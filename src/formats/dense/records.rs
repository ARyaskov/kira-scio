use std::ops::Range;
use std::path::Path;

use crate::error::{ErrorCode, ScioError, ScioResult};
use crate::limits::{ReadLimits, check_limit};
use crate::text_input::TextInput;

pub(super) struct Records<'a> {
    path: &'a Path,
    limits: ReadLimits,
    input: TextInput<'a>,
    delimiter: Option<u8>,
    line: usize,
    record_start: usize,
    physical_line: Vec<u8>,
    record: Vec<u8>,
    fields: Vec<Range<usize>>,
    bom_stripped: bool,
}

pub(super) struct Record<'a> {
    pub line: usize,
    data: &'a str,
    fields: &'a [Range<usize>],
}

impl<'a> Record<'a> {
    pub fn len(&self) -> usize {
        self.fields.len()
    }

    pub fn fields(&self) -> impl Iterator<Item = &'a str> + use<'a> {
        let data = self.data;
        self.fields.iter().map(move |field| &data[field.clone()])
    }
}

impl<'a> Records<'a> {
    pub fn open(path: &'a Path, limits: ReadLimits) -> ScioResult<Self> {
        let name = path
            .file_name()
            .and_then(|name| name.to_str())
            .unwrap_or_default();
        let name = name.to_ascii_lowercase();
        let uncompressed = name.strip_suffix(".gz").unwrap_or(&name);
        let delimiter = if uncompressed.ends_with(".csv") {
            Some(b',')
        } else if uncompressed.ends_with(".tsv") {
            Some(b'\t')
        } else {
            None
        };
        Ok(Self {
            path,
            limits,
            input: TextInput::open(path, limits)?,
            delimiter,
            line: 0,
            record_start: 0,
            physical_line: Vec::new(),
            record: Vec::new(),
            fields: Vec::new(),
            bom_stripped: false,
        })
    }

    pub fn bom_stripped(&self) -> bool {
        self.bom_stripped
    }

    pub fn next(&mut self) -> ScioResult<Option<Record<'_>>> {
        self.record.clear();
        let mut framing = Framing::default();
        while self.input.next_raw(&mut self.physical_line)? {
            self.line += 1;
            let raw = if self.line == 1 {
                let stripped = self.physical_line.strip_prefix("\u{feff}".as_bytes());
                self.bom_stripped = stripped.is_some();
                stripped.unwrap_or(&self.physical_line)
            } else {
                &self.physical_line
            };
            let content = match raw.strip_suffix(b"\n") {
                Some(without_lf) => without_lf.strip_suffix(b"\r").unwrap_or(without_lf),
                None => raw,
            };
            if self.record.is_empty() {
                if is_ignored(content, self.delimiter) {
                    continue;
                }
                self.record_start = self.line;
            }

            check_limit(
                self.record.len().saturating_add(raw.len()),
                self.limits.max_line_bytes,
                "decoded table record size",
                self.path,
            )?;
            framing.inspect(content, self.delimiter, self.path, self.line)?;
            if framing.state == QuoteState::Quoted {
                self.record.extend_from_slice(raw);
                continue;
            }

            self.record.extend_from_slice(content);
            let delimiter = *self.delimiter.get_or_insert({
                if framing.commas > framing.tabs {
                    b','
                } else {
                    b'\t'
                }
            });
            let separators = if delimiter == b',' {
                framing.commas
            } else {
                framing.tabs
            };
            check_limit(
                separators.saturating_add(1),
                self.limits.max_axis_len.saturating_add(1),
                "table record field count",
                self.path,
            )?;
            self.fields.clear();
            decode_fields(
                &mut self.record,
                delimiter,
                &mut self.fields,
                self.path,
                self.record_start,
            )?;
            let data = std::str::from_utf8(&self.record).map_err(|error| {
                ScioError::new(ErrorCode::Io, "input is not valid UTF-8")
                    .with_path(self.path)
                    .with_source(error)
            })?;
            return Ok(Some(Record {
                line: self.record_start,
                data,
                fields: &self.fields,
            }));
        }
        if !self.record.is_empty() {
            return Err(quote_error(
                self.path,
                self.record_start,
                "unterminated quoted field",
            ));
        }
        Ok(None)
    }
}

fn is_ignored(line: &[u8], delimiter: Option<u8>) -> bool {
    let body = line.trim_ascii_start();
    body.starts_with(b"#")
        || (body.is_empty() && (delimiter == Some(b',') || !line.contains(&b'\t')))
}

#[derive(Clone, Copy, Default, PartialEq, Eq)]
enum QuoteState {
    #[default]
    Start,
    Bare,
    Quoted,
    AfterQuote,
}

#[derive(Default)]
struct Framing {
    state: QuoteState,
    commas: usize,
    tabs: usize,
}

impl Framing {
    // When sniffing a header, recognize candidate delimiters only outside
    // quotes. The decoder subsequently validates the chosen delimiter.
    fn inspect(
        &mut self,
        line: &[u8],
        delimiter: Option<u8>,
        path: &Path,
        number: usize,
    ) -> ScioResult<()> {
        for &byte in line {
            let is_separator = match delimiter {
                Some(delimiter) => byte == delimiter,
                None => matches!(byte, b',' | b'\t'),
            };
            self.state = match (self.state, byte, is_separator) {
                (QuoteState::Quoted, b'"', _) => QuoteState::AfterQuote,
                (QuoteState::Quoted, _, _) | (QuoteState::AfterQuote, b'"', _) => {
                    QuoteState::Quoted
                }
                (_, _, true) => {
                    self.commas += usize::from(byte == b',');
                    self.tabs += usize::from(byte == b'\t');
                    QuoteState::Start
                }
                (QuoteState::Start, b'"', _) => QuoteState::Quoted,
                (QuoteState::Bare, b'"', _) => {
                    return Err(quote_error(path, number, "quote inside an unquoted field"));
                }
                (QuoteState::AfterQuote, _, _) => {
                    return Err(quote_error(
                        path,
                        number,
                        "unexpected character after closing quote",
                    ));
                }
                _ => QuoteState::Bare,
            };
        }
        Ok(())
    }
}

fn decode_fields(
    record: &mut Vec<u8>,
    delimiter: u8,
    fields: &mut Vec<Range<usize>>,
    path: &Path,
    line: usize,
) -> ScioResult<()> {
    if !record.contains(&b'"') {
        let mut start = 0;
        for (position, &byte) in record.iter().enumerate() {
            if byte == delimiter {
                fields.push(start..position);
                start = position + 1;
            }
        }
        fields.push(start..record.len());
        return Ok(());
    }
    let mut source = 0;
    let mut destination = 0;
    while source <= record.len() {
        let start = destination;
        if record.get(source) == Some(&b'"') {
            source += 1;
            loop {
                match record.get(source).copied() {
                    Some(b'"') if record.get(source + 1) == Some(&b'"') => {
                        record[destination] = b'"';
                        destination += 1;
                        source += 2;
                    }
                    Some(b'"') => {
                        source += 1;
                        break;
                    }
                    Some(byte) => {
                        record[destination] = byte;
                        destination += 1;
                        source += 1;
                    }
                    None => return Err(quote_error(path, line, "unterminated quoted field")),
                }
            }
            if record.get(source).is_some_and(|&byte| byte != delimiter) {
                return Err(quote_error(
                    path,
                    line,
                    "unexpected character after closing quote",
                ));
            }
        } else {
            while let Some(byte) = record.get(source).copied() {
                if byte == delimiter {
                    break;
                }
                if byte == b'"' {
                    return Err(quote_error(path, line, "quote inside an unquoted field"));
                }
                record[destination] = byte;
                destination += 1;
                source += 1;
            }
        }
        fields.push(start..destination);
        source += 1;
    }
    record.truncate(destination);
    Ok(())
}

fn quote_error(path: &Path, line: usize, reason: &str) -> ScioError {
    ScioError::new(ErrorCode::ParseError, format!("line {line}: {reason}")).with_path(path)
}
