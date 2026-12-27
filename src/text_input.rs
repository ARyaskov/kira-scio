use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use flate2::bufread::MultiGzDecoder;

use crate::error::{ErrorCode, ScioError, ScioResult};
use crate::limits::{ReadLimits, limit_error};

/// Collects at most one byte past the applicable limit to distinguish an exact
/// boundary from a longer record. Counts decoded bytes for gzip inputs.
pub(crate) struct TextInput<'a> {
    path: &'a Path,
    reader: BufReader<Box<dyn Read>>,
    limits: ReadLimits,
    remaining: u64,
}

impl<'a> TextInput<'a> {
    pub(crate) fn open(path: &'a Path, limits: ReadLimits) -> ScioResult<Self> {
        let file = File::open(path).map_err(|e| {
            let code = if e.kind() == std::io::ErrorKind::NotFound {
                ErrorCode::MissingFile
            } else {
                ErrorCode::Io
            };
            ScioError::new(code, e.to_string())
                .with_path(path)
                .with_source(e)
        })?;
        let reader: Box<dyn Read> = if path
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
        {
            Box::new(MultiGzDecoder::new(BufReader::with_capacity(
                64 * 1024,
                file,
            )))
        } else {
            Box::new(file)
        };
        Ok(Self {
            path,
            reader: BufReader::new(reader),
            limits,
            remaining: limits.max_text_bytes,
        })
    }

    /// Reads a physical line without dropping its terminator.
    pub(crate) fn next_raw(&mut self, buffer: &mut Vec<u8>) -> ScioResult<bool> {
        buffer.clear();
        let limit = self.remaining.min(self.limits.max_line_bytes as u64);
        let count = (&mut self.reader)
            .take(limit.saturating_add(1))
            .read_until(b'\n', buffer)
            .map_err(|e| ScioError::from(e).with_path(self.path))?;
        if count as u64 > self.remaining {
            return Err(limit_error(
                "decoded text size",
                self.limits.max_text_bytes,
                self.path,
            ));
        }
        if count > self.limits.max_line_bytes {
            return Err(limit_error(
                "decoded line size",
                self.limits.max_line_bytes,
                self.path,
            ));
        }
        self.remaining -= count as u64;
        Ok(count != 0)
    }

    pub(crate) fn next(&mut self, buffer: &mut Vec<u8>) -> ScioResult<bool> {
        let found = self.next_raw(buffer)?;
        // Match BufRead::lines: remove LF and an immediately preceding CR.
        if buffer.last() == Some(&b'\n') {
            buffer.pop();
            if buffer.last() == Some(&b'\r') {
                buffer.pop();
            }
        }
        Ok(found)
    }

    pub(crate) fn next_str<'b>(&mut self, buffer: &'b mut Vec<u8>) -> ScioResult<Option<&'b str>> {
        if !self.next(buffer)? {
            return Ok(None);
        }
        std::str::from_utf8(buffer).map(Some).map_err(|e| {
            ScioError::new(ErrorCode::Io, "input is not valid UTF-8")
                .with_path(self.path)
                .with_source(e)
        })
    }
}
