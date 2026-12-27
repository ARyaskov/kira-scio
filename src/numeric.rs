//! Sealed numeric conversions for text, HDF5 and duplicate reduction.
use crate::{ErrorCode, IngestReport, ScioError, ScioResult};

mod sealed {
    pub trait Sealed {}
    impl Sealed for u32 {}
    impl Sealed for u64 {}
    impl Sealed for f32 {}
    impl Sealed for f64 {}
}

fn invalid(reason: &str) -> ScioError {
    ScioError::new(ErrorCode::ValidationError, reason)
}

/// Supported matrix storage types. Unsigned reads never truncate, wrap or round.
pub trait Scalar:
    sealed::Sealed + Copy + Default + PartialEq + PartialOrd + std::fmt::Debug
{
    const INTEGER: bool;
    fn as_f64(self) -> f64;
    fn is_finite(self) -> bool {
        self.as_f64().is_finite()
    }
    fn as_count(self) -> Option<u64>;
    #[doc(hidden)]
    fn integer(value: i128, strict: bool, report: &mut IngestReport) -> ScioResult<Self>;
    #[doc(hidden)]
    fn real(value: f64, strict: bool, report: &mut IngestReport) -> ScioResult<Self>;
    #[doc(hidden)]
    fn sum(
        values: &[Self],
        cell: usize,
        gene: u32,
        strict: bool,
        report: &mut IngestReport,
    ) -> ScioResult<Self>;
}

macro_rules! counts {
    ($ty:ty) => {
        impl Scalar for $ty {
            const INTEGER: bool = true;
            fn as_f64(self) -> f64 {
                self as f64
            }
            fn as_count(self) -> Option<u64> {
                Some(self.into())
            }
            fn integer(value: i128, _: bool, _: &mut IngestReport) -> ScioResult<Self> {
                Self::try_from(value)
                    .map_err(|_| invalid("count is negative or exceeds the output type"))
            }
            fn real(value: f64, strict: bool, r: &mut IngestReport) -> ScioResult<Self> {
                if !value.is_finite() || value.fract() != 0.0 {
                    return Err(invalid("expected a finite integer count"));
                }
                Self::integer(value as i128, strict, r)
            }
            fn sum(
                values: &[Self],
                cell: usize,
                gene: u32,
                _: bool,
                _: &mut IngestReport,
            ) -> ScioResult<Self> {
                values
                    .iter()
                    .try_fold(0 as Self, |a, &v| a.checked_add(v))
                    .ok_or_else(|| invalid(&format!("count overflow at cell {cell}, gene {gene}")))
            }
        }
    };
}
counts!(u32);
counts!(u64);

macro_rules! floats {
    ($ty:ty) => {
        impl Scalar for $ty {
            const INTEGER: bool = false;
            fn as_f64(self) -> f64 {
                self.into()
            }
            fn as_count(self) -> Option<u64> {
                None
            }
            fn integer(value: i128, strict: bool, r: &mut IngestReport) -> ScioResult<Self> {
                // Every supported floating-point format represents these counts exactly.
                if (0..=16_777_216).contains(&value) {
                    return Ok(value as u32 as Self);
                }
                r.negative_inputs += usize::from(value < 0);
                let result = value as Self;
                if result as i128 != value || result as f64 >= 2.0f64.powi(127) {
                    if strict {
                        return Err(invalid("inexact integer conversion; use an integer reader"));
                    }
                    r.precision_loss_count += 1;
                }
                Ok(result)
            }
            fn real(value: f64, strict: bool, r: &mut IngestReport) -> ScioResult<Self> {
                let result = value as Self;
                r.negative_inputs += usize::from(value < 0.0);
                r.fractional_inputs += usize::from(value.is_finite() && value.fract() != 0.);
                if value.is_finite() && (result as f64) != value {
                    if strict
                        && ((value.fract() == 0.0 && value.abs() <= u64::MAX as f64)
                            || result == 0.0
                            || !result.is_finite())
                    {
                        return Err(invalid(
                            "value outside the exact storage range; use a wider reader",
                        ));
                    }
                    r.precision_loss_count += 1;
                    r.underflow_count += usize::from(result == 0.0);
                }
                Ok(result)
            }
            fn sum(
                values: &[Self],
                cell: usize,
                gene: u32,
                strict: bool,
                r: &mut IngestReport,
            ) -> ScioResult<Self> {
                if let [v] = values {
                    return Ok(*v);
                }
                if values
                    .iter()
                    .all(|v| v.as_f64().fract() == 0.0 && v.as_f64().abs() <= u64::MAX as f64)
                {
                    // A slice cannot have enough entries to overflow i128 at this magnitude.
                    let exact = values.iter().map(|v| v.as_f64() as i128).sum::<i128>();
                    let negatives = r.negative_inputs;
                    let result = Self::integer(exact, strict, r);
                    r.negative_inputs = negatives;
                    return result;
                }
                // Neumaier compensation keeps small terms when large opposite signs cancel.
                let (mut sum, mut correction) = (0.0f64, 0.0f64);
                for &v in values {
                    let x = v.as_f64();
                    let next = sum + x;
                    correction += if sum.abs() >= x.abs() {
                        (sum - next) + x
                    } else {
                        (x - next) + sum
                    };
                    sum = next;
                }
                let total = sum + correction;
                if !(total as Self).is_finite() {
                    if strict {
                        return Err(invalid(&format!(
                            "non-finite sum at cell {cell}, gene {gene}"
                        )));
                    }
                    r.dropped_non_finite_sums += 1;
                    return Ok(0.0);
                }
                let counts = (r.negative_inputs, r.fractional_inputs);
                let result = Self::real(total, strict, r);
                (r.negative_inputs, r.fractional_inputs) = counts;
                result
            }
        }
    };
}
floats!(f32);
floats!(f64);

pub(crate) fn token<T: Scalar>(
    raw: &str,
    integer: bool,
    strict: bool,
    report: &mut IngestReport,
) -> ScioResult<T> {
    let bad = || ScioError::new(ErrorCode::ParseError, "invalid numeric field");
    if let Ok(v) = raw.parse::<i128>() {
        return T::integer(v, strict, report);
    }
    if integer || T::INTEGER {
        return Err(bad());
    }
    let v = raw.parse::<f64>().map_err(|_| bad())?;
    if v == 0.
        && raw
            .split(['e', 'E'])
            .next()
            .is_some_and(|s| s.bytes().any(|b| matches!(b, b'1'..=b'9')))
    {
        if strict {
            return Err(invalid("underflow in floating-point input"));
        }
        report.underflow_count += 1;
    }
    T::real(v, strict, report)
}

#[cfg(feature = "hdf5")]
mod hdf {
    use super::*;
    use hdf5::{Dataset, types::TypeDescriptor};
    use std::{ops::Range, path::Path};

    pub(crate) fn read_dense<T: Scalar>(
        ds: &Dataset,
        rows: Range<usize>,
        cols: Range<usize>,
        strict: bool,
        report: &mut IngestReport,
        source: &Path,
    ) -> ScioResult<Vec<T>> {
        convert(ds, rows, Some(cols), strict, report, source)
    }
    #[cfg(any(feature = "h5ad", feature = "tenx-h5"))]
    pub(crate) fn read_block<T: Scalar>(
        ds: &Dataset,
        range: Range<usize>,
        strict: bool,
        report: &mut IngestReport,
        source: &Path,
    ) -> ScioResult<Vec<T>> {
        convert(ds, range, None, strict, report, source)
    }

    fn convert<T: Scalar>(
        ds: &Dataset,
        range: Range<usize>,
        cols: Option<Range<usize>>,
        strict: bool,
        report: &mut IngestReport,
        source: &Path,
    ) -> ScioResult<Vec<T>> {
        let fail =
            |e: hdf5::Error| ScioError::new(ErrorCode::ParseError, e.to_string()).with_path(source);
        macro_rules! read {
            ($ty:ty,$method:ident) => {{
                let convert = |&value: &$ty| {
                    T::$method(value.into(), strict, report).map_err(|e| e.with_path(source))
                };
                if let Some(cols) = cols {
                    ds.read_slice_2d::<$ty, _>((range, cols))
                        .map_err(fail)?
                        .iter()
                        .map(convert)
                        .collect()
                } else {
                    ds.read_slice_1d::<$ty, _>(range)
                        .map_err(fail)?
                        .iter()
                        .map(convert)
                        .collect()
                }
            }};
        }
        match ds.dtype().and_then(|ty| ty.to_descriptor()).map_err(fail)? {
            TypeDescriptor::Unsigned(hdf5::types::IntSize::U4) => read!(u32, integer),
            TypeDescriptor::Integer(hdf5::types::IntSize::U4) => read!(i32, integer),
            TypeDescriptor::Integer(_) => read!(i64, integer),
            TypeDescriptor::Unsigned(_) => read!(u64, integer),
            TypeDescriptor::Float(_) => read!(f64, real),
            _ => Err(invalid("unsupported HDF5 numeric type").with_path(source)),
        }
    }
}
#[cfg(any(feature = "h5ad", feature = "tenx-h5"))]
pub(crate) use hdf::read_block;
#[cfg(feature = "hdf5")]
pub(crate) use hdf::read_dense;
