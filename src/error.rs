use std::fmt;

/// Error type produced by `nimer-cad-solids` parsers, evaluators, tessellators, and writers.
#[derive(Debug, Clone, PartialEq)]
pub enum SolidError {
    /// Input stream header or syntax is malformed.
    Parse { offset: usize, message: String },
    /// Binary stream failed bounds or tag decoding.
    BinaryDecode { byte_offset: usize, message: String },
    /// Entity pointer (`$N`) points outside the record table or to the wrong kind.
    InvalidReference { index: i64, expected: &'static str },
    /// Geometric parameters are degenerate (zero radius, fewer than 3 polygon vertices, etc.).
    InvalidGeometry(String),
    /// Serialization or JSON/IO conversion failure.
    Serialization(String),
}

impl fmt::Display for SolidError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SolidError::Parse { offset, message } => {
                write!(f, "parse error at token/offset {offset}: {message}")
            }
            SolidError::BinaryDecode {
                byte_offset,
                message,
            } => {
                write!(
                    f,
                    "binary SAB decode error at byte {byte_offset}: {message}"
                )
            }
            SolidError::InvalidReference { index, expected } => {
                write!(f, "invalid entity reference ${index} (expected {expected})")
            }
            SolidError::InvalidGeometry(msg) => write!(f, "invalid geometry: {msg}"),
            SolidError::Serialization(msg) => write!(f, "serialization error: {msg}"),
        }
    }
}

impl std::error::Error for SolidError {}
