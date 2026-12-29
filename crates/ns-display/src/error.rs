use std::fmt;

/// Every failure names the offending value.
#[derive(Clone, Debug, PartialEq)]
pub enum DisplayError {
    /// A file is missing, truncated or not what it claims to be.
    File(String),
    /// An argument is outside the domain where the result is certified.
    Domain(String),
}

impl fmt::Display for DisplayError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            DisplayError::File(m) => write!(f, "file: {m}"),
            DisplayError::Domain(m) => write!(f, "domain: {m}"),
        }
    }
}

impl std::error::Error for DisplayError {}

pub type Result<T> = std::result::Result<T, DisplayError>;

pub(crate) fn domain<T>(msg: impl Into<String>) -> Result<T> {
    Err(DisplayError::Domain(msg.into()))
}
