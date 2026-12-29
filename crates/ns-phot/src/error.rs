use std::fmt;

/// Every failure names the offending value.
#[derive(Clone, Debug, PartialEq)]
pub enum PhotError {
    /// A file is missing, truncated or not what it claims to be.
    File(String),
    /// An argument is outside the domain where the result is certified.
    Domain(String),
}

impl fmt::Display for PhotError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            PhotError::File(m) => write!(f, "file: {m}"),
            PhotError::Domain(m) => write!(f, "domain: {m}"),
        }
    }
}

impl std::error::Error for PhotError {}

pub type Result<T> = std::result::Result<T, PhotError>;

pub(crate) fn domain<T>(msg: impl Into<String>) -> Result<T> {
    Err(PhotError::Domain(msg.into()))
}
