//! The error type returned by every fallible function in this crate.
use std::path::PathBuf;

/// A specialized [`Result`](std::result::Result) whose error is [`Error`].
pub type Result<T, E = Error> = std::result::Result<T, E>;

/// Errors raised while parsing inputs, loading resources or evaluating baits.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// An I/O operation failed.
    #[error("{context}")]
    Io {
        /// What was being done when the error occurred.
        context: String,
        /// The underlying I/O error.
        #[source]
        source: std::io::Error,
    },

    /// An input record or file could not be parsed.
    #[error("{message}")]
    Parse {
        /// What could not be parsed.
        message: String,
        /// The underlying parse error, when there is one.
        #[source]
        source: Option<Box<dyn std::error::Error + Send + Sync>>,
    },

    /// An in-memory input is invalid, such as a bait whose end precedes its start.
    #[error("{0}")]
    InvalidInput(String),

    /// A tab-separated file could not be read or written.
    #[error(transparent)]
    Tsv(#[from] csv::Error),

    /// A required input file does not exist.
    #[error("{kind} file not found: {}", path.display())]
    FileNotFound {
        /// The kind of file, such as `Mappability` or `RepBase`.
        kind: &'static str,
        /// The missing path.
        path: PathBuf,
    },

    /// A required index file does not exist.
    #[error("{kind} index not found: {}; run `{hint}` to create it", path.display())]
    IndexNotFound {
        /// The kind of index, such as `FASTA` or `Tabix`.
        kind: &'static str,
        /// The missing index path.
        path: PathBuf,
        /// A command that creates the index.
        hint: String,
    },

    /// An external program is not on `$PATH`.
    #[error("`{0}` is not on $PATH")]
    ToolNotFound(String),

    /// An external program failed or wrote unexpected output.
    #[error("{0}")]
    Subprocess(String),

    /// A BLAST database could not be found.
    #[error(
        "BLAST database `{db}` does not exist{}",
        path.as_ref().map(|p| format!(", or in the path at `{}`", p.display())).unwrap_or_default()
    )]
    BlastDatabaseNotFound {
        /// The database name.
        db: String,
        /// The directory searched, when one was given.
        path: Option<PathBuf>,
    },

    /// Baits lie on contigs that an indexed resource does not cover.
    #[error(
        "bait contig(s) not present in the {index} index ({}): {}. Check that contig names \
         match the index (e.g. `chr1` vs `1`) and that the index covers every bait contig.",
        path.display(),
        contigs.join(", ")
    )]
    MissingContigs {
        /// The resource whose index lacks the contigs, such as `mappability`.
        index: &'static str,
        /// The path of the indexed resource.
        path: PathBuf,
        /// The missing contig names.
        contigs: Vec<String>,
    },

    /// A bait has no sequence but the requested analysis needs one.
    #[error("Bait '{0}' has no sequence! Set one.")]
    MissingSequence(String),

    /// A setting is invalid.
    #[error("{0}")]
    InvalidConfig(String),

    /// An error from a caller-supplied backend.
    #[error(transparent)]
    Backend(Box<dyn std::error::Error + Send + Sync>),

    /// An error wrapped with a description of what was being done.
    #[error("{context}")]
    Context {
        /// What was being done when the error occurred.
        context: String,
        /// The underlying error.
        #[source]
        source: Box<Error>,
    },
}

impl Error {
    pub(crate) fn parse(message: impl Into<String>) -> Self {
        Error::Parse {
            message: message.into(),
            source: None,
        }
    }

    pub(crate) fn parse_with(
        message: impl Into<String>,
        source: impl Into<Box<dyn std::error::Error + Send + Sync>>,
    ) -> Self {
        Error::Parse {
            message: message.into(),
            source: Some(source.into()),
        }
    }

    /// Wrap any error from a caller-supplied backend.
    pub fn backend(error: impl Into<Box<dyn std::error::Error + Send + Sync>>) -> Self {
        Error::Backend(error.into())
    }

    /// Wrap this error with a description of what was being done.
    pub fn context(self, context: impl Into<String>) -> Self {
        Error::Context {
            context: context.into(),
            source: Box::new(self),
        }
    }
}

impl From<std::io::Error> for Error {
    fn from(source: std::io::Error) -> Self {
        Error::Io {
            context: "I/O error".to_string(),
            source,
        }
    }
}

/// Attach context to fallible results inside this crate.
pub(crate) trait ResultExt<T> {
    /// Wrap the error with a lazily built description.
    fn context_with<C: Into<String>>(self, f: impl FnOnce() -> C) -> Result<T>;
}

impl<T> ResultExt<T> for std::result::Result<T, std::io::Error> {
    fn context_with<C: Into<String>>(self, f: impl FnOnce() -> C) -> Result<T> {
        self.map_err(|source| Error::Io {
            context: f().into(),
            source,
        })
    }
}

impl<T> ResultExt<T> for Result<T> {
    fn context_with<C: Into<String>>(self, f: impl FnOnce() -> C) -> Result<T> {
        self.map_err(|e| e.context(f()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_io_context_is_displayed_with_source_chain() {
        let err: Result<()> = Err(std::io::Error::other("boom")).context_with(|| "reading x");
        let err = err.unwrap_err();
        assert_eq!(err.to_string(), "reading x");
        assert_eq!(std::error::Error::source(&err).unwrap().to_string(), "boom");
    }

    #[test]
    fn test_context_wraps_inner_error() {
        let err = Error::MissingSequence("b1".to_string()).context("aligning");
        assert_eq!(err.to_string(), "aligning");
        assert!(
            std::error::Error::source(&err)
                .unwrap()
                .to_string()
                .contains("b1")
        );
    }

    #[test]
    fn test_backend_error_is_transparent() {
        let err = Error::backend("custom folder failed");
        assert_eq!(err.to_string(), "custom folder failed");
    }

    #[test]
    fn test_backend_error_can_be_downcast() {
        let err = Error::backend(std::io::Error::from(std::io::ErrorKind::TimedOut));
        let Error::Backend(inner) = &err else {
            panic!("expected a backend error");
        };
        let io = inner.downcast_ref::<std::io::Error>().unwrap();
        assert_eq!(io.kind(), std::io::ErrorKind::TimedOut);
    }

    #[test]
    fn test_parse_error_keeps_its_cause() {
        let cause = "x".parse::<u64>().unwrap_err();
        let err = Error::parse_with("BED line 1: invalid start 'x'", cause);
        assert_eq!(err.to_string(), "BED line 1: invalid start 'x'");
        let source = std::error::Error::source(&err).unwrap();
        assert!(source.downcast_ref::<std::num::ParseIntError>().is_some());
    }

    #[test]
    fn test_blast_database_not_found_mentions_path() {
        let err = Error::BlastDatabaseNotFound {
            db: "db".to_string(),
            path: Some(PathBuf::from("/dbs")),
        };
        assert_eq!(
            err.to_string(),
            "BLAST database `db` does not exist, or in the path at `/dbs`"
        );
    }
}
