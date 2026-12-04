//! Fetch bait sequences from an indexed reference FASTA.

use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

use bio::io::fasta::IndexedReader;
use log::warn;

use crate::error::{Error, Result};
use crate::intervals::Bait;
use crate::sequence;

/// An indexed reference FASTA (`.fai` required) shared behind a lock.
pub struct Reference {
    path: PathBuf,
    reader: Mutex<IndexedReader<File>>,
}

impl std::fmt::Debug for Reference {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Reference")
            .field("path", &self.path)
            .finish()
    }
}

impl Reference {
    /// Open the FASTA at `path`, failing when it or its `.fai` index is missing.
    pub fn open(path: impl Into<PathBuf>) -> Result<Self> {
        let path = path.into();
        if !path.exists() {
            return Err(Error::FileNotFound {
                kind: "Reference",
                path,
            });
        }
        let fai = {
            let mut p = path.as_os_str().to_owned();
            p.push(".fai");
            PathBuf::from(p)
        };
        if !fai.exists() {
            return Err(Error::IndexNotFound {
                kind: "FASTA",
                hint: format!("samtools faidx {}", path.display()),
                path: fai,
            });
        }
        let reader = IndexedReader::from_file(&path).map_err(|e| {
            Error::Parse(format!(
                "Cannot open indexed FASTA: {}: {e:#}",
                path.display()
            ))
        })?;
        Ok(Reference {
            path,
            reader: Mutex::new(reader),
        })
    }

    /// The path of the FASTA.
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// Fetch the sequence under `bait`, reverse complemented when it is on the minus strand.
    ///
    /// A region missing from the reference is an [`Error::Io`].
    pub fn fetch(&self, bait: &Bait) -> Result<String> {
        let mut reader = self
            .reader
            .lock()
            .map_err(|_| Error::InvalidConfig("reference reader lock is poisoned".to_string()))?;
        reader
            .fetch(&bait.chrom, bait.start, bait.end)
            .map_err(|source| Error::Io {
                context: format!("Cannot fetch FASTA region for bait '{}'", bait.name),
                source,
            })?;
        let mut seq_bytes = Vec::new();
        reader.read(&mut seq_bytes).map_err(|source| Error::Io {
            context: format!("Cannot read FASTA sequence for bait '{}'", bait.name),
            source,
        })?;
        let seq = String::from_utf8_lossy(&seq_bytes).into_owned();
        if bait.strand == Some('-') {
            sequence::reverse_complement(&seq).map_err(|e| {
                e.context(format!(
                    "Cannot reverse-complement sequence for bait '{}'",
                    bait.name
                ))
            })
        } else {
            Ok(seq)
        }
    }

    /// Set the sequence of every bait that lacks one, logging a warning for each region that cannot be read.
    pub fn fill_sequences(&self, baits: &mut [Bait]) -> Result<()> {
        for bait in baits.iter_mut().filter(|b| b.sequence.is_none()) {
            match self.fetch(bait) {
                Ok(seq) => bait.sequence = Some(seq),
                Err(Error::Io { context, source }) => {
                    warn!(target: crate::LOG_TARGET, "{context}: {source}")
                }
                Err(e) => return Err(e),
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/blast/hs38DH-chr3:129530791-129531030.fa")
    }

    #[test]
    fn test_open_rejects_missing_file() {
        let err = Reference::open("/nonexistent/ref.fa").unwrap_err();
        assert!(matches!(err, Error::FileNotFound { .. }));
    }

    #[test]
    fn test_open_rejects_missing_fai() {
        let mut f = tempfile::NamedTempFile::new().unwrap();
        std::io::Write::write_all(&mut f, b">chr1\nACGT\n").unwrap();
        let err = Reference::open(f.path()).unwrap_err();
        assert!(matches!(err, Error::IndexNotFound { kind: "FASTA", .. }));
        assert!(err.to_string().contains("FASTA index not found"));
    }

    #[test]
    fn test_fetch_returns_sequence() {
        let reference = Reference::open(fixture()).unwrap();
        let seq = reference
            .fetch(&Bait::new("test-contig", 0, 30, "b"))
            .unwrap();
        assert_eq!(seq.len(), 30);
        assert_eq!(&seq[..4], "CTAG");
    }

    #[test]
    fn test_fetch_unknown_contig_is_io_error() {
        let reference = Reference::open(fixture()).unwrap();
        let err = reference
            .fetch(&Bait::new("nonexistent_chrom_xyz", 0, 10, "b"))
            .unwrap_err();
        assert!(matches!(err, Error::Io { .. }));
        assert!(
            err.to_string()
                .contains("Cannot fetch FASTA region for bait 'b'")
        );
    }

    #[test]
    fn test_fill_sequences_skips_existing_and_unknown() {
        let reference = Reference::open(fixture()).unwrap();
        let mut baits = vec![
            Bait::with_sequence("test-contig", 0, 4, "kept", "AAAA"),
            Bait::new("test-contig", 0, 10, "filled"),
            Bait::new("nonexistent_chrom_xyz", 0, 10, "missing"),
        ];
        reference.fill_sequences(&mut baits).unwrap();
        assert_eq!(baits[0].sequence.as_deref(), Some("AAAA"));
        assert_eq!(baits[1].sequence.as_ref().map(String::len), Some(10));
        assert!(baits[2].sequence.is_none());
    }
}
