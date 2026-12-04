//! Sequence alignment: the [`Aligner`] trait and its default `blastn` implementation.
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::thread;

use serde::Deserialize;

use crate::error::{Error, Result, ResultExt};

/// BLASTn format-6 output record (12 standard columns).
#[derive(Debug, Clone, Deserialize)]
pub struct BlastHitFormat6 {
    /// Query sequence identifier.
    pub qseqid: String,
    /// Subject (database) sequence identifier.
    pub sseqid: String,
    /// Percentage of identical positions (0–100).
    pub pident: f64,
    /// Alignment length in bases.
    pub length: u32,
    /// Number of mismatched positions.
    pub mismatch: u32,
    /// Number of gap-open events.
    pub gapopen: u32,
    /// Start position of the alignment on the query (1-based).
    pub qstart: u32,
    /// End position of the alignment on the query (1-based).
    pub qend: u32,
    /// Start position of the alignment on the subject (1-based).
    pub sstart: u32,
    /// End position of the alignment on the subject (1-based).
    pub send: u32,
    /// Expect value (e-value) of the alignment.
    pub evalue: f64,
    /// Bit score of the alignment.
    pub bitscore: f64,
}

/// An aligner that reports hits for a batch of query sequences.
///
/// The evaluator calls [`Aligner::align_batch`] once per batch of baits and may
/// align several batches at once from different threads. Hits need not be
/// sorted; the evaluator orders them best first by e-value, then identity,
/// then subject name and position. Subject coordinates are 1-based, and
/// `sstart > send` denotes a minus-strand alignment, as in BLAST.
pub trait Aligner: Send + Sync {
    /// Align `sequences` and return one list of hits per sequence, in input order.
    fn align_batch(&self, sequences: &[&str]) -> Result<Vec<Vec<BlastHitFormat6>>>;
}

/// The default [`Aligner`]: runs a `blastn` subprocess per batch.
#[derive(Debug, Clone)]
pub struct BlastnAligner {
    db: String,
    db_path: Option<PathBuf>,
    dust: bool,
    threads: usize,
}

impl BlastnAligner {
    /// Align against the BLAST database `db`, looked up in `db_path` or `$BLASTDB`.
    ///
    /// DUST masking is off and `blastn` uses one thread unless changed with
    /// [`with_dust`](Self::with_dust) and [`with_threads`](Self::with_threads).
    /// Fails when `blastn` is not on `$PATH` or the database does not exist.
    pub fn new(db: impl Into<String>, db_path: Option<PathBuf>) -> Result<Self> {
        let db = db.into();
        if !crate::on_path("blastn") {
            return Err(Error::ToolNotFound("blastn".to_string()));
        }
        if !database_exists(&db, db_path.as_deref()) {
            return Err(Error::BlastDatabaseNotFound { db, path: db_path });
        }
        Ok(Self::unchecked(db, db_path))
    }

    pub(crate) fn unchecked(db: impl Into<String>, db_path: Option<PathBuf>) -> Self {
        BlastnAligner {
            db: db.into(),
            db_path,
            dust: false,
            threads: 1,
        }
    }

    /// Enable or disable DUST low-complexity masking of query sequences.
    pub fn with_dust(mut self, dust: bool) -> Self {
        self.dust = dust;
        self
    }

    /// Set the number of threads each `blastn` subprocess uses (`-num_threads`).
    pub fn with_threads(mut self, threads: usize) -> Self {
        self.threads = threads;
        self
    }
}

impl Aligner for BlastnAligner {
    /// Each sequence is written to the query FASTA under its zero-based batch index
    /// (`>{i}`), so hits route back to their query whatever the bait names are. The
    /// query is streamed to `blastn` via stdin and hits are read from stdout.
    fn align_batch(&self, sequences: &[&str]) -> Result<Vec<Vec<BlastHitFormat6>>> {
        if sequences.is_empty() {
            return Ok(vec![]);
        }

        let mut query = Vec::new();
        for (i, seq) in sequences.iter().enumerate() {
            writeln!(query, ">{i}\n{seq}")?;
        }

        let mut cmd = Command::new("blastn");
        cmd.arg("-query")
            .arg("-")
            .arg("-out")
            .arg("-")
            .arg("-outfmt")
            .arg("6")
            .arg("-db")
            .arg(&self.db)
            .arg("-dust")
            .arg(if self.dust { "yes" } else { "no" })
            .arg("-num_threads")
            .arg(self.threads.to_string())
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped());

        if let Some(db_path) = &self.db_path {
            cmd.env("BLASTDB", db_path);
        }

        let mut child = cmd
            .spawn()
            .context_with(|| "Failed to execute `blastn`; ensure it is on $PATH")?;

        // Write from a thread so a full stdout pipe cannot deadlock the query write.
        let mut stdin = child.stdin.take().unwrap();
        let writer = thread::spawn(move || stdin.write_all(&query));

        let output = child
            .wait_with_output()
            .context_with(|| "Failed to wait for `blastn`")?;
        // A failed blastn closes stdin early, so report its exit status before any BrokenPipe.
        let write_result = writer.join().unwrap();

        if !output.status.success() {
            let stderr = String::from_utf8_lossy(&output.stderr);
            let stderr = stderr.trim();
            return Err(Error::Subprocess(if stderr.is_empty() {
                format!("blastn exited with non-zero status: {}", output.status)
            } else {
                format!(
                    "blastn exited with non-zero status: {}\n{}",
                    output.status, stderr
                )
            }));
        }

        write_result.context_with(|| "Failed to write query to blastn stdin")?;

        let mut hits_by_index: std::collections::HashMap<usize, Vec<BlastHitFormat6>> =
            std::collections::HashMap::new();
        let mut rdr = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .has_headers(false)
            .from_reader(output.stdout.as_slice());
        for result in rdr.deserialize::<BlastHitFormat6>() {
            let hit = result?;
            let idx: usize = hit
                .qseqid
                .parse()
                .map_err(|e| Error::parse_with(format!("Malformed query id: {}", hit.qseqid), e))?;
            hits_by_index.entry(idx).or_default().push(hit);
        }

        Ok((0..sequences.len())
            .map(|i| hits_by_index.remove(&i).unwrap_or_default())
            .collect())
    }
}

/// Sort hits best first: by e-value ascending, identity descending, then subject name and start.
pub(crate) fn sort_hits(hits: &mut [BlastHitFormat6]) {
    hits.sort_by(|a, b| {
        a.evalue
            .total_cmp(&b.evalue)
            .then_with(|| b.pident.total_cmp(&a.pident))
            .then_with(|| a.sseqid.cmp(&b.sseqid))
            .then_with(|| a.sstart.cmp(&b.sstart))
    });
}

/// Check that the BLAST database exists by looking for index files.
///
/// Checks for `.nsq` / `.nal` (BLAST v4), `.nsi` (BLAST v5), and sharded
/// volume files `.00.nsq` (multi-volume databases such as `nt`).
///
/// When `db_path` is `None`, also searches every directory listed in `$BLASTDB`,
/// which may hold several paths separated as in `$PATH`.
pub fn database_exists(db: &str, db_path: Option<&Path>) -> bool {
    // Single-volume extensions (v4 and v5).
    let exts = ["nsq", "nal", "nsi"];
    // First-volume extensions for sharded databases.
    let sharded_exts = ["00.nsq", "00.nal"];

    let search_paths: Vec<PathBuf> = {
        let mut paths = Vec::new();
        if let Some(p) = db_path {
            paths.push(p.to_path_buf());
        } else {
            // Fall back to $BLASTDB when no explicit path is given.
            if let Some(blastdb) = std::env::var_os("BLASTDB") {
                paths.extend(std::env::split_paths(&blastdb));
            }
            // Also check the current directory / relative path.
            paths.push(PathBuf::new());
        }
        paths
    };

    for dir in &search_paths {
        let in_dir = |ext: &str| -> PathBuf {
            if dir.as_os_str().is_empty() {
                PathBuf::from(format!("{db}.{ext}"))
            } else {
                dir.join(format!("{db}.{ext}"))
            }
        };
        let found = exts.iter().any(|e| in_dir(e).exists())
            || sharded_exts.iter().any(|e| in_dir(e).exists());
        if found {
            return true;
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::skip_if_missing;

    #[test]
    fn test_blast_hit_sort_by_evalue() {
        let mut hits = [
            BlastHitFormat6 {
                qseqid: "0".to_string(),
                sseqid: "chr1".to_string(),
                pident: 100.0,
                length: 100,
                mismatch: 0,
                gapopen: 0,
                qstart: 1,
                qend: 100,
                sstart: 1,
                send: 100,
                evalue: 1e-5,
                bitscore: 200.0,
            },
            BlastHitFormat6 {
                qseqid: "0".to_string(),
                sseqid: "chr2".to_string(),
                pident: 95.0,
                length: 100,
                mismatch: 5,
                gapopen: 0,
                qstart: 1,
                qend: 100,
                sstart: 1,
                send: 100,
                evalue: 1e-2,
                bitscore: 150.0,
            },
        ];
        // already sorted; swap and re-sort
        hits.swap(0, 1);
        sort_hits(&mut hits);
        assert_eq!(hits[0].evalue, 1e-5);
        assert_eq!(hits[1].evalue, 1e-2);
    }

    #[test]
    fn test_blastn_aligner_new_errors_for_missing_database() {
        skip_if_missing!("blastn");
        let err = BlastnAligner::new("definitely_nonexistent_blast_db_xyz123", None).unwrap_err();
        assert!(matches!(err, Error::BlastDatabaseNotFound { .. }));
        assert!(err.to_string().contains("does not exist"));
    }

    #[test]
    fn test_blastn_aligner_new_errors_when_blastn_not_on_path() {
        if crate::on_path("blastn") {
            return;
        }
        let err = BlastnAligner::new("some_db", None).unwrap_err();
        assert!(matches!(err, Error::ToolNotFound(ref t) if t == "blastn"));
    }

    #[test]
    fn test_database_exists_returns_false_for_missing_db() {
        assert!(!database_exists("nonexistent_db_xyz", None));
    }

    #[test]
    fn test_database_exists_returns_false_for_nonexistent_sharded() {
        assert!(!database_exists("nonexistent_sharded_db", None));
    }

    #[test]
    fn test_align_batch_empty_returns_empty_without_blastn() {
        let runner = BlastnAligner::unchecked("dummy_db", None);
        let results = runner.align_batch(&[]).unwrap();
        assert!(results.is_empty());
    }

    #[test]
    fn test_database_exists_with_nsq_file() {
        let dir = tempfile::TempDir::new().unwrap();
        std::fs::File::create(dir.path().join("mydb.nsq")).unwrap();
        assert!(database_exists("mydb", Some(dir.path())));
    }

    #[test]
    fn test_database_exists_with_sharded_nsq_file() {
        let dir = tempfile::TempDir::new().unwrap();
        std::fs::File::create(dir.path().join("mydb.00.nsq")).unwrap();
        assert!(database_exists("mydb", Some(dir.path())));
    }

    #[test]
    fn test_database_exists_with_nal_file() {
        let dir = tempfile::TempDir::new().unwrap();
        std::fs::File::create(dir.path().join("mydb.nal")).unwrap();
        assert!(database_exists("mydb", Some(dir.path())));
    }

    #[test]
    fn test_blast_hit_format6_deserialize_from_tsv() {
        let tsv = "query1\tchr1\t100.0\t100\t0\t0\t1\t100\t1\t100\t1e-50\t200.0\n";
        let mut rdr = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .has_headers(false)
            .from_reader(tsv.as_bytes());
        let hit: BlastHitFormat6 = rdr
            .deserialize::<BlastHitFormat6>()
            .next()
            .unwrap()
            .unwrap();
        assert_eq!(hit.qseqid, "query1");
        assert_eq!(hit.sseqid, "chr1");
        assert!((hit.pident - 100.0).abs() < 1e-9);
        assert_eq!(hit.length, 100);
        assert_eq!(hit.mismatch, 0);
        assert_eq!(hit.gapopen, 0);
        assert_eq!(hit.qstart, 1);
        assert_eq!(hit.qend, 100);
        assert_eq!(hit.sstart, 1);
        assert_eq!(hit.send, 100);
        assert!((hit.evalue - 1e-50).abs() < 1e-60);
        assert!((hit.bitscore - 200.0).abs() < 1e-9);
    }

    #[test]
    fn test_sort_hits_places_nan_evalue_last() {
        let make_hit = |sseqid: &str, evalue: f64| BlastHitFormat6 {
            qseqid: "0".to_string(),
            sseqid: sseqid.to_string(),
            pident: 100.0,
            length: 100,
            mismatch: 0,
            gapopen: 0,
            qstart: 1,
            qend: 100,
            sstart: 1,
            send: 100,
            evalue,
            bitscore: 200.0,
        };
        let mut hits = [
            make_hit("nan", f64::NAN),
            make_hit("worse", 1e-2),
            make_hit("best", 1e-9),
        ];
        sort_hits(&mut hits);
        let order: Vec<&str> = hits.iter().map(|h| h.sseqid.as_str()).collect();
        assert_eq!(order, ["best", "worse", "nan"]);
    }

    #[test]
    fn test_blast_hit_sort_by_pident_when_evalue_equal() {
        // Two hits with equal evalue; the one with higher pident should sort first.
        let mut hits = [
            BlastHitFormat6 {
                qseqid: "0".to_string(),
                sseqid: "chr1".to_string(),
                pident: 90.0,
                length: 100,
                mismatch: 10,
                gapopen: 0,
                qstart: 1,
                qend: 100,
                sstart: 1,
                send: 100,
                evalue: 1e-5,
                bitscore: 150.0,
            },
            BlastHitFormat6 {
                qseqid: "0".to_string(),
                sseqid: "chr2".to_string(),
                pident: 100.0,
                length: 100,
                mismatch: 0,
                gapopen: 0,
                qstart: 1,
                qend: 100,
                sstart: 1,
                send: 100,
                evalue: 1e-5,
                bitscore: 200.0,
            },
        ];
        sort_hits(&mut hits);
        assert!(
            (hits[0].pident - 100.0).abs() < 1e-9,
            "higher pident should sort first"
        );
        assert!((hits[1].pident - 90.0).abs() < 1e-9);
    }

    #[test]
    fn test_blast_hit_sort_by_sseqid_when_evalue_and_pident_equal() {
        let make_hit = |sseqid: &str| BlastHitFormat6 {
            qseqid: "0".to_string(),
            sseqid: sseqid.to_string(),
            pident: 100.0,
            length: 100,
            mismatch: 0,
            gapopen: 0,
            qstart: 1,
            qend: 100,
            sstart: 1,
            send: 100,
            evalue: 1e-5,
            bitscore: 200.0,
        };
        let mut hits = [make_hit("chr3"), make_hit("chr1"), make_hit("chr2")];
        sort_hits(&mut hits);
        assert_eq!(hits[0].sseqid, "chr1");
        assert_eq!(hits[1].sseqid, "chr2");
        assert_eq!(hits[2].sseqid, "chr3");
    }

    #[test]
    fn test_database_exists_with_nsi_file() {
        let dir = tempfile::TempDir::new().unwrap();
        std::fs::File::create(dir.path().join("mydb.nsi")).unwrap();
        assert!(database_exists("mydb", Some(dir.path())));
    }

    #[test]
    fn test_database_exists_with_sharded_nal_file() {
        let dir = tempfile::TempDir::new().unwrap();
        std::fs::File::create(dir.path().join("mydb.00.nal")).unwrap();
        assert!(database_exists("mydb", Some(dir.path())));
    }

    #[test]
    fn test_database_exists_with_blastdb_env() {
        let empty = tempfile::TempDir::new().unwrap();
        let dir = tempfile::TempDir::new().unwrap();
        std::fs::File::create(dir.path().join("envdb.nsq")).unwrap();
        let blastdb = std::env::join_paths([empty.path(), dir.path()]).unwrap();
        // Override BLASTDB for this test (safe under --test-threads 1).
        let prev = std::env::var("BLASTDB").ok();
        // SAFETY: test runs with --test-threads 1 (tarpaulin enforces this);
        // no other thread is reading the environment concurrently.
        unsafe {
            std::env::set_var("BLASTDB", &blastdb);
        }
        let found = database_exists("envdb", None);
        unsafe {
            match prev {
                Some(v) => std::env::set_var("BLASTDB", v),
                None => std::env::remove_var("BLASTDB"),
            }
        }
        assert!(found);
    }

    #[test]
    fn test_blastn_aligner_builder_stores_fields() {
        let runner = BlastnAligner::unchecked("mydb", Some(std::path::PathBuf::from("/tmp")))
            .with_dust(true)
            .with_threads(4);
        assert_eq!(runner.db, "mydb");
        assert_eq!(runner.db_path, Some(std::path::PathBuf::from("/tmp")));
        assert!(runner.dust);
        assert_eq!(runner.threads, 4);
    }

    /// Run only when `blastn` and `makeblastdb` are both on $PATH.
    #[test]
    fn test_blastn_aligner_align_batch_if_available() {
        skip_if_missing!("blastn", "makeblastdb");
        use std::process::Command as StdCommand;
        use tempfile::TempDir;

        let dir = TempDir::new().unwrap();
        let db_prefix = dir.path().join("testdb");

        // 100-bp sequence used as both the database subject and the query.
        let seq: String = "ACGT".repeat(25);
        let seq_len = seq.len() as u64;

        // Write subject FASTA.
        let fasta_path = dir.path().join("subject.fa");
        std::fs::write(&fasta_path, format!(">chr1\n{seq}\n")).unwrap();

        // Build BLAST nucleotide database.
        let mdb = StdCommand::new("makeblastdb")
            .args([
                "-in",
                fasta_path.to_str().unwrap(),
                "-dbtype",
                "nucl",
                "-out",
                db_prefix.to_str().unwrap(),
            ])
            .output()
            .expect("makeblastdb failed to spawn");
        assert!(mdb.status.success(), "makeblastdb exited with failure");

        // Query with the exact same sequence; expect a perfect hit.
        let runner = BlastnAligner::new("testdb", Some(dir.path().to_path_buf())).unwrap();

        let results = runner.align_batch(&[&seq]).expect("align_batch failed");
        assert_eq!(results.len(), 1);

        let hits = &results[0];
        assert!(
            !hits.is_empty(),
            "expected at least one BLAST hit for perfect match"
        );

        let top = &hits[0];
        assert_eq!(top.sseqid, "chr1");
        assert!((top.pident - 100.0).abs() < 0.01, "expected 100% identity");
        assert_eq!(top.length, seq_len as u32, "expected full-length alignment");
        assert_eq!(top.mismatch, 0);
        assert_eq!(top.gapopen, 0);
        assert!(
            top.evalue < 1e-10,
            "expected tiny e-value, got {}",
            top.evalue
        );
    }
}
