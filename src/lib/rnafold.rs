//! Oligo secondary structure: the [`Folder`] trait and its default `RNAfold` implementation.
//!
//! [`RnaFold`] spawns a single `RNAfold --noPS --temp=<T>` process and keeps it
//! alive across all bait sequences to amortize process startup cost. Each bait
//! sequence is sent to stdin; two lines are read back: the dot-bracket structure
//! and the MFE annotation line `" (-12.34)"`. The vendored ViennaRNA parameter
//! files are selected with [`ParFile`]; the default configures DNA thermodynamics.

use std::io::{BufRead, BufReader, Write};
use std::process::{Child, ChildStdin, ChildStdout, Command, Stdio};
use std::sync::Mutex;

use crate::error::{Error, Result, ResultExt};
use tempfile::NamedTempFile;

/// The vendored DNA Mathews 1999 parameter file, embedded at compile time.
pub const DNA_MATHEWS1999_PAR: &[u8] = include_bytes!("data/dna_mathews1999.par");

/// The vendored DNA Mathews 2004 parameter file, embedded at compile time.
pub const DNA_MATHEWS2004_PAR: &[u8] = include_bytes!("data/dna_mathews2004.par");

/// The vendored RNA Andronescu 2007 parameter file, embedded at compile time.
pub const RNA_ANDRONESCU2007_PAR: &[u8] = include_bytes!("data/rna_andronescu2007.par");

/// The vendored RNA Langdon 2018 parameter file, embedded at compile time.
pub const RNA_LANGDON2018_PAR: &[u8] = include_bytes!("data/rna_langdon2018.par");

/// The vendored RNA Turner 1999 parameter file, embedded at compile time.
pub const RNA_TURNER1999_PAR: &[u8] = include_bytes!("data/rna_turner1999.par");

/// The vendored RNA Turner 2004 parameter file, embedded at compile time.
pub const RNA_TURNER2004_PAR: &[u8] = include_bytes!("data/rna_turner2004.par");

/// A bundled ViennaRNA thermodynamic parameter file.
///
/// Each variant corresponds to a PAR file vendored into the binary and is
/// passed to [`RnaFold::spawn`]. Use [`ParFile::bytes`] for the raw file, for
/// example to configure an in-process folder, and [`ParFile::file_name`] for
/// its canonical name.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[cfg_attr(feature = "cli", derive(clap::ValueEnum))]
pub enum ParFile {
    /// DNA Mathews 1999 parameters.
    DnaMathews1999,
    /// DNA Mathews 2004 parameters.
    #[default]
    DnaMathews2004,
    /// RNA Andronescu 2007 parameters.
    RnaAndronescu2007,
    /// RNA Langdon 2018 parameters.
    RnaLangdon2018,
    /// RNA Turner 1999 parameters.
    RnaTurner1999,
    /// RNA Turner 2004 parameters.
    RnaTurner2004,
    /// No parameter file; ViennaRNA's RNA defaults.
    ViennaDefault,
}

impl ParFile {
    /// Every variant, in declaration order.
    pub const ALL: [ParFile; 7] = [
        ParFile::DnaMathews1999,
        ParFile::DnaMathews2004,
        ParFile::RnaAndronescu2007,
        ParFile::RnaLangdon2018,
        ParFile::RnaTurner1999,
        ParFile::RnaTurner2004,
        ParFile::ViennaDefault,
    ];

    /// Return the embedded bytes for this parameter file, or `None` for [`ParFile::ViennaDefault`].
    pub fn bytes(self) -> Option<&'static [u8]> {
        match self {
            ParFile::DnaMathews1999 => Some(DNA_MATHEWS1999_PAR),
            ParFile::DnaMathews2004 => Some(DNA_MATHEWS2004_PAR),
            ParFile::RnaAndronescu2007 => Some(RNA_ANDRONESCU2007_PAR),
            ParFile::RnaLangdon2018 => Some(RNA_LANGDON2018_PAR),
            ParFile::RnaTurner1999 => Some(RNA_TURNER1999_PAR),
            ParFile::RnaTurner2004 => Some(RNA_TURNER2004_PAR),
            ParFile::ViennaDefault => None,
        }
    }

    /// Return the canonical file name for this parameter file, or `None` for [`ParFile::ViennaDefault`].
    pub fn file_name(self) -> Option<&'static str> {
        match self {
            ParFile::DnaMathews1999 => Some("dna_mathews1999.par"),
            ParFile::DnaMathews2004 => Some("dna_mathews2004.par"),
            ParFile::RnaAndronescu2007 => Some("rna_andronescu2007.par"),
            ParFile::RnaLangdon2018 => Some("rna_langdon2018.par"),
            ParFile::RnaTurner1999 => Some("rna_turner1999.par"),
            ParFile::RnaTurner2004 => Some("rna_turner2004.par"),
            ParFile::ViennaDefault => None,
        }
    }

    /// Return the kebab-case name used on the command line, such as `dna-mathews2004`.
    pub fn name(self) -> &'static str {
        match self {
            ParFile::DnaMathews1999 => "dna-mathews1999",
            ParFile::DnaMathews2004 => "dna-mathews2004",
            ParFile::RnaAndronescu2007 => "rna-andronescu2007",
            ParFile::RnaLangdon2018 => "rna-langdon2018",
            ParFile::RnaTurner1999 => "rna-turner1999",
            ParFile::RnaTurner2004 => "rna-turner2004",
            ParFile::ViennaDefault => "vienna-default",
        }
    }
}

impl std::fmt::Display for ParFile {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

impl std::str::FromStr for ParFile {
    type Err = Error;

    /// Parse a kebab-case name as returned by [`ParFile::name`].
    fn from_str(s: &str) -> Result<Self> {
        ParFile::ALL
            .into_iter()
            .find(|p| p.name() == s)
            .ok_or_else(|| Error::InvalidConfig(format!("unknown ViennaRNA parameter file: {s}")))
    }
}

/// A secondary structure predictor for single-stranded oligos.
///
/// The evaluator may fold sequences from several threads at once, so
/// implementations must be thread-safe.
pub trait Folder: Send + Sync {
    /// Fold one nucleotide sequence.
    fn fold(&self, sequence: &str) -> Result<FoldResult>;

    /// Folding temperature in °C, reported in `oligo_fold_temperature`.
    fn temperature(&self) -> f64;

    /// Name of the energy parameter set, reported in `oligo_fold_param_file`.
    fn parameter_name(&self) -> Option<&str> {
        None
    }
}

/// The default [`Folder`]: a long-lived `RNAfold` subprocess shared behind a lock.
pub struct RnaFold {
    process: Mutex<RnaFoldProcess>,
    par: ParFile,
}

impl RnaFold {
    /// Spawn `RNAfold` at `temperature` °C with the bundled parameter file `par`.
    ///
    /// Fails when `RNAfold` is not on `$PATH` or cannot be started.
    pub fn spawn(temperature: f64, par: ParFile) -> Result<Self> {
        if !crate::on_path("RNAfold") {
            return Err(Error::ToolNotFound("RNAfold".to_string()));
        }
        let process = RnaFoldProcess::spawn(temperature, par.bytes())?;
        Ok(RnaFold {
            process: Mutex::new(process),
            par,
        })
    }
}

impl std::fmt::Debug for RnaFold {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("RnaFold")
            .field("temperature", &self.temperature())
            .field("par", &self.par)
            .finish()
    }
}

impl Folder for RnaFold {
    fn fold(&self, sequence: &str) -> Result<FoldResult> {
        self.process
            .lock()
            .map_err(|_| Error::Subprocess("RNAfold process lock is poisoned".to_string()))?
            .fold(sequence)
    }

    fn temperature(&self) -> f64 {
        self.process
            .lock()
            .map(|p| p.temp())
            .unwrap_or_else(|e| e.into_inner().temp())
    }

    fn parameter_name(&self) -> Option<&str> {
        self.par.file_name()
    }
}

/// An active RNAfold subprocess.
pub(crate) struct RnaFoldProcess {
    child: Child,
    /// `Option` so `Drop` can take ownership to close stdin before killing the process.
    stdin: Option<ChildStdin>,
    stdout: BufReader<ChildStdout>,
    temp: f64,
    /// Keeps the temporary param file alive for the lifetime of the process.
    _param_file: Option<NamedTempFile>,
}

impl RnaFoldProcess {
    /// Spawn an `RNAfold` process at the given temperature (°C).
    ///
    /// The `param_content` argument holds the raw bytes of a ViennaRNA parameter file to pass via
    /// `--paramFile`. Use [`DNA_MATHEWS2004_PAR`] for DNA thermodynamics (the
    /// recommended default) or `None` to rely on RNAfold's built-in RNA defaults.
    pub(crate) fn spawn(temp: f64, param_content: Option<&[u8]>) -> Result<Self> {
        let mut cmd = Command::new("RNAfold");
        cmd.arg("--noPS").arg(format!("--temp={}", temp));

        // Write param bytes to a temp file and hand the path to RNAfold.
        // The NamedTempFile is kept alive in the struct so it isn't deleted
        // until the process is dropped.
        let param_file: Option<NamedTempFile> = match param_content {
            Some(bytes) => {
                let mut f = NamedTempFile::new()
                    .context_with(|| "Cannot create temp file for RNAfold param")?;
                f.write_all(bytes)
                    .context_with(|| "Cannot write RNAfold param file")?;
                cmd.arg("--paramFile").arg(f.path());
                Some(f)
            }
            None => None,
        };

        let mut child = cmd
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .context_with(|| "Failed to spawn `RNAfold`; ensure it is on $PATH")?;

        let stdin = child
            .stdin
            .take()
            .ok_or_else(|| Error::Subprocess("Could not take RNAfold stdin".to_string()))?;
        let stdout = child
            .stdout
            .take()
            .ok_or_else(|| Error::Subprocess("Could not take RNAfold stdout".to_string()))?;

        Ok(RnaFoldProcess {
            child,
            stdin: Some(stdin),
            stdout: BufReader::new(stdout),
            temp,
            _param_file: param_file,
        })
    }

    /// Fold a single nucleotide sequence. Returns the dot-bracket structure and
    /// minimum free energy (kcal/mol).
    ///
    /// Write `sequence\n` then read two lines:
    ///   1. The input sequence echoed back (or the header)
    ///   2. The structure + MFE: `"((...)). (-7.40)"`
    pub(crate) fn fold(&mut self, sequence: &str) -> Result<FoldResult> {
        check_single_record(sequence)?;
        let stdin = self
            .stdin
            .as_mut()
            .ok_or_else(|| Error::Subprocess("RNAfold stdin is already closed".to_string()))?;
        writeln!(stdin, "{}", sequence)
            .and_then(|_| stdin.flush())
            .context_with(|| "Cannot write sequence to RNAfold stdin")?;

        let mut echo_line = String::new();
        if self
            .stdout
            .read_line(&mut echo_line)
            .context_with(|| "Cannot read RNAfold output")?
            == 0
        {
            return Err(Error::Subprocess(
                "RNAfold exited unexpectedly before echoing the sequence".to_string(),
            ));
        }

        let mut result_line = String::new();
        if self
            .stdout
            .read_line(&mut result_line)
            .context_with(|| "Cannot read RNAfold output")?
            == 0
        {
            return Err(Error::Subprocess(
                "RNAfold exited unexpectedly before writing the structure".to_string(),
            ));
        }

        parse_rnafold_line(&result_line)
    }

    /// Return the temperature the process was started with.
    pub(crate) fn temp(&self) -> f64 {
        self.temp
    }
}

impl Drop for RnaFoldProcess {
    fn drop(&mut self) {
        // Close stdin first so RNAfold receives EOF and can exit on its own.
        drop(self.stdin.take());
        // Kill the process as a fallback (idempotent if it already exited).
        let _ = self.child.kill();
        // Reap the process to avoid zombies.
        let _ = self.child.wait();
    }
}

/// Reject input that RNAfold would not read as exactly one sequence record.
///
/// RNAfold skips blank, comment and constraint lines and treats other symbols as headers,
/// strand breaks or end of input, so only IUPAC nucleotide codes keep replies in step.
fn check_single_record(sequence: &str) -> Result<()> {
    let is_nucleotide = |c: char| "ACGTURYSWKMBDHVN".contains(c.to_ascii_uppercase());
    if sequence.is_empty() || !sequence.chars().all(is_nucleotide) {
        return Err(Error::InvalidInput(format!(
            "Cannot fold {sequence:?}: RNAfold needs one non-empty line of IUPAC nucleotide codes"
        )));
    }
    Ok(())
}

/// The result of folding a single nucleotide sequence.
#[derive(Debug, Clone, PartialEq)]
pub struct FoldResult {
    /// Dot-bracket secondary-structure notation.
    pub structure: String,
    /// Minimum Gibbs free energy (kcal/mol); more negative = more stable folding.
    pub min_free_energy: f64,
}

/// Parse a single RNAfold output line `"structure (mfe)"` without spawning a process.
pub(crate) fn parse_rnafold_line(line: &str) -> Result<FoldResult> {
    let line = line.trim();
    let last_space = line
        .rfind(" (")
        .ok_or_else(|| Error::parse(format!("Unexpected RNAfold line: {:?}", line)))?;
    let structure = line[..last_space].trim().to_string();
    let mfe_str = line[last_space + 2..].trim_end_matches(')').trim();
    let mfe: f64 = mfe_str
        .parse()
        .map_err(|e| Error::parse_with(format!("Cannot parse MFE from {:?}", line), e))?;
    Ok(FoldResult {
        structure,
        min_free_energy: mfe,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::skip_if_missing;

    #[test]
    fn test_check_single_record_rejects_unsafe_input() {
        let bad_inputs = [
            "",
            "ACGT\nACGT",
            "ACGT\r",
            "AC GT",
            ">ACGT",
            "@ACGT",
            "\t",
            "#ACGT",
            "....",
            "(((",
            "AC&GT",
            "ACG*",
            "ACG-T",
        ];
        for bad in bad_inputs {
            assert!(
                matches!(check_single_record(bad), Err(Error::InvalidInput(_))),
                "{bad:?} should be rejected"
            );
        }
        assert!(check_single_record("ACGTacgtN").is_ok());
        assert!(check_single_record("ACGURYSWKMBDHVNacguryswkmbdhvn").is_ok());
    }

    #[test]
    fn test_rnafold_survives_rejected_input_if_available() {
        skip_if_missing!("RNAfold");
        let folder = RnaFold::spawn(65.0, ParFile::DnaMathews2004).expect("spawn failed");
        assert!(folder.fold("").is_err());
        assert!(folder.fold("ACGT\nACGT").is_err());
        assert!(folder.fold("#ACGT").is_err());
        assert!(folder.fold("....").is_err());
        let result = folder.fold("GCGCGCTTTTGCGCGC").expect("fold failed");
        assert_eq!(result.structure.len(), 16);
    }

    #[test]
    fn test_parse_rnafold_line_unfolded() {
        // Sequence with no structure
        let result = parse_rnafold_line("............ ( 0.00)").unwrap();
        assert_eq!(result.structure, "............");
        assert!((result.min_free_energy - 0.0).abs() < 1e-9);
    }

    #[test]
    fn test_parse_rnafold_line_with_structure() {
        let result = parse_rnafold_line(".((....)).. (-7.40)").unwrap();
        assert_eq!(result.structure, ".((....))..");
        assert!((result.min_free_energy - (-7.40)).abs() < 1e-3);
    }

    #[test]
    fn test_parse_rnafold_line_negative_mfe() {
        let result = parse_rnafold_line("(((.....))) (-12.34)").unwrap();
        assert!((result.min_free_energy - (-12.34)).abs() < 1e-3);
    }

    #[test]
    fn test_parse_rnafold_line_invalid_format_returns_error() {
        assert!(parse_rnafold_line("nospace").is_err());
    }

    #[test]
    fn test_parse_rnafold_line_structure_length() {
        let seq = "ACGTTTTCAAAA"; // 12 bases
        let result = parse_rnafold_line(&format!("{} ( 0.00)", ".".repeat(seq.len()))).unwrap();
        assert_eq!(result.structure.len(), seq.len());
        assert!((result.min_free_energy - 0.0).abs() < 1e-9);
    }

    /// Run only when RNAfold is on $PATH.
    #[test]
    fn test_rnafold_process_spawn_and_fold_if_available() {
        skip_if_missing!("RNAfold");
        let mut proc =
            RnaFoldProcess::spawn(65.0, Some(DNA_MATHEWS2004_PAR)).expect("spawn failed");
        let seq = "ACGTTTTCAAAA";
        let result = proc.fold(seq).expect("fold failed");
        assert_eq!(result.structure.len(), seq.len());
        assert!(
            result.min_free_energy <= 1e-3,
            "AT-rich sequence should have near-zero MFE"
        );
        assert_eq!(proc.temp(), 65.0);
        // Structure must contain only valid dot-bracket characters.
        assert!(
            result
                .structure
                .chars()
                .all(|c| matches!(c, '.' | '(' | ')')),
            "unexpected character in structure: {}",
            result.structure
        );
        // Parentheses must be balanced.
        let open = result.structure.chars().filter(|&c| c == '(').count();
        let close = result.structure.chars().filter(|&c| c == ')').count();
        assert_eq!(open, close, "unbalanced parentheses in structure");
    }

    /// Run only when RNAfold is on $PATH. Verifies a GC-rich stem-loop folds with negative MFE.
    #[test]
    fn test_rnafold_hairpin_folds_if_available() {
        skip_if_missing!("RNAfold");
        let mut proc =
            RnaFoldProcess::spawn(65.0, Some(DNA_MATHEWS2004_PAR)).expect("spawn failed");
        // Six-base GC stem flanking a TTTT loop: expected hairpin with negative MFE.
        let seq = "GCGCGCTTTTGCGCGC";
        let result = proc.fold(seq).expect("fold failed");
        assert_eq!(result.structure.len(), seq.len());
        assert!(
            result
                .structure
                .chars()
                .all(|c| matches!(c, '.' | '(' | ')')),
            "unexpected character in structure: {}",
            result.structure
        );
        let open = result.structure.chars().filter(|&c| c == '(').count();
        let close = result.structure.chars().filter(|&c| c == ')').count();
        assert_eq!(open, close, "unbalanced parentheses");
        assert!(
            result.min_free_energy < 0.0,
            "GC-rich hairpin should have negative MFE, got {}",
            result.min_free_energy
        );
        assert!(
            open >= 3,
            "expected at least 3 base pairs in GC hairpin, got {open}"
        );
    }

    #[test]
    fn test_par_file_display_all_variants() {
        // Every variant must produce a non-empty display string and not panic.
        for variant in [
            ParFile::DnaMathews1999,
            ParFile::DnaMathews2004,
            ParFile::RnaAndronescu2007,
            ParFile::RnaLangdon2018,
            ParFile::RnaTurner1999,
            ParFile::RnaTurner2004,
            ParFile::ViennaDefault,
        ] {
            assert!(
                !variant.to_string().is_empty(),
                "Display was empty for {variant:?}"
            );
        }
    }

    #[test]
    fn test_par_file_display_matches_expected_names() {
        assert_eq!(ParFile::DnaMathews1999.to_string(), "dna-mathews1999");
        assert_eq!(ParFile::DnaMathews2004.to_string(), "dna-mathews2004");
        assert_eq!(ParFile::ViennaDefault.to_string(), "vienna-default");
    }

    #[test]
    fn test_par_file_from_str_round_trips() {
        for par in ParFile::ALL {
            assert_eq!(par.name().parse::<ParFile>().unwrap(), par);
        }
        assert!("not-a-par-file".parse::<ParFile>().is_err());
    }

    #[cfg(feature = "cli")]
    #[test]
    fn test_par_file_name_matches_clap_value() {
        use clap::ValueEnum;
        assert_eq!(ParFile::value_variants(), ParFile::ALL);
        for par in ParFile::ALL {
            assert_eq!(par.to_possible_value().unwrap().get_name(), par.name());
        }
    }

    #[test]
    fn test_par_file_bytes_all_variants() {
        assert!(ParFile::DnaMathews1999.bytes().is_some());
        assert!(ParFile::DnaMathews2004.bytes().is_some());
        assert!(ParFile::RnaAndronescu2007.bytes().is_some());
        assert!(ParFile::RnaLangdon2018.bytes().is_some());
        assert!(ParFile::RnaTurner1999.bytes().is_some());
        assert!(ParFile::RnaTurner2004.bytes().is_some());
        assert!(ParFile::ViennaDefault.bytes().is_none());
    }

    #[test]
    fn test_par_file_file_name_all_variants() {
        assert_eq!(
            ParFile::DnaMathews1999.file_name(),
            Some("dna_mathews1999.par")
        );
        assert_eq!(
            ParFile::DnaMathews2004.file_name(),
            Some("dna_mathews2004.par")
        );
        assert_eq!(
            ParFile::RnaAndronescu2007.file_name(),
            Some("rna_andronescu2007.par")
        );
        assert_eq!(
            ParFile::RnaLangdon2018.file_name(),
            Some("rna_langdon2018.par")
        );
        assert_eq!(
            ParFile::RnaTurner1999.file_name(),
            Some("rna_turner1999.par")
        );
        assert_eq!(
            ParFile::RnaTurner2004.file_name(),
            Some("rna_turner2004.par")
        );
        assert_eq!(ParFile::ViennaDefault.file_name(), None);
    }

    #[test]
    fn test_rnafold_spawn_with_none_param_if_available() {
        skip_if_missing!("RNAfold");
        let mut proc = RnaFoldProcess::spawn(65.0, None).expect("spawn failed");
        let result = proc.fold("ACGTACGT").expect("fold failed");
        assert_eq!(result.structure.len(), 8);
    }

    /// Run only when RNAfold is on $PATH. Verifies the long-lived process handles multiple
    /// sequential sequences correctly (tests stdin/stdout framing across multiple folds).
    #[test]
    fn test_rnafold_multiple_sequences_if_available() {
        skip_if_missing!("RNAfold");
        let mut proc =
            RnaFoldProcess::spawn(65.0, Some(DNA_MATHEWS2004_PAR)).expect("spawn failed");
        let seqs = ["ACGTTTTCAAAA", "GCGCGCTTTTGCGCGC", "TTTTTTTTTTTTTTTT"];
        for seq in seqs {
            let result = proc.fold(seq).expect("fold failed");
            assert_eq!(
                result.structure.len(),
                seq.len(),
                "structure length mismatch for {seq}"
            );
            assert!(
                result
                    .structure
                    .chars()
                    .all(|c| matches!(c, '.' | '(' | ')'))
            );
            let open = result.structure.chars().filter(|&c| c == '(').count();
            let close = result.structure.chars().filter(|&c| c == ')').count();
            assert_eq!(open, close, "unbalanced parens for {seq}");
        }
    }
}
