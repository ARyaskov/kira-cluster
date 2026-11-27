use std::fs::File;
use std::io::{self, BufRead, BufReader, Cursor, Read};
use std::path::Path;

use flate2::read::MultiGzDecoder;

use crate::error::{AppError, ErrorKind, Result};

pub mod fasta;
pub mod fastq;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InputFormat {
    Fasta,
    Fastq,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DbType {
    Auto,
    Protein,
    Nucleotide,
}

impl DbType {
    pub fn as_str(self) -> &'static str {
        match self {
            DbType::Auto => "auto",
            DbType::Protein => "protein",
            DbType::Nucleotide => "nucleotide",
        }
    }
}

#[derive(Debug, Clone)]
pub struct SeqRecord {
    pub id: u32,
    pub name: String,
    pub seq: Vec<u8>,
}

type DecodedReader = Box<dyn BufRead + Send>;

fn open_input(path: &Path) -> Result<File> {
    File::open(path).map_err(|e| AppError::io(format!("open {}", path.display()), e))
}

pub(crate) fn open_maybe_gzip_reader(path: &Path) -> Result<DecodedReader> {
    let compressed_extension = path
        .extension()
        .and_then(|ext| ext.to_str())
        .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"));
    decode_stream(open_input(path)?, compressed_extension)
}

fn decode_stream(mut input: impl Read + Send + 'static, force_gzip: bool) -> Result<DecodedReader> {
    let mut prefix = Vec::with_capacity(2);
    (&mut input).take(2).read_to_end(&mut prefix)?;
    let compressed = force_gzip || prefix == [0x1f, 0x8b];
    let stream = Cursor::new(prefix).chain(input);
    Ok(if compressed {
        Box::new(BufReader::new(MultiGzDecoder::new(stream)))
    } else {
        Box::new(BufReader::new(stream))
    })
}

fn format_from_extension(path: &Path) -> Option<InputFormat> {
    let mut ext = path.extension()?.to_str()?.to_ascii_lowercase();
    if ext == "gz" || ext == "bgzf" || ext == "bgz" {
        ext = Path::new(path.file_stem()?)
            .extension()?
            .to_str()?
            .to_ascii_lowercase();
    }
    match ext.as_str() {
        "fa" | "fasta" | "faa" | "fna" => Some(InputFormat::Fasta),
        "fq" | "fastq" => Some(InputFormat::Fastq),
        _ => None,
    }
}

fn format_from_content(reader: &mut impl BufRead) -> Result<InputFormat> {
    match reader.fill_buf()?.first() {
        Some(b'>') => Ok(InputFormat::Fasta),
        Some(b'@') => Ok(InputFormat::Fastq),
        Some(other) => Err(AppError::new(
            ErrorKind::Parse,
            format!("unknown sequence format: first byte {other}"),
        )),
        None => Err(AppError::new(ErrorKind::Parse, "empty sequence stream")),
    }
}

/// Read FASTA or FASTQ once. Pass `-` for stdin, including gzip-compressed stdin.
pub fn parse_records(
    path: &Path,
    on_record: impl FnMut(String, Vec<u8>) -> Result<()>,
) -> Result<()> {
    if path == Path::new("-") {
        return parse_stream(io::stdin(), on_record);
    }
    match format_from_extension(path) {
        Some(InputFormat::Fasta) => fasta::parse_fasta(path, on_record),
        Some(InputFormat::Fastq) => fastq::parse_fastq(path, on_record),
        None => parse_decoded(
            open_maybe_gzip_reader(path)?,
            &path.display().to_string(),
            on_record,
        ),
    }
}

/// Detect FASTA/FASTQ and gzip by content without reopening or seeking.
pub fn parse_stream(
    input: impl Read + Send + 'static,
    on_record: impl FnMut(String, Vec<u8>) -> Result<()>,
) -> Result<()> {
    parse_decoded(decode_stream(input, false)?, "sequence stream", on_record)
}

fn parse_decoded(
    mut reader: DecodedReader,
    source: &str,
    on_record: impl FnMut(String, Vec<u8>) -> Result<()>,
) -> Result<()> {
    match format_from_content(&mut reader)? {
        InputFormat::Fasta => fasta::parse_reader(reader, source, on_record),
        InputFormat::Fastq => fastq::parse_reader(
            kira_fastq::FastqReader::from_reader(reader),
            source,
            on_record,
        ),
    }
}

pub fn validate_seq(seq: &[u8], dbtype: DbType) -> Result<()> {
    match dbtype {
        DbType::Auto => Ok(()),
        DbType::Protein => {
            // Standard residues and IUPAC ambiguity codes are all A-Z; also
            // accept '*' (stop) and '-' (gap), which occur in real protein
            // FASTA. Both are excluded from seeds and scored as 'X'.
            if seq
                .iter()
                .all(|&b| b.is_ascii_uppercase() || b == b'*' || b == b'-')
            {
                Ok(())
            } else {
                Err(AppError::new(
                    ErrorKind::Validation,
                    "protein sequence contains invalid characters (allowed: A-Z, *, -)",
                ))
            }
        }
        DbType::Nucleotide => {
            const ALLOWED: &[u8] = b"ACGTUNRYSWKMBDHV";
            if seq.iter().all(|b| ALLOWED.contains(b)) {
                Ok(())
            } else {
                Err(AppError::new(
                    ErrorKind::Validation,
                    "nucleotide sequence contains invalid characters",
                ))
            }
        }
    }
}
