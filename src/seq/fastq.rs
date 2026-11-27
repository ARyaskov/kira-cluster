use std::path::Path;

use kira_fastq::{FastqFormat, FastqReader, ValidationMode};

use crate::error::{AppError, ErrorKind, Result};

pub fn parse_fastq<F>(path: &Path, on_record: F) -> Result<()>
where
    F: FnMut(String, Vec<u8>) -> Result<()>,
{
    let reader = FastqReader::from_path_auto(path).map_err(|e| {
        AppError::new(
            ErrorKind::Parse,
            format!("parse FASTQ {}: {e}", path.display()),
        )
    })?;
    parse_reader(reader, &path.display().to_string(), on_record)
}

pub(super) fn parse_reader(
    reader: FastqReader,
    source: &str,
    mut on_record: impl FnMut(String, Vec<u8>) -> Result<()>,
) -> Result<()> {
    let mut reader = reader
        .with_format(FastqFormat::MultiLine)
        .with_validation(ValidationMode::Qualities);

    while let Some(record) = reader
        .next()
        .map_err(|e| AppError::new(ErrorKind::Parse, format!("parse FASTQ {source}: {e}")))?
    {
        let name = std::str::from_utf8(record.header())
            .map_err(|e| {
                AppError::new(ErrorKind::Parse, format!("FASTQ header is not UTF-8: {e}"))
            })?
            .trim()
            .to_string();
        let seq = record
            .seq()
            .iter()
            .map(|b| b.to_ascii_uppercase())
            .collect::<Vec<_>>();
        on_record(name, seq)?;
    }

    Ok(())
}
