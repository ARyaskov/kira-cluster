use std::io::Write;
use std::str::FromStr;

use crate::error::{AppError, ErrorKind, Result};
use crate::index::search::Hit;
use crate::io::tsv::{EscapedField, sequence_id};

#[derive(Debug, Clone, Copy)]
pub enum SearchField {
    Query,
    Target,
    QueryStart,
    QueryEnd,
    TargetStart,
    TargetEnd,
    AlignmentLength,
    Identical,
    FractionIdentity,
    PercentIdentity,
    QueryCoverage,
    TargetCoverage,
    RawScore,
    RankScore,
    Strand,
}

impl SearchField {
    const FIELDS: [Self; 15] = [
        Self::Query,
        Self::Target,
        Self::QueryStart,
        Self::QueryEnd,
        Self::TargetStart,
        Self::TargetEnd,
        Self::AlignmentLength,
        Self::Identical,
        Self::FractionIdentity,
        Self::PercentIdentity,
        Self::QueryCoverage,
        Self::TargetCoverage,
        Self::RawScore,
        Self::RankScore,
        Self::Strand,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Self::Query => "query",
            Self::Target => "target",
            Self::QueryStart => "qstart",
            Self::QueryEnd => "qend",
            Self::TargetStart => "tstart",
            Self::TargetEnd => "tend",
            Self::AlignmentLength => "alnlen",
            Self::Identical => "nident",
            Self::FractionIdentity => "fident",
            Self::PercentIdentity => "pident",
            Self::QueryCoverage => "qcov",
            Self::TargetCoverage => "tcov",
            Self::RawScore => "raw",
            Self::RankScore => "rank_score",
            Self::Strand => "strand",
        }
    }

    fn write(self, w: &mut impl Write, hit: &Hit) -> std::io::Result<()> {
        match self {
            Self::Query => write!(w, "{}", sequence_id(&hit.query_id)),
            Self::Target => write!(w, "{}", sequence_id(&hit.target_name)),
            Self::QueryStart => write!(w, "{}", hit.alignment.query.start + 1),
            Self::QueryEnd => write!(w, "{}", hit.alignment.query.end),
            Self::TargetStart => write!(w, "{}", hit.alignment.target.start + 1),
            Self::TargetEnd => write!(w, "{}", hit.alignment.target.end),
            Self::AlignmentLength => write!(w, "{}", hit.alignment.aligned_len),
            Self::Identical => write!(w, "{}", hit.alignment.matches),
            Self::FractionIdentity => write!(w, "{:.6}", hit.identity),
            Self::PercentIdentity => write!(w, "{:.4}", 100.0 * hit.identity),
            Self::QueryCoverage => write!(w, "{:.6}", hit.query_coverage),
            Self::TargetCoverage => write!(w, "{:.6}", hit.target_coverage),
            Self::RawScore => write!(w, "{}", hit.alignment.score),
            Self::RankScore => write!(w, "{}", hit.score),
            Self::Strand => w.write_all(hit.strand.symbol().as_bytes()),
        }
    }
}

impl FromStr for SearchField {
    type Err = AppError;

    fn from_str(value: &str) -> Result<Self> {
        Self::FIELDS
            .into_iter()
            .find(|field| field.name() == value)
            .ok_or_else(|| {
                AppError::new(
                    ErrorKind::Validation,
                    format!("unknown search output field {value:?}"),
                )
            })
    }
}

#[derive(Debug, Default)]
pub struct SearchOutput {
    pub fields: Vec<SearchField>,
    pub header: bool,
}

impl SearchOutput {
    pub(crate) fn write_header(
        &self,
        w: &mut impl Write,
        strand_column: bool,
    ) -> std::io::Result<()> {
        if !self.header {
            return Ok(());
        }
        if self.fields.is_empty() {
            w.write_all(b"query_id\ttarget_global_id\tscore\tidentity\tcoverage\tseed_hits\tsegment_id\texplain\ttarget_name\ttarget_local_id")?;
            if strand_column {
                w.write_all(b"\tquery_strand")?;
            }
            return w.write_all(b"\n");
        }
        for (idx, field) in self.fields.iter().enumerate() {
            if idx != 0 {
                w.write_all(b"\t")?;
            }
            w.write_all(field.name().as_bytes())?;
        }
        w.write_all(b"\n")
    }

    pub(crate) fn write_hit(
        &self,
        w: &mut impl Write,
        h: &Hit,
        strand_column: bool,
    ) -> std::io::Result<()> {
        if self.fields.is_empty() {
            write!(
                w,
                "{}\t{}\t{}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{}",
                EscapedField(&h.query_id),
                h.target_id,
                h.score,
                h.identity,
                h.coverage,
                h.seeds_hit,
                h.segment_id,
                h.explain,
                EscapedField(&h.target_name),
                h.local_id,
            )?;
            if strand_column {
                write!(w, "\t{}", h.strand.symbol())?;
            }
            return w.write_all(b"\n");
        }
        for (idx, field) in self.fields.iter().enumerate() {
            if idx != 0 {
                w.write_all(b"\t")?;
            }
            field.write(w, h)?;
        }
        w.write_all(b"\n")
    }
}
