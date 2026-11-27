use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::io::Write;
use std::path::Path;

use crate::alignment::banded::{TraceStep, align_with_trace, smith_waterman_gotoh_banded_tb};
use crate::alignment::{AlignmentResult, AlignmentSpan};
use crate::cascade::CascadeLevel;
use crate::cluster::ClusterConfig;
use crate::cluster::greedy::ClusterResult;
use crate::db::SeqDb;
use crate::error::{AppError, ErrorKind, Result};
use crate::io::atomic::write_atomic_with;
use crate::io::tsv::{EscapedField, sequence_id};
use crate::scheduler::band_half_width;
use crate::seq::DbType;

/// Number of residues per line in the representative FASTA output.
const FASTA_WRAP: usize = 60;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ClusterFormat {
    Native,
    Mmseqs,
    CdHit,
    Uc,
}

pub fn write_outputs(
    result_dir: &Path,
    db: &SeqDb,
    result: &ClusterResult,
    config: &ClusterConfig,
    format: ClusterFormat,
) -> Result<()> {
    if format == ClusterFormat::Uc && db.dbtype() != DbType::Nucleotide {
        return Err(AppError::new(
            ErrorKind::Validation,
            "UC cluster output requires a nucleotide database",
        ));
    }
    if format != ClusterFormat::Native {
        let mut ids = BTreeSet::new();
        for seq_id in 0..db.n_seqs() as u32 {
            let id = sequence_id(db.name(seq_id));
            if id.is_empty() || !ids.insert(id) {
                return Err(AppError::new(
                    ErrorKind::Validation,
                    format!(
                        "external cluster output requires unique nonempty identifiers; invalid ID {id:?}"
                    ),
                ));
            }
        }
        write_atomic_with(&result_dir.join("sequence_ids.tsv"), |w| {
            writeln!(w, "seq_id\tid\theader")?;
            for seq_id in 0..db.n_seqs() as u32 {
                let header = db.name(seq_id);
                writeln!(
                    w,
                    "{seq_id}\t{}\t{}",
                    sequence_id(header),
                    EscapedField(header)
                )?;
            }
            Ok(())
        })?;
    }
    let mut by_cluster: Vec<Vec<u32>> = vec![Vec::new(); result.representatives.len()];
    for (seq_id, &cid) in result.assignments.iter().enumerate() {
        by_cluster[cid as usize].push(seq_id as u32);
    }
    let filename = match format {
        ClusterFormat::Native | ClusterFormat::Mmseqs => "clusters.tsv",
        ClusterFormat::CdHit => "clusters.clstr",
        ClusterFormat::Uc => "clusters.uc",
    };
    write_atomic_with(&result_dir.join(filename), |w| {
        for (cid, members) in by_cluster.iter().enumerate() {
            let rep = result.representatives[cid];
            match format {
                ClusterFormat::Native => {
                    for &member in members {
                        writeln!(w, "{cid}\t{rep}\t{member}")?;
                    }
                }
                ClusterFormat::Mmseqs => {
                    for &member in members {
                        writeln!(
                            w,
                            "{}\t{}",
                            sequence_id(db.name(rep)),
                            sequence_id(db.name(member))
                        )?;
                    }
                }
                ClusterFormat::CdHit => write_cd_hit(w, db, config, cid, rep, members)?,
                ClusterFormat::Uc => write_uc(w, db, config, cid, rep, members)?,
            }
        }
        if format == ClusterFormat::Uc {
            for (cid, members) in by_cluster.iter().enumerate() {
                let rep = result.representatives[cid];
                writeln!(
                    w,
                    "C\t{cid}\t{}\t*\t*\t*\t*\t*\t{}\t*",
                    members.len(),
                    sequence_id(db.name(rep))
                )?;
            }
        }
        Ok(())
    })?;

    write_atomic_with(&result_dir.join("rep_seqs.fasta"), |w| {
        for &rep_id in &result.representatives {
            w.write_all(b">")
                .and_then(|_| w.write_all(db.name(rep_id).as_bytes()))
                .and_then(|_| w.write_all(b"\n"))
                .map_err(|e| AppError::io("write rep_seqs.fasta", e))?;
            let seq = db.seq(rep_id);
            for chunk in seq.chunks(FASTA_WRAP) {
                w.write_all(chunk)
                    .and_then(|_| w.write_all(b"\n"))
                    .map_err(|e| AppError::io("write rep_seqs.fasta", e))?;
            }
        }
        Ok(())
    })?;

    Ok(())
}

fn write_cd_hit(
    w: &mut impl Write,
    db: &SeqDb,
    cfg: &ClusterConfig,
    cid: usize,
    rep: u32,
    members: &[u32],
) -> Result<()> {
    let nucleotide = db.dbtype() == DbType::Nucleotide;
    let units = if nucleotide { "nt" } else { "aa" };
    let rep_id = sequence_id(db.name(rep));
    writeln!(w, ">Cluster {cid}")?;
    writeln!(w, "0\t{}{units}, >{rep_id}... *", db.seq_len(rep))?;
    for (ordinal, &member) in members.iter().filter(|&&member| member != rep).enumerate() {
        let alignment = member_alignment(db.seq(rep), db.seq(member), cfg, None);
        let member_id = sequence_id(db.name(member));
        let strand = if nucleotide { "+/" } else { "" };
        writeln!(
            w,
            "{}\t{}{units}, >{member_id}... at {}:{}:{}:{}/{strand}{:.2}%",
            ordinal + 1,
            db.seq_len(member),
            alignment.target.start + 1,
            alignment.target.end,
            alignment.query.start + 1,
            alignment.query.end,
            alignment.identity() * 100.0
        )?;
    }
    Ok(())
}

fn write_uc(
    w: &mut impl Write,
    db: &SeqDb,
    cfg: &ClusterConfig,
    cid: usize,
    rep: u32,
    members: &[u32],
) -> Result<()> {
    let rep_id = sequence_id(db.name(rep));
    let rep_seq = db.seq(rep);
    writeln!(w, "S\t{cid}\t{}\t*\t*\t*\t*\t*\t{rep_id}\t*", rep_seq.len())?;
    let mut trace = Vec::new();
    for &member in members.iter().filter(|&&member| member != rep) {
        let member_seq = db.seq(member);
        trace.clear();
        let alignment = member_alignment(rep_seq, member_seq, cfg, Some(&mut trace));
        let cigar = if rep_seq == member_seq {
            "=".to_owned()
        } else {
            uc_cigar(alignment, &trace, rep_seq.len(), member_seq.len())
        };
        writeln!(
            w,
            "H\t{cid}\t{}\t{:.1}\t+\t0\t0\t{cigar}\t{}\t{rep_id}",
            member_seq.len(),
            alignment.identity() * 100.0,
            sequence_id(db.name(member))
        )?;
    }
    Ok(())
}

fn member_alignment(
    rep: &[u8],
    member: &[u8],
    cfg: &ClusterConfig,
    trace: Option<&mut Vec<u8>>,
) -> AlignmentResult {
    if rep == member || cfg.cascade_level == CascadeLevel::Fast {
        let aligned_len = rep.len().min(member.len()) as u32;
        let span = AlignmentSpan {
            start: 0,
            end: aligned_len,
        };
        if let Some(trace) = trace {
            trace.resize(aligned_len as usize, b'M');
        }
        return AlignmentResult {
            score: 0,
            aligned_len,
            matches: rep.iter().zip(member).filter(|(a, b)| a == b).count() as u32,
            query: span,
            target: span,
        };
    }
    let band = band_half_width(rep.len(), member.len());
    match trace {
        None => smith_waterman_gotoh_banded_tb(rep, member, &cfg.scoring, band),
        Some(trace) => align_with_trace(rep, member, &cfg.scoring, band, |step| {
            // UC describes the member's edits to become the representative.
            trace.push(match step {
                TraceStep::Pair => b'M',
                TraceStep::GapInFirst => b'D',
                TraceStep::GapInSecond => b'I',
            });
        }),
    }
}

fn uc_cigar(
    alignment: AlignmentResult,
    backwards: &[u8],
    rep_len: usize,
    member_len: usize,
) -> String {
    let mut cigar = String::new();
    let mut run = (0, 0u8);
    let mut push = |count, operation| {
        if count == 0 {
            return;
        }
        if run.1 != operation {
            write_run(&mut cigar, run);
            run = (0, operation);
        }
        run.0 += count;
    };

    push(alignment.target.start as usize, b'D');
    push(alignment.query.start as usize, b'I');
    for &operation in backwards.iter().rev() {
        push(1, operation);
    }
    push(member_len - alignment.target.end as usize, b'D');
    push(rep_len - alignment.query.end as usize, b'I');
    write_run(&mut cigar, run);
    cigar
}

fn write_run(out: &mut String, (count, operation): (usize, u8)) {
    if count > 1 {
        write!(out, "{count}").expect("writing to String cannot fail");
    }
    if count > 0 {
        out.push(char::from(operation));
    }
}
