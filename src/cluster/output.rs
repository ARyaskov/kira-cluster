use std::collections::BTreeSet;
use std::io::Write;
use std::path::Path;

use crate::cluster::SeqDb;
use crate::cluster::greedy::ClusterResult;
use crate::error::{AppError, ErrorKind, Result};
use crate::io::atomic::write_atomic_with;
use crate::io::tsv::{EscapedField, sequence_id};

/// Number of residues per line in the representative FASTA output.
const FASTA_WRAP: usize = 60;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ClusterFormat {
    Native,
    Mmseqs,
}

pub fn write_outputs(
    result_dir: &Path,
    db: &SeqDb,
    result: &ClusterResult,
    format: ClusterFormat,
) -> Result<()> {
    if format == ClusterFormat::Mmseqs {
        let mut ids = BTreeSet::new();
        for seq_id in 0..db.n_seqs() as u32 {
            let id = sequence_id(db.name(seq_id));
            if id.is_empty() || !ids.insert(id) {
                return Err(AppError::new(
                    ErrorKind::Validation,
                    format!("MMseqs TSV requires unique nonempty identifiers; invalid ID {id:?}"),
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
    write_atomic_with(&result_dir.join("clusters.tsv"), |w| {
        for (cid, members) in by_cluster.iter().enumerate() {
            let rep = result.representatives[cid];
            for &member in members {
                match format {
                    ClusterFormat::Native => writeln!(w, "{cid}\t{rep}\t{member}"),
                    ClusterFormat::Mmseqs => writeln!(
                        w,
                        "{}\t{}",
                        sequence_id(db.name(rep)),
                        sequence_id(db.name(member)),
                    ),
                }
                .map_err(|e| AppError::io("write clusters.tsv", e))?;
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
