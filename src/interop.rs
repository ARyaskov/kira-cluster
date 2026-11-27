//! Read cluster memberships written by common sequence analysis tools.

use std::collections::BTreeMap;
use std::io::BufRead;

use crate::io::tsv::sequence_id;

#[derive(Debug, Clone, Copy)]
pub enum ClusterEncoding {
    Mmseqs,
    CdHit,
    Uc,
}

/// Maps each sequence ID to exactly one cluster.
pub type Membership = BTreeMap<String, String>;

pub fn read_membership(
    reader: impl BufRead,
    encoding: ClusterEncoding,
) -> std::io::Result<Membership> {
    let mut membership = Membership::new();
    let mut cd_hit_group = String::new();
    for (idx, line) in reader.lines().enumerate() {
        let line = line?;
        if line.is_empty() {
            continue;
        }
        let error = |message| {
            std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!("{encoding:?} line {}: {message}", idx + 1),
            )
        };
        let (group, member) = match encoding {
            ClusterEncoding::Mmseqs => {
                let (group, member) = line
                    .split_once('\t')
                    .ok_or_else(|| error("expected two columns"))?;
                if member.contains('\t') {
                    return Err(error("expected exactly two columns"));
                }
                (group, member)
            }
            ClusterEncoding::CdHit => {
                if let Some(group) = line.strip_prefix(">Cluster ") {
                    cd_hit_group = group.to_owned();
                    continue;
                }
                let (_, label) = line
                    .split_once('>')
                    .ok_or_else(|| error("missing member name"))?;
                let (id, _) = label
                    .rsplit_once("...")
                    .ok_or_else(|| error("missing member terminator"))?;
                (&cd_hit_group[..], sequence_id(id))
            }
            ClusterEncoding::Uc => {
                let columns: Vec<_> = line.split('\t').collect();
                let [kind, group, _, _, _, _, _, _, member, _] = columns.as_slice() else {
                    return Err(error("expected ten columns"));
                };
                match *kind {
                    "C" => continue,
                    "S" | "H" => (*group, sequence_id(member)),
                    _ => return Err(error("expected a cluster record")),
                }
            }
        };
        if group.is_empty() || member.is_empty() {
            return Err(error("empty cluster or member"));
        }
        if membership
            .insert(member.to_owned(), group.to_owned())
            .is_some()
        {
            return Err(error("duplicate member identifier"));
        }
    }
    Ok(membership)
}

#[cfg(test)]
mod tests {
    use super::{ClusterEncoding, read_membership};

    #[test]
    fn parses_tool_membership_and_rejects_malformed_rows() {
        let expected =
            read_membership(&b"alpha\ta\nalpha\tb\n"[..], ClusterEncoding::Mmseqs).unwrap();
        let clstr = b">Cluster alpha\n0\t72aa, >a... *\n1\t72aa, >b... at 97.22%\n";
        assert_eq!(
            read_membership(&clstr[..], ClusterEncoding::CdHit).unwrap(),
            expected
        );
        let uc = b"S\talpha\t72\t*\t*\t*\t*\t*\ta\t*\nH\talpha\t72\t97.2\t+\t0\t0\t72M\tb\ta\n";
        assert_eq!(
            read_membership(&uc[..], ClusterEncoding::Uc).unwrap(),
            expected
        );
        assert!(read_membership(&b"alpha\ta\nalpha\ta\n"[..], ClusterEncoding::Mmseqs).is_err());
        assert!(read_membership(&b"S\t1\ta\n"[..], ClusterEncoding::Uc).is_err());
    }
}
