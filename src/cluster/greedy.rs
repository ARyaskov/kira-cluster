use std::collections::HashMap;

use crate::cascade::thresholds_for;
use crate::cluster::ClusterConfig;
use crate::cluster::table::KmerTable;
use crate::db::SeqDb;
use crate::error::{AppError, ErrorKind, Result};
use crate::profile::WorkCounters;
use crate::scheduler::evaluate_candidates;

#[derive(Debug, Clone)]
pub struct ClusterResult {
    pub representatives: Vec<u32>,
    pub assignments: Vec<u32>,
}

pub fn cluster(db: &SeqDb, cfg: &ClusterConfig, k: usize) -> Result<ClusterResult> {
    let pool = if cfg.cpu_threads > 1 {
        Some(
            rayon::ThreadPoolBuilder::new()
                .num_threads(cfg.cpu_threads)
                .build()
                .map_err(|e| {
                    AppError::new(ErrorKind::Internal, format!("build thread pool: {e}"))
                })?,
        )
    } else {
        None
    };
    let pool_ref = pool.as_ref();

    let mut first_by_sequence = HashMap::new();
    let mut unique = Vec::new();
    let canonical: Vec<_> = (0..db.n_seqs() as u32)
        .map(|id| {
            *first_by_sequence.entry(db.seq(id)).or_insert_with(|| {
                unique.push(id);
                id
            })
        })
        .collect();
    drop(first_by_sequence);

    let table = KmerTable::build_for_ids(
        db,
        &unique,
        k,
        cfg.kmer_per_seq,
        cfg.reduce_alphabet,
        pool_ref,
        cfg.profiler.as_deref(),
    );
    let grouping_guard = cfg.profiler.as_ref().map(|p| p.stage("candidate_grouping"));
    let rep_candidates = CandidateGroups::build(db, &table);
    drop(table);
    drop(grouping_guard);
    let thresholds = thresholds_for(
        cfg.cascade_level,
        cfg.min_identity,
        cfg.min_coverage,
        cfg.sensitivity,
    );

    let mut order = unique;
    order.sort_by(|a, b| db.seq_len(*b).cmp(&db.seq_len(*a)).then(a.cmp(b)));

    let mut assignments: Vec<Option<u32>> = vec![None; db.n_seqs()];
    let mut representatives: Vec<u32> = Vec::new();

    let greedy_guard = cfg.profiler.as_ref().map(|p| p.stage("greedy_assignment"));
    let mut counters = WorkCounters::default();

    for rep_id in order {
        if assignments[rep_id as usize].is_some() {
            continue;
        }

        let cid = representatives.len() as u32;
        representatives.push(rep_id);
        assignments[rep_id as usize] = Some(cid);

        let (posting_len, pending) = rep_candidates.unassigned(rep_id, &assignments);

        let (passes, eval_stats) =
            evaluate_candidates(db, cfg, thresholds, rep_id, &pending, pool_ref);
        counters.total_posting_length_read += posting_len;
        counters.candidate_pairs_evaluated += eval_stats.candidate_pairs_evaluated;
        counters.hamming_rejected += eval_stats.hamming_rejected;
        counters.ungapped_rejected += eval_stats.ungapped_rejected;
        counters.gapped_rejected += eval_stats.gapped_rejected;
        counters.gpu_pairs_screened += eval_stats.gpu_pairs_screened;

        for decision in passes {
            let sid = decision.seq_id;
            if decision.passed && assignments[sid as usize].is_none() {
                assignments[sid as usize] = Some(cid);
                counters.assigned_pairs += 1;
            }
        }
    }
    drop(greedy_guard);

    let assignments = canonical
        .into_iter()
        .map(|id| assignments[id as usize].expect("every unique sequence was assigned"))
        .collect();

    if let Some(p) = &cfg.profiler {
        p.add_counters(&counters);
    }

    Ok(ClusterResult {
        representatives,
        assignments,
    })
}

/// Groups up to this many distinct sequences become a full candidate clique so
/// that mutually-similar members are linked even when the longest member is not
/// similar to them. Larger groups fall back to a symmetric star to bound memory.
const CLIQUE_CAP: usize = 64;
/// Groups larger than this are treated as uninformative high-frequency k-mers
/// (repeats / low complexity) and skipped, mirroring df-based masking.
const MAX_GROUP: usize = 1024;

struct CandidateGroup {
    members: Vec<u32>,
    leader: Option<u32>,
}

struct CandidateGroups {
    groups: Vec<CandidateGroup>,
    by_sequence: Vec<Vec<usize>>,
}

impl CandidateGroups {
    fn build(db: &SeqDb, table: &KmerTable) -> Self {
        let mut groups = Vec::new();
        let mut by_sequence = vec![Vec::new(); db.n_seqs()];
        for entries in table.groups() {
            let mut members: Vec<_> = entries.iter().map(|entry| entry.seq_id).collect();
            members.dedup(); // KmerTable sorts each group by sequence ID.
            if !(2..=MAX_GROUP).contains(&members.len()) {
                continue;
            }

            let leader = (members.len() > CLIQUE_CAP).then(|| {
                *members
                    .iter()
                    .min_by_key(|&&id| (std::cmp::Reverse(db.seq_len(id)), id))
                    .unwrap()
            });
            for &id in &members {
                by_sequence[id as usize].push(groups.len());
            }
            groups.push(CandidateGroup { members, leader });
        }
        Self {
            groups,
            by_sequence,
        }
    }

    fn unassigned(&self, representative: u32, assignments: &[Option<u32>]) -> (u64, Vec<u32>) {
        let mut candidates = Vec::new();
        for &group_id in &self.by_sequence[representative as usize] {
            let group = &self.groups[group_id];
            match group.leader {
                Some(leader) if leader != representative => candidates.push(leader),
                _ => candidates.extend(
                    group
                        .members
                        .iter()
                        .copied()
                        .filter(|&id| id != representative),
                ),
            }
        }
        candidates.sort_unstable();
        candidates.dedup();
        let posting_length = candidates.len() as u64;
        candidates.retain(|&id| assignments[id as usize].is_none());
        (posting_length, candidates)
    }
}
