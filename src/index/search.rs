use std::collections::BTreeMap;
use std::path::Path;

use crate::alignment::AlignmentResult;
use crate::alignment::scoring::ScoringParams;
use crate::cluster::kmer::{KmerSeed, SeedAlphabet, extract_seeds};
use crate::error::{AppError, ErrorKind, Result};
use crate::index::IndexHandle;
use crate::index::df::idf;
use crate::index::output::SearchOutput;
use crate::index::scoring::{MAX_ALIGNMENT_CELLS, score_candidate};
use crate::index::segment::SegmentHandle;
use crate::io::atomic::write_atomic_with;
use crate::seq::fasta;
use crate::simd::SimdBackend;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SearchAlignment {
    Fast,
    Sensitive,
}

#[derive(Debug, Clone)]
pub struct SearchOpts {
    pub k: usize,
    pub m: usize,
    pub top_k: usize,
    pub min_seed_hits: u32,
    pub min_identity: f32,
    pub min_coverage: f32,
    pub cov_mode: u8,
    pub alignment_mode: SearchAlignment,
    pub max_df: Option<u32>,
    pub prune_df_quantile: f32,
    pub max_seeds_per_query: u32,
    pub work_budget: u64,
    pub alignment_cell_budget: u64,
    pub scoring: ScoringParams,
    pub backend: SimdBackend,
    pub seed: u64,
}

#[derive(Debug, Clone)]
pub struct Hit {
    pub query_id: String,
    pub target_id: u64,
    pub target_name: String,
    pub local_id: u32,
    pub score: i32,
    pub alignment: AlignmentResult,
    pub identity: f32,
    pub coverage: f32,
    pub query_coverage: f32,
    pub target_coverage: f32,
    pub seeds_hit: u32,
    pub segment_id: u32,
    pub explain: String,
}

#[derive(Debug, Clone, Copy, Default)]
pub struct SearchStats {
    pub queries: u64,
    pub queries_with_hits: u64,
    pub total_hits: u64,
    pub postings_read: u64,
    pub alignment_cells: u64,
    pub budget_limited_queries: u64,
}

#[derive(Debug, Default, Clone, Copy)]
pub struct QueryWork {
    pub postings_read: u64,
    pub alignment_cells: u64,
    pub budget_limited: bool,
}

#[derive(Default)]
struct CandidateEvidence {
    seed_hits: u32,
    weight: i32,
    top_keys: [u64; 4],
}

impl SearchStats {
    pub fn zero_hit_queries(&self) -> u64 {
        self.queries.saturating_sub(self.queries_with_hits)
    }
}

/// Verify that the search-time k/seed match what the index was built with.
/// A mismatch otherwise produces a silently empty result file: the probe key is
/// `hash ^ seed` over k-mers of length k, so any divergence misses every key.
fn validate_search_opts(handle: &IndexHandle, opts: &SearchOpts) -> Result<()> {
    for seg in &handle.segments {
        if opts.k != seg.meta.k {
            return Err(AppError::new(
                ErrorKind::Validation,
                format!(
                    "search --k {} does not match index k {} (segment {}); rebuild the index or pass --k {}",
                    opts.k, seg.meta.k, seg.meta.segment_id, seg.meta.k
                ),
            ));
        }
        if opts.seed != seg.meta.seed {
            return Err(AppError::new(
                ErrorKind::Validation,
                format!(
                    "search --seed {} does not match index seed {} (segment {}); pass --seed {}",
                    opts.seed, seg.meta.seed, seg.meta.segment_id, seg.meta.seed
                ),
            ));
        }
        if opts.m != seg.meta.m {
            return Err(AppError::new(
                ErrorKind::Validation,
                format!(
                    "search --m {} does not match index m {} (segment {})",
                    opts.m, seg.meta.m, seg.meta.segment_id
                ),
            ));
        }
    }
    Ok(())
}

pub fn search_index(
    handle: &IndexHandle,
    query_fasta: &Path,
    out_tsv: &Path,
    opts: &SearchOpts,
    output: &SearchOutput,
) -> Result<SearchStats> {
    validate_search_opts(handle, opts)?;

    let mut stats = SearchStats::default();
    write_atomic_with(out_tsv, |w| {
        output.write_header(w)?;
        fasta::parse_fasta(query_fasta, |query_name, query_seq| {
            let mut hits = Vec::new();
            let work = search_query_sequence(&handle.segments, &query_seq, opts, &mut hits);
            stats.postings_read += work.postings_read;
            stats.alignment_cells += work.alignment_cells;
            stats.budget_limited_queries += u64::from(work.budget_limited);

            stats.queries += 1;
            if !hits.is_empty() {
                stats.queries_with_hits += 1;
            }
            stats.total_hits += hits.len() as u64;

            for mut h in hits {
                h.query_id = query_name.clone();
                output.write_hit(w, &h)?;
            }
            Ok(())
        })
    })?;

    Ok(stats)
}

pub fn search_query_sequence(
    segments: &[SegmentHandle],
    query: &[u8],
    opts: &SearchOpts,
    out_hits: &mut Vec<Hit>,
) -> QueryWork {
    let mut work = QueryWork::default();
    let effective_k = opts.k;
    let Some(first_segment) = segments.first() else {
        return work;
    };
    let alphabet = SeedAlphabet::for_db(&first_segment.db.meta.dbtype);
    let seeds = extract_seeds(query, 0, effective_k, opts.m, alphabet);
    let selected_seeds = adaptive_seed_subset(&seeds, segments, opts);

    for seg in segments {
        let mut evidence: BTreeMap<u32, CandidateEvidence> = BTreeMap::new();
        for s in &selected_seeds {
            let key = s.hash ^ opts.seed;
            let Some(idx) = seg.find_key(key) else {
                continue;
            };
            let df = seg.df(idx);
            if opts.max_df.is_some_and(|limit| df > limit) {
                continue;
            }
            if u64::from(df) > opts.work_budget.saturating_sub(work.postings_read) {
                work.budget_limited = true;
                continue;
            }
            let Some(postings) = seg.postings_for_key_index(idx, opts.backend) else {
                continue;
            };
            work.postings_read += u64::from(df);
            let weight = (idf(seg.meta.n_seqs, df) * 1024.0).round().max(1.0) as i32;
            for seq_id in postings {
                let item = evidence.entry(seq_id).or_default();
                if let Some(slot) = item.top_keys.get_mut(item.seed_hits as usize) {
                    *slot = key;
                }
                item.seed_hits += 1;
                item.weight = item.weight.saturating_add(weight);
            }
        }

        let mut candidates: Vec<_> = evidence
            .into_iter()
            .filter(|(_, item)| item.seed_hits >= opts.min_seed_hits)
            .collect();
        candidates.sort_unstable_by_key(|(id, item)| {
            (
                std::cmp::Reverse(item.seed_hits),
                std::cmp::Reverse(item.weight),
                *id,
            )
        });
        let mut cand_hits = Vec::new();
        for (seq_id, item) in candidates {
            let cells = (query.len() as u64).saturating_mul(u64::from(seg.db.seq_len(seq_id)));
            if cells > MAX_ALIGNMENT_CELLS
                || cells
                    > opts
                        .alignment_cell_budget
                        .saturating_sub(work.alignment_cells)
            {
                work.budget_limited = true;
                continue;
            }
            // Charge the full upper bound before entering the alignment path.
            work.alignment_cells += cells;
            let seeds_hit = item.seed_hits;
            let seed_weight = item.weight;
            let top_keys = &item.top_keys[..(seeds_hit as usize).min(item.top_keys.len())];
            if let Some(sc) = score_candidate(query, seg.db.seq(seq_id), opts) {
                let final_score = sc
                    .alignment
                    .score
                    .saturating_add((seeds_hit as i32).saturating_mul(4))
                    .saturating_add(seed_weight / 256);
                let target = seg.seq_ref(seq_id);
                let explain = format!(
                    "k={};keys={:x?};count={};w={}",
                    effective_k, top_keys, seeds_hit, seed_weight
                );
                cand_hits.push(Hit {
                    query_id: String::new(),
                    target_id: target.global_id,
                    target_name: target.name.to_string(),
                    local_id: target.local_id,
                    score: final_score,
                    alignment: sc.alignment,
                    identity: sc.identity,
                    coverage: sc.query_coverage.min(sc.target_coverage),
                    query_coverage: sc.query_coverage,
                    target_coverage: sc.target_coverage,
                    seeds_hit,
                    segment_id: seg.meta.segment_id,
                    explain,
                });
            }
        }

        cand_hits.sort_by(|a, b| {
            b.score
                .cmp(&a.score)
                .then(a.target_id.cmp(&b.target_id))
                .then(a.segment_id.cmp(&b.segment_id))
        });
        if cand_hits.len() > opts.top_k {
            cand_hits.truncate(opts.top_k);
        }
        out_hits.extend(cand_hits);
    }

    out_hits.sort_by(|a, b| {
        b.score
            .cmp(&a.score)
            .then(a.target_id.cmp(&b.target_id))
            .then(a.segment_id.cmp(&b.segment_id))
    });
    if out_hits.len() > opts.top_k {
        out_hits.truncate(opts.top_k);
    }
    work
}

fn adaptive_seed_subset(
    seeds: &[KmerSeed],
    segments: &[SegmentHandle],
    opts: &SearchOpts,
) -> Vec<KmerSeed> {
    if seeds.is_empty() {
        return Vec::new();
    }

    let mut distinct = BTreeMap::new();
    for seed in seeds {
        distinct
            .entry(seed.hash)
            .and_modify(|current: &mut KmerSeed| {
                if seed.pos < current.pos {
                    *current = *seed;
                }
            })
            .or_insert(*seed);
    }
    let mut seed_df: Vec<(KmerSeed, u32)> = Vec::with_capacity(distinct.len());
    for s in distinct.into_values() {
        let mut best_df = u32::MAX;
        for seg in segments {
            let key = s.hash ^ opts.seed;
            if let Some(idx) = seg.find_key(key) {
                best_df = best_df.min(seg.df(idx));
            }
        }
        seed_df.push((s, best_df));
    }

    let q = opts.prune_df_quantile.clamp(0.0, 1.0);
    let mut vals: Vec<u32> = seed_df.iter().map(|(_, df)| *df).collect();
    let idx = ((vals.len() - 1) as f32 * q).round() as usize;
    let idx = idx.min(vals.len() - 1);
    let (_, threshold, _) = vals.select_nth_unstable(idx);
    let threshold = *threshold;

    let mut kept: Vec<(KmerSeed, u32)> = seed_df
        .into_iter()
        .filter(|(_, df)| *df <= threshold)
        .collect();

    kept.sort_unstable_by(|a, b| {
        a.1.cmp(&b.1)
            .then(a.0.hash.cmp(&b.0.hash))
            .then(a.0.pos.cmp(&b.0.pos))
    });
    let cap = opts.max_seeds_per_query.max(1) as usize;
    if kept.len() > cap {
        kept.truncate(cap);
    }

    kept.into_iter().map(|(s, _)| s).collect()
}
