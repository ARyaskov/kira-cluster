use std::borrow::Cow;
use std::collections::{BTreeMap, HashSet};
use std::path::Path;

use crate::alignment::scoring::ScoringParams;
use crate::alignment::{AlignmentResult, AlignmentSpan};
use crate::cluster::kmer::{KmerSeed, SeedAlphabet, extract_seeds};
use crate::error::{AppError, ErrorKind, Result};
use crate::index::IndexHandle;
use crate::index::df::idf;
use crate::index::output::SearchOutput;
use crate::index::scoring::{MAX_ALIGNMENT_CELLS, score_candidate};
use crate::index::segment::SegmentHandle;
use crate::io::atomic::write_atomic_with;
use crate::seq::{DbType, parse_records, validate_seq};
use crate::simd::SimdBackend;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SearchAlignment {
    Fast,
    Sensitive,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SearchStrand {
    Plus,
    Minus,
    Both,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum HitStrand {
    Plus,
    Minus,
}

impl HitStrand {
    pub fn symbol(self) -> &'static str {
        match self {
            Self::Plus => "+",
            Self::Minus => "-",
        }
    }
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
    pub strand: SearchStrand,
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
    pub strand: HitStrand,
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

pub(crate) fn validate_search_opts(handle: &IndexHandle, opts: &SearchOpts) -> Result<()> {
    let expected = handle.parameters();
    for (name, actual, stored) in [
        ("k", opts.k as u64, expected.k as u64),
        ("m", opts.m as u64, expected.m as u64),
        ("seed", opts.seed, expected.seed),
    ] {
        if actual != stored {
            return Err(AppError::new(
                ErrorKind::Validation,
                format!("search --{name} {actual} does not match index {name} {stored}"),
            ));
        }
    }
    for (name, value) in [
        ("min-seq-id", opts.min_identity),
        ("cov", opts.min_coverage),
        ("prune-df-quantile", opts.prune_df_quantile),
    ] {
        if !(0.0..=1.0).contains(&value) {
            return Err(AppError::new(
                ErrorKind::Validation,
                format!("--{name} must be within 0..1"),
            ));
        }
    }
    if opts.cov_mode > 3 {
        return Err(AppError::new(
            ErrorKind::Validation,
            "--cov-mode must be one of 0,1,2,3",
        ));
    }
    if opts.strand != SearchStrand::Plus && expected.dbtype != "nucleotide" {
        return Err(AppError::new(
            ErrorKind::Validation,
            "--strand minus/both requires a nucleotide index",
        ));
    }
    Ok(())
}

pub fn search_index(
    handle: &IndexHandle,
    query_input: &Path,
    out_tsv: &Path,
    opts: &SearchOpts,
    output: &SearchOutput,
) -> Result<SearchStats> {
    validate_search_opts(handle, opts)?;

    let mut stats = SearchStats::default();
    write_atomic_with(out_tsv, |w| {
        let strand_column = opts.strand != SearchStrand::Plus;
        output.write_header(w, strand_column)?;
        parse_records(query_input, |query_name, query_seq| {
            let mut hits = Vec::new();
            let work = search_query_sequence(handle, &query_seq, opts, &mut hits)?;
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
                output.write_hit(w, &h, strand_column)?;
            }
            Ok(())
        })
    })?;

    Ok(stats)
}

pub(crate) fn search_query_sequence(
    handle: &IndexHandle,
    query: &[u8],
    opts: &SearchOpts,
    out_hits: &mut Vec<Hit>,
) -> Result<QueryWork> {
    let query = if query.iter().any(u8::is_ascii_lowercase) {
        Cow::Owned(query.to_ascii_uppercase())
    } else {
        Cow::Borrowed(query)
    };
    let qlen = u32::try_from(query.len())
        .map_err(|_| AppError::new(ErrorKind::Validation, "query length exceeds u32"))?;
    let nucleotide = handle.parameters().dbtype == "nucleotide";
    let dbtype = if nucleotide {
        DbType::Nucleotide
    } else {
        DbType::Protein
    };
    validate_seq(&query, dbtype)?;
    let alphabet = handle.parameters().alphabet();
    let mut work = QueryWork::default();
    let mut plus_hits = Vec::new();
    if opts.strand != SearchStrand::Minus {
        search_orientation(
            &handle.segments,
            &query,
            opts,
            alphabet,
            &mut work,
            &mut plus_hits,
        )?;
    }
    if opts.strand != SearchStrand::Plus {
        let reverse: Vec<_> = query.iter().rev().map(|&base| complement(base)).collect();
        let mut minus_hits = Vec::new();
        search_orientation(
            &handle.segments,
            &reverse,
            opts,
            alphabet,
            &mut work,
            &mut minus_hits,
        )?;
        for hit in &mut minus_hits {
            hit.strand = HitStrand::Minus;
            let span = hit.alignment.query;
            hit.alignment.query = AlignmentSpan {
                start: qlen - span.end,
                end: qlen - span.start,
            };
        }
        plus_hits.extend(minus_hits);
    }
    plus_hits.sort_unstable_by_key(|hit| (std::cmp::Reverse(hit.score), hit.target_id, hit.strand));
    let mut seen = HashSet::with_capacity(plus_hits.len());
    out_hits.extend(
        plus_hits
            .into_iter()
            .filter(|hit| seen.insert(hit.target_id))
            .take(opts.top_k),
    );
    Ok(work)
}

fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'T' | b'U' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        other => other,
    }
}

fn search_orientation(
    segments: &[SegmentHandle],
    query: &[u8],
    opts: &SearchOpts,
    alphabet: SeedAlphabet,
    work: &mut QueryWork,
    out_hits: &mut Vec<Hit>,
) -> Result<()> {
    let effective_k = opts.k;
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
            let Some(postings) = seg.postings_for_key_index(idx, opts.backend)? else {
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
                    strand: HitStrand::Plus,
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
    Ok(())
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
