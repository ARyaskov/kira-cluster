use rayon::prelude::*;

use crate::alignment::AlignmentResult;
use crate::alignment::banded::smith_waterman_gotoh_banded_tb;
use crate::alignment::farrar::sw_score;
use crate::alignment::scoring::ScoringParams;
use crate::cascade::{CascadeLevel, CascadeThresholds};
use crate::cluster::ClusterConfig;
use crate::cluster::filter::{coverage_prefilter, coverage_satisfied, ungapped_filter};
use crate::db::SeqDb;
use crate::error::Result;
use crate::gpu::{GpuConfig, align_pairs_on_gpu};

#[derive(Debug, Clone, Copy)]
pub struct PairDecision {
    pub seq_id: u32,
    pub passed: bool,
}

#[derive(Debug, Clone, Default)]
pub struct EvalStats {
    pub candidate_pairs_evaluated: u64,
    pub hamming_rejected: u64,
    pub ungapped_rejected: u64,
    pub gapped_rejected: u64,
    pub gpu_pairs_screened: u64,
}

/// Candidate lists at least this long use the rayon pool for the prefilter
/// stage. Smaller lists run sequentially to avoid per-task overhead (most
/// representatives have only a handful of candidates).
const PAR_PREFILTER_THRESHOLD: usize = 512;

/// Maximum Smith-Waterman DP matrix size (|a| * |b|) aligned exactly. Pairs
/// above this (very long sequences) are skipped rather than merged, bounding
/// worst-case per-pair work. 16M cells covers proteins up to ~4000 residues.
const MAX_DP_CELLS: u64 = 16_000_000;

#[derive(Clone, Copy)]
enum Screen {
    HammingReject,
    UngappedReject,
    Pass,
    NeedsGapped,
}

pub fn evaluate_candidates(
    db: &SeqDb,
    cfg: &ClusterConfig,
    thresholds: CascadeThresholds,
    rep_id: u32,
    candidates: &[u32],
    pool: Option<&rayon::ThreadPool>,
) -> (Vec<PairDecision>, EvalStats) {
    let rep = db.seq(rep_id);
    let mut stats = EvalStats {
        candidate_pairs_evaluated: candidates.len() as u64,
        ..EvalStats::default()
    };

    let screen = |&sid: &u32| -> Screen {
        let seq = db.seq(sid);
        // A gapped alignment can independently span both inputs, even with
        // unequal lengths. Only the length-ratio mode has a length-only gate.
        if (!thresholds.run_gapped || cfg.cov_mode == 3)
            && !coverage_prefilter(
                rep.len(),
                seq.len(),
                thresholds.final_coverage,
                cfg.cov_mode,
            )
        {
            return Screen::UngappedReject;
        }
        if matches!(cfg.cascade_level, CascadeLevel::Fast | CascadeLevel::Medium)
            && !ungapped_filter(rep, seq, thresholds.prefilter_identity, 0.0, cfg.backend)
        {
            return Screen::HammingReject;
        }
        if thresholds.run_gapped {
            Screen::NeedsGapped
        } else {
            Screen::Pass
        }
    };

    let prefilter_t0 = std::time::Instant::now();
    let screens: Vec<Screen> = match pool {
        Some(p) if candidates.len() >= PAR_PREFILTER_THRESHOLD => {
            p.install(|| candidates.par_iter().map(screen).collect())
        }
        _ => candidates.iter().map(screen).collect(),
    };
    if let Some(p) = &cfg.profiler {
        p.add_stage_time("filter_prefilter", prefilter_t0.elapsed().as_nanos());
    }

    let mut decisions: Vec<PairDecision> = candidates
        .iter()
        .map(|&sid| PairDecision {
            seq_id: sid,
            passed: false,
        })
        .collect();
    let mut gapped_pairs: Vec<(u32, u32)> = Vec::new();
    let mut gapped_index: Vec<usize> = Vec::new();
    for (i, screen) in screens.iter().enumerate() {
        match screen {
            Screen::HammingReject => stats.hamming_rejected += 1,
            Screen::UngappedReject => stats.ungapped_rejected += 1,
            Screen::Pass => decisions[i].passed = true,
            Screen::NeedsGapped => {
                gapped_pairs.push((rep_id, candidates[i]));
                gapped_index.push(i);
            }
        }
    }

    if gapped_pairs.is_empty() {
        return (decisions, stats);
    }

    let gapped_t0 = std::time::Instant::now();
    let (gapped_results, gpu_pairs_screened) =
        run_gapped_stage(db, cfg, &gapped_pairs, pool, align_pairs_on_gpu);
    stats.gpu_pairs_screened = gpu_pairs_screened;
    if let Some(p) = &cfg.profiler {
        p.add_stage_time("filter_gapped", gapped_t0.elapsed().as_nanos());
    }

    for (local_idx, aln) in gapped_results.into_iter().enumerate() {
        let decision_idx = gapped_index[local_idx];
        if aln.aligned_len == 0 {
            stats.gapped_rejected += 1;
            continue;
        }
        let seq = db.seq(candidates[decision_idx]);
        let identity = aln.identity();
        let coverage_ok = coverage_satisfied(
            aln.query.fraction(rep.len()),
            aln.target.fraction(seq.len()),
            rep.len(),
            seq.len(),
            thresholds.final_coverage,
            cfg.cov_mode,
        );
        let passed = identity >= thresholds.final_identity && coverage_ok;
        decisions[decision_idx].passed = passed;
        if !passed {
            stats.gapped_rejected += 1;
        }
    }

    (decisions, stats)
}

fn run_gapped_stage(
    db: &SeqDb,
    cfg: &ClusterConfig,
    pairs: &[(u32, u32)],
    pool: Option<&rayon::ThreadPool>,
    gpu: impl FnOnce(&SeqDb, &[(u32, u32)], &ScoringParams, GpuConfig) -> Result<Vec<AlignmentResult>>,
) -> (Vec<AlignmentResult>, u64) {
    let mut gpu_scores = None;
    // The CUDA kernel accepts flat scores and has fixed sequence buffers.
    // Its full DP score can rule out positive alignments inside a CPU band.
    if cfg.use_gpu
        && !cfg.scoring.use_matrix
        && pairs.iter().all(|&(a, b)| {
            (1..=2048).contains(&db.seq_len(a)) && (1..=1023).contains(&db.seq_len(b))
        })
    {
        let gpu_cfg = GpuConfig {
            backend: cfg.gpu_backend,
            batch_size: cfg.batch_size,
            gpu_memory_limit: cfg.gpu_memory_limit,
        };
        match gpu(db, pairs, &cfg.scoring, gpu_cfg) {
            Ok(results) => gpu_scores = Some(results),
            Err(err) => eprintln!("WARN KW2001 GPU_EXECUTION_FALLBACK {err}"),
        }
    }

    let align_pair = |(idx, &(a, b)): (usize, &(u32, u32))| -> AlignmentResult {
        let sa = db.seq(a);
        let sb = db.seq(b);
        if (sa.len() as u64).saturating_mul(sb.len() as u64) > MAX_DP_CELLS {
            return AlignmentResult::default();
        }
        let optimal_score = match &gpu_scores {
            Some(results) => results[idx].score,
            None => sw_score(sa, sb, &cfg.scoring, cfg.backend),
        };
        if optimal_score <= 0 {
            return AlignmentResult::default();
        }

        // Banded row-DP with traceback for exact matches/aligned_len.
        let half_band = band_half_width(sa.len(), sb.len());
        smith_waterman_gotoh_banded_tb(sa, sb, &cfg.scoring, half_band)
    };

    let results = match pool {
        Some(p) => p.install(|| pairs.par_iter().enumerate().map(align_pair).collect()),
        None => pairs.iter().enumerate().map(align_pair).collect(),
    };
    (results, gpu_scores.map_or(0, |scores| scores.len() as u64))
}

/// Half-width of the alignment band around the start→end diagonal. The band
/// absorbs internal indel wiggle (the length difference is already covered by
/// the diagonal slope). 1/4 of the longer sequence reproduced the full
/// (unbanded) clustering result bit-for-bit on UniRef50; 1/8 was ~1.6x faster
/// but lost a handful of merges, so 1/4 is kept as the lossless default. Short
/// sequences get a band >= their length, i.e. a full alignment.
pub(crate) fn band_half_width(la: usize, lb: usize) -> usize {
    (la.max(lb) / 4).max(64)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::db::createdb::{CreateDbConfig, run_createdb};
    use crate::error::{AppError, ErrorKind};
    use crate::gpu::GpuBackend;
    use crate::seq::DbType;
    use crate::simd::SimdBackend;

    #[test]
    fn gpu_failure_retries_the_batch_on_cpu() {
        let root = std::env::temp_dir().join(format!("kira_gpu_fallback_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("fixture.fa");
        let dbdir = root.join("db");
        std::fs::write(
            &input,
            b">a\nCGTACGAGGCAGATCCACATAGGC\n>b\nCGTACGAGGCAGTTATCCACATAGGC\n",
        )
        .unwrap();
        run_createdb(&CreateDbConfig {
            input,
            dbdir: dbdir.clone(),
            dbtype: DbType::Nucleotide,
            max_seq_len: None,
        })
        .unwrap();
        let db = SeqDb::load(&dbdir).unwrap();
        let mut cfg = ClusterConfig {
            min_identity: 0.9,
            min_coverage: 0.8,
            cov_mode: 0,
            kmer_size: None,
            kmer_per_seq: 20,
            cascade_level: CascadeLevel::Sensitive,
            sensitivity: 1.0,
            scoring: ScoringParams::nucleotide_default(),
            use_gpu: false,
            gpu_backend: GpuBackend::Cuda,
            batch_size: 4,
            gpu_memory_limit: 1 << 30,
            cpu_threads: 1,
            backend: SimdBackend::Scalar,
            reduce_alphabet: false,
            profiler: None,
        };
        let pairs = [(0, 1)];
        let cpu = run_gapped_stage(&db, &cfg, &pairs, None, |_, _, _, _| unreachable!());
        assert!(cpu.0[0].aligned_len > 0);
        cfg.use_gpu = true;
        let mut attempted = false;
        let fallback = run_gapped_stage(&db, &cfg, &pairs, None, |_, _, _, _| {
            attempted = true;
            Err(AppError::new(
                ErrorKind::Unsupported,
                "injected CUDA copy failure",
            ))
        });
        assert!(attempted);
        assert_eq!(fallback, cpu);
        drop(db);
        std::fs::remove_dir_all(root).unwrap();
    }
}
