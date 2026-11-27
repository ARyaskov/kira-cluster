use std::path::Path;

use crate::alignment::scoring::ScoringParams;
use crate::cascade::CascadeLevel;
use crate::db::SeqDb;
use crate::error::{AppError, ErrorKind, Result};
use crate::gpu::GpuBackend;
use crate::profile::{ProfileReport, Profiler};
use crate::simd::SimdBackend;

pub mod filter;
pub mod greedy;
pub mod kmer;
pub mod output;
pub mod table;

#[derive(Debug, Clone)]
pub struct ClusterConfig {
    pub min_identity: f32,
    pub min_coverage: f32,
    /// MMseqs2-style coverage mode (0=bidirectional, 1=target, 2=query,
    /// 3=length ratio). See [`crate::cluster::filter::coverage_satisfied`].
    pub cov_mode: u8,
    pub kmer_size: Option<usize>,
    pub kmer_per_seq: usize,
    pub cascade_level: CascadeLevel,
    pub sensitivity: f32,
    pub scoring: ScoringParams,
    pub use_gpu: bool,
    pub gpu_backend: GpuBackend,
    pub batch_size: usize,
    pub gpu_memory_limit: usize,
    pub cpu_threads: usize,
    pub backend: SimdBackend,
    /// Use the reduced amino-acid alphabet for seed generation (protein only).
    /// Lets clustering find diverged homologs that exact k-mers miss.
    pub reduce_alphabet: bool,
    pub profiler: Option<std::sync::Arc<Profiler>>,
}

#[derive(Debug, Clone)]
pub struct ClusterSummary {
    pub n_clusters: usize,
    pub n_sequences: usize,
    pub profile: Option<ProfileReport>,
}

pub fn run_clustering(
    dbdir: &Path,
    result_dir: &Path,
    cfg: &ClusterConfig,
    format: output::ClusterFormat,
) -> Result<ClusterSummary> {
    let parse_guard = cfg.profiler.as_ref().map(|p| p.stage("parse_ingest"));
    let db = SeqDb::load(dbdir)?;
    drop(parse_guard);
    cluster_snapshot(&db, result_dir, cfg, format)
}

pub(crate) fn cluster_snapshot(
    db: &SeqDb,
    result_dir: &Path,
    cfg: &ClusterConfig,
    format: output::ClusterFormat,
) -> Result<ClusterSummary> {
    if let Some(p) = &cfg.profiler {
        p.set_n_sequences(db.n_seqs() as u64);
    }
    let k = cfg.kmer_size.unwrap_or_else(|| match db.dbtype() {
        crate::seq::DbType::Nucleotide => 15,
        _ => 10,
    });
    if k == 0 || cfg.kmer_per_seq == 0 {
        return Err(AppError::new(
            ErrorKind::Validation,
            "k-mer-size and kmer-per-seq must be >= 1",
        ));
    }

    let result = greedy::cluster(db, cfg, k)?;
    let write_guard = cfg.profiler.as_ref().map(|p| p.stage("final_write"));
    output::write_outputs(result_dir, db, &result, cfg, format)?;
    drop(write_guard);

    let profile = cfg.profiler.as_ref().map(|p| p.snapshot());

    Ok(ClusterSummary {
        n_clusters: result.representatives.len(),
        n_sequences: db.n_seqs(),
        profile,
    })
}
