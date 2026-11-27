use crate::alignment::scoring::ScoringParams;
use crate::alignment::{AlignmentResult, SeqId};
use crate::cluster::SeqDb;
use crate::error::{AppError, ErrorKind, Result};

pub mod cuda;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GpuBackend {
    Cuda,
}

impl GpuBackend {
    pub fn as_str(self) -> &'static str {
        match self {
            GpuBackend::Cuda => "cuda",
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct GpuConfig {
    pub backend: GpuBackend,
    pub batch_size: usize,
    pub gpu_memory_limit: usize,
}

pub fn is_backend_available(backend: GpuBackend) -> bool {
    match backend {
        GpuBackend::Cuda => cuda::is_available(),
    }
}

pub fn align_pairs_on_gpu(
    db: &SeqDb,
    pairs: &[(SeqId, SeqId)],
    scoring: &ScoringParams,
    cfg: GpuConfig,
) -> Result<Vec<AlignmentResult>> {
    if !is_backend_available(cfg.backend) {
        return Err(AppError::new(
            ErrorKind::Unsupported,
            "CUDA backend unavailable",
        ));
    }
    if cfg.batch_size == 0 {
        return Err(AppError::new(
            ErrorKind::Validation,
            "GPU batch size must be positive",
        ));
    }
    // Two packed inputs, four descriptor arrays and the result array, plus
    // twelve 1024-element local arrays per CUDA thread in the score kernel.
    const BYTES_PER_PAIR: usize = 12 * 1024 * 4 + 4 * 4 + 3 * 4;
    let memory_limit = cfg.gpu_memory_limit.min(u32::MAX as usize);
    let mut results = Vec::with_capacity(pairs.len());
    let mut batch_start = 0;
    let mut batch_bytes = 0;
    for (idx, &(a, b)) in pairs.iter().enumerate() {
        let pair_bytes = BYTES_PER_PAIR
            .saturating_add(db.seq_len(a) as usize)
            .saturating_add(db.seq_len(b) as usize);
        if pair_bytes > memory_limit {
            return Err(AppError::new(
                ErrorKind::Unsupported,
                "a pair exceeds the GPU memory budget",
            ));
        }
        if idx - batch_start == cfg.batch_size || pair_bytes > memory_limit - batch_bytes {
            results.extend(cuda::align_pairs_cuda(
                db,
                &pairs[batch_start..idx],
                scoring,
            )?);
            batch_start = idx;
            batch_bytes = 0;
        }
        batch_bytes += pair_bytes;
    }
    if batch_start < pairs.len() {
        results.extend(cuda::align_pairs_cuda(db, &pairs[batch_start..], scoring)?);
    }
    Ok(results)
}
