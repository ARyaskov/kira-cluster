use crate::alignment::scoring::ScoringParams;
use crate::simd::SimdBackend;

pub mod banded;
pub mod farrar;
pub mod gapped_avx2;
pub mod gapped_neon;
pub mod gapped_scalar;
mod gapped_simd;
pub mod gpu;
pub mod scoring;

pub type SeqId = u32;

/// Zero-based half-open coordinates in an input sequence.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct AlignmentSpan {
    pub start: u32,
    pub end: u32,
}

impl AlignmentSpan {
    pub fn fraction(self, input_len: usize) -> f32 {
        (self.end - self.start) as f32 / input_len.max(1) as f32
    }
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct AlignmentResult {
    pub score: i32,
    pub aligned_len: u32,
    pub matches: u32,
    pub query: AlignmentSpan,
    pub target: AlignmentSpan,
}

impl AlignmentResult {
    pub fn identity(self) -> f32 {
        self.matches as f32 / self.aligned_len.max(1) as f32
    }
}

pub fn smith_waterman_gotoh(
    a: &[u8],
    b: &[u8],
    scoring: &ScoringParams,
    backend: SimdBackend,
) -> AlignmentResult {
    match backend {
        SimdBackend::Avx2 => gapped_avx2::smith_waterman_gotoh_avx2(a, b, scoring),
        SimdBackend::Neon => gapped_neon::smith_waterman_gotoh_neon(a, b, scoring),
        SimdBackend::Scalar => gapped_scalar::smith_waterman_gotoh_scalar(a, b, scoring),
    }
}
