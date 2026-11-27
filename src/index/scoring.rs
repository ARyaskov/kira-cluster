use crate::alignment::AlignmentResult;
use crate::alignment::gapped_scalar::smith_waterman_gotoh_scalar;
use crate::alignment::smith_waterman_gotoh;
use crate::cluster::filter::{coverage_satisfied, ungapped_filter};
use crate::index::search::{SearchAlignment, SearchOpts};

pub(crate) const MAX_ALIGNMENT_CELLS: u64 = 16_000_000;

#[derive(Debug, Clone, Copy)]
pub struct CandidateScore {
    pub alignment: AlignmentResult,
    pub identity: f32,
    pub query_coverage: f32,
    pub target_coverage: f32,
}

pub fn score_candidate(query: &[u8], target: &[u8], opts: &SearchOpts) -> Option<CandidateScore> {
    let cells = (query.len() as u64).saturating_mul(target.len() as u64);
    if cells == 0 || cells > MAX_ALIGNMENT_CELLS {
        return None;
    }

    let alignment = match opts.alignment_mode {
        SearchAlignment::Fast => {
            if !ungapped_filter(query, target, opts.min_identity * 0.9, 0.0, opts.backend) {
                return None;
            }
            smith_waterman_gotoh(query, target, &opts.scoring, opts.backend)
        }
        SearchAlignment::Sensitive => smith_waterman_gotoh_scalar(query, target, &opts.scoring),
    };
    let identity = alignment.identity();
    let query_coverage = alignment.query.fraction(query.len());
    let target_coverage = alignment.target.fraction(target.len());
    if alignment.aligned_len == 0
        || identity < opts.min_identity
        || !coverage_satisfied(
            query_coverage,
            target_coverage,
            query.len(),
            target.len(),
            opts.min_coverage,
            opts.cov_mode,
        )
    {
        return None;
    }
    Some(CandidateScore {
        alignment,
        identity,
        query_coverage,
        target_coverage,
    })
}
