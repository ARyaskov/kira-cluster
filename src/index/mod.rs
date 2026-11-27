use std::path::Path;

use crate::alignment::scoring::ScoringParams;
use crate::error::{AppError, ErrorKind, Result};
use crate::index::manifest::Manifest;
use crate::index::search::{
    Hit, SearchAlignment, SearchOpts, SearchStrand, search_query_sequence, validate_search_opts,
};

pub mod bloom;
pub mod build;
pub mod codec;
pub mod df;
pub mod index_info;
pub mod learned;
pub mod manifest;
pub mod output;
pub mod scoring;
pub mod search;
pub mod segment;
pub mod sketch;
pub mod tier;
pub mod tune;
pub mod update;

pub struct IndexHandle {
    pub(crate) manifest: Manifest,
    pub(crate) segments: Vec<segment::SegmentHandle>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ResolvedSeqId<'a> {
    pub global_id: u64,
    pub segment_id: u32,
    pub local_id: u32,
    pub name: &'a str,
}

impl IndexHandle {
    pub fn open(indexdir: &Path) -> Result<Self> {
        let manifest = manifest::load_manifest(indexdir)?;
        let mut segments = Vec::with_capacity(manifest.segments.len());
        let mut next_global_id = 0u64;
        for seg in &manifest.segments {
            let handle = segment::SegmentHandle::open(indexdir, seg.segment_id)?;
            let expected = &manifest.parameters;
            if handle.meta.segment_id != seg.segment_id
                || handle.meta.global_seq_base != next_global_id
                || handle.meta.k != expected.k
                || handle.meta.m != expected.m
                || handle.meta.seed != expected.seed
                || handle.meta.seed_hash_version != expected.seed_hash_version
                || handle.meta.reduced_alphabet != expected.reduced_alphabet
                || handle.db.meta.dbtype != expected.dbtype
            {
                return Err(AppError::new(
                    ErrorKind::Validation,
                    format!("segment {} conflicts with index manifest", seg.segment_id),
                ));
            }
            next_global_id = next_global_id
                .checked_add(handle.meta.n_seqs)
                .ok_or_else(|| {
                    AppError::new(ErrorKind::Validation, "global sequence id space exhausted")
                })?;
            segments.push(handle);
        }
        Ok(Self { manifest, segments })
    }

    pub fn parameters(&self) -> &manifest::IndexParameters {
        &self.manifest.parameters
    }

    pub fn search_options(&self) -> SearchOpts {
        let parameters = self.parameters();
        let scoring = if parameters.dbtype == "nucleotide" {
            ScoringParams::nucleotide_default()
        } else {
            ScoringParams::protein_blosum62()
        };
        SearchOpts {
            k: parameters.k,
            m: parameters.m,
            seed: parameters.seed,
            top_k: 10,
            min_seed_hits: 1,
            min_identity: 0.9,
            min_coverage: 0.8,
            cov_mode: 0,
            alignment_mode: SearchAlignment::Fast,
            strand: SearchStrand::Plus,
            max_df: None,
            prune_df_quantile: 0.9,
            max_seeds_per_query: 128,
            work_budget: 1_000_000,
            alignment_cell_budget: 256_000_000,
            scoring,
            backend: crate::simd::active_backend(),
        }
    }

    /// Search a single sequence using the same parameter validation as the CLI.
    pub fn search(&self, query: &[u8], opts: &SearchOpts) -> Result<Vec<Hit>> {
        validate_search_opts(self, opts)?;
        let mut hits = Vec::new();
        search_query_sequence(self, query, opts, &mut hits)?;
        Ok(hits)
    }

    pub fn resolve_global_seq_id(&self, global_id: u64) -> Option<ResolvedSeqId<'_>> {
        self.segments
            .iter()
            .find_map(|seg| seg.resolve_global_seq_id(global_id))
            .map(|seq| ResolvedSeqId {
                global_id: seq.global_id,
                segment_id: seq.segment_id,
                local_id: seq.local_id,
                name: seq.name,
            })
    }
}
