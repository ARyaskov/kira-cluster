use std::path::PathBuf;

use crate::db::SeqDb;
use crate::error::{AppError, ErrorKind, Result};
use crate::index::build::{BuildIndexConfig, SegmentBuildOptions, publish_segment};
use crate::index::manifest::{
    ManifestSegment, load_manifest, lock_index_writer, next_segment_id, save_manifest,
};
use crate::index::segment::load_segment_meta;
use crate::index::tune::seed_policy::{SeedPolicyMode, require_fixed_policy};

pub struct UpdateIndexConfig {
    pub dbdir: PathBuf,
    pub indexdir: PathBuf,
    pub k: Option<usize>,
    pub m: Option<usize>,
    pub seed: Option<u64>,
    pub storage: SegmentBuildOptions,
    pub seed_policy_mode: Option<SeedPolicyMode>,
}

pub fn update_index(update: UpdateIndexConfig) -> Result<u32> {
    require_fixed_policy(update.seed_policy_mode.as_ref())?;
    let indexdir = &update.indexdir;
    let _lock = lock_index_writer(indexdir)?;
    let mut manifest = load_manifest(indexdir)?;
    let cfg = BuildIndexConfig {
        dbdir: update.dbdir,
        indexdir: indexdir.to_owned(),
        k: update.k.unwrap_or(manifest.parameters.k),
        m: update.m.unwrap_or(manifest.parameters.m),
        seed: update.seed.unwrap_or(manifest.parameters.seed),
        reduced_alphabet: manifest.parameters.reduced_alphabet,
        storage: update.storage,
        seed_policy_mode: update.seed_policy_mode,
    };

    let db = SeqDb::load(&cfg.dbdir)?;
    if cfg.parameters(&db) != manifest.parameters {
        return Err(AppError::new(
            ErrorKind::Validation,
            format!(
                "update parameters {:?} conflict with index {:?}",
                cfg.parameters(&db),
                manifest.parameters
            ),
        ));
    }

    let mut global_seq_base = 0;
    for seg in &manifest.segments {
        let meta = load_segment_meta(indexdir, seg.segment_id)?;
        if meta.global_seq_base != global_seq_base
            || meta.k != manifest.parameters.k
            || meta.m != manifest.parameters.m
            || meta.seed != manifest.parameters.seed
            || meta.reduced_alphabet != manifest.parameters.reduced_alphabet
        {
            return Err(AppError::new(
                ErrorKind::Validation,
                format!("segment {} conflicts with index manifest", seg.segment_id),
            ));
        }
        global_seq_base = meta
            .global_seq_base
            .checked_add(meta.n_seqs)
            .ok_or_else(|| {
                AppError::new(ErrorKind::Validation, "global sequence id space exhausted")
            })?;
    }
    global_seq_base
        .checked_add(db.n_seqs() as u64)
        .ok_or_else(|| {
            AppError::new(ErrorKind::Validation, "global sequence id space exhausted")
        })?;
    let seg_id = next_segment_id(indexdir, &manifest.segments)?;
    publish_segment(&cfg, &db, seg_id, global_seq_base)?;
    manifest
        .segments
        .push(ManifestSegment { segment_id: seg_id });
    save_manifest(indexdir, &manifest)?;
    Ok(seg_id)
}
