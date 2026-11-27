use std::path::Path;

use crate::cluster::SeqDb;
use crate::error::{AppError, ErrorKind, Result};
use crate::index::build::{BuildIndexConfig, publish_segment};
use crate::index::manifest::{
    ManifestSegment, load_manifest, lock_index_writer, next_segment_id, save_manifest,
};
use crate::index::segment::load_segment_meta;
use crate::index::tune::seed_policy::require_fixed_policy;

pub fn update_index(
    indexdir: &Path,
    mut cfg: BuildIndexConfig,
    k: Option<usize>,
    m: Option<usize>,
    seed: Option<u64>,
) -> Result<u32> {
    require_fixed_policy(cfg.seed_policy_mode.as_ref())?;
    let _lock = lock_index_writer(indexdir)?;
    let mut manifest = load_manifest(indexdir)?;
    cfg.indexdir = indexdir.to_owned();
    cfg.k = k.unwrap_or(manifest.parameters.k);
    cfg.m = m.unwrap_or(manifest.parameters.m);
    cfg.seed = seed.unwrap_or(manifest.parameters.seed);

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
