use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use crate::cluster::kmer::{SEED_HASH_VERSION, extract_seeds};
use crate::db::SeqDb;
use crate::error::{AppError, ErrorKind, Result};
use crate::index::bloom::BloomFilter;
use crate::index::codec::simd_dispatch::preferred_codec_for_cold;
use crate::index::codec::{CodecKind, delta_encode};
use crate::index::learned::PgmIndexV2;
use crate::index::manifest::{
    IndexParameters, MANIFEST_VERSION, Manifest, ManifestSegment, lock_index_writer, manifest_path,
    next_segment_id, save_manifest,
};
use crate::index::segment::{SegmentMeta, segment_dir, write_codec_meta, write_segment_meta};
use crate::index::tier::{HotMode, TierAssignment, assign_tiers};
use crate::index::tune::pruning::{SegmentStats, write_segment_stats};
use crate::index::tune::seed_policy::{
    SeedPolicy, SeedPolicyMode, require_fixed_policy, write_seed_policy,
};
use crate::io::atomic::write_atomic;

#[derive(Debug, Clone)]
pub struct BuildIndexConfig {
    pub dbdir: PathBuf,
    pub indexdir: PathBuf,
    pub k: usize,
    pub m: usize,
    pub seed: u64,
    pub reduced_alphabet: bool,
    pub storage: SegmentBuildOptions,
    pub seed_policy_mode: Option<SeedPolicyMode>,
}

#[derive(Debug, Clone)]
pub struct SegmentBuildOptions {
    pub hot_df_threshold: Option<u32>,
    pub hot_mode: HotMode,
    pub legacy_uncompressed: bool,
    pub pgm_epsilon: usize,
}

pub fn build_fresh_index(cfg: &BuildIndexConfig) -> Result<u32> {
    require_fixed_policy(cfg.seed_policy_mode.as_ref())?;
    let _lock = lock_index_writer(&cfg.indexdir)?;
    if manifest_path(&cfg.indexdir).try_exists()? {
        return Err(AppError::new(
            ErrorKind::Validation,
            "index already exists; use update-index or choose a new directory",
        ));
    }
    let db = SeqDb::load(&cfg.dbdir)?;
    let id = next_segment_id(&cfg.indexdir, &[])?;
    publish_segment(cfg, &db, id, 0)?;
    write_seed_policy(&cfg.indexdir, &SeedPolicy::fixed(cfg.k, cfg.m))?;
    let manifest = Manifest {
        version: MANIFEST_VERSION,
        index_name: "kira-index".to_string(),
        parameters: cfg.parameters(&db),
        segments: vec![ManifestSegment { segment_id: id }],
    };
    save_manifest(&cfg.indexdir, &manifest)?;
    Ok(id)
}

impl BuildIndexConfig {
    pub(crate) fn parameters(&self, db: &SeqDb) -> IndexParameters {
        IndexParameters {
            dbtype: db.meta.dbtype.clone(),
            seed_hash_version: SEED_HASH_VERSION,
            reduced_alphabet: self.reduced_alphabet,
            k: self.k,
            m: self.m,
            seed: self.seed,
        }
    }
}

/// The caller holds the index writer lock until the manifest is published.
pub(crate) fn publish_segment(
    cfg: &BuildIndexConfig,
    db: &SeqDb,
    segment_id: u32,
    global_seq_base: u64,
) -> Result<()> {
    let final_dir = segment_dir(&cfg.indexdir, segment_id);
    let staging = final_dir.with_extension("staging");
    fs::create_dir(&staging)?;
    let published = build_segment(cfg, db, &staging, segment_id, global_seq_base).and_then(|()| {
        fs::rename(&staging, &final_dir)
            .map_err(|e| AppError::io(format!("publish segment {}", final_dir.display()), e))
    });
    if published.is_err() {
        let _ = fs::remove_dir_all(&staging);
    }
    published
}

fn build_segment(
    cfg: &BuildIndexConfig,
    db: &SeqDb,
    seg_dir: &Path,
    segment_id: u32,
    global_seq_base: u64,
) -> Result<()> {
    if cfg.reduced_alphabet && db.meta.dbtype != "protein" {
        return Err(AppError::new(
            ErrorKind::Validation,
            "Dayhoff-6 seeds require a protein database",
        ));
    }
    if cfg.k == 0 || cfg.m == 0 {
        return Err(AppError::new(ErrorKind::Validation, "k and m must be >= 1"));
    }

    if cfg.storage.hot_mode == HotMode::Roaring && !cfg!(feature = "roaring") {
        return Err(AppError::new(
            ErrorKind::Unsupported,
            "ROARING_FEATURE_NOT_ENABLED",
        ));
    }

    let mut pairs: Vec<(u64, u32)> = Vec::new();

    let alphabet = cfg.parameters(db).alphabet();
    for seq_id in 0..db.n_seqs() as u32 {
        let seeds = extract_seeds(db.seq(seq_id), seq_id, cfg.k, cfg.m, alphabet);
        for s in seeds {
            pairs.push((s.hash ^ cfg.seed, s.seq_id));
        }
    }

    pairs.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));

    let mut postings_by_key: BTreeMap<u64, Vec<u32>> = BTreeMap::new();
    for (key, seq_id) in pairs {
        let entry = postings_by_key.entry(key).or_default();
        if entry.last().copied() != Some(seq_id) {
            entry.push(seq_id);
        }
    }

    let mut keys = Vec::with_capacity(postings_by_key.len());
    let mut postings_lists = Vec::with_capacity(postings_by_key.len());
    let mut dfs = Vec::with_capacity(postings_by_key.len());
    for (key, list) in postings_by_key {
        dfs.push(list.len() as u32);
        keys.push(key);
        postings_lists.push(list);
    }

    let hot_df_threshold = cfg
        .storage
        .hot_df_threshold
        .unwrap_or(((db.n_seqs() as u32) / 64).max(32));
    let tiers = assign_tiers(&dfs, hot_df_threshold);

    write_atomic(&seg_dir.join("keys.u64"), &u64_to_bytes(&keys))?;

    let pgm = PgmIndexV2::build(&keys, cfg.storage.pgm_epsilon.max(1))?;
    pgm.save_to_segment(seg_dir)?;

    if cfg.storage.legacy_uncompressed {
        write_legacy_postings(seg_dir, &postings_lists)?;
    } else {
        write_compressed_postings(seg_dir, &postings_lists, &dfs, &tiers, cfg.storage.hot_mode)?;
        write_atomic(&seg_dir.join("df.u32"), &u32_to_bytes(&dfs))?;

        let bloom = BloomFilter::build(&keys, 10, 7, cfg.seed ^ 0xB100B100);
        write_atomic(&seg_dir.join("bloom.bin"), bloom.bits())?;
        let bloom_meta = serde_json::to_vec_pretty(bloom.meta()).map_err(|e| {
            AppError::new(ErrorKind::Internal, format!("serialize bloom meta: {e}"))
        })?;
        write_atomic(&seg_dir.join("bloom_meta.json"), &bloom_meta)?;
    }

    let stats = SegmentStats::from_data(segment_id, db.n_seqs() as u64, &keys, &dfs);
    write_segment_stats(seg_dir, &stats)?;

    let db_path = cfg
        .dbdir
        .canonicalize()
        .map_err(|e| AppError::io(format!("resolve database path {}", cfg.dbdir.display()), e))?;
    let meta = SegmentMeta {
        version: 2,
        seed_hash_version: SEED_HASH_VERSION,
        reduced_alphabet: cfg.reduced_alphabet,
        segment_id,
        db_fingerprint: db.stored_fingerprint().unwrap_or_else(|| db.fingerprint()),
        db_generation: db.generation().map(str::to_owned),
        db_path: db_path
            .to_str()
            .ok_or_else(|| AppError::new(ErrorKind::Validation, "database path is not UTF-8"))?
            .to_owned(),
        k: cfg.k,
        m: cfg.m,
        seed: cfg.seed,
        n_seqs: db.n_seqs() as u64,
        global_seq_base,
        compressed: !cfg.storage.legacy_uncompressed,
        hot_df_threshold,
        hot_mode: cfg.storage.hot_mode.as_str().to_string(),
        codec_hot: cfg.storage.hot_mode.as_str().to_owned(),
        codec_cold: preferred_codec_for_cold().name().to_string(),
    };
    write_segment_meta(seg_dir, &meta)?;

    Ok(())
}

fn write_legacy_postings(seg_dir: &Path, postings_lists: &[Vec<u32>]) -> Result<()> {
    let mut offsets = Vec::with_capacity(postings_lists.len() + 1);
    let mut postings = Vec::new();
    offsets.push(0u64);
    for list in postings_lists {
        postings.extend_from_slice(list);
        offsets.push(postings.len() as u64);
    }
    write_atomic(&seg_dir.join("offsets.u64"), &u64_to_bytes(&offsets))?;
    write_atomic(&seg_dir.join("postings.u32"), &u32_to_bytes(&postings))
}

fn write_compressed_postings(
    seg_dir: &Path,
    postings_lists: &[Vec<u32>],
    _dfs: &[u32],
    tiers: &[TierAssignment],
    hot_mode: HotMode,
) -> Result<()> {
    let codec_hot = CodecKind::Bp128;
    let codec_cold = preferred_codec_for_cold();

    let mut tiers_u8 = Vec::with_capacity(tiers.len());
    let mut tier_pos = Vec::with_capacity(tiers.len());

    let mut offs_hot = vec![0u64];
    let mut offs_cold = vec![0u64];
    let mut post_hot = Vec::new();
    let mut post_cold = Vec::new();
    let mut hot_idx = 0u32;
    let mut cold_idx = 0u32;

    let mut gaps = Vec::new();
    for (i, list) in postings_lists.iter().enumerate() {
        delta_encode(list, &mut gaps);

        match tiers[i] {
            TierAssignment::Hot => {
                tiers_u8.push(1);
                tier_pos.push(hot_idx);
                hot_idx += 1;
                match hot_mode {
                    HotMode::Skip => {}
                    HotMode::Bp128 => codec_hot.encode(&gaps, &mut post_hot),
                    HotMode::Roaring => {
                        #[cfg(feature = "roaring")]
                        {
                            let bitmap: roaring::RoaringBitmap = list.iter().copied().collect();
                            bitmap.serialize_into(&mut post_hot)?;
                        }
                        #[cfg(not(feature = "roaring"))]
                        return Err(AppError::new(
                            ErrorKind::Unsupported,
                            "ROARING_FEATURE_NOT_ENABLED",
                        ));
                    }
                }
                offs_hot.push(post_hot.len() as u64);
            }
            TierAssignment::Cold => {
                tiers_u8.push(0);
                tier_pos.push(cold_idx);
                cold_idx += 1;
                codec_cold.encode(&gaps, &mut post_cold);
                offs_cold.push(post_cold.len() as u64);
            }
        }
    }

    write_atomic(&seg_dir.join("tiers.u8"), &tiers_u8)?;
    write_atomic(&seg_dir.join("tier_pos.u32"), &u32_to_bytes(&tier_pos))?;
    write_atomic(&seg_dir.join("offsets_hot.u64"), &u64_to_bytes(&offs_hot))?;
    write_atomic(&seg_dir.join("offsets_cold.u64"), &u64_to_bytes(&offs_cold))?;
    write_atomic(&seg_dir.join("postings_hot.bin"), &post_hot)?;
    write_atomic(&seg_dir.join("postings_cold.bin"), &post_cold)?;

    write_codec_meta(seg_dir, "codec_hot.json", hot_mode.as_str())?;
    write_codec_meta(seg_dir, "codec_cold.json", codec_cold.name())?;

    Ok(())
}

fn u64_to_bytes(v: &[u64]) -> Vec<u8> {
    let mut out = Vec::with_capacity(v.len() * 8);
    for x in v {
        out.extend_from_slice(&x.to_le_bytes());
    }
    out
}

fn u32_to_bytes(v: &[u32]) -> Vec<u8> {
    let mut out = Vec::with_capacity(v.len() * 4);
    for x in v {
        out.extend_from_slice(&x.to_le_bytes());
    }
    out
}
