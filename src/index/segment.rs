use std::path::{Path, PathBuf};

use memmap2::Mmap;
use serde::{Deserialize, Serialize};

use crate::cluster::kmer::SEED_HASH_VERSION;
use crate::db::SeqDb;
use crate::error::{AppError, ErrorKind, Result};
use crate::index::bloom::{BloomFilter, BloomMeta};
use crate::index::codec::simd_dispatch::decode_bp128_simd;
use crate::index::codec::{CodecKind, delta_decode};
use crate::index::learned::PgmIndexV2;
use crate::io::atomic::write_atomic;
use crate::io::mmap::map_readonly;
use crate::simd::SimdBackend;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SegmentMeta {
    pub version: u32,
    #[serde(default)]
    pub seed_hash_version: u32,
    #[serde(default)]
    pub reduced_alphabet: bool,
    pub segment_id: u32,
    pub db_fingerprint: u64,
    pub db_path: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub db_generation: Option<String>,
    pub k: usize,
    pub m: usize,
    pub seed: u64,
    pub n_seqs: u64,
    #[serde(default)]
    pub global_seq_base: u64,
    #[serde(default)]
    pub compressed: bool,
    #[serde(default)]
    pub hot_df_threshold: u32,
    #[serde(default)]
    pub hot_mode: String,
    #[serde(default)]
    pub codec_hot: String,
    #[serde(default)]
    pub codec_cold: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CodecMeta {
    pub codec: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SegmentSeqRef<'a> {
    pub global_id: u64,
    pub segment_id: u32,
    pub local_id: u32,
    pub name: &'a str,
}

enum HotCodec {
    Skip,
    Packed(CodecKind),
    #[cfg(feature = "roaring")]
    Roaring,
}

impl HotCodec {
    fn name(&self) -> &'static str {
        match self {
            Self::Skip => "skip",
            Self::Packed(codec) => codec.name(),
            #[cfg(feature = "roaring")]
            Self::Roaring => "roaring",
        }
    }

    fn from_meta(path: &Path, mode: &str) -> Result<Self> {
        if mode == "skip" {
            return Ok(Self::Skip);
        }
        let name = read_codec_name(path)?;
        if name == "roaring" {
            #[cfg(feature = "roaring")]
            return Ok(Self::Roaring);
            #[cfg(not(feature = "roaring"))]
            return Err(AppError::new(
                ErrorKind::Unsupported,
                "ROARING_FEATURE_NOT_ENABLED",
            ));
        }
        parse_codec_kind(&name).map(Self::Packed)
    }
}

enum SegmentStorage {
    Legacy {
        offsets_map: Mmap,
        postings_map: Mmap,
    },
    Tiered {
        df_map: Mmap,
        tiers_map: Mmap,
        tier_pos_map: Mmap,
        offsets_hot_map: Mmap,
        offsets_cold_map: Mmap,
        postings_hot_map: Mmap,
        postings_cold_map: Mmap,
        codec_hot: HotCodec,
        codec_cold: CodecKind,
        bloom: Option<BloomFilter>,
    },
}

pub struct SegmentHandle {
    pub meta: SegmentMeta,
    pub db: SeqDb,
    keys_map: Mmap,
    pgm: PgmIndexV2,
    storage: SegmentStorage,
}

impl SegmentHandle {
    pub fn open(indexdir: &Path, segment_id: u32) -> Result<Self> {
        Self::open_with_verification(indexdir, segment_id, false)
    }

    pub(crate) fn open_with_verification(
        indexdir: &Path,
        segment_id: u32,
        verify: bool,
    ) -> Result<Self> {
        let dir = segment_dir(indexdir, segment_id);
        let meta = load_segment_meta(indexdir, segment_id)?;

        let keys_map = map_readonly(&dir.join("keys.u64"))?;
        let keys_len = keys_map.len() / 8;
        let pgm = if dir.join("kv_pgm.bin").exists() {
            PgmIndexV2::load_from_segment(&dir)?
        } else {
            PgmIndexV2::build(as_u64_slice(&keys_map), 1024.max(keys_len / 64))?
        };
        let db = SeqDb::load_generation(Path::new(&meta.db_path), meta.db_generation.as_deref())?;
        let fingerprint = db
            .stored_fingerprint()
            .filter(|_| !verify)
            .unwrap_or_else(|| db.fingerprint());
        if meta.n_seqs != db.n_seqs() as u64 || meta.db_fingerprint != fingerprint {
            return Err(AppError::new(
                ErrorKind::Validation,
                format!("database contents changed for segment {segment_id}; rebuild the index"),
            ));
        }

        let storage = if dir.join("offsets_hot.u64").exists() {
            let codec_hot = HotCodec::from_meta(&dir.join("codec_hot.json"), &meta.hot_mode)?;
            let codec_cold = parse_codec_kind(&read_codec_name(&dir.join("codec_cold.json"))?)?;
            let bloom = if dir.join("bloom_meta.json").exists() && dir.join("bloom.bin").exists() {
                let mm = map_readonly(&dir.join("bloom_meta.json"))?;
                let meta: BloomMeta = serde_json::from_slice(&mm).map_err(|e| {
                    AppError::new(ErrorKind::Parse, format!("parse bloom meta: {e}"))
                })?;
                let bits = std::fs::read(dir.join("bloom.bin"))
                    .map_err(|e| AppError::io(format!("read {}/bloom.bin", dir.display()), e))?;
                Some(BloomFilter::from_parts(meta, bits))
            } else {
                None
            };

            SegmentStorage::Tiered {
                df_map: map_readonly(&dir.join("df.u32"))?,
                tiers_map: map_readonly(&dir.join("tiers.u8"))?,
                tier_pos_map: map_readonly(&dir.join("tier_pos.u32"))?,
                offsets_hot_map: map_readonly(&dir.join("offsets_hot.u64"))?,
                offsets_cold_map: map_readonly(&dir.join("offsets_cold.u64"))?,
                postings_hot_map: map_readonly(&dir.join("postings_hot.bin"))?,
                postings_cold_map: map_readonly(&dir.join("postings_cold.bin"))?,
                codec_hot,
                codec_cold,
                bloom,
            }
        } else {
            SegmentStorage::Legacy {
                offsets_map: map_readonly(&dir.join("offsets.u64"))?,
                postings_map: map_readonly(&dir.join("postings.u32"))?,
            }
        };

        Ok(Self {
            meta,
            db,
            keys_map,
            pgm,
            storage,
        })
    }

    pub fn keys(&self) -> &[u64] {
        as_u64_slice(&self.keys_map)
    }

    pub fn codec_hot_name(&self) -> &'static str {
        match &self.storage {
            SegmentStorage::Legacy { .. } => "legacy_u32",
            SegmentStorage::Tiered { codec_hot, .. } => codec_hot.name(),
        }
    }

    pub fn codec_cold_name(&self) -> &'static str {
        match &self.storage {
            SegmentStorage::Legacy { .. } => "legacy_u32",
            SegmentStorage::Tiered { codec_cold, .. } => codec_cold.name(),
        }
    }

    pub fn find_key(&self, key: u64) -> Option<usize> {
        if let SegmentStorage::Tiered { bloom: Some(b), .. } = &self.storage
            && !b.maybe_contains(key)
        {
            return None;
        }

        let keys = self.keys();
        if let Some(idx) = self.pgm.find_key(key)
            && keys.get(idx).copied() == Some(key)
        {
            return Some(idx);
        }

        keys.binary_search(&key).ok()
    }

    pub fn global_seq_id(&self, local_seq_id: u32) -> u64 {
        self.meta.global_seq_base + local_seq_id as u64
    }

    pub fn local_seq_id(&self, global_seq_id: u64) -> Option<u32> {
        let rel = global_seq_id.checked_sub(self.meta.global_seq_base)?;
        if rel < self.meta.n_seqs {
            u32::try_from(rel).ok()
        } else {
            None
        }
    }

    pub fn seq_ref(&self, local_seq_id: u32) -> SegmentSeqRef<'_> {
        SegmentSeqRef {
            global_id: self.global_seq_id(local_seq_id),
            segment_id: self.meta.segment_id,
            local_id: local_seq_id,
            name: self.db.name(local_seq_id),
        }
    }

    pub fn resolve_global_seq_id(&self, global_seq_id: u64) -> Option<SegmentSeqRef<'_>> {
        self.local_seq_id(global_seq_id)
            .map(|local_id| self.seq_ref(local_id))
    }

    pub fn df(&self, idx: usize) -> u32 {
        match &self.storage {
            SegmentStorage::Legacy {
                offsets_map,
                postings_map: _,
            } => {
                let offs = as_u64_slice(offsets_map);
                (offs[idx + 1] - offs[idx]) as u32
            }
            SegmentStorage::Tiered { df_map, .. } => as_u32_slice(df_map)[idx],
        }
    }

    pub(crate) fn has_postings(&self, idx: usize) -> bool {
        !matches!(&self.storage, SegmentStorage::Tiered { codec_hot: HotCodec::Skip, tiers_map, .. }
            if tiers_map.as_ref()[idx] == 1)
    }

    pub fn postings_for_key_index(
        &self,
        idx: usize,
        backend: SimdBackend,
    ) -> Result<Option<Vec<u32>>> {
        match &self.storage {
            SegmentStorage::Legacy {
                offsets_map,
                postings_map,
            } => {
                let offs = as_u64_slice(offsets_map);
                let posts = as_u32_slice(postings_map);
                let start = offs[idx] as usize;
                let end = offs[idx + 1] as usize;
                Ok(Some(posts[start..end].to_vec()))
            }
            SegmentStorage::Tiered {
                tiers_map,
                tier_pos_map,
                offsets_hot_map,
                offsets_cold_map,
                postings_hot_map,
                postings_cold_map,
                codec_hot,
                codec_cold,
                ..
            } => {
                let tiers = tiers_map.as_ref();
                let tier_pos = as_u32_slice(tier_pos_map);
                let tier = tiers[idx];
                let tier_idx = tier_pos[idx] as usize;

                if tier == 1 {
                    if matches!(codec_hot, HotCodec::Skip) {
                        return Ok(None);
                    }
                    let offs = as_u64_slice(offsets_hot_map);
                    let start = offs[tier_idx] as usize;
                    let end = offs[tier_idx + 1] as usize;
                    let encoded = &postings_hot_map[start..end];
                    match codec_hot {
                        HotCodec::Skip => Ok(None),
                        HotCodec::Packed(codec) => {
                            Ok(Some(decode_postings(*codec, encoded, backend)))
                        }
                        #[cfg(feature = "roaring")]
                        HotCodec::Roaring => {
                            let bitmap = roaring::RoaringBitmap::deserialize_from(encoded)
                                .map_err(|e| {
                                    AppError::new(
                                        ErrorKind::Parse,
                                        format!("decode Roaring postings: {e}"),
                                    )
                                })?;
                            Ok(Some(bitmap.into_iter().collect()))
                        }
                    }
                } else {
                    let offs = as_u64_slice(offsets_cold_map);
                    let start = offs[tier_idx] as usize;
                    let end = offs[tier_idx + 1] as usize;
                    let encoded = &postings_cold_map[start..end];
                    Ok(Some(decode_postings(*codec_cold, encoded, backend)))
                }
            }
        }
    }
}

fn decode_postings(codec: CodecKind, encoded: &[u8], backend: SimdBackend) -> Vec<u32> {
    let mut gaps = Vec::new();
    if codec == CodecKind::Bp128 {
        decode_bp128_simd(encoded, &mut gaps, backend);
    } else {
        codec.decode(encoded, &mut gaps);
    }
    let mut ids = Vec::new();
    delta_decode(&gaps, &mut ids);
    ids
}

fn read_codec_name(path: &Path) -> Result<String> {
    let mm = map_readonly(path)?;
    let meta: CodecMeta = serde_json::from_slice(&mm)
        .map_err(|e| AppError::new(ErrorKind::Parse, format!("parse {}: {e}", path.display())))?;
    Ok(meta.codec)
}

fn parse_codec_kind(name: &str) -> Result<CodecKind> {
    CodecKind::from_name(name)
        .ok_or_else(|| AppError::new(ErrorKind::Parse, format!("unknown codec {name}")))
}

fn as_u64_slice(map: &Mmap) -> &[u64] {
    if map.is_empty() {
        return &[];
    }
    // SAFETY: mmap starts at a page boundary and nonempty tables store u64s.
    unsafe { std::slice::from_raw_parts(map.as_ptr() as *const u64, map.len() / 8) }
}

fn as_u32_slice(map: &Mmap) -> &[u32] {
    if map.is_empty() {
        return &[];
    }
    // SAFETY: mmap starts at a page boundary and nonempty tables store u32s.
    unsafe { std::slice::from_raw_parts(map.as_ptr() as *const u32, map.len() / 4) }
}

pub fn segment_dir(indexdir: &Path, segment_id: u32) -> PathBuf {
    indexdir.join(format!("segment_{segment_id:04}"))
}

pub fn load_segment_meta(indexdir: &Path, segment_id: u32) -> Result<SegmentMeta> {
    let path = segment_dir(indexdir, segment_id).join("segment_meta.json");
    let map = map_readonly(&path)?;
    let meta: SegmentMeta = serde_json::from_slice(&map)
        .map_err(|e| AppError::new(ErrorKind::Parse, format!("parse {}: {e}", path.display())))?;
    if meta.seed_hash_version != SEED_HASH_VERSION {
        return Err(AppError::new(
            ErrorKind::Unsupported,
            format!(
                "segment {segment_id} uses seed hash version {}; rebuild the index from the sequence databases",
                meta.seed_hash_version
            ),
        ));
    }
    Ok(meta)
}

pub fn write_segment_meta(dir: &Path, meta: &SegmentMeta) -> Result<()> {
    let bytes = serde_json::to_vec_pretty(meta)
        .map_err(|e| AppError::new(ErrorKind::Internal, format!("serialize segment meta: {e}")))?;
    write_atomic(&dir.join("segment_meta.json"), &bytes)
}

pub fn write_codec_meta(dir: &Path, name: &str, codec: &str) -> Result<()> {
    let meta = CodecMeta {
        codec: codec.to_owned(),
    };
    let bytes = serde_json::to_vec_pretty(&meta)
        .map_err(|e| AppError::new(ErrorKind::Internal, format!("serialize codec meta: {e}")))?;
    write_atomic(&dir.join(name), &bytes)
}
