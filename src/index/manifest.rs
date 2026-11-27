use std::fs::{self, File, OpenOptions};
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};

use crate::cluster::kmer::SeedAlphabet;
use crate::error::{AppError, ErrorKind, Result};
use crate::io::atomic::write_atomic;
use crate::io::mmap::map_readonly;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ManifestSegment {
    pub segment_id: u32,
}

pub const MANIFEST_VERSION: u32 = 2;

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct IndexParameters {
    pub dbtype: String,
    pub seed_hash_version: u32,
    #[serde(default)]
    pub reduced_alphabet: bool,
    pub k: usize,
    pub m: usize,
    pub seed: u64,
}

impl IndexParameters {
    pub(crate) fn alphabet(&self) -> SeedAlphabet {
        if self.reduced_alphabet {
            SeedAlphabet::Dayhoff6
        } else {
            SeedAlphabet::for_db(&self.dbtype)
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Manifest {
    pub version: u32,
    pub index_name: String,
    pub parameters: IndexParameters,
    pub segments: Vec<ManifestSegment>,
}

pub fn manifest_path(indexdir: &Path) -> PathBuf {
    indexdir.join("manifest.json")
}

pub fn load_manifest(indexdir: &Path) -> Result<Manifest> {
    let path = manifest_path(indexdir);
    let map = map_readonly(&path)?;
    let raw: serde_json::Value = serde_json::from_slice(&map)
        .map_err(|e| AppError::new(ErrorKind::Parse, format!("parse {}: {e}", path.display())))?;
    if raw["version"].as_u64() != Some(u64::from(MANIFEST_VERSION)) {
        return Err(AppError::new(
            ErrorKind::Unsupported,
            "unsupported index manifest version; rebuild the index from the sequence databases",
        ));
    }
    serde_json::from_value(raw)
        .map_err(|e| AppError::new(ErrorKind::Parse, format!("parse {}: {e}", path.display())))
}

pub fn save_manifest(indexdir: &Path, manifest: &Manifest) -> Result<()> {
    let bytes = serde_json::to_vec_pretty(manifest)
        .map_err(|e| AppError::new(ErrorKind::Internal, format!("serialize manifest: {e}")))?;
    write_atomic(&manifest_path(indexdir), &bytes)
}

pub(crate) fn lock_index_writer(indexdir: &Path) -> Result<File> {
    fs::create_dir_all(indexdir)
        .map_err(|e| AppError::io(format!("create dir {}", indexdir.display()), e))?;
    let lock = OpenOptions::new()
        .write(true)
        .create(true)
        .truncate(false)
        .open(indexdir.join(".writer.lock"))
        .map_err(|e| AppError::io(format!("open writer lock in {}", indexdir.display()), e))?;
    lock.lock()
        .map_err(|e| AppError::io(format!("lock index {}", indexdir.display()), e))?;
    Ok(lock)
}

pub(crate) fn next_segment_id(indexdir: &Path, segments: &[ManifestSegment]) -> Result<u32> {
    let mut last = segments.iter().map(|s| s.segment_id).max();
    loop {
        let id = match last {
            Some(id) => id.checked_add(1).ok_or_else(|| {
                AppError::new(ErrorKind::Validation, "segment id space exhausted")
            })?,
            None => 0,
        };
        let dir = super::segment::segment_dir(indexdir, id);
        if !dir.try_exists()? && !dir.with_extension("staging").try_exists()? {
            return Ok(id);
        }
        // A process can exit after renaming the segment and before publishing
        // its manifest. Skip such directories without changing committed IDs.
        last = Some(id);
    }
}
