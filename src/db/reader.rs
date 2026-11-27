use std::path::Path;

use memmap2::Mmap;

use crate::db::layout::{DbMeta, Fingerprint};
use crate::error::{AppError, ErrorKind, Result};
use crate::io::mmap::map_readonly;

pub struct SeqDb {
    pub(crate) meta: DbMeta,
    generation: Option<String>,
    names_map: Mmap,
    name_offsets: Vec<u64>,
    seq_offsets: Vec<u64>,
    seq_lens: Vec<u32>,
    seqs_map: Mmap,
}

impl SeqDb {
    pub fn load(dbdir: &Path) -> Result<Self> {
        let generation = super::generation::current(dbdir)?;
        Self::load_generation(dbdir, generation.as_deref())
    }

    pub(crate) fn load_generation(root: &Path, generation: Option<&str>) -> Result<Self> {
        let dbdir = super::generation::path(root, generation)?;
        let meta = super::createdb::read_meta(&dbdir)?;
        if meta.version != 1
            || meta.endian != "little"
            || meta.encoding != "ascii_upper"
            || !matches!(meta.dbtype.as_str(), "nucleotide" | "protein")
        {
            return Err(AppError::new(
                ErrorKind::Unsupported,
                "unsupported sequence database format",
            ));
        }

        let n = usize::try_from(meta.n_seqs)
            .map_err(|_| AppError::new(ErrorKind::Validation, "n_seqs does not fit usize"))?;

        let name_offsets = read_u64_table(&dbdir.join("name_offsets.u64"))?;
        let seq_offsets = read_u64_table(&dbdir.join("seq_offsets.u64"))?;
        let seq_lens = read_u32_table(&dbdir.join("seq_lens.u32"))?;
        if name_offsets.len() != n || seq_offsets.len() != n || seq_lens.len() != n {
            return Err(AppError::new(
                ErrorKind::Validation,
                "db tables have inconsistent length",
            ));
        }

        let names_map = map_readonly(&dbdir.join("names.bin"))?;
        let seqs_map = map_readonly(&dbdir.join("seqs.bin"))?;
        validate_names(&names_map, &name_offsets)?;
        if n > u32::MAX as usize
            || seq_offsets.iter().zip(&seq_lens).any(|(&start, &len)| {
                start
                    .checked_add(u64::from(len))
                    .is_none_or(|end| end > seqs_map.len() as u64)
            })
        {
            return Err(AppError::new(
                ErrorKind::Validation,
                "invalid sequence database offsets or count",
            ));
        }

        Ok(Self {
            meta,
            generation: generation.map(str::to_owned),
            names_map,
            name_offsets,
            seq_offsets,
            seq_lens,
            seqs_map,
        })
    }

    pub fn generation(&self) -> Option<&str> {
        self.generation.as_deref()
    }

    pub fn metadata(&self) -> &DbMeta {
        &self.meta
    }

    pub fn get(&self, seq_id: u32) -> Option<(&str, &[u8])> {
        ((seq_id as usize) < self.n_seqs()).then(|| (self.name(seq_id), self.seq(seq_id)))
    }

    pub fn n_seqs(&self) -> usize {
        self.seq_lens.len()
    }

    pub(crate) fn seq_len(&self, seq_id: u32) -> u32 {
        self.seq_lens[seq_id as usize]
    }

    pub(crate) fn seq(&self, seq_id: u32) -> &[u8] {
        let idx = seq_id as usize;
        let start = self.seq_offsets[idx] as usize;
        let end = start + (self.seq_lens[idx] as usize);
        &self.seqs_map[start..end]
    }

    pub(crate) fn name(&self, seq_id: u32) -> &str {
        let bytes = name_bytes(&self.names_map, &self.name_offsets, seq_id as usize)
            .expect("validated name offsets");
        std::str::from_utf8(bytes).expect("validated name UTF-8")
    }

    pub(crate) fn stored_fingerprint(&self) -> Option<u64> {
        self.generation.as_ref().and(self.meta.content_fingerprint)
    }

    pub(crate) fn fingerprint(&self) -> u64 {
        let mut fingerprint = Fingerprint::new();
        let recorded = self.meta.content_fingerprint.is_some();
        if !recorded {
            fingerprint.update(self.meta.dbtype.as_bytes());
        }
        for id in 0..self.n_seqs() as u32 {
            fingerprint.record(self.name(id).as_bytes(), self.seq(id));
        }
        if recorded {
            fingerprint.update(self.meta.dbtype.as_bytes());
        }
        fingerprint.finish()
    }

    pub fn dbtype(&self) -> crate::seq::DbType {
        if self.meta.dbtype == "nucleotide" {
            crate::seq::DbType::Nucleotide
        } else {
            crate::seq::DbType::Protein
        }
    }
}

fn read_u64_table(path: &Path) -> Result<Vec<u64>> {
    let map = map_readonly(path)?;
    let (words, remainder) = map.as_chunks::<8>();
    if !remainder.is_empty() {
        return Err(AppError::new(
            ErrorKind::Parse,
            format!("{} length is not divisible by 8", path.display()),
        ));
    }
    Ok(words.iter().copied().map(u64::from_le_bytes).collect())
}

fn read_u32_table(path: &Path) -> Result<Vec<u32>> {
    let map = map_readonly(path)?;
    let (words, remainder) = map.as_chunks::<4>();
    if !remainder.is_empty() {
        return Err(AppError::new(
            ErrorKind::Parse,
            format!("{} length is not divisible by 4", path.display()),
        ));
    }
    Ok(words.iter().copied().map(u32::from_le_bytes).collect())
}

fn name_bytes<'a>(names: &'a [u8], offsets: &[u64], id: usize) -> Option<&'a [u8]> {
    let start = usize::try_from(*offsets.get(id)?).ok()?;
    let end = match offsets.get(id + 1) {
        Some(&offset) => usize::try_from(offset).ok()?,
        None => names.len(),
    };
    let bytes = names.get(start..end)?;
    Some(bytes.strip_suffix(b"\n").unwrap_or(bytes))
}

fn validate_names(names: &[u8], offsets: &[u64]) -> Result<()> {
    for id in 0..offsets.len() {
        let bytes = name_bytes(names, offsets, id)
            .ok_or_else(|| AppError::new(ErrorKind::Parse, "invalid name offsets in db"))?;
        std::str::from_utf8(bytes).map_err(|e| {
            AppError::new(ErrorKind::Parse, format!("invalid UTF-8 in names.bin: {e}"))
        })?;
    }
    Ok(())
}
