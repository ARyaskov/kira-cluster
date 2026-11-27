use serde::{Deserialize, Serialize};

#[derive(Debug, Serialize, Deserialize)]
pub struct DbMeta {
    pub version: u32,
    pub dbtype: String,
    pub n_seqs: u64,
    pub total_bases: u64,
    pub max_seq_len: u32,
    pub encoding: String,
    pub endian: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub content_fingerprint: Option<u64>,
}

pub(super) struct Fingerprint(u64);

impl Fingerprint {
    pub(super) fn new() -> Self {
        Self(0xcbf29ce484222325)
    }

    pub(super) fn update(&mut self, bytes: &[u8]) {
        for &byte in bytes {
            self.0 = (self.0 ^ u64::from(byte)).wrapping_mul(0x100000001b3);
        }
    }

    pub(super) fn record(&mut self, name: &[u8], seq: &[u8]) {
        self.update(&(name.len() as u64).to_le_bytes());
        self.update(name);
        self.update(&(seq.len() as u32).to_le_bytes());
        self.update(seq);
    }

    pub(super) fn finish(self) -> u64 {
        self.0
    }
}
