use std::path::Path;

use serde::{Deserialize, Serialize};

use crate::error::{AppError, ErrorKind, Result};
use crate::io::atomic::write_atomic;

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum SeedPolicyMode {
    FixedK,
    VariableK,
    Syncmer,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SeedPolicy {
    pub mode: SeedPolicyMode,
    pub k_values: Vec<usize>,
    pub m: usize,
    pub rules: SeedPolicyRules,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SeedPolicyRules {
    pub short_query_use_k: usize,
    pub long_query_use_k: usize,
}

impl SeedPolicy {
    pub fn fixed(k: usize, m: usize) -> Self {
        Self {
            mode: SeedPolicyMode::FixedK,
            k_values: vec![k],
            m,
            rules: SeedPolicyRules {
                short_query_use_k: k,
                long_query_use_k: k,
            },
        }
    }
}

pub fn require_fixed_policy(mode: Option<&SeedPolicyMode>) -> Result<()> {
    match mode {
        None | Some(SeedPolicyMode::FixedK) => Ok(()),
        Some(mode) => Err(AppError::new(
            ErrorKind::Unsupported,
            format!(
                "seed policy {mode:?} is unsupported by this single-k index; use --seed-policy fixed-k"
            ),
        )),
    }
}

pub fn write_seed_policy(indexdir: &Path, policy: &SeedPolicy) -> Result<()> {
    let bytes = serde_json::to_vec_pretty(policy)
        .map_err(|e| AppError::new(ErrorKind::Internal, format!("serialize seed policy: {e}")))?;
    write_atomic(&indexdir.join("seed_policy.json"), &bytes)
}
