#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct KmerSeed {
    pub hash: u64,
    pub seq_id: u32,
    pub pos: u32,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeedAlphabet {
    Nucleotide,
    Protein,
    Dayhoff6,
}

impl SeedAlphabet {
    pub fn for_db(dbtype: &str) -> Self {
        if dbtype == "nucleotide" {
            Self::Nucleotide
        } else {
            Self::Protein
        }
    }

    fn encode(self, base: u8) -> Option<u64> {
        let symbol = base.to_ascii_uppercase();
        match self {
            Self::Nucleotide if matches!(symbol, b'A' | b'C' | b'G' | b'T' | b'U') => {
                Some(u64::from(symbol) + 1)
            }
            Self::Protein if symbol.is_ascii_uppercase() && symbol != b'X' => {
                Some(u64::from(symbol) + 1)
            }
            Self::Dayhoff6 if symbol.is_ascii_uppercase() && symbol != b'X' => {
                Some(u64::from(DAYHOFF6[symbol as usize]) + 1)
            }
            _ => None,
        }
    }
}

pub const SEED_HASH_VERSION: u32 = 1;

const ROLL_BASE: u64 = 1_099_511_628_211;
const ROLL_SEED: u64 = 0x9e3779b97f4a7c15;

/// Reusable working buffers for seed extraction. Held per worker thread so the
/// per-sequence buffers are not re-allocated for every sequence (seed generation
/// dominates the fast clustering path).
#[derive(Default)]
pub struct SeedScratch {
    vals: Vec<u64>,
    invalid_prefix: Vec<u32>,
    candidates: Vec<(u64, u32)>,
}

/// Exact-alphabet seeds: every residue is its own symbol. Used by the index
/// build/search path, which relies on exact k-mer identity.
pub fn extract_seeds(
    seq: &[u8],
    seq_id: u32,
    k: usize,
    m: usize,
    alphabet: SeedAlphabet,
) -> Vec<KmerSeed> {
    let mut scratch = SeedScratch::default();
    let mut out = Vec::new();
    extract_seeds_into(seq, seq_id, k, m, alphabet, &mut scratch, &mut out);
    out
}

/// Seed extraction into caller-provided, reusable buffers. `out` is cleared and
/// filled with the bottom-`m` seeds. With `Dayhoff6`, residues are
/// mapped to a 6-class Dayhoff grouping (protein clustering) so that
/// conservative substitutions collide and clustering can surface homologs well
/// below ~90% identity; otherwise every residue is its own symbol.
pub fn extract_seeds_into(
    seq: &[u8],
    seq_id: u32,
    k: usize,
    m: usize,
    alphabet: SeedAlphabet,
    scratch: &mut SeedScratch,
    out: &mut Vec<KmerSeed>,
) {
    out.clear();
    if k == 0 || m == 0 || seq.len() < k {
        return;
    }

    let vals = &mut scratch.vals;
    let invalid_prefix = &mut scratch.invalid_prefix;
    let candidates = &mut scratch.candidates;
    vals.clear();
    invalid_prefix.clear();
    candidates.clear();

    invalid_prefix.push(0u32);
    for &b in seq {
        let symbol = alphabet.encode(b);
        vals.push(symbol.unwrap_or_default());
        let next = invalid_prefix.last().copied().unwrap_or_default() + u32::from(symbol.is_none());
        invalid_prefix.push(next);
    }

    let mut pow = 1u64;
    for _ in 1..k {
        pow = pow.wrapping_mul(ROLL_BASE);
    }

    let mut hash = 0u64;
    for &v in &vals[..k] {
        hash = hash.wrapping_mul(ROLL_BASE).wrapping_add(v);
    }

    for start in 0..=(vals.len() - k) {
        if invalid_prefix[start + k] == invalid_prefix[start] {
            candidates.push((mix_hash(hash ^ ROLL_SEED), start as u32));
        }

        if start + k < vals.len() {
            let old = vals[start];
            let new = vals[start + k];
            hash = hash
                .wrapping_sub(old.wrapping_mul(pow))
                .wrapping_mul(ROLL_BASE)
                .wrapping_add(new);
        }
    }

    // Keep the m smallest-hash seeds. select_nth is O(n) vs O(n log n) for a
    // full sort, and the kept SET is identical (total order on (hash, pos)); the
    // table build sorts globally afterwards, so per-sequence order is irrelevant.
    if candidates.len() > m {
        candidates.select_nth_unstable_by(m, |a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        candidates.truncate(m);
    }

    out.reserve(candidates.len());
    for &(hash, pos) in candidates.iter() {
        out.push(KmerSeed { hash, seq_id, pos });
    }
}

fn mix_hash(mut x: u64) -> u64 {
    x ^= x >> 33;
    x = x.wrapping_mul(0xff51afd7ed558ccd);
    x ^= x >> 33;
    x = x.wrapping_mul(0xc4ceb9fe1a85ec53);
    x ^ (x >> 33)
}

/// Dayhoff classes use distinct nonzero codes, with a separate "other" code.
const DAYHOFF6: [u8; 128] = build_dayhoff6();

const fn build_dayhoff6() -> [u8; 128] {
    let mut t = [6u8; 128]; // class 6 = "other"
    // class 1: C, U (sulfur)
    t[b'C' as usize] = 1;
    t[b'U' as usize] = 1;
    // class 2: A G P S T (small)
    t[b'A' as usize] = 2;
    t[b'G' as usize] = 2;
    t[b'P' as usize] = 2;
    t[b'S' as usize] = 2;
    t[b'T' as usize] = 2;
    // class 3: D E N Q B Z (acid / amide)
    t[b'D' as usize] = 3;
    t[b'E' as usize] = 3;
    t[b'N' as usize] = 3;
    t[b'Q' as usize] = 3;
    t[b'B' as usize] = 3;
    t[b'Z' as usize] = 3;
    // class 4: H K R O (basic)
    t[b'H' as usize] = 4;
    t[b'K' as usize] = 4;
    t[b'R' as usize] = 4;
    t[b'O' as usize] = 4;
    // class 5: I L M V (hydrophobic)
    t[b'I' as usize] = 5;
    t[b'L' as usize] = 5;
    t[b'M' as usize] = 5;
    t[b'V' as usize] = 5;
    // class 7: F W Y (aromatic) — note Y/W/F kept distinct from "other"
    t[b'F' as usize] = 7;
    t[b'W' as usize] = 7;
    t[b'Y' as usize] = 7;
    t
}

#[cfg(test)]
mod tests {
    use super::{ROLL_BASE, ROLL_SEED, SeedAlphabet, extract_seeds, mix_hash};

    #[test]
    fn rolling_hash_matches_direct_windows() {
        for alphabet in [
            SeedAlphabet::Protein,
            SeedAlphabet::Nucleotide,
            SeedAlphabet::Dayhoff6,
        ] {
            let seq = b"AACGTNAACGT";
            for k in 1..=seq.len() {
                let seeds = extract_seeds(seq, 0, k, seq.len(), alphabet);
                let expected: Vec<_> = seq
                    .windows(k)
                    .enumerate()
                    .filter_map(|(pos, window)| {
                        let hash = window.iter().try_fold(0u64, |hash, &symbol| {
                            Some(
                                hash.wrapping_mul(ROLL_BASE)
                                    .wrapping_add(alphabet.encode(symbol)?),
                            )
                        })?;
                        Some((pos as u32, mix_hash(hash ^ ROLL_SEED)))
                    })
                    .collect();
                assert_eq!(
                    seeds
                        .iter()
                        .map(|seed| (seed.pos, seed.hash))
                        .collect::<Vec<_>>(),
                    expected
                );
            }
        }
        assert_eq!(extract_seeds(b"N", 0, 1, 1, SeedAlphabet::Protein).len(), 1);
        assert!(extract_seeds(b"N", 0, 1, 1, SeedAlphabet::Nucleotide).is_empty());
    }

    #[test]
    fn reduced_alphabet_collides_conservative_substitutions() {
        // Two sequences differing only by conservative substitutions
        // (I<->L<->V, K<->R) share reduced seeds but not exact seeds.
        let a = b"MKTAYIAKQRQISFVKSHFSRQDILDLVAA";
        let b = b"MRTAYLAKQRQLSFVKSHFSRQDILDLIAA";

        let exact_a = extract_seeds(a, 0, 6, 32, SeedAlphabet::Protein);
        let exact_b = extract_seeds(b, 1, 6, 32, SeedAlphabet::Protein);
        let reduced_a = extract_seeds(a, 0, 6, 32, SeedAlphabet::Dayhoff6);
        let reduced_b = extract_seeds(b, 1, 6, 32, SeedAlphabet::Dayhoff6);

        let shared = |xs: &[super::KmerSeed], ys: &[super::KmerSeed]| {
            let set: std::collections::BTreeSet<u64> = xs.iter().map(|s| s.hash).collect();
            ys.iter().filter(|s| set.contains(&s.hash)).count()
        };

        let reduced_shared = shared(&reduced_a, &reduced_b);
        let exact_shared = shared(&exact_a, &exact_b);
        assert!(
            reduced_shared > exact_shared,
            "reduced should surface more shared seeds: reduced={reduced_shared} exact={exact_shared}"
        );
    }
}
