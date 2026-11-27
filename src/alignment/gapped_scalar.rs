use crate::alignment::scoring::ScoringParams;
use crate::alignment::{AlignmentResult, AlignmentSpan};

const NEG_INF: i32 = i32::MIN / 4;

#[derive(Clone, Copy)]
struct Cell {
    score: i32,
    aligned_len: u32,
    matches: u32,
    query_start: u32,
    target_start: u32,
}

impl Cell {
    const ZERO: Self = Self {
        score: 0,
        aligned_len: 0,
        matches: 0,
        query_start: 0,
        target_start: 0,
    };

    const NEG: Self = Self {
        score: NEG_INF,
        aligned_len: 0,
        matches: 0,
        query_start: 0,
        target_start: 0,
    };
}

/// Full (unbanded) local Gotoh alignment with `matches`/`aligned_len` tracking.
/// This is the reference implementation used to validate the faster banded and
/// SIMD kernels.
pub fn smith_waterman_gotoh_scalar(a: &[u8], b: &[u8], scoring: &ScoringParams) -> AlignmentResult {
    if a.is_empty() || b.is_empty() {
        return AlignmentResult::default();
    }

    let n = b.len();
    let go_ge = scoring.gap_open as i32 + scoring.gap_extend as i32;
    let ge = scoring.gap_extend as i32;

    let mut prev_h = vec![Cell::ZERO; n + 1];
    let mut curr_h = vec![Cell::ZERO; n + 1];
    let mut prev_f = vec![Cell::NEG; n + 1];
    let mut curr_f = vec![Cell::NEG; n + 1];

    let mut best = Cell::ZERO;
    let mut best_end = (0u32, 0u32);

    for i in 1..=a.len() {
        curr_h[0] = Cell::ZERO;
        curr_f[0] = Cell::NEG;
        let mut e = Cell::NEG;

        for j in 1..=n {
            let sub = scoring.score_pair(a[i - 1], b[j - 1]) as i32;

            let diag = add_score(prev_h[j - 1], sub, a[i - 1] == b[j - 1], i as u32, j as u32);

            let e_open = add_gap(curr_h[j - 1], go_ge);
            let e_ext = add_gap(e, ge);
            e = pick_better(e_open, e_ext);

            let f_open = add_gap(prev_h[j], go_ge);
            let f_ext = add_gap(prev_f[j], ge);
            curr_f[j] = pick_better(f_open, f_ext);

            let h = pick_best_local(diag, e, curr_f[j]);
            curr_h[j] = h;
            let end = (i as u32, j as u32);
            if h.score > 0
                && (rank(h), std::cmp::Reverse(end)) > (rank(best), std::cmp::Reverse(best_end))
            {
                best = h;
                best_end = end;
            }
        }

        std::mem::swap(&mut prev_h, &mut curr_h);
        std::mem::swap(&mut prev_f, &mut curr_f);
    }

    AlignmentResult {
        score: best.score,
        aligned_len: best.aligned_len,
        matches: best.matches,
        query: AlignmentSpan {
            start: best.query_start,
            end: best_end.0,
        },
        target: AlignmentSpan {
            start: best.target_start,
            end: best_end.1,
        },
    }
}

fn add_score(src: Cell, score: i32, is_match: bool, i: u32, j: u32) -> Cell {
    if src.score <= NEG_INF / 2 {
        return Cell::NEG;
    }
    Cell {
        score: src.score + score,
        aligned_len: src.aligned_len + 1,
        matches: src.matches + u32::from(is_match),
        query_start: if src.score == 0 {
            i - 1
        } else {
            src.query_start
        },
        target_start: if src.score == 0 {
            j - 1
        } else {
            src.target_start
        },
    }
}

fn add_gap(src: Cell, gap_score: i32) -> Cell {
    if src.score <= NEG_INF / 2 {
        return Cell::NEG;
    }
    Cell {
        score: src.score + gap_score,
        aligned_len: src.aligned_len + 1,
        ..src
    }
}

fn pick_best_local(a: Cell, b: Cell, c: Cell) -> Cell {
    let best_nonzero = pick_better(pick_better(a, b), c);
    if best_nonzero.score <= 0 {
        Cell::ZERO
    } else {
        best_nonzero
    }
}

fn pick_better(a: Cell, b: Cell) -> Cell {
    if rank(b) > rank(a) { b } else { a }
}

fn rank(cell: Cell) -> (i32, u32, std::cmp::Reverse<u32>) {
    (
        cell.score,
        cell.matches,
        std::cmp::Reverse(cell.aligned_len),
    )
}
