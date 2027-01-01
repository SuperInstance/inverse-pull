//! Packed ternary ({-1, 0, +1}) neighbor offsets, 2 bits per trit.
//!
//! # Parity note (published crate)
//!
//! Packing is byte-identical to the published `ternary-engine-q32` 0.1.0
//! (`src/ternary.rs`, z3-sm89 / ternary-slot convention): 16 trits per u32
//! word, little-endian trit order (trit j in bits [2j+1 : 2j]), codes
//! 00 = 0, 01 = +1, 10 = -1, 11 = reserved (never emitted; decoded as 0).
//! The reference spec's `apply_ternary_delta` uses exactly this layout.

/// Trits per u32 word (published convention).
pub const TRITS_PER_WORD: usize = 16;

/// Maximum lattice dimension for full 3^N neighbor enumeration (house cap:
/// 3^6 = 729 candidates, one packed u32 word).
pub const MAX_ENUM_N: usize = 6;

/// Trit value for a 2-bit code (11 -> 0, reserved).
#[inline]
pub const fn code_to_weight(code: u32) -> i32 {
    match code & 3 {
        1 => 1,
        2 => -1,
        _ => 0,
    }
}

/// Trit code at position `j` (little-endian) within a word.
#[inline]
pub const fn trit_code(word: u32, j: usize) -> u32 {
    (word >> (2 * j)) & 3
}

/// Pack a delta slice (values in {-1, 0, +1}) into one u32 word (n <= 16).
/// Values outside {-1, 0, +1} are clamped to 0 (defensive; callers enumerate).
#[inline]
pub const fn pack_delta(delta: &[i32]) -> u32 {
    let mut w = 0u32;
    let mut j = 0usize;
    while j < delta.len() && j < TRITS_PER_WORD {
        let code = match delta[j] {
            1 => 1u32,
            -1 => 2u32,
            _ => 0u32,
        };
        w |= code << (2 * j);
        j += 1;
    }
    w
}

/// Number of candidates in the full ternary neighborhood: 3^n.
#[inline]
pub const fn neighbor_count(n: usize) -> u32 {
    let mut c = 1u32;
    let mut i = 0;
    while i < n {
        c *= 3;
        i += 1;
    }
    c
}

/// The `idx`-th delta (idx in 0..3^n) as a packed trit word, digits in
/// little-endian base 3: digit 0 -> code 00 (0), 1 -> 01 (+1), 2 -> 10 (-1).
/// Enumeration order is deterministic and independent of any RNG.
#[inline]
pub const fn delta_word(idx: u32, n: usize) -> u32 {
    let mut w = 0u32;
    let mut rest = idx;
    let mut j = 0usize;
    while j < n {
        let digit = rest % 3;
        rest /= 3;
        let code = match digit {
            1 => 1u32,
            2 => 2u32,
            _ => 0u32,
        };
        w |= code << (2 * j);
        j += 1;
    }
    w
}

/// Decode trit `i` of a packed delta word into its {-1, 0, +1} step.
#[inline]
pub const fn delta_step(word: u32, i: usize) -> i32 {
    code_to_weight(trit_code(word, i))
}
