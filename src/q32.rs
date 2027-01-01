//! Minimal checked Q32.32 fixed point on two 32-bit limbs (no i128/u128).
//!
//! # Parity note (published crate)
//!
//! Layout and semantics follow the published `ternary-engine-q32` 0.1.0
//! (`src/q32.rs`): a value is a signed 64-bit two's-complement integer split
//! into `{ lo, hi }` u32 limbs, numeric value `bits / 2^32`, range
//! `[-2^31, 2^31 - 2^-32]`; multiply is a 64x64 product from 32-bit limbs with
//! u64 intermediates only, rounded half away from zero. The published crate
//! **wraps** on overflow (Cortex-M33-mirroring consumer semantics). Under
//! house law this reimplementation is **checked**: every operation returns
//! `Option`, overflow is `None`, never a silent wrap. Bit patterns, rounding
//! direction, and limb layout are identical where both are defined; the
//! `tests/props.rs` i128 oracle cross-checks the in-range results against the
//! published semantics.

use core::cmp::Ordering;

/// Signed Q32.32 value stored as two 32-bit limbs (`hi` signed integer part,
/// `lo` fractional part). Value == `to_bits() as i64 / 2^32`.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct Q32 {
    /// Low 32 bits (fractional part).
    pub lo: u32,
    /// High 32 bits (signed integer part, two's complement).
    pub hi: u32,
}

impl Q32 {
    /// Zero.
    pub const ZERO: Q32 = Q32 { lo: 0, hi: 0 };
    /// One.
    pub const ONE: Q32 = Q32 { lo: 0, hi: 1 };
    /// Minus one.
    pub const NEG_ONE: Q32 = Q32 {
        lo: 0,
        hi: 0xFFFF_FFFF,
    };
    /// One half.
    pub const HALF: Q32 = Q32 {
        lo: 0x8000_0000,
        hi: 0,
    };

    /// Reinterpret a 64-bit two's-complement bit pattern.
    pub const fn from_bits(bits: u64) -> Q32 {
        Q32 {
            lo: bits as u32,
            hi: (bits >> 32) as u32,
        }
    }

    /// The 64-bit two's-complement bit pattern.
    pub const fn to_bits(self) -> u64 {
        ((self.hi as u64) << 32) | self.lo as u64
    }

    /// Exact construction from an i32 integer.
    pub const fn from_i32(n: i32) -> Q32 {
        Q32 {
            lo: 0,
            hi: n as u32,
        }
    }

    /// Sign bit.
    pub const fn is_negative(self) -> bool {
        (self.hi & 0x8000_0000) != 0
    }

    /// The value as an i64 numerator over 2^32 (exact, no rounding).
    pub const fn as_i64_bits(self) -> i64 {
        self.to_bits() as i64
    }

    /// Checked limb-wise two's-complement add. `None` on overflow.
    pub const fn checked_add(self, o: Q32) -> Option<Q32> {
        let lo = self.lo.wrapping_add(o.lo);
        let carry = (lo < self.lo) as u32;
        let hi = self.hi.wrapping_add(o.hi).wrapping_add(carry);
        // Overflow iff operand signs agree and result sign differs.
        let same_sign = (self.hi ^ o.hi) & 0x8000_0000 == 0;
        let flipped = (self.hi ^ hi) & 0x8000_0000 != 0;
        if same_sign && flipped {
            return None;
        }
        Some(Q32 { lo, hi })
    }

    /// Checked limb-wise two's-complement sub. `None` on overflow.
    pub const fn checked_sub(self, o: Q32) -> Option<Q32> {
        let lo = self.lo.wrapping_sub(o.lo);
        let borrow = (self.lo < o.lo) as u32;
        let hi = self.hi.wrapping_sub(o.hi).wrapping_sub(borrow);
        let diff_sign = (self.hi ^ o.hi) & 0x8000_0000 != 0;
        let flipped = (self.hi ^ hi) & 0x8000_0000 != 0;
        if diff_sign && flipped {
            return None;
        }
        Some(Q32 { lo, hi })
    }

    /// Checked two's-complement negation. `None` only for MIN.
    pub const fn checked_neg(self) -> Option<Q32> {
        if self.to_bits() == 0x8000_0000_0000_0000 {
            return None;
        }
        let nlo = (!self.lo).wrapping_add(1);
        let carry = (nlo == 0) as u32;
        Some(Q32 {
            lo: nlo,
            hi: (!self.hi).wrapping_add(carry),
        })
    }

    /// Signed comparison (two's complement).
    pub fn cmp_signed(&self, o: &Q32) -> Ordering {
        match (self.hi as i32).cmp(&(o.hi as i32)) {
            Ordering::Equal => self.lo.cmp(&o.lo),
            other => other,
        }
    }

    /// Absolute value as a non-negative Q32. `None` only for MIN.
    pub fn checked_abs(self) -> Option<Q32> {
        if self.is_negative() {
            self.checked_neg()
        } else {
            Some(self)
        }
    }

    /// Unsigned 64x64 -> 128 product as four little-endian u32 limbs.
    fn umul128(a: u64, b: u64) -> [u32; 4] {
        let a0 = a as u32;
        let a1 = (a >> 32) as u32;
        let b0 = b as u32;
        let b1 = (b >> 32) as u32;
        let p00 = (a0 as u64) * (b0 as u64);
        let p01 = (a0 as u64) * (b1 as u64);
        let p10 = (a1 as u64) * (b0 as u64);
        let p11 = (a1 as u64) * (b1 as u64);
        let l0 = p00 as u32;
        let s1 = (p00 >> 32) + (p01 & 0xFFFF_FFFF) + (p10 & 0xFFFF_FFFF);
        let l1 = s1 as u32;
        let c1 = s1 >> 32;
        let s2 = (p01 >> 32) + (p10 >> 32) + (p11 & 0xFFFF_FFFF) + c1;
        let l2 = s2 as u32;
        let c2 = s2 >> 32;
        let l3 = (p11 >> 32) + c2;
        [l0, l1, l2, l3 as u32]
    }

    fn magnitude(self) -> u64 {
        if self.is_negative() {
            (!self.to_bits()).wrapping_add(1)
        } else {
            self.to_bits()
        }
    }

    /// Checked Q32.32 multiply: round half away from zero (same direction as
    /// the published crate), `None` when the result leaves the Q32.32 range.
    /// No 128-bit type is used.
    pub fn checked_mul(self, o: Q32) -> Option<Q32> {
        let neg = self.is_negative() ^ o.is_negative();
        let l = Self::umul128(self.magnitude(), o.magnitude());
        // Result magnitude bits are product bits [32, 96): limbs l1, l2.
        let mut r_lo = l[1];
        let mut r_hi = l[2];
        if l[3] != 0 {
            return None; // product magnitude >= 2^96: far out of range
        }
        if l[0] >= 0x8000_0000 {
            // round half away from zero
            let lo = r_lo.wrapping_add(1);
            let carry = (lo < r_lo) as u32;
            r_lo = lo;
            r_hi = r_hi.wrapping_add(carry);
        }
        if r_hi & 0x8000_0000 != 0 {
            return None; // magnitude >= 2^31 in Q32 units
        }
        let mag = Q32 { lo: r_lo, hi: r_hi };
        if neg {
            // -2^31 is representable (MIN); mag == 2^31 with neg is allowed.
            if mag.hi == 0x8000_0000 && mag.lo == 0 {
                return Some(Q32 {
                    lo: 0,
                    hi: 0x8000_0000,
                });
            }
            mag.checked_neg()
        } else {
            Some(mag)
        }
    }

    /// Checked `self * num` for an i32 integer scale (exact: integer has zero
    /// fractional part, so no rounding occurs).
    pub fn checked_scale_i32(self, num: i32) -> Option<Q32> {
        self.checked_mul(Q32::from_i32(num))
    }

    /// Round to the nearest i32, ties away from zero (the lift rounding of the
    /// reference). `None` when the rounded value leaves the i32 range.
    pub fn round_to_i32(self) -> Option<i32> {
        let bits = self.as_i64_bits();
        let half: i64 = 1 << 31;
        let rounded = if bits >= 0 { bits + half } else { bits - half };
        let n = rounded >> 32;
        if n > i32::MAX as i64 || n < i32::MIN as i64 {
            None
        } else {
            Some(n as i32)
        }
    }
}

impl PartialOrd for Q32 {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Q32 {
    fn cmp(&self, other: &Self) -> Ordering {
        self.cmp_signed(other)
    }
}

impl core::fmt::Debug for Q32 {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "Q32(0x{:016x})", self.to_bits())
    }
}
