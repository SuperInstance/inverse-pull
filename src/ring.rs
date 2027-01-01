//! Exact register-resident ring state in Z[lambda]^N and the checked
//! companion / inverse-companion steps.
//!
//! Translation of the reference spec (`src-inverse-pull.md` §1B, §2) under
//! house law: the reference's `wrapping_sub`/`wrapping_mul` become checked
//! operations; overflow returns [`crate::Error::DepthOverflow`] carrying the
//! generation depth reached, so the AUDIT-M4 silent wrap at g = 47 (i32) /
//! g = 93 (i64) for lambda = phi is a typed, observable stop.
//!
//! For lambda^D = sum_{k=0}^{D-1} c_k lambda^k with c0 in {-1, +1}:
//! * inflate (multiply by lambda): `x'_0 = c0*x_{D-1}`,
//!   `x'_k = x_{k-1} + c_k*x_{D-1}`;
//! * deflate (multiply by lambda^-1, zero division):
//!   `x'_{D-1} = c0*x_0`, `x'_k = x_{k+1} - c0*c_{k+1}*x_0`.
//!
//! deflate(inflate(x)) == x exactly while the coefficients fit the limb.

use crate::ternary::{delta_step, TRITS_PER_WORD};
use crate::Error;

/// Maximum embedding dimension (reference MAX_DIM_N).
pub const MAX_DIM_N: usize = 16;
/// Maximum algebraic degree (reference MAX_DEG_D).
pub const MAX_DEG_D: usize = 8;

/// Checked fixed-width limb arithmetic. Implemented for i32 and i64 so the
/// regime table can measure both widths through one code path.
pub trait Limb: Copy + PartialEq + core::fmt::Debug {
    /// Zero.
    fn zero() -> Self;
    /// From a small integer coefficient (specs use small c_k).
    fn from_i32(v: i32) -> Self;
    /// Checked add.
    fn cadd(self, o: Self) -> Option<Self>;
    /// Checked sub.
    fn csub(self, o: Self) -> Option<Self>;
    /// Checked mul.
    fn cmul(self, o: Self) -> Option<Self>;
    /// Widen to i64 for magnitude reporting (exact for i32 and i64).
    fn to_i64(self) -> i64;
    /// Checked construction from an i64 lattice coordinate.
    fn from_i64_checked(v: i64) -> Option<Self>;
}

impl Limb for i32 {
    fn zero() -> Self {
        0
    }
    fn from_i32(v: i32) -> Self {
        v
    }
    fn cadd(self, o: Self) -> Option<Self> {
        self.checked_add(o)
    }
    fn csub(self, o: Self) -> Option<Self> {
        self.checked_sub(o)
    }
    fn cmul(self, o: Self) -> Option<Self> {
        self.checked_mul(o)
    }
    fn to_i64(self) -> i64 {
        self as i64
    }
    fn from_i64_checked(v: i64) -> Option<Self> {
        if v < i32::MIN as i64 || v > i32::MAX as i64 {
            None
        } else {
            Some(v as i32)
        }
    }
}

impl Limb for i64 {
    fn zero() -> Self {
        0
    }
    fn from_i32(v: i32) -> Self {
        v as i64
    }
    fn cadd(self, o: Self) -> Option<Self> {
        self.checked_add(o)
    }
    fn csub(self, o: Self) -> Option<Self> {
        self.checked_sub(o)
    }
    fn cmul(self, o: Self) -> Option<Self> {
        self.checked_mul(o)
    }
    fn to_i64(self) -> i64 {
        self
    }
    fn from_i64_checked(v: i64) -> Option<Self> {
        Some(v)
    }
}

/// Situation-agnostic algebraic descriptor (reference InversePullSpec's
/// algebraic half; the geometric half lives in [`crate::pull::PullSpec`]).
#[derive(Clone, Copy, Debug)]
pub struct AlgebraSpec {
    /// N: lattice embedding dimension.
    pub dim_n: usize,
    /// D: degree of the minimal polynomial of lambda.
    pub deg_d: usize,
    /// c0 in {-1, +1} (unimodular unit requirement).
    pub c0: i32,
    /// c_0 .. c_{D-1}, little-endian; entries beyond D are ignored.
    pub coeffs: [i32; MAX_DEG_D],
}

impl AlgebraSpec {
    /// Build from a coefficient slice; validates structural bounds and |c0|=1.
    pub fn new(dim_n: usize, deg_d: usize, coeffs: &[i32]) -> Result<Self, Error> {
        if dim_n == 0 || dim_n > MAX_DIM_N || deg_d == 0 || deg_d > MAX_DEG_D {
            return Err(Error::BadSpec);
        }
        if coeffs.len() < deg_d {
            return Err(Error::BadSpec);
        }
        let c0 = coeffs[0];
        if c0 != 1 && c0 != -1 {
            return Err(Error::BadSpec);
        }
        let mut c = [0i32; MAX_DEG_D];
        let mut k = 0;
        while k < deg_d {
            c[k] = coeffs[k];
            k += 1;
        }
        Ok(AlgebraSpec {
            dim_n,
            deg_d,
            c0,
            coeffs: c,
        })
    }
}

/// O(1) register-resident algebraic state in Z[lambda]^N (reference
/// RingCoord): a fixed N x D stack array, no heap, no tree nodes.
#[derive(Clone, Copy, Debug)]
pub struct RingCoord<L: Limb> {
    /// Coordinate i, coefficient of lambda^k in slot `[i][k]`.
    pub x: [[L; MAX_DEG_D]; MAX_DIM_N],
}

impl<L: Limb> RingCoord<L> {
    /// Zero state.
    pub fn zero() -> Self {
        RingCoord {
            x: [[L::zero(); MAX_DEG_D]; MAX_DIM_N],
        }
    }

    /// Initialize from a lifted integer lattice point n in Z^N (coefficient
    /// of lambda^0 only), as in the reference `from_lattice`.
    pub fn from_lattice(n: &[i32], dim_n: usize) -> Self {
        let mut s = Self::zero();
        let mut i = 0;
        while i < dim_n && i < n.len() {
            s.x[i][0] = L::from_i32(n[i]);
            i += 1;
        }
        s
    }

    /// Initialize from i64 lattice coordinates with checked limb conversion
    /// (deep-generation regime entry: coordinates may exceed i32).
    pub fn from_lattice_wide(n: &[i64], dim_n: usize) -> Result<Self, Error> {
        let mut s = Self::zero();
        let mut i = 0;
        while i < dim_n && i < n.len() {
            s.x[i][0] = L::from_i64_checked(n[i]).ok_or(Error::DepthOverflow { depth: 0 })?;
            i += 1;
        }
        Ok(s)
    }

    /// Apply a packed 2-bit ternary delta to the lambda^0 coefficients
    /// (reference `apply_ternary_delta`, checked).
    pub fn apply_ternary_delta(&mut self, packed: u32, dim_n: usize) -> Result<(), Error> {
        let mut i = 0;
        while i < dim_n {
            let step = delta_step(packed, i);
            if step != 0 {
                self.x[i][0] = self.x[i][0]
                    .cadd(L::from_i32(step))
                    .ok_or(Error::DepthOverflow { depth: 0 })?;
            }
            i += 1;
        }
        Ok(())
    }

    /// One exact forward companion step (multiply every coordinate by lambda),
    /// checked. `depth` is the step index about to be executed, carried into
    /// any overflow error.
    pub fn inflate_step(&mut self, spec: &AlgebraSpec, depth: u32) -> Result<(), Error> {
        let ov = Error::DepthOverflow { depth };
        let n = spec.dim_n;
        let d = spec.deg_d;
        let c0 = L::from_i32(spec.c0);
        let mut i = 0;
        while i < n {
            let top = self.x[i][d - 1];
            let mut k = d - 1;
            while k >= 1 {
                let ck = L::from_i32(spec.coeffs[k]);
                let t = ck.cmul(top).ok_or(ov)?;
                self.x[i][k] = self.x[i][k - 1].cadd(t).ok_or(ov)?;
                k -= 1;
            }
            self.x[i][0] = c0.cmul(top).ok_or(ov)?;
            i += 1;
        }
        Ok(())
    }

    /// One exact inverse-companion deflation step (multiply every coordinate
    /// by lambda^-1), zero division, checked. This is the reference
    /// `deflate_step` with every `wrapping_*` replaced by checked semantics.
    pub fn deflate_step(&mut self, spec: &AlgebraSpec, depth: u32) -> Result<(), Error> {
        let ov = Error::DepthOverflow { depth };
        let n = spec.dim_n;
        let d = spec.deg_d;
        let s = spec.c0;
        let mut i = 0;
        while i < n {
            let x0 = self.x[i][0];
            let mut k = 0;
            while k < d - 1 {
                // x'_k = x_{k+1} - c0*c_{k+1}*x0
                let c = L::from_i32(s * spec.coeffs[k + 1]);
                let t = c.cmul(x0).ok_or(ov)?;
                self.x[i][k] = self.x[i][k + 1].csub(t).ok_or(ov)?;
                k += 1;
            }
            self.x[i][d - 1] = L::from_i32(s).cmul(x0).ok_or(ov)?;
            i += 1;
        }
        Ok(())
    }

    /// Walk `generations` deflation steps in place; on overflow return the
    /// typed depth reached (steps completed). O(1) memory: one register array.
    pub fn deflate_walk(&mut self, spec: &AlgebraSpec, generations: u32) -> Result<(), Error> {
        let mut g = 0u32;
        while g < generations {
            self.deflate_step(spec, g)?;
            g += 1;
        }
        Ok(())
    }

    /// Walk `generations` inflation steps in place (forward companion).
    pub fn inflate_walk(&mut self, spec: &AlgebraSpec, generations: u32) -> Result<(), Error> {
        let mut g = 0u32;
        while g < generations {
            self.inflate_step(spec, g)?;
            g += 1;
        }
        Ok(())
    }

    /// Maximum |coefficient| over the active N x D block (i64 magnitude).
    pub fn max_abs_coeff(&self, spec: &AlgebraSpec) -> i64 {
        let mut m = 0i64;
        let mut i = 0;
        while i < spec.dim_n {
            let mut k = 0;
            while k < spec.deg_d {
                let v = self.x[i][k].to_i64();
                let a = if v == i64::MIN { i64::MAX } else { v.abs() };
                if a > m {
                    m = a;
                }
                k += 1;
            }
            i += 1;
        }
        m
    }
}

/// Limb-operations performed by one deflate step on an N x D block, counted
/// the way AUDIT-M4 counts them: each checked mul/sub/add is one limb-op.
/// Per coordinate: (D-1) muls + (D-1) subs + 1 mul = 2D-1; times N.
pub const fn deflate_step_ops(n: usize, d: usize) -> u64 {
    (n as u64) * (2 * d as u64 - 1)
}

/// Words needed to pack N trits (published 16-trit words).
pub const fn delta_words(n: usize) -> usize {
    (n + TRITS_PER_WORD - 1) / TRITS_PER_WORD
}
