//! The inverse-pull query: lift -> ternary-delta neighbors -> checked
//! deflation -> Q32 window membership with a typed REFUSE band.
//!
//! Reference: `src-inverse-pull.md` §2 `pull_query_candidate`. House-law
//! differences, stated plainly:
//! * all arithmetic checked; overflow is typed with the depth reached;
//! * the reference's silent `perp_norm_sq > max_sq` flip is guarded by a
//!   REFUSE band: when the shadow norm lies within `margin` of the window
//!   radius, the verdict is [`Verdict::BoundaryUncertain`] carrying the exact
//!   squared gap. Motivation (AUDIT-M4 §3.3, E3 measured): detection is 100%
//!   for internal s < 0.6, 18.0% for 0.6 <= s < 0.7, and 0% for s >= 0.7 —
//!   the window test carries no information near the boundary, so the engine
//!   must refuse rather than flip a coin.

use crate::q32::Q32;
use crate::ring::{deflate_step_ops, AlgebraSpec, RingCoord, MAX_DIM_N};
use crate::ternary::{delta_word, neighbor_count, MAX_ENUM_N};
use crate::Error;

/// Maximum physical query dimension supported by the stack output.
pub const MAX_PHYS: usize = 4;

/// Geometric + algebraic descriptor of one inverse-pull situation.
#[derive(Clone, Copy, Debug)]
pub struct PullSpec {
    /// Algebraic half (N, D, c0, coefficients).
    pub alg: AlgebraSpec,
    /// d: physical query dimension (perp dimension is N - d).
    pub phys_d: usize,
    /// Lift matrix P_parallel^T (reference layout `[phys_d][dim_n]`), Q32.
    /// For an orthogonal basis this is the transpose of the parallel rows up
    /// to the known scale S; the harness may supply the exact inverse-basis
    /// lift rows instead (documented in README).
    pub basis_par_t: [[Q32; MAX_DIM_N]; MAX_PHYS],
    /// Perpendicular projection rows `[dim_n - phys_d][dim_n]`, Q32.
    pub basis_perp: [[Q32; MAX_DIM_N]; MAX_DIM_N],
    /// Phason shift gamma in E_perp (first N - phys_d entries used).
    pub gamma: [Q32; MAX_DIM_N],
    /// Acceptance window radius (perp norm), Q32, non-negative.
    pub radius: Q32,
    /// REFUSE band half-width in perp-norm units, Q32, 0 <= margin <= radius.
    /// Queries whose shadow norm lies strictly inside (radius - margin,
    /// radius + margin) are refused as boundary-uncertain.
    pub margin: Q32,
}

impl PullSpec {
    /// Validate structural bounds (does not validate the geometry).
    pub fn validate(&self) -> Result<(), Error> {
        let n = self.alg.dim_n;
        if n > MAX_ENUM_N || self.phys_d == 0 || self.phys_d > n || self.phys_d > MAX_PHYS {
            return Err(Error::BadSpec);
        }
        if self.radius.is_negative() || self.margin.is_negative() {
            return Err(Error::BadSpec);
        }
        if self.margin.cmp_signed(&self.radius) == core::cmp::Ordering::Greater {
            return Err(Error::BadSpec);
        }
        Ok(())
    }
}

/// Typed outcome of one candidate pull. Never a silent boundary flip.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    /// Shadow inside the window, outside the refuse band; `phys` is the exact
    /// E_parallel position (Q32) of the accepted tile, first phys_d entries.
    Accepted {
        /// Exact E_parallel position, Q32; first phys_d entries are meaningful.
        phys: [Q32; MAX_PHYS],
    },
    /// Shadow outside the window and outside the refuse band.
    Rejected,
    /// Shadow norm within `margin` of the radius: REFUSED. `gap_sq` is the
    /// exact |norm_sq - radius_sq| in Q32 (squared-norm units — no sqrt, no
    /// rounding); `inside` says which side of the radius the shadow fell on.
    BoundaryUncertain {
        /// Exact |norm_sq - radius_sq| in Q32 (squared-norm units, no sqrt).
        gap_sq: Q32,
        /// Measured perpendicular shadow squared norm, Q32.
        norm_sq: Q32,
        /// Window radius squared, Q32.
        radius_sq: Q32,
        /// Which side of the radius the shadow fell on (true = inside).
        inside: bool,
    },
    /// Ring coefficients overflowed the limb width; `depth` steps completed.
    DepthOverflow {
        /// Deflation steps completed before the overflow.
        depth: u32,
    },
    /// Q32 lift/projection overflowed at the given depth.
    Q32Overflow {
        /// Generation depth at which the projection overflowed.
        depth: u32,
    },
    /// The lift left the i32 lattice range.
    LiftOverflow,
}

/// Counters accumulated across one full 3^N query sweep.
#[derive(Clone, Copy, Debug, Default)]
pub struct PullReport {
    /// Candidates examined (3^N when N <= 6).
    pub candidates: u32,
    /// Accepted candidates.
    pub accepted: u32,
    /// Rejected candidates.
    pub rejected: u32,
    /// Refused boundary-uncertain candidates.
    pub uncertain: u32,
    /// Candidates stopped by typed depth overflow.
    pub depth_overflow: u32,
    /// Candidates stopped by typed Q32 overflow / lift overflow.
    pub q32_overflow: u32,
    /// Total checked limb-ops executed (deflation + projection + lift).
    pub ops: u64,
    /// First accepted physical position (if any).
    pub first_phys: Option<[Q32; MAX_PHYS]>,
}

/// Lift a physical query to the nearest integer lattice point n0 in Z^N
/// (reference step 1), checked. `ops` counts Q32 mul/add limb-ops.
fn lift(x_query: &[Q32], spec: &PullSpec, ops: &mut u64) -> Result<[i32; MAX_DIM_N], Error> {
    let n = spec.alg.dim_n;
    let d = spec.phys_d;
    let mut n_lat = [0i32; MAX_DIM_N];
    let mut i = 0;
    while i < n {
        let mut acc = Q32::ZERO;
        let mut j = 0;
        while j < d && j < x_query.len() {
            let t = spec.basis_par_t[j][i]
                .checked_mul(x_query[j])
                .ok_or(Error::LiftOverflow)?;
            *ops += 1;
            acc = acc.checked_add(t).ok_or(Error::LiftOverflow)?;
            *ops += 1;
            j += 1;
        }
        n_lat[i] = acc.round_to_i32().ok_or(Error::LiftOverflow)?;
        i += 1;
    }
    Ok(n_lat)
}

/// Pull one candidate: the reference `pull_query_candidate` with checked
/// arithmetic and the typed refuse band. `delta` is a packed 2-bit trit word
/// (one u32 covers N <= 16). Returns the verdict and the limb-ops executed.
pub fn pull_query_candidate(
    x_query: &[Q32],
    delta: u32,
    generations: u32,
    spec: &PullSpec,
) -> (Verdict, u64) {
    pull_candidate_limb::<i64>(x_query, delta, generations, spec)
}

/// Generic-limb candidate pull (i32 or i64 registers) — same pipeline as
/// [`pull_query_candidate`]; used by the regime table to measure both widths.
pub fn pull_candidate_limb<L: crate::ring::Limb>(
    x_query: &[Q32],
    delta: u32,
    generations: u32,
    spec: &PullSpec,
) -> (Verdict, u64) {
    let mut ops = 0u64;
    let n = spec.alg.dim_n;

    let n_lat = match lift(x_query, spec, &mut ops) {
        Ok(v) => v,
        Err(_) => return (Verdict::LiftOverflow, ops),
    };
    let mut wide = [0i64; MAX_DIM_N];
    let mut i = 0;
    while i < n {
        wide[i] = n_lat[i] as i64;
        i += 1;
    }
    pull_from_lattice::<L>(&wide, delta, generations, spec)
}

/// Deflation + window-membership pipeline from an explicit lifted lattice
/// point (i64 coordinates, checked limb conversion). This is the regime-table
/// entry point: the Q32 lift stage has its own representability bound
/// (|x_query| < 2^31), reported separately in RESULTS-P02.md; the ring
/// deflation regime (g_max, typed overflow, decision degradation) lives here.
pub fn pull_from_lattice<L: crate::ring::Limb>(
    n_lat: &[i64],
    delta: u32,
    generations: u32,
    spec: &PullSpec,
) -> (Verdict, u64) {
    let mut ops = 0u64;
    let n = spec.alg.dim_n;
    let d_phys = spec.phys_d;
    let mut state: RingCoord<L> = match RingCoord::from_lattice_wide(n_lat, n) {
        Ok(s) => s,
        Err(_) => return (Verdict::DepthOverflow { depth: 0 }, ops),
    };
    if state.apply_ternary_delta(delta, n).is_err() {
        return (Verdict::DepthOverflow { depth: 0 }, ops);
    }
    ops += n as u64;
    let mut g = 0u32;
    while g < generations {
        if state.deflate_step(&spec.alg, g).is_err() {
            return (Verdict::DepthOverflow { depth: g }, ops);
        }
        ops += deflate_step_ops(n, spec.alg.deg_d);
        g += 1;
    }

    // Window test on the lambda^0 coefficients, widened to i64 for Q32 scale.
    let mut coeffs = [0i32; MAX_DIM_N];
    let mut k = 0;
    while k < n {
        let c = state.x[k][0].to_i64();
        if c < i32::MIN as i64 || c > i32::MAX as i64 {
            return (Verdict::Q32Overflow { depth: generations }, ops);
        }
        coeffs[k] = c as i32;
        k += 1;
    }
    match window_test_i32(&coeffs, spec, generations, &mut ops) {
        Ok((norm_sq, radius_sq, lo_sq, hi_sq)) => {
            let inside = norm_sq.cmp_signed(&radius_sq) != core::cmp::Ordering::Greater;
            let in_band = norm_sq.cmp_signed(&lo_sq) == core::cmp::Ordering::Greater
                && norm_sq.cmp_signed(&hi_sq) == core::cmp::Ordering::Less;
            if in_band {
                let gap_sq = if inside {
                    radius_sq.checked_sub(norm_sq)
                } else {
                    norm_sq.checked_sub(radius_sq)
                };
                match gap_sq {
                    Some(gap) => (
                        Verdict::BoundaryUncertain {
                            gap_sq: gap,
                            norm_sq,
                            radius_sq,
                            inside,
                        },
                        ops,
                    ),
                    None => (Verdict::Q32Overflow { depth: generations }, ops),
                }
            } else if inside {
                let mut phys = [Q32::ZERO; MAX_PHYS];
                let mut j = 0;
                while j < d_phys {
                    let mut acc = Q32::ZERO;
                    let mut k = 0;
                    while k < n {
                        let t = match spec.basis_par_t[j][k].checked_scale_i32(coeffs[k]) {
                            Some(t) => t,
                            None => return (Verdict::Q32Overflow { depth: generations }, ops),
                        };
                        ops += 1;
                        acc = match acc.checked_add(t) {
                            Some(a) => a,
                            None => return (Verdict::Q32Overflow { depth: generations }, ops),
                        };
                        ops += 1;
                        k += 1;
                    }
                    phys[j] = acc;
                    j += 1;
                }
                (Verdict::Accepted { phys }, ops)
            } else {
                (Verdict::Rejected, ops)
            }
        }
        Err(e) => (e, ops),
    }
}

/// Q32 window test from i32 lambda^0 coefficients. Returns
/// (norm_sq, radius_sq, (r-m)^2, (r+m)^2), all checked.
fn window_test_i32(
    coeffs: &[i32; MAX_DIM_N],
    spec: &PullSpec,
    depth: u32,
    ops: &mut u64,
) -> Result<(Q32, Q32, Q32, Q32), Verdict> {
    let ov = Verdict::Q32Overflow { depth };
    let n = spec.alg.dim_n;
    let d_perp = n - spec.phys_d;
    let mut norm_sq = Q32::ZERO;
    let mut p = 0;
    while p < d_perp {
        let mut coord = spec.gamma[p];
        let mut k = 0;
        while k < n {
            let t = spec.basis_perp[p][k]
                .checked_scale_i32(coeffs[k])
                .ok_or(ov)?;
            *ops += 1;
            coord = coord.checked_add(t).ok_or(ov)?;
            *ops += 1;
            k += 1;
        }
        let sq = coord.checked_mul(coord).ok_or(ov)?;
        *ops += 1;
        norm_sq = norm_sq.checked_add(sq).ok_or(ov)?;
        *ops += 1;
        p += 1;
    }
    let radius_sq = spec.radius.checked_mul(spec.radius).ok_or(ov)?;
    *ops += 1;
    let r_minus = spec.radius.checked_sub(spec.margin).ok_or(ov)?;
    let r_plus = spec.radius.checked_add(spec.margin).ok_or(ov)?;
    *ops += 2;
    let lo_sq = r_minus.checked_mul(r_minus).ok_or(ov)?;
    let hi_sq = r_plus.checked_mul(r_plus).ok_or(ov)?;
    *ops += 2;
    Ok((norm_sq, radius_sq, lo_sq, hi_sq))
}

/// Full query: enumerate all 3^N ternary neighbors of the lift (N <= 6 cap),
/// pull each, aggregate. Deterministic enumeration order (base-3 digits).
pub fn pull_query<L: crate::ring::Limb>(
    x_query: &[Q32],
    generations: u32,
    spec: &PullSpec,
) -> Result<PullReport, Error> {
    spec.validate()?;
    let n = spec.alg.dim_n;
    let count = neighbor_count(n);
    let mut rep = PullReport {
        candidates: count,
        ..Default::default()
    };
    let mut idx = 0u32;
    while idx < count {
        let delta = delta_word(idx, n);
        let (v, ops) = pull_candidate_limb::<L>(x_query, delta, generations, spec);
        rep.ops += ops;
        match v {
            Verdict::Accepted { phys } => {
                rep.accepted += 1;
                if rep.first_phys.is_none() {
                    rep.first_phys = Some(phys);
                }
            }
            Verdict::Rejected => rep.rejected += 1,
            Verdict::BoundaryUncertain { .. } => rep.uncertain += 1,
            Verdict::DepthOverflow { .. } => rep.depth_overflow += 1,
            Verdict::Q32Overflow { .. } | Verdict::LiftOverflow => rep.q32_overflow += 1,
        }
        idx += 1;
    }
    Ok(rep)
}
