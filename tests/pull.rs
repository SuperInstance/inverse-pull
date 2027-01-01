//! Golden tests for the pull pipeline: acceptance, the typed refuse band with
//! exact gap data, rejection, typed overflow, and spec validation.
//! f64 appears ONLY in test descriptor construction (the library has none).
//!
//! Semantics note (reference-faithful): the lifted integer n_k is a ring
//! element; deflation multiplies it by lambda^-g, whose coefficients GROW as
//! lambda^g (for phi: lambda^-g = ((-1)^g F_{g+1}, (-1)^{g+1} F_g)). The
//! window tests the lambda^0 coefficients of the deflated state. This is why
//! the ring overflow bound g_max = 46 (i32) / 92 (i64) appears even for O(1)
//! queries — and why the AUDIT-M4 terminal error model N*lambda^g*2^-33
//! applies to the Q32 projection of the deflated state.

use inverse_pull::pull::{pull_query, pull_query_candidate, PullSpec, Verdict, MAX_PHYS};
use inverse_pull::q32::Q32;
use inverse_pull::ring::{AlgebraSpec, MAX_DIM_N};
use inverse_pull::ternary::{delta_word, neighbor_count, pack_delta};

fn q(x: f64) -> Q32 {
    Q32::from_bits((x * 4294967296.0).round() as i64 as u64)
}

fn phi_spec(margin: f64, gamma0: f64) -> PullSpec {
    let lam = (1.0 + 5f64.sqrt()) / 2.0;
    let s = 1.0 + lam * lam;
    let alg = AlgebraSpec::new(2, 2, &[1, 1]).unwrap();
    let mut spec = PullSpec {
        alg,
        phys_d: 1,
        basis_par_t: [[Q32::ZERO; MAX_DIM_N]; MAX_PHYS],
        basis_perp: [[Q32::ZERO; MAX_DIM_N]; MAX_DIM_N],
        gamma: [Q32::ZERO; MAX_DIM_N],
        radius: q(1.0),
        margin: q(margin),
    };
    spec.basis_par_t[0][0] = q(1.0 / s);
    spec.basis_par_t[0][1] = q(lam / s);
    spec.basis_perp[0][0] = q(1.0);
    spec.basis_perp[0][1] = q(-1.0 / lam);
    spec.gamma[0] = q(gamma0);
    spec
}

/// Independent i128 deflation of the ring element 1 (test oracle): returns
/// (a_g, b_g) = coefficients of lambda^-g. For phi: (a,b) -> (b-a, a).
fn lambda_inv_coeffs(g: u32) -> (i128, i128) {
    let mut a: i128 = 1;
    let mut b: i128 = 0;
    for _ in 0..g {
        let na = b - a;
        let nb = a;
        a = na;
        b = nb;
    }
    (a, b)
}

#[test]
fn accepted_tile_recovers_seed_exactly() {
    let lam = (1.0 + 5f64.sqrt()) / 2.0;
    let spec = phi_spec(0.05, 0.0);
    let g = 2u32;
    let seed = [1i64, 1]; // perp shadow 0.382; a_2 = 2 -> 0.764, outside band
    let x = q(seed[0] as f64 + lam * seed[1] as f64);
    let rep = pull_query::<i64>(&[x], g, &spec).unwrap();
    assert!(rep.accepted >= 1, "report {:?}", rep);
    let (a_g, _) = lambda_inv_coeffs(g);
    // expected physical position: exact dyadic evaluation of the descriptor
    // rows on the deflated lambda^0 coefficients a_g * seed[k].
    let mut acc: i128 = 0;
    for (k, &sv) in seed.iter().enumerate() {
        acc += spec.basis_par_t[0][k].as_i64_bits() as i128 * (a_g * sv as i128);
    }
    let expected = Q32::from_bits(acc as u64);
    let mut found = false;
    for idx in 0..neighbor_count(2) {
        let (v, _) = pull_query_candidate(&[x], delta_word(idx, 2), g, &spec);
        if let Verdict::Accepted { phys } = v {
            if phys[0] == expected {
                found = true;
            }
        }
    }
    assert!(
        found,
        "accepted candidate must reproduce the exact deflated position"
    );
}

#[test]
fn boundary_refusal_gap_zero() {
    let lam = (1.0 + 5f64.sqrt()) / 2.0;
    let spec = phi_spec(0.05, 0.0);
    let g = 0u32; // a_0 = 1: shadow of (1,0) is exactly the radius
    let seed = [1i64, 0];
    let x = q(seed[0] as f64 + lam * seed[1] as f64);
    let mut saw_gap0 = false;
    for idx in 0..neighbor_count(2) {
        let (v, _) = pull_query_candidate(&[x], delta_word(idx, 2), g, &spec);
        if let Verdict::BoundaryUncertain {
            gap_sq,
            inside,
            norm_sq,
            radius_sq,
        } = v
        {
            assert!(inside);
            assert_eq!(norm_sq, radius_sq);
            if gap_sq == Q32::ZERO {
                saw_gap0 = true;
            }
        }
    }
    assert!(
        saw_gap0,
        "shadow on the radius must be refused with exact gap 0"
    );
}

#[test]
fn refuse_band_carries_exact_gap() {
    let lam = (1.0 + 5f64.sqrt()) / 2.0;
    let spec = phi_spec(0.05, -0.02); // shadow norm 0.98: inside band
    let g = 0u32;
    let seed = [1i64, 0];
    let x = q(seed[0] as f64 + lam * seed[1] as f64);
    let mut saw = false;
    for idx in 0..neighbor_count(2) {
        let (v, _) = pull_query_candidate(&[x], delta_word(idx, 2), g, &spec);
        if let Verdict::BoundaryUncertain {
            gap_sq,
            inside,
            norm_sq,
            radius_sq,
        } = v
        {
            if inside && norm_sq.cmp_signed(&radius_sq) == core::cmp::Ordering::Less {
                assert_eq!(gap_sq, radius_sq.checked_sub(norm_sq).unwrap());
                assert!(gap_sq != Q32::ZERO);
                saw = true;
            }
        }
    }
    assert!(
        saw,
        "near-boundary shadow must be refused with nonzero exact gap"
    );
}

#[test]
fn outside_band_rejects() {
    let lam = (1.0 + 5f64.sqrt()) / 2.0;
    let spec = phi_spec(0.05, 0.0);
    let g = 0u32;
    let seed = [2i64, 1]; // perp = 2 - 1/phi = 1.382 > 1.05, lift residual <= 1
    let x = q(seed[0] as f64 + lam * seed[1] as f64);
    let s = 1.0 + lam * lam;
    let lift0 = (seed[0] as f64 + lam * seed[1] as f64) / s;
    let lift1 = lam * (seed[0] as f64 + lam * seed[1] as f64) / s;
    let d0 = seed[0] - lift0.round() as i64;
    let d1 = seed[1] - lift1.round() as i64;
    assert!(d0.abs() <= 1 && d1.abs() <= 1);
    let w = pack_delta(&[d0 as i32, d1 as i32]);
    let (v, _) = pull_query_candidate(&[x], w, g, &spec);
    assert_eq!(v, Verdict::Rejected);
}

#[test]
fn deep_deflate_overflow_is_typed_with_depth() {
    // Deflating the O(1) lift (1,0): lambda^-g = ((-1)^g F_{g+1}, ...), so
    // the walk reaches F_{g+1} — one Fibonacci index AHEAD of inflation
    // (lambda^g reaches F_g). AUDIT-M4 E1 measured inflate wrap at 47/93;
    // deflate-from-unit therefore stops typed at depth 45 (i32) / 91 (i64):
    // the last fitting depths are 45/91, wrap steps 46/92. Direction matters.
    let spec = phi_spec(0.05, 0.0);
    let (v, _) = inverse_pull::pull::pull_from_lattice::<i32>(&[1, 0], 0, 60, &spec);
    assert_eq!(v, Verdict::DepthOverflow { depth: 45 });
    let (v, _) = inverse_pull::pull::pull_from_lattice::<i64>(&[1, 0], 0, 120, &spec);
    assert_eq!(v, Verdict::DepthOverflow { depth: 91 });
    // lattice coordinate beyond i32: typed stop at construction.
    let (v, _) = inverse_pull::pull::pull_from_lattice::<i32>(&[1i64 << 40, 0], 0, 2, &spec);
    assert_eq!(v, Verdict::DepthOverflow { depth: 0 });
}

#[test]
fn lift_overflow_typed() {
    let mut spec = phi_spec(0.05, 0.0);
    spec.basis_par_t[0][0] = q(1e6);
    spec.basis_par_t[0][1] = q(1e6);
    let x = q(1e6);
    let rep = pull_query::<i64>(&[x], 2, &spec).unwrap();
    assert_eq!(rep.q32_overflow, rep.candidates);
    assert_eq!(rep.accepted, 0);
}

#[test]
fn bad_specs_are_typed() {
    assert!(AlgebraSpec::new(2, 2, &[2, 1]).is_err());
    let alg = AlgebraSpec::new(7, 2, &[1, 1]).unwrap();
    let mut spec = phi_spec(0.05, 0.0);
    spec.alg = alg;
    assert!(spec.validate().is_err());
    let mut spec2 = phi_spec(0.05, 0.0);
    spec2.margin = q(2.0);
    assert!(spec2.validate().is_err());
}
