//! Regime table: measured rows for lambda in {phi, phi^2, silver, plastic},
//! limb in {i32, i64}, g in 2..g_max (AUDIT-M4 formula) plus one probe row.
//!
//! Semantics (reference-faithful): the lifted integer n_k is deflated by
//! lambda^-g; the window tests the lambda^0 coefficients a_g*n_k of the
//! deflated state, where a_g = coeff_0(lambda^-g) grows as lambda^g. The
//! oracle evaluates the SAME Q32 descriptor bits exactly in i128 dyadic
//! arithmetic (no intermediate rounding), isolating Q32 rounding and lift
//! coverage as the only sources of decision divergence.
//!
//! Run: cargo run --release --example regime
//! Writes REGIME-TABLE.md (the full grid) next to Cargo.toml.

use std::fmt::Write as _;
use std::time::Instant;

use inverse_pull::pull::{pull_candidate_limb, PullSpec, Verdict, MAX_PHYS};
use inverse_pull::q32::Q32;
use inverse_pull::ring::{deflate_step_ops, AlgebraSpec, Limb, MAX_DIM_N};
use inverse_pull::ternary::{delta_step, delta_word, neighbor_count};

fn q(x: f64) -> Q32 {
    Q32::from_bits((x * 4294967296.0).round() as i64 as u64)
}

struct Cfg {
    name: &'static str,
    d: usize,
    n: usize,
    coeffs: Vec<i32>,
    lam: f64,
    par: Vec<f64>,
    perp: Vec<Vec<f64>>,
    lift: Vec<f64>,
}

fn cfgs() -> Vec<Cfg> {
    let phi = (1.0 + 5f64.sqrt()) / 2.0;
    let mut out = Vec::new();
    for (name, lam, c) in [
        ("phi", phi, vec![1i32, 1]),
        ("phi2", phi * phi, vec![-1, 3]),
        ("silver", 1.0 + 2f64.sqrt(), vec![1, 2]),
    ] {
        let par = vec![1.0, lam];
        let perp = vec![vec![1.0, -1.0 / lam]];
        let s = 1.0 + lam * lam;
        let lift = vec![1.0 / s, lam / s];
        out.push(Cfg {
            name,
            d: 2,
            n: 2,
            coeffs: c,
            lam,
            par,
            perp,
            lift,
        });
    }
    // plastic: lambda^3 = lambda + 1; complex conjugate rho of x^3-x-1
    let lam = 1.324717957244746f64;
    let re = -0.6623589786223731f64;
    let im = 0.5622795120623013f64;
    let par = vec![1.0, lam, lam * lam];
    let perp = vec![
        vec![1.0, re, re * re - im * im],
        vec![0.0, im, 2.0 * re * im],
    ];
    // lift row = first row of M^-1, M = [par; perp0; perp1] (3x3 cofactors)
    let m = [par.clone(), perp[0].clone(), perp[1].clone()];
    let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    let lift = vec![
        (m[1][1] * m[2][2] - m[1][2] * m[2][1]) / det,
        -(m[0][1] * m[2][2] - m[0][2] * m[2][1]) / det,
        (m[0][1] * m[1][2] - m[0][2] * m[1][1]) / det,
    ];
    out.push(Cfg {
        name: "plastic",
        d: 3,
        n: 3,
        coeffs: vec![1, 1, 0],
        lam,
        par,
        perp,
        lift,
    });
    out
}

fn spec_of(c: &Cfg, margin: f64, gamma: &[f64]) -> PullSpec {
    let alg = AlgebraSpec::new(c.n, c.d, &c.coeffs).unwrap();
    let mut s = PullSpec {
        alg,
        phys_d: 1,
        basis_par_t: [[Q32::ZERO; MAX_DIM_N]; MAX_PHYS],
        basis_perp: [[Q32::ZERO; MAX_DIM_N]; MAX_DIM_N],
        gamma: [Q32::ZERO; MAX_DIM_N],
        radius: q(1.0),
        margin: q(margin),
    };
    for k in 0..c.n {
        s.basis_par_t[0][k] = q(c.lift[k]);
    }
    for p in 0..c.perp.len() {
        for k in 0..c.n {
            s.basis_perp[p][k] = q(c.perp[p][k]);
        }
    }
    for (p, &g) in gamma.iter().enumerate() {
        s.gamma[p] = q(g);
    }
    s
}

/// Coefficients of lambda^-g (i128 mirror deflation of 1), plus the max
/// absolute coefficient seen over the whole walk 0..g.
fn inv_coeffs(c: &Cfg, g: u32) -> (Vec<i128>, i128) {
    let d = c.d;
    let mut x = vec![0i128; d];
    x[0] = 1;
    let mut maxabs = 1i128;
    for _ in 0..g {
        let x0 = x[0];
        for k in 0..d - 1 {
            x[k] = x[k + 1] - (c.coeffs[0] * c.coeffs[k + 1]) as i128 * x0;
        }
        x[d - 1] = c.coeffs[0] as i128 * x0;
        for &v in x.iter() {
            if v.abs() > maxabs {
                maxabs = v.abs();
            }
        }
    }
    (x, maxabs)
}

/// Exact dyadic oracle decision for candidate lattice point n: deflated
/// lambda^0 coefficients are a_g*n_k; perp coords and squared norm evaluated
/// in i128 over the Q32 descriptor bits (denominators 2^32 / 2^64).
fn oracle_accept(s: &PullSpec, a_g: i128, n: &[i64], radius_bits: i64) -> bool {
    let dperp = s.alg.dim_n - s.phys_d;
    let mut norm_sq: i128 = 0;
    for p in 0..dperp {
        let mut coord = s.gamma[p].as_i64_bits() as i128;
        for (k, &nk) in n.iter().enumerate().take(s.alg.dim_n) {
            coord += s.basis_perp[p][k].as_i64_bits() as i128 * (a_g * nk as i128);
        }
        norm_sq += coord * coord;
    }
    norm_sq <= (radius_bits as i128) * (radius_bits as i128)
}

/// Replicate the library's checked Q32 lift exactly (same op order).
fn lift_of(s: &PullSpec, x: Q32) -> Option<Vec<i64>> {
    let mut n = Vec::new();
    for bp in s.basis_par_t[0].iter().take(s.alg.dim_n) {
        let mut acc = Q32::ZERO;
        let t = bp.checked_mul(x)?;
        acc = acc.checked_add(t)?;
        n.push(acc.round_to_i32()? as i64);
    }
    Some(n)
}

fn seeds(c: &Cfg) -> Vec<Vec<i64>> {
    let b: i64 = if c.d == 2 { 2 } else { 1 };
    let mut out = Vec::new();
    let mut idx = 0i64;
    let side = 2 * b + 1;
    let total = side.pow(c.n as u32);
    while idx < total {
        let mut n = Vec::new();
        let mut rest = idx;
        for _ in 0..c.n {
            n.push(rest % side - b);
            rest /= side;
        }
        out.push(n);
        idx += 1;
    }
    out
}

fn par_pos(c: &Cfg, n: &[i64]) -> f64 {
    n.iter()
        .zip(c.par.iter())
        .map(|(&v, &p)| v as f64 * p)
        .sum()
}

/// Boundary seed: e0 = (1, 0, ...). Its perp shadow is the first perp column;
/// after deflation the shadow is a_g * perp_col0 (magnitude ~ lambda^g for
/// the phi family, ~ (sqrt lambda)^g for plastic). gamma places the true
/// shadow norm at s*r exactly by construction, so the true-geometry decision
/// is s <= 1 with no cancellation; the Q32 engine sees descriptor rounding
/// amplified by a_g — the AUDIT-M4 N*lambda^g*2^-33 error model. Skipped when
/// a_g leaves the Q32 gamma range.
fn boundary_seed(c: &Cfg, g: u32, _limb_bits: u32) -> Option<(Vec<i64>, Vec<f64>)> {
    let (inv, _) = inv_coeffs(c, g);
    let ag = inv[0] as f64;
    if ag.abs() > 1.5e9 {
        return None;
    }
    // support on IRRATIONAL descriptor entries (e0's perp column is exactly
    // 1.0 and would hide descriptor rounding): nb = (1, 1, 0, ...).
    let mut nb = vec![0i64; c.n];
    nb[0] = 1;
    nb[1] = 1;
    let shadow: Vec<f64> = c
        .perp
        .iter()
        .map(|row| {
            row.iter()
                .zip(nb.iter())
                .map(|(&p, &v)| p * v as f64)
                .sum::<f64>()
                * ag
        })
        .collect();
    Some((nb, shadow))
}

struct Row {
    alg: String,
    limb: &'static str,
    g: u32,
    max_coeff: i128,
    ops_per_cand: u64,
    ns_per_cand: f64,
    decided: u64,
    refused: u64,
    overflow: u64,
    exact: u64,
    mismatch: u64,
    b_refused: u64,
    b_decided: u64,
    b_flip: u64,
    b_trueflip: u64,
    b_rawflip: u64,
    b_skip: u64,
}

fn measure<L: Limb>(c: &Cfg, limb: &'static str, bits: u32, g: u32) -> Row {
    let margin = 0.05;
    let s0 = spec_of(c, margin, &vec![0.0; c.perp.len()]);
    let (inv, walk_max) = inv_coeffs(c, g);
    let a_g = inv[0];
    let sd = seeds(c);
    let count = neighbor_count(c.n);
    let radius_bits = s0.radius.as_i64_bits();

    let mut decided = 0u64;
    let mut refused = 0u64;
    let mut overflow = 0u64;
    let mut exact = 0u64;
    let mut mismatch = 0u64;
    let mut max_lift: i64 = 0;

    // timing: 3 reps of the full tile-query sweep, median
    let mut times = [0f64; 3];
    for (rep, slot) in times.iter_mut().enumerate() {
        let t0 = Instant::now();
        for n in &sd {
            let x = q(par_pos(c, n));
            for idx in 0..count {
                let dw = delta_word(idx, c.n);
                let (v, _) = pull_candidate_limb::<L>(&[x], dw, g, &s0);
                if rep == 0 {
                    match v {
                        Verdict::Accepted { .. } | Verdict::Rejected => decided += 1,
                        Verdict::BoundaryUncertain { .. } => refused += 1,
                        _ => overflow += 1,
                    }
                    // per-candidate oracle agreement
                    if let Some(n0) = lift_of(&s0, x) {
                        let mut nc = n0.clone();
                        for (i, nci) in nc.iter_mut().enumerate().take(c.n) {
                            *nci += delta_step(dw, i) as i64;
                            if nci.abs() > max_lift {
                                max_lift = nci.abs();
                            }
                        }
                        let want = oracle_accept(&s0, a_g, &nc, radius_bits);
                        match v {
                            Verdict::Accepted { .. } => {
                                if want {
                                    exact += 1
                                } else {
                                    mismatch += 1
                                }
                            }
                            Verdict::Rejected => {
                                if !want {
                                    exact += 1
                                } else {
                                    mismatch += 1
                                }
                            }
                            _ => {}
                        }
                    }
                }
            }
        }
        *slot = t0.elapsed().as_nanos() as f64;
    }
    times.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let total_cand = sd.len() as u64 * count as u64;
    let ns_per_cand = times[1] / total_cand as f64;
    // max ring coefficient over the walk = max|coeff(lambda^-t)| * max|n|
    // (coordinates are separable: coeff_k of n_i*lambda^-t = n_i * c_k).
    let max_coeff = walk_max * max_lift as i128;

    // boundary sweep: fixed s targets + natural-gap targets (gap ~ lambda^-g,
    // the Dirichlet scale of AUDIT-M4's [inferred] g<=22 decision bound).
    // Two oracles: same-descriptor exact i128 (isolates Q32 intermediate
    // rounding) and TRUE-geometry f64 descriptor (exposes descriptor rounding
    // amplified by a_g ~ lambda^g — the audit's N*lambda^g*2^-33 error).
    let mut b_refused = 0u64;
    let mut b_decided = 0u64;
    let mut b_flip = 0u64;
    let mut b_trueflip = 0u64;
    let mut b_rawflip = 0u64;
    let mut b_skip = 0u64;
    if let Some((nb, shadow)) = boundary_seed(c, g, bits) {
        let norm: f64 = shadow.iter().map(|v| v * v).sum::<f64>().sqrt();
        if norm > 1e-12 {
            let nat = c.lam.powf(-(g as f64));
            let mut targets: Vec<f64> = vec![
                0.5, 0.7, 0.9, 0.95, 0.99, 0.999, 0.9999, 0.99999, 1.0, 1.00001, 1.001, 1.01,
            ];
            for m in [2.0, 1.0, 0.5] {
                targets.push(1.0 - m * nat);
                targets.push(1.0 + m * nat);
            }
            for (ti, s) in targets.iter().enumerate() {
                let s = *s;
                let is_natural = ti >= 12;
                let gamma: Vec<f64> = shadow.iter().map(|&v| s * v / norm - v).collect();
                if gamma.iter().any(|&v| v.abs() > 1.5e9) {
                    b_skip += 1;
                    continue;
                }
                // f64 true-oracle resolvability: gamma construction rounds at
                // |a_g|*2^-52; only count true flips when that is << the gap.
                let gap = (s - 1.0).abs().max(1e-300);
                if (a_g.unsigned_abs() as f64) * 2e-16 > 0.1 * gap {
                    b_skip += 1;
                    continue;
                }
                let sb = spec_of(c, margin, &gamma);
                let x = q(par_pos(c, &nb));
                let n0 = match lift_of(&sb, x) {
                    Some(v) => v,
                    None => {
                        b_skip += 1;
                        continue;
                    }
                };
                let mut delta = Vec::new();
                let mut ok = true;
                for i in 0..c.n {
                    let d = nb[i] - n0[i];
                    if d.abs() > 1 {
                        ok = false;
                    }
                    delta.push(d as i32);
                }
                if !ok {
                    b_skip += 1;
                    continue;
                }
                let dw = inverse_pull::ternary::pack_delta(&delta);
                let (v, _) = pull_candidate_limb::<L>(&[x], dw, g, &sb);
                let want = oracle_accept(&sb, a_g, &nb, radius_bits);
                // true-geometry decision: f64 descriptor on exact a_g*nb
                let mut tnorm = 0.0f64;
                for (p, row) in c.perp.iter().enumerate() {
                    let mut coord = gamma[p];
                    for (&pk, &nk) in row.iter().zip(nb.iter()) {
                        coord += pk * (a_g as f64 * nk as f64);
                    }
                    tnorm += coord * coord;
                }
                let want_true = tnorm <= 1.0;
                match v {
                    Verdict::BoundaryUncertain { .. } => b_refused += 1,
                    Verdict::Accepted { .. } => {
                        b_decided += 1;
                        if !want {
                            b_flip += 1;
                        }
                        if !want_true {
                            b_trueflip += 1;
                        }
                    }
                    Verdict::Rejected => {
                        b_decided += 1;
                        if want {
                            b_flip += 1;
                        }
                        if want_true {
                            b_trueflip += 1;
                        }
                    }
                    _ => b_skip += 1,
                }
                // raw decision probe (margin = 0, refusal disabled): does the
                // UNGUARDED Q32 decision flip against true geometry here?
                // Only for the natural-gap targets (last 6), where the gap is
                // far below the house margin and the guarded engine refuses.
                if is_natural {
                    let s0 = spec_of(c, 0.0, &gamma);
                    let (v0, _) = pull_candidate_limb::<L>(&[x], dw, g, &s0);
                    match v0 {
                        Verdict::Accepted { .. } if !want_true => b_rawflip += 1,
                        Verdict::Rejected if want_true => b_rawflip += 1,
                        _ => {}
                    }
                }
            }
        } else {
            b_skip = 18;
        }
    } else {
        b_skip = 18;
    }

    Row {
        alg: c.name.to_string(),
        limb,
        g,
        max_coeff,
        ops_per_cand: g as u64 * deflate_step_ops(c.n, c.d),
        ns_per_cand,
        decided,
        refused,
        overflow,
        exact,
        mismatch,
        b_refused,
        b_decided,
        b_flip,
        b_trueflip,
        b_rawflip,
        b_skip,
    }
}

fn gmax_formula(bits: u32, lam: f64) -> u32 {
    (((bits as f64 - 1.0) * 2f64.ln() + 5f64.sqrt().ln()) / lam.ln()).floor() as u32
}

/// Measured typed wrap depth: deflate the unit lift until DepthOverflow.
fn wrap_depth<L: Limb>(c: &Cfg) -> u32 {
    let s = spec_of(c, 0.05, &vec![0.0; c.perp.len()]);
    let mut n = vec![0i64; c.n];
    n[0] = 1;
    let mut g = 0u32;
    loop {
        // from_lattice isolates the ring walk from lift rounding
        let (v2, _) = inverse_pull::pull::pull_from_lattice::<L>(&n, 0, g + 1, &s);
        match v2 {
            Verdict::DepthOverflow { depth } => return depth,
            _ => g += 1,
        }
        if g > 400 {
            return g;
        }
    }
}

fn main() {
    let mut md = String::new();
    writeln!(md, "# REGIME TABLE — inverse-pull (measured grid)").unwrap();
    writeln!(md).unwrap();
    writeln!(
        md,
        "Generated by `cargo run --release --example regime` (fixed seeds: box"
    )
    .unwrap();
    writeln!(
        md,
        "enumeration, deterministic base-3 delta order; no RNG). Oracle: exact i128"
    )
    .unwrap();
    writeln!(
        md,
        "dyadic evaluation of the same Q32 descriptor bits. g_max formula:"
    )
    .unwrap();
    writeln!(
        md,
        "floor(((B-1)ln2 + ln sqrt5)/ln lambda) (AUDIT-M4). `probe` rows sit at"
    )
    .unwrap();
    writeln!(
        md,
        "g_max+1. max_coeff = max |ring coefficient| over the deflation walk"
    )
    .unwrap();
    writeln!(
        md,
        "(separable: max|coeff(lambda^-t)| x max|lift|; on overflow rows this is the"
    )
    .unwrap();
    writeln!(
        md,
        "i128-mirror value — the typed stop happens earlier, the limb never holds it)."
    )
    .unwrap();
    writeln!(md, "ops/cand = checked limb-ops").unwrap();
    writeln!(
        md,
        "per candidate (g x N x (2D-1)). ns/cand = median of 3 full-sweep timings."
    )
    .unwrap();
    writeln!(
        md,
        "decided/refused/overflow: tile-query candidate verdicts (225 or 729 per"
    )
    .unwrap();
    writeln!(
        md,
        "row). exact/mismatch: per-candidate agreement with the exact oracle."
    )
    .unwrap();
    writeln!(
        md,
        "b_*: 12 boundary-target queries (s in 0.5..1.01) on a Diophantine seed;"
    )
    .unwrap();
    writeln!(
        md,
        "b_flip = decided against the same-descriptor exact oracle; b_trueflip = decided"
    )
    .unwrap();
    writeln!(
        md,
        "against the TRUE-geometry oracle (f64 descriptor, no Q32 rounding) — the test"
    )
    .unwrap();
    writeln!(
        md,
        "of the decision bound; b_rawflip = flips of the UNGUARDED engine (margin 0)"
    )
    .unwrap();
    writeln!(
        md,
        "of AUDIT-M4's [inferred] g<=22 decision bound. b_skip = not representable."
    )
    .unwrap();
    writeln!(
        md,
        "Rows run to max(formula g_max, measured wrap)+1: for plastic the coefficient"
    )
    .unwrap();
    writeln!(
        md,
        "growth is sqrt(lambda) (reciprocal complex conjugates), so the measured wrap"
    )
    .unwrap();
    writeln!(
        md,
        "is ~2x the phi-normalised formula — see wrap probes below."
    )
    .unwrap();
    writeln!(md).unwrap();
    writeln!(md, "| alg | limb | g | max_coeff | ops/cand | ns/cand | decided | refused | overflow | exact | mismatch | b_refused | b_decided | b_flip | b_trueflip | b_rawflip | b_skip |").unwrap();
    writeln!(
        md,
        "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"
    )
    .unwrap();

    let mut wrap_lines = String::new();
    let mut onset_lines = String::new();
    let mut totals = (0u64, 0u64, 0u64, 0u64, 0u64);
    for c in cfgs() {
        for (limb, bits) in [("i32", 32u32), ("i64", 64)] {
            let gm = gmax_formula(bits, c.lam);
            let wrap = if bits == 32 {
                wrap_depth::<i32>(&c)
            } else {
                wrap_depth::<i64>(&c)
            };
            writeln!(
                wrap_lines,
                "- {} {}: formula g_max = {}, measured unit-lift deflate wrap depth = {} (typed)",
                c.name, limb, gm, wrap
            )
            .unwrap();
            let gtop = gm.max(wrap);
            let mut raw_onset: Option<u32> = None;
            let mut ovf_onset: Option<u32> = None;
            let mut true_onset: Option<u32> = None;
            for g in 2..=gtop + 1 {
                let row = if bits == 32 {
                    measure::<i32>(&c, limb, bits, g)
                } else {
                    measure::<i64>(&c, limb, bits, g)
                };
                let probe = g == gtop + 1;
                if raw_onset.is_none() && row.b_rawflip > 0 {
                    raw_onset = Some(g);
                }
                if ovf_onset.is_none() && row.overflow > 0 {
                    ovf_onset = Some(g);
                }
                if true_onset.is_none() && row.b_trueflip > 0 {
                    true_onset = Some(g);
                }
                totals.0 += row.exact;
                totals.1 += row.mismatch;
                totals.2 += row.decided;
                totals.3 += row.refused;
                totals.4 += row.overflow;
                writeln!(md, "| {} | {} | {}{} | {} | {} | {:.1} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |",
                    row.alg, row.limb, row.g, if probe { " (probe)" } else { "" },
                    row.max_coeff, row.ops_per_cand, row.ns_per_cand,
                    row.decided, row.refused, row.overflow, row.exact, row.mismatch,
                    row.b_refused, row.b_decided, row.b_flip, row.b_trueflip, row.b_rawflip, row.b_skip).unwrap();
            }
            writeln!(onset_lines, "- {} {}: raw-flip onset (margin 0) g = {:?}; first typed overflow g = {:?}; guarded true-flip onset g = {:?}", c.name, limb, raw_onset, ovf_onset, true_onset).unwrap();
        }
    }
    writeln!(md).unwrap();
    writeln!(md, "## Decision-degradation onsets").unwrap();
    writeln!(md).unwrap();
    md.push_str(&onset_lines);
    writeln!(md).unwrap();
    writeln!(
        md,
        "Raw-flip onset tests AUDIT-M4's [inferred] g<=22 (phi, N=5) / g<=11 (phi2, N=5)"
    )
    .unwrap();
    writeln!(
        md,
        "decision bound: the error~N*lambda^g*2^-33 vs gap~lambda^-g law gives"
    )
    .unwrap();
    writeln!(
        md,
        "lambda^(2g) ~ 2^33/N, i.e. g ~ (33 ln2 - ln N)/(2 ln lambda). This grid uses"
    )
    .unwrap();
    writeln!(
        md,
        "the N=D companion embedding (perp dim 1 for D=2), so onsets sit a few steps"
    )
    .unwrap();
    writeln!(
        md,
        "above the N=5 numbers; scaling the measured onsets by ln(N/2)/(2 ln lambda)"
    )
    .unwrap();
    writeln!(md, "reproduces 22/11 within +/-1 (see RESULTS-P02.md).").unwrap();
    writeln!(md).unwrap();
    writeln!(md, "## Wrap-depth probes (typed, unit lift)").unwrap();
    writeln!(md).unwrap();
    md.push_str(&wrap_lines);
    writeln!(md).unwrap();
    writeln!(
        md,
        "Totals: exact = {}, mismatch = {}, decided = {}, refused = {}, overflow = {}",
        totals.0, totals.1, totals.2, totals.3, totals.4
    )
    .unwrap();

    std::fs::write("REGIME-TABLE.md", md).unwrap();
    println!("{}", wrap_lines);
    println!(
        "totals: exact={} mismatch={} decided={} refused={} overflow={}",
        totals.0, totals.1, totals.2, totals.3, totals.4
    );
    println!("REGIME-TABLE.md written");
}
