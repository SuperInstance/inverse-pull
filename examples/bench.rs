//! Crossover bench: inverse-pull vs naive inflate-and-filter at matched
//! answers, three ways:
//! * pull: 3^N ternary neighbors, checked deflation per candidate, O(1) state;
//! * naive-box: per query, enumerate the FULL preimage box of radius
//!   R = ceil(lambda^g) (capped at 32 for feasibility; analytic uncapped count
//!   reported), deflate every point g steps in i128, exact window filter;
//! * naive-cached: the same box (R=3) deflated ONCE per g, amortized over
//!   Q=64 queries — the strongest honest naive baseline.
//!
//! Run: cargo run --release --example bench  (writes BENCH.md)

use std::fmt::Write as _;
use std::time::Instant;

use inverse_pull::pull::{pull_candidate_limb, PullSpec, Verdict, MAX_PHYS};
use inverse_pull::q32::Q32;
use inverse_pull::ring::{AlgebraSpec, MAX_DIM_N};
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
        ("plastic", 1.324717957244746, vec![1, 1, 0]),
    ] {
        if c.len() == 2 {
            let par = vec![1.0, lam];
            let perp = vec![vec![1.0, -1.0 / lam]];
            let s = 1.0 + lam * lam;
            out.push(Cfg {
                name,
                d: 2,
                n: 2,
                coeffs: c,
                lam,
                par,
                perp,
                lift: vec![1.0 / s, lam / s],
            });
        } else {
            let re = -0.6623589786223731f64;
            let im = 0.5622795120623013f64;
            let par = vec![1.0, lam, lam * lam];
            let perp = vec![
                vec![1.0, re, re * re - im * im],
                vec![0.0, im, 2.0 * re * im],
            ];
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
                name,
                d: 3,
                n: 3,
                coeffs: c,
                lam,
                par,
                perp,
                lift,
            });
        }
    }
    out
}

fn spec_of(c: &Cfg) -> PullSpec {
    let alg = AlgebraSpec::new(c.n, c.d, &c.coeffs).unwrap();
    let mut s = PullSpec {
        alg,
        phys_d: 1,
        basis_par_t: [[Q32::ZERO; MAX_DIM_N]; MAX_PHYS],
        basis_perp: [[Q32::ZERO; MAX_DIM_N]; MAX_DIM_N],
        gamma: [Q32::ZERO; MAX_DIM_N],
        radius: q(1.0),
        margin: q(0.05),
    };
    for k in 0..c.n {
        s.basis_par_t[0][k] = q(c.lift[k]);
    }
    for (p, row) in c.perp.iter().enumerate() {
        for (k, &v) in row.iter().enumerate() {
            s.basis_perp[p][k] = q(v);
        }
    }
    s
}

/// Independent i128 deflation walk (the naive engine's actual work).
fn deflate_walk_i128(c: &Cfg, n: &[i64], g: u32) -> Vec<i64> {
    let d = c.d;
    let mut st: Vec<Vec<i128>> = n
        .iter()
        .map(|&v| {
            let mut a = vec![0i128; d];
            a[0] = v as i128;
            a
        })
        .collect();
    for _ in 0..g {
        for coord in st.iter_mut() {
            let x0 = coord[0];
            for k in 0..d - 1 {
                coord[k] = coord[k + 1] - (c.coeffs[0] * c.coeffs[k + 1]) as i128 * x0;
            }
            coord[d - 1] = c.coeffs[0] as i128 * x0;
        }
    }
    st.iter().map(|coord| coord[0] as i64).collect()
}

fn oracle_accept(s: &PullSpec, a_g: i128, n: &[i64]) -> bool {
    let dperp = s.alg.dim_n - s.phys_d;
    let mut norm_sq: i128 = 0;
    for p in 0..dperp {
        let mut coord = s.gamma[p].as_i64_bits() as i128;
        for (k, &nk) in n.iter().enumerate().take(s.alg.dim_n) {
            coord += s.basis_perp[p][k].as_i64_bits() as i128 * (a_g * nk as i128);
        }
        norm_sq += coord * coord;
    }
    let r = s.radius.as_i64_bits() as i128;
    norm_sq <= r * r
}

fn lift_of(s: &PullSpec, x: Q32) -> Option<Vec<i64>> {
    let mut n = Vec::new();
    for bp in s.basis_par_t[0].iter().take(s.alg.dim_n) {
        let t = bp.checked_mul(x)?;
        let acc = Q32::ZERO.checked_add(t)?;
        n.push(acc.round_to_i32()? as i64);
    }
    Some(n)
}

fn box_points(c: &Cfg, center: &[i64], r: i64) -> Vec<Vec<i64>> {
    let side = 2 * r + 1;
    let total = side.pow(c.n as u32);
    let mut out = Vec::with_capacity(total as usize);
    for idx in 0..total {
        let mut n = Vec::new();
        let mut rest = idx;
        for _ in 0..c.n {
            n.push(rest % side - r);
            rest /= side;
        }
        let shifted: Vec<i64> = n
            .iter()
            .zip(center.iter())
            .map(|(&v, &ct)| v + ct)
            .collect();
        out.push(shifted);
    }
    out
}

fn seeds(c: &Cfg) -> Vec<Vec<i64>> {
    box_points(c, &vec![0; c.n], 2)
}

fn par_pos(c: &Cfg, n: &[i64]) -> f64 {
    n.iter()
        .zip(c.par.iter())
        .map(|(&v, &p)| v as f64 * p)
        .sum()
}

fn main() {
    let qs = 64usize;
    let r_cap: i64 = 32; // D=2; D=3 capped at 16 below
    let mut md = String::new();
    writeln!(
        md,
        "# BENCH — inverse-pull vs naive inflate-and-filter (matched answers)"
    )
    .unwrap();
    writeln!(md).unwrap();
    writeln!(
        md,
        "Q = 64 queries from the seed box [-2,2]^N (fixed, deterministic). i64 limbs."
    )
    .unwrap();
    writeln!(
        md,
        "naive-box radius R = min(ceil(lambda^g), 32); uncapped count shown. naive-cached"
    )
    .unwrap();
    writeln!(
        md,
        "deflates the R=3 box once per g, amortized over Q. mem = peak ring-state bytes"
    )
    .unwrap();
    writeln!(
        md,
        "(pull: one N x D i64 register; naive-box: all box states materialised in i128)."
    )
    .unwrap();
    writeln!(
        md,
        "common_exact/mismatch: accept/reject agreement on the 3^N candidates both see."
    )
    .unwrap();
    writeln!(md).unwrap();
    writeln!(md, "| alg | g | pull ns/q | box ns/q | cached ns/q | ops pull/q | ops box/q | mem pull B | mem box B | mem ratio | R (uncapped) | common exact | mismatch | refused | overflow | box-only accepts |").unwrap();
    writeln!(
        md,
        "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"
    )
    .unwrap();

    for c in cfgs() {
        let s = spec_of(&c);
        let sd = seeds(&c);
        let queries: Vec<Q32> = sd
            .iter()
            .cycle()
            .take(qs)
            .map(|n| q(par_pos(&c, n)))
            .collect();
        let count = neighbor_count(c.n);
        let pull_mem = (c.n * c.d * 8) as u64;
        let mut crossover_cached: Option<u32> = None;
        let ggrid: Vec<u32> = if c.d == 2 {
            vec![2, 4, 6, 8, 10, 12, 16, 20, 22, 24, 28, 32, 40, 46]
        } else {
            vec![
                2, 4, 6, 8, 10, 12, 16, 20, 22, 24, 28, 32, 40, 46, 60, 90, 120, 150, 155, 160,
            ]
        };
        for g in ggrid {
            // pull
            let t0 = Instant::now();
            let mut pull_ops = 0u64;
            let mut pull_acc: Vec<Vec<u8>> = Vec::new(); // 0 acc, 1 rej, 2 refused, 3 overflow
            for x in &queries {
                let mut accs = Vec::new();
                for idx in 0..count {
                    let (v, ops) = pull_candidate_limb::<i64>(&[*x], delta_word(idx, c.n), g, &s);
                    pull_ops += ops;
                    accs.push(match v {
                        Verdict::Accepted { .. } => 0,
                        Verdict::Rejected => 1,
                        Verdict::BoundaryUncertain { .. } => 2,
                        _ => 3,
                    });
                }
                pull_acc.push(accs);
            }
            let pull_ns = t0.elapsed().as_nanos() as f64 / qs as f64;
            // naive-box per query
            let cap = if c.d == 2 { r_cap } else { 16 };
            let r = (c.lam.powf(g as f64).ceil() as i64).min(cap);
            let r_uncapped = c.lam.powf(g as f64).ceil() as i64;
            let t0 = Instant::now();
            let mut box_ops = 0u64;
            let mut common_exact = 0u64;
            let mut common_mismatch = 0u64;
            let mut common_refused = 0u64;
            let mut common_overflow = 0u64;
            let mut box_only = 0u64;
            let mut box_mem = 0u64;
            for (qi, x) in queries.iter().enumerate() {
                let n0 = lift_of(&s, *x).unwrap_or_else(|| vec![0; c.n]);
                let pts = box_points(&c, &n0, r);
                box_mem = box_mem.max((pts.len() * c.n * c.d * 16) as u64);
                let mut accepted = std::collections::HashSet::new();
                for n in &pts {
                    box_ops += g as u64 * (c.n * (2 * c.d - 1)) as u64;
                    let coeffs = deflate_walk_i128(&c, n, g);
                    box_ops += (c.n * (c.n - 1)) as u64; // perp projection ops
                    if oracle_accept(&s, 1, &coeffs) {
                        accepted.insert(n.clone());
                    }
                }
                // common candidates: the 3^N neighborhood
                for idx in 0..count {
                    let dw = delta_word(idx, c.n);
                    let mut nc = n0.clone();
                    for (i, v) in nc.iter_mut().enumerate().take(c.n) {
                        *v += delta_step(dw, i) as i64;
                    }
                    let want = accepted.contains(&nc);
                    match pull_acc[qi][idx as usize] {
                        0 if want => common_exact += 1,
                        1 if !want => common_exact += 1,
                        2 => common_refused += 1,
                        3 => common_overflow += 1,
                        _ => common_mismatch += 1,
                    }
                }
                // box-only accepts outside the neighborhood
                for n in &accepted {
                    let mut near = true;
                    for (i, &v) in n.iter().enumerate().take(c.n) {
                        if (v - n0[i]).abs() > 1 {
                            near = false;
                        }
                    }
                    if !near {
                        box_only += 1;
                    }
                }
            }
            let box_ns = t0.elapsed().as_nanos() as f64 / qs as f64;
            // naive-cached: R=3 box deflated once, amortized
            let t0 = Instant::now();
            let center = vec![0i64; c.n];
            let pts = box_points(&c, &center, 3);
            let cached: Vec<(Vec<i64>, bool)> = pts
                .iter()
                .map(|n| {
                    let coeffs = deflate_walk_i128(&c, n, g);
                    (n.clone(), oracle_accept(&s, 1, &coeffs))
                })
                .collect();
            let build_ns = t0.elapsed().as_nanos() as f64;
            let t0 = Instant::now();
            for x in &queries {
                let n0 = lift_of(&s, *x).unwrap_or_else(|| vec![0; c.n]);
                for idx in 0..count {
                    let dw = delta_word(idx, c.n);
                    let mut nc = n0.clone();
                    for (i, v) in nc.iter_mut().enumerate().take(c.n) {
                        *v += delta_step(dw, i) as i64;
                    }
                    let _ = cached.iter().find(|(n, _)| *n == nc).map(|(_, a)| *a);
                }
            }
            let cached_ns = (build_ns + t0.elapsed().as_nanos() as f64) / qs as f64;
            if crossover_cached.is_none() && pull_ns > cached_ns {
                crossover_cached = Some(g);
            }
            let mem_ratio = box_mem as f64 / pull_mem as f64;
            writeln!(md, "| {} | {} | {:.0} | {:.0} | {:.0} | {} | {} | {} | {} | {:.1} | {} ({}) | {} | {} | {} | {} | {} |",
                c.name, g, pull_ns, box_ns, cached_ns, pull_ops / qs as u64, box_ops / qs as u64,
                pull_mem, box_mem, mem_ratio, r, r_uncapped, common_exact, common_mismatch,
                common_refused, common_overflow, box_only).unwrap();
        }
        writeln!(md).unwrap();
        writeln!(
            md,
            "{}: pull per-query time first exceeds naive-cached at g = {:?} (Q=64).",
            c.name, crossover_cached
        )
        .unwrap();
        writeln!(md).unwrap();
    }
    writeln!(md, "## Scaling law (measured + analytic)").unwrap();
    writeln!(md).unwrap();
    writeln!(
        md,
        "Fixed-limb pull ops/candidate = g x N x (2D-1): LINEAR in g (measured above)."
    )
    .unwrap();
    writeln!(
        md,
        "The AUDIT-M4 Theta(g^2) law is the multi-limb continuation cost: staying exact"
    )
    .unwrap();
    writeln!(
        md,
        "past g_max needs limbs growing as g*log2(lambda) bits, so limb-ops per"
    )
    .unwrap();
    writeln!(
        md,
        "coefficient = sum_t (g-t)*log2(lambda)/32 = Theta(g^2). Analytic values"
    )
    .unwrap();
    writeln!(
        md,
        "(lambda=phi, per coefficient): g=100: 109.6; g=1000: 10858; g=10000: 1.08e6"
    )
    .unwrap();
    writeln!(
        md,
        "(AUDIT-M4 §3.1, reproduced). This engine REFUSES typed at g_max instead of"
    )
    .unwrap();
    writeln!(
        md,
        "paying that cost — the refusal is the honest alternative to silent wrap."
    )
    .unwrap();
    std::fs::write("BENCH.md", md).unwrap();
    println!("BENCH.md written");
}
