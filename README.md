# inverse-pull

`inverse-pull` answers a cut-and-project query: given a physical point, which
nearby tiles of a quasilattice cover it? A cut-and-project quasilattice is
built by lifting a higher-dimensional integer lattice, keeping the points
whose perpendicular shadow lands inside an acceptance window, and reading
the surviving points in physical space.

This crate does that query without inflating a generation tree. It lifts the
query into `Z^N`, enumerates the `3^N` immediate ternary neighbors, deflates
each neighbor `G` generations through the exact inverse companion (no
division, `|c0| = 1`), and tests the perpendicular shadow against the window
in checked Q32.32 arithmetic. Near the window boundary it returns a typed
refusal instead of a silent accept/reject flip.

`no_std` core, `#![forbid(unsafe_code)]`, zero third-party dependencies,
edition 2021, MSRV 1.70. `publish = false` at that session until root flipped it. Subsequently published on crates.io (max 0.1.1 at this prose correction). The Q32.32
type and the 2-bit trit packing are in-crate reimplementations of the
published `ternary-engine-q32` 0.1.0 conventions; there are no path
dependencies.

## What a caller gets

One candidate returns one of:

- `Accepted` — shadow inside the window and outside the refuse band; the
  physical position is the exact Q32 `E_parallel` coordinate.
- `Rejected` — shadow outside the window and outside the refuse band.
- `BoundaryUncertain` — shadow norm lies strictly inside
  `(radius - margin, radius + margin)`. The exact squared gap is returned as
  data. The engine refuses rather than guessing.
- `DepthOverflow` / `Q32Overflow` / `LiftOverflow` — a checked operation left
  the limb or Q32 range. Overflow is typed and carries the generation depth.
  Nothing wraps, saturates, or panics.

A full query enumerates all `3^N` neighbors (`N <= 6`) and reports the
counts.

## Example

```rust
use inverse_pull::pull::{pull_query, PullSpec, MAX_PHYS};
use inverse_pull::q32::Q32;
use inverse_pull::ring::{AlgebraSpec, MAX_DIM_N};

fn q(x: f64) -> Q32 {
    Q32::from_bits((x * 4294967296.0).round() as i64 as u64)
}

// Fibonacci / golden-ratio model set: N = 2, D = 2, lambda^2 = lambda + 1.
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
    margin: q(0.05),
};
spec.basis_par_t[0][0] = q(1.0 / s);
spec.basis_par_t[0][1] = q(lam / s);
spec.basis_perp[0][0] = q(1.0);
spec.basis_perp[0][1] = q(-1.0 / lam);

// Seed lattice point (1, 1) at generation 2. The golden test recovers it.
let x = q(1.0 + lam);
let report = pull_query::<i64>(&[x], 2, &spec).unwrap();
assert_eq!(report.candidates, 9); // 3^2 neighbors
assert!(report.accepted >= 1);
assert!(report.first_phys.is_some());
```

`f64` appears only while building the Q32 descriptor. The library itself has
no floating-point type.

## Measured agreement (two-number)

The headline is the all-trials fraction, with the decision-loop rate and the
typed exclusions printed beside it. Both numbers, or neither.

On the regime grid (`REGIME-TABLE.md`, 749 data rows) the harness ran
**403,893** candidate trials:

| count | fraction | meaning |
|---|---|---|
| exact agreement with the same-descriptor oracle | **139,361 / 403,893** | phenomenon rate over every trial the harness ran |
| mismatches among decided candidates | **0 / 139,361** | decision-loop rate: only the candidates the engine actually decided |
| typed boundary refusals | **780 / 403,893** | refused, not decided |
| typed overflow stops | **263,752 / 403,893** | ring wrap or Q32 range, not decided |

`139,361 + 780 + 263,752 = 403,893`. The oracle is an i128 dyadic evaluation
of the same Q32 descriptor bits. `0 / 139,361` is not an all-trials
reliability rate: most trials never reached a decision.

The bench common-candidate set (`BENCH.md`) ran **42,624** further trials:
exact **30,916 / 42,624**, mismatch **0 / 30,916** decided, refused
**487 / 42,624**, overflow **11,221 / 42,624**.

Across regime + bench: exact **170,277 / 446,517**, mismatch **0 / 170,277**
decided, refused **1,267 / 446,517**, overflow **274,973 / 446,517**. Every
divergence from the oracle is a typed refusal or a typed overflow.

Reproduce the grid with `cargo run --release --example regime` and the bench
with `cargo run --release --example bench`. Full asked-vs-measured notes:
[RESULTS.md](RESULTS.md) and [RESULTS-P02.md](RESULTS-P02.md).

## Regime table

Full measured grid: [REGIME-TABLE.md](REGIME-TABLE.md). `lambda` in
`{phi, phi^2, silver = 1+sqrt(2), plastic (D=3)}`, limb in `{i32, i64}`,
`g` from 2 through `max(formula g_max, measured wrap)+1`.

| lambda | limb | formula g_max | measured wrap (typed, unit-lift deflate) | raw-flip onset (margin 0) | guarded true-flip onset | first typed overflow |
|---|---|---|---|---|---|---|
| phi | i32 | 46 | **45** | 24 | 42 | 22 |
| phi | i64 | 92 | **91** | 24 | 42 | 22 |
| phi^2 | i32 | 23 | **22** | 12 | 21 | 10 |
| phi^2 | i64 | 46 | **45** | 12 | 21 | 10 |
| silver | i32 | 25 | **24** | 15 | never (to wrap) | 12 |
| silver | i64 | 50 | **49** | 15 | never (to wrap) | 12 |
| plastic | i32 | 79 | **155** | 54 | 143 | 68 |
| plastic | i64 | 158 | **312** | 54 | 143 | 68 |

- Wrap depths sit one step below the AUDIT-M4 formula for the phi-family
  because deflation from a unit lift reaches `F_{g+1}` (`lambda^{-g}`
  coefficients), one Fibonacci index ahead of inflation's `F_g`. The
  inflate-direction figures 46/92 are a different walk; the typed deflate
  stops measured here are 45/91.
- The formula is phi-normalised, not universal. Plastic's `lambda^{-g}`
  coefficients grow as `(sqrt(lambda))^g`, so the measured wrap is about
  twice the formula: 155/312 vs 79/158.
- The inferred `g <= 22` decision bound is confirmed in law on this grid.
  Raw Q32-vs-true-geometry flips begin where descriptor error
  `~ N * lambda^g * 2^{-33}` meets the natural gap `~ lambda^{-g}`. Measured
  onsets at the `N = D` companion embedding (perp dim 1): `g = 24` (phi),
  `g = 12` (phi^2). Scaling to `N = 5` gives 22.3 / 11.2, within ±1 of the
  audit's 22 / 11.
- The refusal band buys depth. With margin 0.05, would-be flips become typed
  `BoundaryUncertain`. Guarded true-flip onsets move to `g = 42` (phi),
  21 (phi^2), 143 (plastic); silver never flips while guarded. A fixed
  margin is valid only while `margin >> N * |a_g| * 2^{-33}`; at `g = 42`
  (phi) the 0.05 margin itself is breached. The 100% / 18.0% / 0% detection
  figures by distance-to-boundary are cited from AUDIT-M4 / E3, not
  remeasured as a rate of this crate.

## Crossover

O(1) memory, Theta(g) time on fixed limbs (Theta(g^2) to stay exact past
`g_max`), refusal near the boundary. Pull wins memory from `g = 2`
(98x phi, 250x plastic, growing to 8,450x / 71,874x at the box cap) and
beats per-query naive inflate-and-filter time at every measured `g`. Against
a cached oracle amortized over `Q = 64` queries, pull's per-query time
crosses at **g = 2 (phi)** and **g = 160 (plastic)**. Depth is never free.
The reference claim that `g = 10,000` costs the same as `g = 2` is refuted:
measured ops/candidate = `g * N * (2D - 1)`, linear. The Theta(g^2) limb-op
law is the multi-limb continuation cost past `g_max`; this engine declines
it by refusing typed at the wrap depth. See [BENCH.md](BENCH.md).

## What the reference got right

1. The inverse companion is exact and division-free. For
   `lambda^D = sum c_k lambda^k` with `c0 = ±1`:
   `x'_{D-1} = c0 * x0`, `x'_k = x_{k+1} - c0 * c_{k+1} * x0`.
   Measured: `deflate(inflate(x)) == x` exactly, **0 / 100,000** failures
   per limb width, `D` in `{2,3,4}`, `c0` both signs, both walk directions
   (`tests/props.rs`, seed `0x1F5EED02`).
2. O(1) register memory is real. One `N x D` stack array, no tree, no heap;
   the bench measures 32 B (phi) / 72 B (plastic) per live coordinate at
   every `g`.
3. The 2-bit trit packing plugs in unchanged. 16 trits/u32, codes
   `00/01/10 = 0/+1/-1`, `11` reserved. `3^6 = 729` deltas exhaustively
   round-trip (`tests/props.rs`).
4. Lift, neighbors, deflate, window is a sound pipeline on the candidates
   the engine decides. The all-trials figures are in the table above.

## What the reference got wrong

1. `wrapping_*` everywhere. Silent wrap at the limb bound is the E1 failure
   (step 47/93). Here every operation is checked; overflow is
   `Error::DepthOverflow { depth }` / `Verdict::DepthOverflow { depth }`.
2. "`g = 10,000` costs the same as `g = 2`." False: Theta(g) fixed-limb work
   measured, Theta(g^2) multi-limb. The engine refuses at `g_max`.
3. The silent boundary flip. `perp_norm_sq > max_sq -> false` with no
   uncertainty class ignores the audit's 0% detection for `s >= 0.7`. Here:
   typed `BoundaryUncertain` whenever the shadow norm lies strictly inside
   `(r - m, r + m)`.
4. "Only `3^N` neighbors can possibly cover `x_query`." True for the lift
   rounding residual, false for the full window preimage: the exhaustive box
   finds accepted points outside ±1 (up to 1.16M box-only accepts at plastic
   `g = 160`, R capped 16). Coverage is a lift claim, not a window claim.
5. The `g_max` formula as universal. Phi-normalised; plastic wraps at about
   twice the formula.
6. Q32 range is a regime too. Before ring wrap, the squared-norm test leaves
   Q32 (`|coord| >= 2^15.5`) and the integer scale leaves i32
   (`|a_g * n| >= 2^31`); both are typed stops, both measured.

## Known limits

- `N <= 6` for full `3^N` enumeration (729 candidates, one trit word). The
  reference's `N = 12` sparse-shell / Gray-code route is not in this crate.
- `D <= 8`, `MAX_DIM_N = 16` stack arrays.
- Fixed-width limbs only. Multi-limb exact continuation past `g_max` is not
  built; the typed refusal is the v0.1 alternative.
- The margin is a declared constant. Depth-adaptive margins
  (`m(g)` proportional to `N * |a_g| * 2^{-33}`) are not built. Measured
  breach points are above.
- No CUDA/warp port. The core is the integer-only reference oracle a GPU
  port would be checked against.
- Window geometry is a norm ball in `E_perp` with phason `gamma`. Polytope
  windows and gamma-refinement are out of scope.

## Overflow policy

Every arithmetic operation is checked. Overflow is a typed error carrying
the generation depth reached — never wrapping, never saturating, never
panicking. No floating-point type exists in the library (`f64` appears only
in test/example descriptor construction and the true-geometry oracle).
`#![no_std]`, `#![forbid(unsafe_code)]`, `#![deny(missing_docs)]`, zero
dependencies.

## Testing

- `tests/props.rs` — seed `0x1F5EED02` (splitmix64): **0 / 100,000**
  round-trip failures per limb width (8 algebras x 12,500, `D` in `{2,3,4}`,
  `c0 = ±1`), wrap-depth goldens (45/91 deflate, typed), **300,000** Q32 op
  checks vs an i128 oracle, **50,000** lift-rounding checks, exhaustive
  `3^N` trit enumeration.
- `tests/pull.rs` — goldens: exact accepted position, gap-0 refusal on the
  radius, nonzero exact gap inside the band, rejection outside the band,
  typed depth overflow at 45/91, lift overflow, bad-spec typing.
- README example above is a doctest.
- `examples/regime.rs` writes `REGIME-TABLE.md`.
- `examples/bench.rs` writes `BENCH.md`.

```bash
cargo test --locked
cargo +1.70.0 test --locked
cargo clippy --all-targets -- -D warnings
cargo fmt --check
```

## Licence

MIT OR Apache-2.0. See [LICENSE-MIT](LICENSE-MIT) and
[LICENSE-APACHE](LICENSE-APACHE).
