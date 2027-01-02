# RESULTS-P02 — inverse-pull v0.1.0 (asked vs measured)

Date: 2026-12-30 AKST. Lane: algebraic-AI program, spike **P0.2 `inverse-pull`**.
Scope lived entirely under `breakthroughs/rnd/inverse-pull/`; `publish = false`;
no git operations; no /tmp usage. The dated spike `publish = false` record stays. The crate was subsequently published on crates.io (max 0.1.1 at this prose correction). Reference read in full:
`.research-cache/algebraic-ai/src-inverse-pull.md`; falsification lens:
`.research-cache/algebraic-ai/AUDIT-M4.md`. Type conventions: published
`ternary-engine-q32` 0.1.0 and `phi-lattice` 0.6.3 README.

**Source-note (assumption):** the brief pointed at tarballs in `/home/proart/pub50/`;
that directory does not exist on this machine. The published crate was read from
its extracted tarball at `.scratch/algebraic-program/ternary-engine-q32-0.1.0/`
(`src/q32.rs`, `src/ternary.rs`, `Cargo.toml`) and `phi-lattice-0.6.3/README.md`
in the same directory. No path dependency was created; q32/ternary conventions
are reimplemented minimally in-crate with parity notes.

## Asked vs measured

| # | Asked | Measured | Status |
|---|---|---|---|
| 1 | RingCoord + inverse companion, reference math translated to checked semantics; overflow = typed error carrying generation depth | `ring.rs`: `RingCoord<L>` (L = i32/i64 via `Limb` trait), `deflate_step`/`inflate_step` checked; `Error::DepthOverflow { depth }` / `Verdict::DepthOverflow { depth }`; zero division, |c0|=1 enforced by `AlgebraSpec::new` | done |
| 1b | Property test deflate(inflate(x)) == x EXACTLY, 10^5 seeded, D∈{2,3,4}, c0=±1 | `tests/props.rs`: 8 algebras × 12,500 = 100,000 seeded cases **per limb width** (fixed seed 0x1F5EED02, splitmix64), both walk directions, **0 / 100,000** failures per limb; wrap-depth goldens typed at 45/91 (deflate-from-unit, φ) | done |
| 2 | pull_query_candidate: lift → 3^N enumeration (N≤6, 2-bit trit words) → G-step deflate → Q32 integer-only window → E_parallel position; REFUSE band with exact gap | `pull.rs`: `pull_query_candidate` / `pull_candidate_limb::<L>` / `pull_from_lattice` / `pull_query`; `Verdict::BoundaryUncertain { gap_sq, norm_sq, radius_sq, inside }` when shadow norm ∈ (r−m, r+m); gap is exact Q32 squared-norm difference (no sqrt, no rounding); E3 motivation cited in module docs (100% / 18.0% / 0% detection by decile) | done |
| 3 | REGIME TABLE: λ∈{φ,φ²,silver,plastic}, limb∈{i32,i64}, g∈2..g_max; max coeff, ops/cand, time/cand, decided/refused/uncertain, oracle agreement; test the [inferred] g≤22 bound | `examples/regime.rs` → **REGIME-TABLE.md, 748 data rows** (g runs to max(formula, measured wrap)+1; plastic extended to measured wrap 155/312). All columns measured. g≤22 bound: **confirmed in law** — raw-flip onsets 24 (φ) / 12 (φ²) at N=2, N-scaled to 22.3 / 11.2 vs audit 22 / 11 (±1) | done |
| 4 | Bench vs naive inflate-and-filter at matched answers: ops + memory ratios vs g, crossover | `examples/bench.rs` → **BENCH.md**: pull vs naive-box (exhaustive preimage, real i128 deflation walks, R capped 32/16, uncapped counts shown) vs naive-cached (amortized Q=64). Memory ratio 98×→8,450× (φ), 250×→71,874× (plastic). Crossover vs cached: g=2 (φ), g=160 (plastic). Fixed-limb time Θ(g) measured; Θ(g²) multi-limb analytic (audit §3.1 reproduced) | done |
| 5 | House gates | all green (below) | done |

## Gate outputs (2026-12-30)

```
cargo test                     -> 14 passed, 0 failed (7 props + 7 pull)
cargo test --release           -> 14 passed, 0 failed
cargo +1.70.0 test             -> 14 passed, 0 failed   (MSRV verified)
cargo clippy --all-targets -- -D warnings -> clean
cargo fmt --check              -> clean
#![no_std] + #![forbid(unsafe_code)] + #![deny(missing_docs)] -> src/lib.rs
grep i128/u128 in src/         -> doc comments only (library: i32/i64/u32/u64)
grep unsafe in src/            -> forbid(unsafe_code) attribute only
[dependencies]                 -> empty (zero third-party deps, no path deps)
edition 2021, rust-version 1.70, publish = false -> Cargo.toml
fixed seeds                    -> 0x1F5EED02 (props), 0x03232 / 0x5252 (q32 oracles);
                                  regime/bench: deterministic box + base-3 enumeration, no RNG
```

## Regime table — summary (full grid: REGIME-TABLE.md)

Wrap probes (typed, unit-lift deflate) vs AUDIT-M4 formula
`floor(((B−1)ln2 + ln√5)/lnλ)`:

| λ | limb | formula | measured wrap | note |
|---|---|---|---|---|
| φ | i32 | 46 | 45 | deflate reaches F_{g+1}: one step ahead of inflate (E1: 46) |
| φ | i64 | 92 | 91 | same asymmetry (E1: 92) |
| φ² | i32 | 23 | 22 | |
| φ² | i64 | 46 | 45 | |
| silver | i32 | 25 | 24 | |
| silver | i64 | 50 | 49 | |
| plastic | i32 | 79 | **155** | coefficient growth (√λ)^g, not λ^g — formula is φ-normalised |
| plastic | i64 | 158 | **312** | same |

Decision-degradation onsets (per row-grid, both limbs identical):

| λ | raw-flip onset (margin 0) | first typed overflow | guarded true-flip onset (margin 0.05) |
|---|---|---|---|
| φ | 24 | 22 | 42 |
| φ² | 12 | 10 | 21 |
| silver | 15 | 12 | never (to wrap) |
| plastic | 54 | 68 | 143 |

- raw-flip = unguarded Q32 decision vs TRUE-geometry oracle (f64 descriptor),
  natural-gap targets s = 1 ± m·λ⁻ᵍ, m ∈ {0.5, 1, 2}; resolvability-guarded
  (f64 oracle only counted when its own rounding ≪ gap).
- first typed overflow = Q32 squared-norm range (|perp coord| ≥ 2^15.5) on the
  tile-query seed box — a Q32 range limit, not ring wrap.
- guarded true-flip = the fixed margin itself is breached by descriptor error
  (margin ≫ N·|a_g|·2⁻³³ is the validity condition; measured breach at g=42 φ).

**Agreement (regime), two-number:** harness trials **403,893**. Exact
agreement with the same-descriptor i128 dyadic oracle: **139,361 / 403,893**.
Mismatches among decided candidates: **0 / 139,361** (decision-loop rate).
Typed boundary refusals: **780 / 403,893**. Typed overflow stops (ring wrap +
Q32 range): **263,752 / 403,893**. Check: 139,361 + 780 + 263,752 = 403,893.

**Agreement (bench, common 3^N candidate set):** harness trials **42,624**.
φ 5,418 / 8,064 exact, 0 / 5,418 mismatch, 0 refused, 2,646 / 8,064 overflow.
Plastic 25,498 / 34,560 exact, 0 / 25,498 mismatch, 487 / 34,560 refused,
8,575 / 34,560 overflow. Bench total: exact **30,916 / 42,624**, mismatch
**0 / 30,916** decided, refused **487 / 42,624**, overflow **11,221 / 42,624**.

**Agreement (regime + bench):** exact **170,277 / 446,517**, mismatch
**0 / 170,277** decided, refused **1,267 / 446,517**, overflow
**274,973 / 446,517**. Every divergence from the naive oracle is a typed
refusal or a typed overflow — never a silent wrong answer.

## Crossover sentence (the honest headline)

> **O(1) memory, Θ(g) time on fixed limbs (Θ(g²) to stay exact past g_max),
> refusal near boundary.** Pull wins memory from g=2 (98× φ / 250× plastic,
> growing to 8,450× / 71,874× at the box cap) and beats per-query naive
> inflate-and-filter time at every measured g (naive-box is exponential in g:
> uncapped preimage counts reach 4.1e9 at φ g=46, 2.1e18 at plastic g=150);
> against a cached oracle amortized over Q=64 queries, pull's per-query time
> crosses at g=2 (φ) and g=160 (plastic). The reference's g-independent cost
> claim is refuted: measured ops/candidate = g·N·(2D−1) (237→2,509 over g=2→46,
> φ), ns/candidate 709→1,661; the Θ(g²) limb-op law (audit: 1.08e7 limb-ops at
> g=10,000 vs 0.7 at g=2, ~1.5e7×) is the multi-limb continuation cost this
> engine declines by refusing typed at the wrap depth.

## Findings (10)

1. **The reference's inverse-companion math is correct.** Zero-division
   deflation for |c0|=1 is exact: 100,000 seeded round-trips per limb width
   (D∈{2,3,4}, c0=±1, both directions), **0 / 100,000** failures per limb
   width. The translation to checked semantics preserves it bit-for-bit in range.
2. **Checked arithmetic makes g_max runtime-visible.** Typed
   `DepthOverflow { depth }` stops at 45 (i32) / 91 (i64) for φ deflate-from-unit
   — one step BELOW E1's inflate wrap 46/92, because λ⁻ᵍ coefficients reach
   F_{g+1} while λ^g reaches F_g. The wrap bound is direction-dependent; the
   audit's formula is inflate-normalised.
3. **The g_max formula is φ-family-specific, not universal.** Plastic (D=3,
   complex conjugate pair) grows λ⁻ᵍ coefficients as (√λ)^g — the reciprocal
   complex roots have modulus √λ — so measured wraps are 155/312 ≈ 2× the
   formula's 79/158. Confirmed for the φ-family, refuted as a general law.
4. **The [inferred] g≤22 decision bound is confirmed in law, tested.** Raw
   Q32-vs-true-geometry flips onset at λ^{2g}·2⁻³³ ~ gap: measured g=24 (φ),
   g=12 (φ²) at the N=2 companion embedding; scaling to N=5 (−ln(5/2)/(2lnλ))
   gives 22.3 / 11.2 — the audit's 22 / 11 within ±1. The bound is
   precision-driven, not limb-driven (audit's claim reproduced).
5. **The refusal band converts would-be silent flips into typed refusals.**
   Guarded true-flip onsets move to g=42 (φ), 21 (φ²), 143 (plastic); silver
   never flips while guarded. Regime refusals **780 / 403,893** carry the exact
   squared gap. Exact agreement **139,361 / 403,893**; mismatches among decided
   candidates **0 / 139,361**. E3's 0% detection for s≥0.7 is the cited
   motivation, not a rate remeasured here.
6. **A fixed margin has a depth validity condition.** margin ≫ N·|a_g|·2⁻³³;
   at g=42 (φ) / 21 (φ²) the 0.05 margin is itself breached and guarded flips
   appear. Depth-adaptive margins are [design]; the breach points are measured.
7. **Q32 range is a distinct regime from ring wrap.** The squared-norm test
   overflows Q32 at |perp coord| ≥ 2^15.5 (decided-count degradation from g≈22
   φ, 10 φ², 12 silver, 68 plastic on the seed box), and the integer scale
   needs |a_g·n| < 2^31 (φ projection dies at g≈46 even with i64 registers).
   "Limb width is not the operative limit" — confirmed, with sharper mechanisms.
8. **Θ(g²) is the multi-limb law; fixed-limb pull is Θ(g).** Measured
   ops/candidate = g·N·(2D−1), ns/candidate grows ~linearly (709→1,661, φ
   g=2→46). The audit's Θ(g²) (1.5e7× g=10,000 vs g=2) is the cost of exact
   continuation past g_max with growing limbs — analytic here, reproduced from
   the audit's formula; the engine refuses instead of paying it silently.
9. **Crossover is real and measured both ways.** Pull wins memory at every g
   (O(1) 32/72 B register vs materialised box states) and per-query time vs
   exhaustive naive at every g; it LOSES per-query time to a cached/amortized
   naive from g=2 (φ) / g=160 (plastic) at Q=64 — re-deflation per query is the
   price of O(1) memory. Depth is never free; the g-independent claim is dead.
10. **3^N coverage is a lift claim, not a window claim.** The exhaustive box
    finds accepted points outside the ±1 neighborhood (box-only accepts up to
    133,183 at φ g=46 and 1.16M at plastic g=160, capped R): the reference's
    "only 3^N neighbors can cover x_query" holds for the lift rounding residual,
    not for the full window preimage. On the common 3^N set, agreement is exact
    (mismatch **0 / 170,277** decided, beside exact **170,277 / 446,517**
    all trials) — the engine is correct where it claims coverage.

## Semantics note (reference-faithful, stated plainly)

The reference deflates the LIFTED INTEGER n_k by λ⁻ᵍ and tests the λ⁰
coefficients of the deflated state (its step 4 projects `state.x[k][0]`). The
coefficients of λ⁻ᵍ GROW as λ^g (φ: ((−1)^g F_{g+1}, (−1)^{g+1} F_g)) — this is
why O(1) physical queries still exercise the full g_max regime, and why the
audit's N·λ^g·2⁻³³ terminal-error model applies to the Q32 projection. Queries
stay O(1) in Q32; the ring state grows. An earlier draft of this spike inverted
the direction (inflate seeds, project full ring values); the goldens caught it
and the engine follows the reference, not the draft.

## What is deliberately NOT here ([design])

- CUDA warp port / Gray-code stepping / ballot compaction (reference §3).
- Multi-limb exact continuation past g_max (the Θ(g²) regime).
- N > 6 sparse-shell enumeration; polytope windows; γ-refinement (audit S3);
  depth-adaptive refusal margins; 48-byte DeltaSlot receipts (the published
  crate already ships that layout — this spike is the query engine, not the
  receipt layer).
