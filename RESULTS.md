# RESULTS — inverse-pull 0.1.0

Date of the original measurement: 2026-12-30 AKST. Honesty-denominator
restatement: 2026-12-31. Counts below are the crate's own measured grid,
re-summed from `REGIME-TABLE.md` and `BENCH.md`. No threshold was retuned.
`publish = false` at the measurement session. Subsequently published on crates.io (max 0.1.1 at this prose correction).

## Two-number agreement

A mismatch rate whose denominator is only the candidates the engine decided
is a decision-loop rate. The phenomenon rate uses every trial the harness
ran. Both are printed.

### Regime grid

Harness trials: **403,893**. Source: `REGIME-TABLE.md` row sums
(749 data rows).

| quantity | numerator / denominator |
|---|---|
| exact agreement with the same-descriptor i128 oracle | **139,361 / 403,893** |
| mismatches among decided candidates | **0 / 139,361** |
| typed boundary refusals | **780 / 403,893** |
| typed overflow stops (ring wrap + Q32 range) | **263,752 / 403,893** |

Check: `139,361 + 780 + 263,752 = 403,893`.
`exact + mismatch = 139,361 + 0 = 139,361 = decided`.

The previously published headline "0 mismatches over 139,361 decided
candidates" named only the decision-loop pair and omitted `exact/all =
139,361/403,893`. That omission is the honesty-oracle T3 flag.

### Bench, common 3^N candidate set

Harness trials: **42,624**. Source: `BENCH.md` row sums.

| slice | exact | mismatch / decided | refused | overflow | all trials |
|---|---|---|---|---|---|
| phi | 5,418 | 0 / 5,418 | 0 | 2,646 | 8,064 |
| plastic | 25,498 | 0 / 25,498 | 487 | 8,575 | 34,560 |
| bench total | **30,916** | **0 / 30,916** | **487** | **11,221** | **42,624** |

Bench fractions: exact **30,916 / 42,624**, refused **487 / 42,624**,
overflow **11,221 / 42,624**.

### Regime + bench

| quantity | numerator / denominator |
|---|---|
| exact | **170,277 / 446,517** |
| mismatch / decided | **0 / 170,277** |
| refused | **1,267 / 446,517** |
| overflow | **274,973 / 446,517** |

Check: `170,277 + 1,267 + 274,973 = 446,517`.

## Property tests (samples actually checked)

| check | result |
|---|---|
| `deflate(inflate(x)) == x`, i32 limbs | **0 / 100,000** failures |
| `deflate(inflate(x)) == x`, i64 limbs | **0 / 100,000** failures |
| Q32 ops vs i128 oracle | **300,000** checks (seeded; see `tests/props.rs`) |
| lift-rounding checks | **50,000** |
| trit round-trip | **729 / 729** (`3^6`) |

Seeds: `0x1F5EED02` (props), `0x03232` / `0x5252` (q32 oracles). Regime and
bench use deterministic box + base-3 enumeration, no RNG.

## Wrap depths (typed, unit-lift deflate)

| lambda | limb | formula g_max | measured wrap |
|---|---|---|---|
| phi | i32 | 46 | 45 |
| phi | i64 | 92 | 91 |
| phi^2 | i32 | 23 | 22 |
| phi^2 | i64 | 46 | 45 |
| silver | i32 | 25 | 24 |
| silver | i64 | 50 | 49 |
| plastic | i32 | 79 | 155 |
| plastic | i64 | 158 | 312 |

Decision-degradation onsets (both limbs identical): raw-flip `g = 24` (phi),
`12` (phi^2), `15` (silver), `54` (plastic); first typed overflow `22 / 10 /
12 / 68`; guarded true-flip `42 / 21 / never-to-wrap / 143`.

## Gates

Measured 2026-12-31 on this completion:

- `cargo test --locked` (stable 1.99.1): **16 / 16** (7 props + 7 pull + 2 doctest)
- `cargo +1.70.0 test --locked`: **16 / 16**
- `cargo clippy --all-targets --locked -- -D warnings`: clean
- `cargo fmt --check`: clean

Asked-vs-measured history of the original spike remains in
[RESULTS-P02.md](RESULTS-P02.md).
