//! Seeded property suite (fixed seed 0x1F5EED02, splitmix64). No RNG crate.
//!
//! Headline property (asked): deflate(inflate(x)) == x EXACTLY, >= 10^5
//! seeded cases, D in {2,3,4}, c0 = +1 and -1, both limb widths.

use inverse_pull::q32::Q32;
use inverse_pull::ring::{AlgebraSpec, RingCoord, MAX_DIM_N};
use inverse_pull::ternary::{delta_step, delta_word, neighbor_count, pack_delta, trit_code};
use inverse_pull::Error;

fn splitmix64(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9E3779B97F4A7C15);
    let mut x = z;
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB);
    x ^ (x >> 31)
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(1);
        splitmix64(self.0)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    fn coeff(&mut self, range: i64) -> i64 {
        (self.next() % (2 * range as u64 + 1)) as i64 - range
    }
}

/// (name, D, coefficients) covering D in {2,3,4} and c0 in {+1,-1}.
const ALGEBRAS: &[(&str, usize, &[i32])] = &[
    ("phi", 2, &[1, 1]),              // lambda^2 = lambda + 1, c0=+1
    ("silver", 2, &[1, 2]),           // lambda^2 = 2 lambda + 1, c0=+1
    ("phi2", 2, &[-1, 3]),            // lambda^2 = 3 lambda - 1, c0=-1
    ("2+sqrt3", 2, &[-1, 4]),         // lambda^2 = 4 lambda - 1, c0=-1
    ("plastic", 3, &[1, 1, 0]),       // lambda^3 = lambda + 1, c0=+1
    ("d3neg", 3, &[-1, 2, 1]),        // lambda^3 = lambda^2 + 2 lambda - 1, c0=-1
    ("tetranacci", 4, &[1, 1, 1, 1]), // lambda^4 = lambda^3+lambda^2+lambda+1, c0=+1
    ("d4neg", 4, &[-1, 0, 0, 1]),     // lambda^4 = lambda^3 + 1, c0=-1
];

fn roundtrip<L: inverse_pull::ring::Limb>(cases_per_alg: usize, seed: u64) -> (u64, u64) {
    let mut rng = Rng(seed);
    let mut checks = 0u64;
    let fails = 0u64;
    for &(name, d, coeffs) in ALGEBRAS {
        let n = d; // companion embedding N = D
        let spec = AlgebraSpec::new(n, d, coeffs).unwrap();
        for _ in 0..cases_per_alg {
            let mut x: RingCoord<L> = RingCoord::zero();
            for row in x.x.iter_mut().take(n) {
                for cell in row.iter_mut().take(d) {
                    *cell = L::from_i32(rng.coeff(1000) as i32);
                }
            }
            let t = 1 + rng.below(8) as u32; // depth 1..8
            let orig = x;
            // inflate then deflate: exact identity while coefficients fit.
            let up = x.inflate_walk(&spec, t);
            if up.is_ok() {
                let down = x.deflate_walk(&spec, t);
                checks += 1;
                if down.is_err() || x.x != orig.x {
                    panic!("roundtrip fail {} t={} depth {:?}", name, t, down);
                }
            } else {
                // overflow must be typed with a depth < t
                match up {
                    Err(Error::DepthOverflow { depth }) => assert!(depth < t),
                    other => panic!("unexpected {:?}", other),
                }
            }
            // deflate then inflate: also an exact identity (lambda is a unit).
            let mut y = orig;
            let down = y.deflate_walk(&spec, t);
            if down.is_ok() {
                let up2 = y.inflate_walk(&spec, t);
                checks += 1;
                if up2.is_err() || y.x != orig.x {
                    panic!("reverse roundtrip fail {} t={}", name, t);
                }
            }
        }
    }
    (checks, fails)
}

#[test]
fn roundtrip_100k_i32() {
    // 8 algebras x 12_500 = 100_000 seeded cases (each up to 2 checks).
    let (checks, fails) = roundtrip::<i32>(12_500, 0x1F5EED02);
    assert!(checks >= 100_000, "checks {} < 100_000", checks);
    assert_eq!(fails, 0);
}

#[test]
fn roundtrip_100k_i64() {
    let (checks, fails) = roundtrip::<i64>(12_500, 0x1F5EED02);
    assert!(checks >= 100_000, "checks {} < 100_000", checks);
    assert_eq!(fails, 0);
}

#[test]
fn wrap_depth_golden_phi() {
    // AUDIT-M4 / E1: Z[phi] from 1 wraps at step 47 (i32) / 93 (i64):
    // exact for steps 1..46 / 1..92. Typed depth = steps completed.
    let spec = AlgebraSpec::new(1, 2, &[1, 1]).unwrap();
    let mut x: RingCoord<i32> = RingCoord::from_lattice(&[1], 1);
    let mut g = 0u32;
    loop {
        match x.inflate_step(&spec, g) {
            Ok(()) => g += 1,
            Err(Error::DepthOverflow { depth }) => {
                assert_eq!(depth, 46, "i32 phi wrap depth");
                assert_eq!(g, 46);
                break;
            }
            Err(e) => panic!("{:?}", e),
        }
        assert!(g < 200);
    }
    let mut y: RingCoord<i64> = RingCoord::from_lattice(&[1], 1);
    let mut g = 0u32;
    loop {
        match y.inflate_step(&spec, g) {
            Ok(()) => g += 1,
            Err(Error::DepthOverflow { depth }) => {
                assert_eq!(depth, 92, "i64 phi wrap depth");
                assert_eq!(g, 92);
                break;
            }
            Err(e) => panic!("{:?}", e),
        }
        assert!(g < 400);
    }
}

#[test]
fn q32_oracle_i128() {
    // 200k seeded pairs: checked ops == i128 reference in range, None outside.
    let mut rng = Rng(0x03232);
    let mut checked = 0u64;
    for _ in 0..100_000 {
        let a = rng.next() as i64;
        let b = rng.next() as i64;
        let qa = Q32::from_bits(a as u64);
        let qb = Q32::from_bits(b as u64);
        // add
        let want = (a as i128) + (b as i128);
        let got = qa.checked_add(qb);
        if want >= i64::MIN as i128 && want <= i64::MAX as i128 {
            assert_eq!(got.unwrap().to_bits(), want as u64);
        } else {
            assert!(got.is_none());
        }
        // sub
        let want = (a as i128) - (b as i128);
        let got = qa.checked_sub(qb);
        if want >= i64::MIN as i128 && want <= i64::MAX as i128 {
            assert_eq!(got.unwrap().to_bits(), want as u64);
        } else {
            assert!(got.is_none());
        }
        // mul: round half away from zero on the exact i128 product
        let p = (a as i128) * (b as i128);
        let half: i128 = 1 << 31;
        let rounded = if p >= 0 {
            (p + half) >> 32
        } else {
            -(((-p) + half) >> 32)
        };
        let got = qa.checked_mul(qb);
        if rounded >= i64::MIN as i128 && rounded <= i64::MAX as i128 {
            assert_eq!(
                got.unwrap().to_bits(),
                rounded as u64,
                "mul {:016x} {:016x}",
                a,
                b
            );
        } else {
            assert!(
                got.is_none(),
                "mul overflow not typed: {} {} -> {}",
                a,
                b,
                rounded
            );
        }
        checked += 3;
    }
    assert_eq!(checked, 300_000);
}

#[test]
fn q32_round_oracle() {
    let mut rng = Rng(0x5252);
    for _ in 0..50_000 {
        let bits = rng.next() as i64;
        let q = Q32::from_bits(bits as u64);
        let half: i64 = 1 << 31;
        let rounded = if bits >= 0 { bits + half } else { bits - half };
        let n = rounded >> 32;
        match q.round_to_i32() {
            Some(v) => {
                assert!(n >= i32::MIN as i64 && n <= i32::MAX as i64);
                assert_eq!(v as i64, n);
            }
            None => assert!(n < i32::MIN as i64 || n > i32::MAX as i64),
        }
    }
}

#[test]
fn ternary_enumeration_exhaustive() {
    // N=6: all 729 deltas, decode == base-3 digits, pack roundtrip.
    for n in 1..=6usize {
        let count = neighbor_count(n);
        assert_eq!(count, 3u32.pow(n as u32));
        let mut seen = std::collections::HashSet::new();
        for idx in 0..count {
            let w = delta_word(idx, n);
            let mut delta = [0i32; MAX_DIM_N];
            let mut rest = idx;
            for (i, slot) in delta.iter_mut().enumerate().take(n) {
                let digit = rest % 3;
                rest /= 3;
                let want = match digit {
                    1 => 1,
                    2 => -1,
                    _ => 0,
                };
                assert_eq!(delta_step(w, i), want);
                assert_eq!(
                    trit_code(w, i),
                    match digit {
                        1 => 1,
                        2 => 2,
                        _ => 0,
                    }
                );
                *slot = want;
            }
            assert_eq!(pack_delta(&delta[..n]), w);
            assert!(seen.insert(w), "duplicate delta word");
        }
    }
    // reserved code 11 decodes as 0 (published convention)
    assert_eq!(delta_step(0xFFFF_FFFF, 0), 0);
}

#[test]
fn overflow_is_typed_not_wrapped() {
    // Adversarial large coefficients: every overflow is a typed depth error,
    // never a panic, never a silent wrap.
    let spec = AlgebraSpec::new(2, 2, &[1, 1]).unwrap();
    let mut x: RingCoord<i32> = RingCoord::from_lattice(&[i32::MAX / 2, i32::MAX / 2], 2);
    let r = x.inflate_walk(&spec, 40);
    match r {
        Err(Error::DepthOverflow { depth }) => assert!(depth < 40),
        other => panic!("expected typed overflow, got {:?}", other),
    }
    let mut y: RingCoord<i32> = RingCoord::from_lattice(&[i32::MIN / 2, i32::MIN / 2], 2);
    let r = y.deflate_walk(&spec, 40);
    match r {
        Err(Error::DepthOverflow { depth }) => assert!(depth < 40),
        other => panic!("expected typed overflow, got {:?}", other),
    }
}
