//! Pure-Rust port of the random sampling used by upstream preseq's bootstrap.
//!
//! Upstream preseq draws its bootstrap resamples with C++ `std::mt19937` and a
//! temporary `std::binomial_distribution` per call. On Linux preseq is built
//! with GCC, so the reference stream is libstdc++'s. This module reproduces it
//! draw for draw:
//!
//! - [`Mt19937`]: the 32-bit Mersenne Twister, seeded like `std::mt19937(seed)`.
//! - [`Mt19937::binomial`]: libstdc++'s `binomial_distribution<IntType>`
//!   (Devroye's rejection method for `t * min(p, 1-p) >= 8`, the "waiting
//!   time" method otherwise), including its `normal_distribution` (Marsaglia
//!   polar) and `generate_canonical<double, 53>` helpers.
//!
//! The code follows `libstdc++-v3/include/bits/random.tcc` from GCC; line
//! numbers below refer to the `releases/gcc-14` branch. The binomial, normal
//! and Mersenne Twister code is identical in GCC 12.4, 13.3, 14, 15 and 16.
//! Earlier releases lack the PR libstdc++/114359 fix (see `binomial_impl`),
//! which only matters for more than 2^30 trials.
//! `generate_canonical` is identical in GCC 12 through 15; GCC 16 (P0952)
//! retries instead of returning `nextafter(1.0, 0.0)` when the sum rounds up
//! to 1.0, which happens with probability ~2^-54 per draw.
//!
//! Floating-point operations keep libstdc++'s evaluation order. `ln`, `exp`
//! and `lgamma` come from the platform libm, as they do for `std::log`,
//! `std::exp` and `std::lgamma`, so on Linux/glibc the samples are the same
//! as those of a GCC-built preseq. On other platforms the algorithm is the
//! same, but libm may round differently in rare cases.

// `std::lgamma(double)` in libstdc++ is `__builtin_lgamma`, i.e. the C
// library's `lgamma`. Rust's std has no lgamma, so take it from libm, which
// every Rust binary already links. `lgamma` also stores the sign of Gamma(x)
// in the global `signgam`, a data race when several BAMs bootstrap preseq at
// once, so call the reentrant `lgamma_r` (glibc, musl and macOS libm), which
// returns the same value and writes the sign to a local instead.
extern "C" {
    fn lgamma_r(x: f64, sign: *mut std::ffi::c_int) -> f64;
}

#[inline]
fn ln_gamma(x: f64) -> f64 {
    let mut sign: std::ffi::c_int = 0;
    // SAFETY: `lgamma_r` is a libm function that reads a double and writes
    // one int through a pointer to a live local.
    unsafe { lgamma_r(x, &mut sign) }
}

const MT_N: usize = 624;
const MT_M: usize = 397;
const MT_MATRIX_A: u32 = 0x9908_b0df;
const MT_UPPER_MASK: u32 = 0x8000_0000;
const MT_LOWER_MASK: u32 = 0x7fff_ffff;

/// A 32-bit Mersenne Twister (MT19937), equivalent to C++ `std::mt19937`.
#[derive(Clone)]
pub struct Mt19937 {
    state: [u32; MT_N],
    index: usize,
}

impl Mt19937 {
    /// Create a generator seeded like `std::mt19937 rng(seed)`.
    ///
    /// `mersenne_twister_engine::seed` (random.tcc:323-343).
    pub fn new(seed: u32) -> Self {
        let mut state = [0u32; MT_N];
        state[0] = seed;
        for i in 1..MT_N {
            let prev = state[i - 1];
            state[i] = 1_812_433_253u32
                .wrapping_mul(prev ^ (prev >> 30))
                .wrapping_add(i as u32);
        }
        Self { state, index: MT_N }
    }

    /// Regenerate the state block (`_M_gen_rand`, random.tcc:396-425).
    fn generate(&mut self) {
        for k in 0..MT_N {
            let y = (self.state[k] & MT_UPPER_MASK) | (self.state[(k + 1) % MT_N] & MT_LOWER_MASK);
            let mag = if y & 1 != 0 { MT_MATRIX_A } else { 0 };
            self.state[k] = self.state[(k + MT_M) % MT_N] ^ (y >> 1) ^ mag;
        }
        self.index = 0;
    }

    /// Next 32-bit output (`operator()`, random.tcc:450-470).
    pub fn next_u32(&mut self) -> u32 {
        if self.index >= MT_N {
            self.generate();
        }
        let mut z = self.state[self.index];
        self.index += 1;
        z ^= z >> 11;
        z ^= (z << 7) & 0x9d2c_5680;
        z ^= (z << 15) & 0xefc6_0000;
        z ^= z >> 18;
        z
    }

    /// `std::generate_canonical<double, 53>(*this)` (random.tcc:3346-3380):
    /// two draws, low word first, summed in double precision.
    fn canonical(&mut self) -> f64 {
        const R: f64 = 4_294_967_296.0; // 2^32
        let lo = self.next_u32() as f64;
        let hi = self.next_u32() as f64;
        let ret = (lo + hi * R) / (R * R);
        if ret >= 1.0 {
            // std::nextafter(1.0, 0.0)
            1.0 - f64::EPSILON / 2.0
        } else {
            ret
        }
    }

    /// One standard normal sample from libstdc++'s `normal_distribution`
    /// (Marsaglia polar method, random.tcc:1809-1843). `saved` is the
    /// distribution object's cached second value.
    fn normal(&mut self, saved: &mut Option<f64>) -> f64 {
        if let Some(v) = saved.take() {
            return v;
        }
        let (x, y, r2) = loop {
            let x = 2.0 * self.canonical() - 1.0;
            let y = 2.0 * self.canonical() - 1.0;
            let r2 = x * x + y * y;
            if r2 > 1.0 || r2 == 0.0 {
                continue;
            }
            break (x, y, r2);
        };
        let mult = (-2.0 * r2.ln() / r2).sqrt();
        *saved = Some(x * mult);
        // `ret * stddev() + mean()` with stddev 1 and mean 0.
        y * mult + 0.0
    }

    /// `binomial_distribution::_M_waiting` (random.tcc:1528-1552).
    fn waiting(&mut self, t: u64, q: f64) -> u64 {
        let mut x: u64 = 0;
        let mut sum = 0.0;
        loop {
            if t == x {
                return x;
            }
            let e = -(1.0 - self.canonical()).ln();
            sum += e / ((t - x) as f64);
            x += 1;
            // `while (__sum <= __q)`, written so that NaN also ends the loop.
            if sum <= q {
                continue;
            }
            return x - 1;
        }
    }

    /// Draw one sample from `Binomial(trials, p)`.
    ///
    /// Matches constructing a temporary `std::binomial_distribution` and
    /// sampling it once, as preseq's `multinomial()` does. As in the former C++
    /// shim, `uint32_t` is used as the `IntType` when `trials` fits, otherwise
    /// `uint64_t`. The two instantiations differ only in the integer product
    /// `32 * _M_t` and the overflow threshold, both handled below.
    pub fn binomial(&mut self, trials: u64, p: f64) -> u64 {
        self.binomial_impl(trials, p, trials > u64::from(u32::MAX))
    }

    /// `binomial_distribution::param_type::_M_initialize` (random.tcc:1476-1527)
    /// followed by `binomial_distribution::operator()` (random.tcc:1563-1680).
    fn binomial_impl(&mut self, t: u64, p: f64, wide: bool) -> u64 {
        let tf = t as f64;
        // `32 * _M_t` is an `IntType` product in libstdc++, so it wraps for
        // large `t` (t >= 2^27 with `uint32_t`). Reproduce that.
        let t_times_32 = if wide {
            32u64.wrapping_mul(t) as f64
        } else {
            f64::from(32u32.wrapping_mul(t as u32))
        };
        let int_max = if wide {
            u64::MAX as f64
        } else {
            f64::from(u32::MAX)
        };
        let p12 = if p <= 0.5 { p } else { 1.0 - p };

        let ret = if tf * p12 >= 8.0 {
            // --- _M_initialize, !_M_easy branch ---
            let np = (tf * p12).floor();
            let pa = np / tf;
            let one_p = 1.0 - pa;

            let pi_4 = std::f64::consts::FRAC_PI_4;
            let d1x = (np * one_p * (32.0 * np / (81.0 * pi_4 * one_p)).ln()).sqrt();
            // std::max<double>(1.0, x) is `1.0 < x ? x : 1.0` (NaN gives 1.0).
            let d1 = if 1.0 < d1x { d1x } else { 1.0 }.round();
            let d2x = (np * one_p * (t_times_32 * one_p / (pi_4 * pa)).ln()).sqrt();
            let d2 = if 1.0 < d2x { d2x } else { 1.0 }.round();

            // sqrt(pi / 2), from the long double literal
            // 1.2533141373155002512078826424055226L
            let spi_2 = 1.253_314_137_315_500_3;
            let s1 = (np * one_p).sqrt() * (1.0 + d1 / (4.0 * np));
            // GCC >= 12.4 / 13.3 / 14 (PR libstdc++/114359). Older releases
            // computed the integer product `4 * _M_t` first, which wraps for
            // t >= 2^30 (`uint32_t`) and can make sampling loop forever.
            let s2 = (np * one_p).sqrt() * (1.0 + d2 / (4.0 * (tf * one_p)));
            let c = 2.0 * d1 / np;
            let a1 = c.exp() * s1 * spi_2;
            let a12 = a1 + s2 * spi_2;
            let s1s = s1 * s1;
            let a123 =
                a12 + ((d1 / (tf * one_p)).exp() * 2.0 * s1s / d1 * (-d1 * d1 / (2.0 * s1s)).exp());
            let s2s = s2 * s2;
            let s = a123 + 2.0 * s2s / d2 * (-d2 * d2 / (2.0 * s2s)).exp();
            let lf = ln_gamma(np + 1.0) + ln_gamma(tf - np + 1.0);
            let lp1p = (pa / one_p).ln();
            let q = -(1.0 - (p12 - pa) / one_p).ln();

            // --- operator(), rejection branch ---
            let naf = (1.0 - f64::EPSILON) / 2.0;
            let thr = int_max + naf;
            let mut saved_normal = None;
            let mut x;
            loop {
                let u = s * self.canonical();
                let v;
                let mut reject;
                // `__x` is left unchanged by a region 1/2 rejection; the
                // checks below then short-circuit on `reject`, except the
                // `thr` check, which cannot change the outcome.
                x = 0.0;

                if u <= a1 {
                    let n = self.normal(&mut saved_normal);
                    let y = s1 * n.abs();
                    reject = y >= d1;
                    if !reject {
                        let e = -(1.0 - self.canonical()).ln();
                        x = y.floor();
                        v = -e - n * n / 2.0 + c;
                    } else {
                        v = 0.0;
                    }
                } else if u <= a12 {
                    let n = self.normal(&mut saved_normal);
                    let y = s2 * n.abs();
                    reject = y >= d2;
                    if !reject {
                        let e = -(1.0 - self.canonical()).ln();
                        x = (-y).floor();
                        v = -e - n * n / 2.0;
                    } else {
                        v = 0.0;
                    }
                } else if u <= a123 {
                    let e1 = -(1.0 - self.canonical()).ln();
                    let e2 = -(1.0 - self.canonical()).ln();
                    let y = d1 + 2.0 * s1s * e1 / d1;
                    x = y.floor();
                    v = -e2 + d1 * (1.0 / (tf - np) - y / (2.0 * s1s));
                    reject = false;
                } else {
                    let e1 = -(1.0 - self.canonical()).ln();
                    let e2 = -(1.0 - self.canonical()).ln();
                    let y = d2 + 2.0 * s2s * e1 / d2;
                    x = (-y).floor();
                    v = -e2 - d2 * y / (2.0 * s2s);
                    reject = false;
                }

                reject = reject || x < -np || x > tf - np;
                if !reject {
                    let lfx = ln_gamma(np + x + 1.0) + ln_gamma(tf - (np + x) + 1.0);
                    reject = v > lf - lfx + x * lp1p;
                }
                reject |= x + np >= thr;
                if !reject {
                    break;
                }
            }

            x += np + naf;
            let xi = x as u64;
            let z = self.waiting(t - xi, q);
            xi + z
        } else {
            // _M_easy: q from _M_initialize, then the waiting-time method.
            let q = -(1.0 - p12).ln();
            self.waiting(t, q)
        };

        if p12 != p {
            t - ret
        } else {
            ret
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    extern "C" {
        fn lgamma(x: f64) -> f64;
        static mut signgam: std::ffi::c_int;
    }

    /// `ln_gamma` leaves the global `signgam` alone and returns exactly what
    /// `lgamma` (libstdc++'s `std::lgamma`) returns.
    #[test]
    fn test_ln_gamma_is_reentrant_and_matches_lgamma() {
        // Gamma(-0.5) < 0, so `lgamma` would set signgam to -1.
        // SAFETY: no other test calls `lgamma`, so nothing else writes signgam.
        unsafe { signgam = 7 };
        let value = ln_gamma(-0.5);
        assert_eq!(unsafe { signgam }, 7, "ln_gamma must not write signgam");
        assert_eq!(value.to_bits(), unsafe { lgamma(-0.5) }.to_bits());

        let mut x = 0.015625;
        while x < 1e7 {
            for v in [x, x + 0.5, x + 1.0 / 3.0] {
                // SAFETY: pure libm call.
                let expected = unsafe { lgamma(v) };
                assert_eq!(ln_gamma(v).to_bits(), expected.to_bits(), "x = {v}");
            }
            x *= 1.25;
        }
        for v in [1.0, 2.0, 0.0, -1.0, f64::INFINITY, f64::NAN] {
            let expected = unsafe { lgamma(v) };
            assert_eq!(ln_gamma(v).to_bits(), expected.to_bits(), "x = {v}");
        }
    }

    #[test]
    fn test_mt19937_reference_outputs() {
        // Default seed 5489: first outputs and the 10000th output required by
        // the C++ standard ([rand.predef]).
        let mut rng = Mt19937::new(5489);
        let first: Vec<u32> = (0..5).map(|_| rng.next_u32()).collect();
        assert_eq!(
            first,
            [3499211612, 581869302, 3890346734, 3586334585, 545404204]
        );
        let mut rng = Mt19937::new(5489);
        for _ in 0..9999 {
            rng.next_u32();
        }
        assert_eq!(rng.next_u32(), 4123659995);
    }

    #[test]
    fn test_binomial_deterministic() {
        let mut rng1 = Mt19937::new(1);
        let mut rng2 = Mt19937::new(1);
        for _ in 0..20 {
            assert_eq!(rng1.binomial(1000, 0.3), rng2.binomial(1000, 0.3));
        }
    }

    #[test]
    fn test_binomial_edge_cases() {
        let mut rng = Mt19937::new(1);
        for _ in 0..10 {
            assert_eq!(rng.binomial(1000, 0.0), 0);
        }
        for _ in 0..10 {
            assert_eq!(rng.binomial(1000, 1.0), 1000);
        }
        for _ in 0..10 {
            assert_eq!(rng.binomial(0, 0.5), 0);
        }
    }

    #[test]
    fn test_binomial_range_and_mean() {
        let mut rng = Mt19937::new(42);
        let n = 20_000;
        let mut sum = 0u64;
        for _ in 0..n {
            let s = rng.binomial(500, 0.5);
            assert!(s <= 500);
            sum += s;
        }
        let mean = sum as f64 / n as f64;
        assert!((mean - 250.0).abs() < 1.0, "mean {mean}");
    }

    /// Draw `cases` in order from one generator, then one raw output.
    fn draw(seed: u32, cases: &[(u64, f64)]) -> (Vec<u64>, u32) {
        let mut rng = Mt19937::new(seed);
        let got = cases.iter().map(|&(t, p)| rng.binomial(t, p)).collect();
        (got, rng.next_u32())
    }

    #[test]
    fn test_binomial_libstdcxx_reference() {
        // Expected values from GCC 12.2 and 14.4 (libstdc++, glibc, x86_64):
        //   std::mt19937 g(42);
        //   std::binomial_distribution<uint32_t>(t, p)(g) for each (t, p).
        // Covers the waiting-time path, the rejection path, p > 0.5, p = 1
        // and p = 0.
        let (got, _) = draw(
            42,
            &[
                (10, 0.3),
                (1000, 0.3),
                (1000, 0.9),
                (100_000, 0.001),
                (5, 1.0),
                (7, 0.0),
            ],
        );
        assert_eq!(got, [2, 286, 897, 100, 5, 0]);
    }

    #[test]
    fn test_binomial_libstdcxx_reference_large_trials() {
        // Expected values from GCC 14.4 (libstdc++, glibc, x86_64), seed 7.
        // t >= 2^27 makes libstdc++'s `32 * _M_t` wrap in `uint32_t`; t > 2^32
        // uses `binomial_distribution<uint64_t>`. The trailing raw output checks
        // that the same number of engine draws was consumed.
        let (got, next) = draw(
            7,
            &[
                (200_000_000, 0.3),
                (200_000_000, 1e-6),
                (3_000_000_000, 0.5),
                (3_000_000_000, 0.999),
                (5_000_000_000, 0.25),
                (1_000_000_000_000, 1e-9),
            ],
        );
        assert_eq!(
            got,
            [60012186, 200, 1500032510, 2997001530, 1250065682, 1077]
        );
        assert_eq!(next, 1571487242);
    }
}
