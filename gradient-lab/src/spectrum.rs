//! Dependency-free radix-two FFT. The forward transform is unnormalized.
use std::f64::consts::TAU;
#[derive(Clone, Copy, Debug, Default)]
struct Complex {
    re: f64,
    im: f64,
}
impl Complex {
    fn norm(self) -> f64 {
        self.re * self.re + self.im * self.im
    }
    fn mul(self, z: Self) -> Self {
        Self {
            re: self.re * z.re - self.im * z.im,
            im: self.re * z.im + self.im * z.re,
        }
    }
}
pub struct Plan {
    n: usize,
    rev: Vec<usize>,
    roots: Vec<Complex>,
    window: Vec<f64>,
}
#[derive(Debug, Default, Clone, Copy)]
pub struct Bands {
    pub low: f64,
    pub mid: f64,
    pub high: f64,
    pub fixed: f64,
    pub peak: f64,
    pub kx: i32,
    pub ky: i32,
}
impl Plan {
    pub fn new(n: usize) -> Self {
        assert!(n.is_power_of_two() && n >= 4);
        let rev = (0..n)
            .map(|i| i.reverse_bits() >> (usize::BITS - n.trailing_zeros()))
            .collect();
        let roots = (0..n / 2)
            .map(|i| {
                let (im, re) = (-TAU * i as f64 / n as f64).sin_cos();
                Complex { re, im }
            })
            .collect();
        let window = (0..n)
            .map(|i| 0.5 - 0.5 * (TAU * i as f64 / n as f64).cos())
            .collect();
        Self {
            n,
            rev,
            roots,
            window,
        }
    }
    fn line(&self, a: &mut [Complex]) {
        for (i, &j) in self.rev.iter().enumerate() {
            if i < j {
                a.swap(i, j);
            }
        }
        let mut len = 2;
        while len <= self.n {
            for chunk in a.chunks_exact_mut(len) {
                let (left, right) = chunk.split_at_mut(len / 2);
                for (k, (l, r)) in left.iter_mut().zip(right).enumerate() {
                    let t = r.mul(self.roots[k * (self.n / len)]);
                    let u = *l;
                    *l = Complex {
                        re: u.re + t.re,
                        im: u.im + t.im,
                    };
                    *r = Complex {
                        re: u.re - t.re,
                        im: u.im - t.im,
                    };
                }
            }
            len *= 2;
        }
    }
    fn transform(&self, mut a: Vec<Complex>) -> Vec<Complex> {
        let n = self.n;
        assert_eq!(a.len(), n * n);
        for row in a.chunks_exact_mut(n) {
            self.line(row);
        }
        let mut col = vec![Complex::default(); n];
        for x in 0..n {
            for y in 0..n {
                col[y] = a[y * n + x];
            }
            self.line(&mut col);
            for y in 0..n {
                a[y * n + x] = col[y];
            }
        }
        a
    }
    pub fn bands(&self, errors: &[f64], taper: bool) -> Bands {
        let n = self.n;
        let w = |i: usize| {
            if taper {
                self.window[i / n] * self.window[i % n]
            } else {
                1.0
            }
        };
        let mean = if taper {
            errors
                .iter()
                .enumerate()
                .map(|(i, e)| e * w(i))
                .sum::<f64>()
                / self.window.iter().sum::<f64>().powi(2)
        } else {
            errors.iter().sum::<f64>() / (n * n) as f64
        };
        let sum_w2 = if taper {
            self.window.iter().map(|x| x * x).sum::<f64>().powi(2)
        } else {
            (n * n) as f64
        };
        let a = self.transform(
            errors
                .iter()
                .enumerate()
                .map(|(i, e)| Complex {
                    re: (e - mean) * w(i),
                    im: 0.0,
                })
                .collect(),
        );
        let scale = 1.0 / ((n * n) as f64 * sum_w2);
        let mut out = Bands::default();
        let signed = |k: usize| {
            if k < n / 2 {
                k as i32
            } else {
                k as i32 - n as i32
            }
        };
        for (i, z) in a.iter().enumerate().skip(1) {
            let (x, y) = (signed(i % n), signed(i / n));
            let r2 = (x * x + y * y) as usize;
            let p = z.norm() * scale;
            if 256 * r2 <= n * n {
                out.low += p
            } else if 16 * r2 <= n * n {
                out.mid += p
            } else {
                out.high += p
            }
            if r2 <= 32 * 32 {
                out.fixed += p
            }
            if p > out.peak {
                out.peak = p;
                out.kx = x;
                out.ky = y;
            }
        }
        let total = out.low + out.mid + out.high;
        if total > 0.0 {
            out.peak /= total;
        }
        out
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    fn close(a: f64, b: f64) {
        assert!((a - b).abs() < 3e-12, "{a} vs {b}");
    }
    #[test]
    fn every_bin_vs_direct_dft() {
        for n in [4, 8, 16] {
            let plan = Plan::new(n);
            let data: Vec<f64> = (0..n * n)
                .map(|i| {
                    ((7 * (i % n) + 11 * (i / n) + (i % n) * (i / n)) % 23) as f64 / 16.0
                        - 9.0 / 16.0
                })
                .collect();
            let fft = plan.transform(data.iter().map(|&re| Complex { re, im: 0.0 }).collect());
            for v in 0..n {
                for u in 0..n {
                    let mut expected = Complex::default();
                    for (i, &val) in data.iter().enumerate() {
                        let angle = -TAU * (u * (i % n) + v * (i / n)) as f64 / n as f64;
                        expected.re += val * angle.cos();
                        expected.im += val * angle.sin();
                    }
                    close(expected.re, fft[v * n + u].re);
                    close(expected.im, fft[v * n + u].im);
                }
            }
        }
    }
    #[test]
    fn constant_impulse_and_corners() {
        let p = Plan::new(16);
        let mut a = vec![2.0; 256];
        let b = p.bands(&a, false);
        close(b.low + b.mid + b.high, 0.0);
        a[0] = 3.0;
        let b = p.bands(&a, false);
        close(b.low, 4.0 / 65536.0);
        close(b.peak, 1.0 / 255.0);
        close(b.low + b.mid + b.high, 255.0 / 65536.0);
        for (i, x) in a.iter_mut().enumerate() {
            *x = if (i / 16 + i % 16) % 2 == 0 {
                1.0
            } else {
                -1.0
            };
        }
        let b = p.bands(&a, false);
        close(b.high, 1.0);
        close(b.peak, 1.0);
        assert_eq!((b.kx, b.ky), (-8, -8));
    }
    #[test]
    fn paired_modes_and_band_edges() {
        let p = Plan::new(64);
        for (k, band) in [(4, 0), (5, 1), (16, 1), (17, 2)] {
            let a: Vec<_> = (0..4096)
                .map(|i| (TAU * (i % 64 * k) as f64 / 64.0).cos())
                .collect();
            let b = p.bands(&a, false);
            close([b.low, b.mid, b.high][band], 0.5);
            close(b.peak, 0.5);
            close(b.fixed, 0.5);
            let h = p.bands(&a, true);
            close(h.low + h.mid + h.high, 0.5);
        }
    }
}
