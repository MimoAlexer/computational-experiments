//! Generate continuous test fields, quantize and reduce in a common light space.
use crate::dither::{mix, quantize, uniform};
use std::f64::consts::TAU;

pub const N: usize = 512;
pub const SEEDS: usize = 16;
pub const ANGLES: [usize; 5] = [0, 15, 30, 45, 90];
pub const OFFSETS: [(usize, usize); 8] = [
    (0, 0),
    (1, 0),
    (0, 1),
    (1, 1),
    (7, 11),
    (31, 23),
    (16, 32),
    (63, 61),
];
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub enum Scene {
    Shadow,
    Mid,
    Steep,
    Curved,
}
pub const PLANES: [Scene; 3] = [Scene::Shadow, Scene::Mid, Scene::Steep];
impl Scene {
    pub fn name(self) -> &'static str {
        match self {
            Self::Shadow => "shadow",
            Self::Mid => "midtone",
            Self::Steep => "steep",
            Self::Curved => "curved",
        }
    }
}
#[derive(Clone, Copy)]
pub struct Case {
    pub scene: Scene,
    pub seed: usize,
    pub angle: usize,
    pub group: &'static str,
    pub offset: (usize, usize),
}
impl Case {
    pub fn key(self) -> u64 {
        let master = if self.scene == Scene::Curved {
            0x686f6c646f757421
        } else {
            0x6772616469656e74
        };
        mix(master ^ self.seed as u64)
    }
    pub fn white_key(self) -> u64 {
        mix(self.key() ^ 0x77686974655f6b79)
    }
    pub fn jitter(self) -> f64 {
        uniform(self.key()) - 0.5
    }
    pub fn id(self) -> String {
        format!(
            "{}_{}_s{:02}_a{:02}_x{}_y{}",
            self.group,
            self.scene.name(),
            self.seed,
            self.angle,
            self.offset.0,
            self.offset.1
        )
    }
    pub fn generate(self) -> Vec<f64> {
        let (dx, dy) = if self.group == "phase" {
            (0, 0)
        } else {
            self.offset
        };
        let coord = |i: usize| (i as f64 + 0.5) / N as f64 - 0.5;
        let mut data = Vec::with_capacity(N * N);
        let jitter = self.jitter();
        if self.scene == Scene::Curved {
            // Held out: a smoothly rounded, off-center cone plus faint structured texture.
            let mut waves = Vec::new();
            for j in 0..6_u64 {
                let u = |k: u64| uniform(self.key() ^ (0x7465787400000000 + 3 * j + k));
                let (s, c) = (TAU * u(0)).sin_cos();
                let freq = 12.0 + 74.0 * u(1);
                waves.push((c * freq, s * freq, u(2)));
            }
            for y in 0..N {
                for x in 0..N {
                    let (u, v) = (coord(x + dx), coord(y + dy));
                    let r = ((u + 0.17).powi(2) + (v - 0.09).powi(2) + 0.0025).sqrt();
                    let chirp = 0.24 * (TAU * (5.0 * u + 44.0 * u * u + 7.0 * v)).sin();
                    let texture = waves
                        .iter()
                        .map(|&(a, b, p)| 0.085 * (TAU * (a * u + b * v + p)).cos())
                        .sum::<f64>();
                    data.push(34.5 + jitter + 25.0 * r + chirp + texture);
                }
            }
        } else {
            let (base, span) = match self.scene {
                Scene::Shadow => (9.5, 6.5),
                Scene::Mid => (51.5, 18.5),
                Scene::Steep => (127.5, 128.5),
                _ => unreachable!(),
            };
            let (s, c) = match self.angle {
                0 => (0.0, 1.0),
                90 => (1.0, 0.0),
                a => (a as f64).to_radians().sin_cos(),
            };
            for y in 0..N {
                for x in 0..N {
                    data.push(base + jitter + span * (coord(x + dx) * c + coord(y + dy) * s));
                }
            }
        }
        assert!(
            data.iter().all(|&v| v > 0.0 && v < 255.0),
            "reference outside gamut"
        );
        data
    }
    pub fn archive(self) -> bool {
        match self.group {
            "main" => (self.seed, self.angle) == (0, 0) || (self.seed, self.angle) == (1, 45),
            "holdout" => self.seed == 0 || self.seed == 15,
            "crop" | "phase" => {
                self.scene == Scene::Mid && self.seed == 2 && self.offset == (7, 11)
            }
            _ => false,
        }
    }
}
pub fn cases(pass: &str) -> Vec<Case> {
    let mut out = Vec::new();
    for seed in 0..SEEDS {
        match pass {
            "main" => {
                for scene in PLANES {
                    for angle in ANGLES {
                        out.push(Case {
                            scene,
                            seed,
                            angle,
                            group: "main",
                            offset: (0, 0),
                        })
                    }
                }
            }
            "sensitivity" => {
                for scene in [Scene::Shadow, Scene::Mid] {
                    for group in ["crop", "phase"] {
                        for &offset in &OFFSETS[1..] {
                            out.push(Case {
                                scene,
                                seed,
                                angle: 15,
                                group,
                                offset,
                            })
                        }
                    }
                }
            }
            "holdout" => out.push(Case {
                scene: Scene::Curved,
                seed,
                angle: 0,
                group: "holdout",
                offset: (0, 0),
            }),
            _ => panic!("pass must be main, sensitivity or holdout"),
        }
    }
    out
}
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub enum Pipe {
    Linear,
    Srgb,
}
pub const PIPES: [Pipe; 2] = [Pipe::Linear, Pipe::Srgb];
impl Pipe {
    pub fn name(self) -> &'static str {
        if self == Self::Linear {
            "linear"
        } else {
            "srgb"
        }
    }
    pub fn encode(self, light: f64) -> f64 {
        if self == Self::Linear {
            return light;
        }
        let l = light / 255.0;
        255.0
            * if l <= 0.0031308 {
                12.92 * l
            } else {
                1.055 * l.powf(1.0 / 2.4) - 0.055
            }
    }
    pub fn decode(self, code: f64) -> f64 {
        if self == Self::Linear {
            return code;
        }
        let c = code / 255.0;
        255.0
            * if c <= 0.04045 {
                c / 12.92
            } else {
                ((c + 0.055) / 1.055).powf(2.4)
            }
    }
    pub fn table(self) -> [f64; 256] {
        std::array::from_fn(|i| self.decode(i as f64))
    }
}
pub fn mean2(a: &[f64], n: usize) -> Vec<f64> {
    assert_eq!(a.len(), n * n);
    assert_eq!(n % 2, 0);
    let mut b = Vec::with_capacity(n * n / 4);
    for y in (0..n).step_by(2) {
        for x in (0..n).step_by(2) {
            let i = y * n + x;
            b.push(((a[i] + a[i + 1]) + (a[i + n] + a[i + n + 1])) * 0.25);
        }
    }
    b
}
/// Return continuous encoded box means, then the final nearest codes. Within
/// the straight sRGB toe take the exact integer-code mean to preserve ties.
pub fn encode_reduced(pipe: Pipe, light: &[f64], codes: &[u8], n: usize) -> (Vec<f64>, Vec<u8>) {
    let mut values = Vec::with_capacity(light.len());
    let mut rounded = Vec::with_capacity(light.len());
    for (j, &u) in light.iter().enumerate() {
        let i = (j / (n / 2)) * 2 * n + (j % (n / 2)) * 2;
        let q = if pipe == Pipe::Srgb
            && u <= 10.0 / 12.92
            && [i, i + 1, i + n, i + n + 1].iter().all(|&k| codes[k] <= 10)
        {
            (codes[i] as f64 + codes[i + 1] as f64 + codes[i + n] as f64 + codes[i + n + 1] as f64)
                * 0.25
        } else {
            pipe.encode(u)
        };
        values.push(q);
        rounded.push(quantize(q, 0.5));
    }
    (values, rounded)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn srgb_reference_and_endpoints() {
        for pipe in PIPES {
            for q in 0..=255 {
                assert!((pipe.encode(pipe.decode(q as f64)) - q as f64).abs() < 2e-13);
            }
        }
        assert!((Pipe::Srgb.decode(127.5) / 255.0 - 0.21404114048223255).abs() < 1e-15);
        assert!((Pipe::Srgb.decode(10.0) - 10.0 / 12.92).abs() < 1e-15);
        assert!((Pipe::Srgb.encode(0.003 * 255.0) - 0.003 * 255.0 * 12.92).abs() < 2e-15);
    }
    #[test]
    fn block_means_and_impulse() {
        let a: Vec<_> = (0..16).map(|i| i as f64).collect();
        assert_eq!(mean2(&a, 4), [2.5, 4.5, 10.5, 12.5]);
        let mut spike = [0.0; 16];
        spike[6] = 1.0;
        assert_eq!(mean2(&spike, 4), [0.0, 0.25, 0.0, 0.0]);
    }
    #[test]
    fn recoding_half_and_curve() {
        for pipe in PIPES {
            for b in [8u8, 100u8] {
                let q = [b, b + 1, b + 1, b];
                let u = q.map(|c| pipe.decode(c as f64));
                let (z, out) = encode_reduced(pipe, &mean2(&u, 2), &q, 2);
                assert_eq!(out, [b + 1]);
                if pipe == Pipe::Srgb && b > 10 {
                    assert!(z[0] > b as f64 + 0.5)
                } else {
                    assert_eq!(z[0], b as f64 + 0.5)
                }
            }
        }
    }
    #[test]
    fn crop_overlap_and_phase_invariance() {
        let base = Case {
            scene: Scene::Mid,
            seed: 2,
            angle: 15,
            group: "main",
            offset: (0, 0),
        };
        let a = base.generate();
        let b = Case {
            group: "crop",
            offset: (7, 11),
            ..base
        }
        .generate();
        let c = Case {
            group: "phase",
            offset: (7, 11),
            ..base
        }
        .generate();
        assert_eq!(a, c);
        for y in 0..N - 11 {
            assert_eq!(a[(y + 11) * N + 7..(y + 12) * N], b[y * N..(y + 1) * N - 7]);
        }
        assert_eq!(cases("main").len(), 240);
        assert_eq!(cases("sensitivity").len(), 448);
    }
}
