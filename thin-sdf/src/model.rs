//! Closed-form world geometry and deterministic orthographic rays.
use std::ops::{Add, Mul, Sub};

pub const FAR: f64 = 6.;
pub const EPS: f64 = 1e-4;
pub const LIMIT: u16 = 512;
pub const SEED: u64 = 0x5344465f5448494e;
pub const N: usize = 40;
pub const PHASES: usize = 8;
pub const H: [f64; 3] = [0.0625, 0.125, 0.25];
pub const RATIOS: [f64; 6] = [0.125, 0.25, 0.5, 1., 2., 4.];
pub const ANGLES: [u32; 3] = [0, 60, 82];
pub const R: f64 = 1.16;
pub const HALF_HEIGHT: f64 = 0.375;

#[derive(Clone, Copy, Debug, Default)]
pub struct V(pub f64, pub f64, pub f64);

impl Add for V {
    type Output = Self;
    fn add(self, v: Self) -> Self {
        V(self.0 + v.0, self.1 + v.1, self.2 + v.2)
    }
}
impl Sub for V {
    type Output = Self;
    fn sub(self, v: Self) -> Self {
        V(self.0 - v.0, self.1 - v.1, self.2 - v.2)
    }
}
impl Mul<f64> for V {
    type Output = Self;
    fn mul(self, s: f64) -> Self {
        V(self.0 * s, self.1 * s, self.2 * s)
    }
}
impl V {
    pub fn dot(self, v: Self) -> f64 {
        self.0 * v.0 + self.1 * v.1 + self.2 * v.2
    }
    pub fn len(self) -> f64 {
        self.dot(self).sqrt()
    }
    pub fn cross(self, v: Self) -> Self {
        V(
            self.1 * v.2 - self.2 * v.1,
            self.2 * v.0 - self.0 * v.2,
            self.0 * v.1 - self.1 * v.0,
        )
    }
    pub fn components(self) -> [f64; 3] {
        [self.0, self.1, self.2]
    }
}
#[derive(Clone, Copy, Debug)]
pub struct Ray {
    pub o: V,
    pub d: V,
}
impl Ray {
    pub fn at(self, t: f64) -> V {
        self.o + self.d * t
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Frame {
    pub x: V,
    pub y: V,
    pub z: V,
}
impl Frame {
    pub fn new() -> Self {
        let x = V(3., 2., 0.) * (1. / 13f64.sqrt());
        let z = V(2., -3., 6.) * (1. / 7.);
        Self {
            x,
            y: z.cross(x),
            z,
        }
    }
    pub fn to_local(self, p: V) -> V {
        V(p.dot(self.x), p.dot(self.y), p.dot(self.z))
    }
    pub fn world(self, p: V) -> V {
        self.x * p.0 + self.y * p.1 + self.z * p.2
    }
    pub fn ray(self, u: f64, v: f64, angle: u32) -> Ray {
        let (s, c) = (angle as f64).to_radians().sin_cos();
        let d = self.world(V(0., s, -c));
        Ray {
            o: self.world(V(u, v * c, v * s)) - d * (FAR / 2.),
            d,
        }
    }
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Scene {
    Plate,
    Ring,
    Bead,
}
impl Scene {
    pub fn name(self) -> &'static str {
        match self {
            Self::Plate => "plate",
            Self::Ring => "ring",
            Self::Bead => "bead",
        }
    }
}
#[derive(Clone, Copy, Debug)]
pub struct Shape {
    pub kind: Scene,
    pub frame: Frame,
    pub width: f64,
}

/// A closed interval on the ray. Touching counts as intersection.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Iv {
    pub lo: f64,
    pub hi: f64,
}
impl Iv {
    fn clip(self, other: Self) -> Option<Self> {
        let lo = self.lo.max(other.lo);
        let hi = self.hi.min(other.hi);
        (hi >= lo).then_some(Self { lo, hi })
    }
    fn all() -> Self {
        Self {
            lo: f64::NEG_INFINITY,
            hi: f64::INFINITY,
        }
    }
    fn slab(o: f64, d: f64, half: f64) -> Option<Self> {
        if d.abs() < 1e-14 {
            return (o.abs() <= half).then_some(Self::all());
        }
        let a = (-half - o) / d;
        let b = (half - o) / d;
        Some(Self {
            lo: a.min(b),
            hi: a.max(b),
        })
    }
    /// Solve a*t^2+2*b*t+c <= 0. Negative discriminant means a miss.
    fn quad(a: f64, b: f64, c: f64) -> Option<Self> {
        if a < 1e-28 {
            return (c <= 0.).then_some(Self::all());
        }
        let disc = b * b - a * c;
        if disc < 0. {
            return None;
        }
        let root = disc.sqrt();
        let q = -b - root.copysign(b);
        if q == 0. {
            return Some(Self { lo: 0., hi: 0. });
        }
        let t0 = q / a;
        let t1 = c / q;
        Some(Self {
            lo: t0.min(t1),
            hi: t0.max(t1),
        })
    }
}

impl Shape {
    pub fn new(kind: Scene, width: f64) -> Self {
        Self {
            kind,
            frame: Frame::new(),
            width,
        }
    }
    /// Product of intervals in local xyz, or in (radius, axial height).
    /// Inside use the nearest face. Outside combine distances by Euclidean norm.
    pub fn distance(self, p: V) -> f64 {
        let V(x, y, z) = self.frame.to_local(p);
        let (a, b, c) = match self.kind {
            Scene::Plate => (x.abs() - 1.5, y.abs() - 1., z.abs() - 0.5 * self.width),
            Scene::Ring => (
                ((x * x + y * y).sqrt() - R).abs() - 0.5 * self.width,
                z.abs() - HALF_HEIGHT,
                f64::NEG_INFINITY,
            ),
            Scene::Bead => return p.len() - 0.5 * self.width,
        };
        V(a.max(0.), b.max(0.), c.max(0.)).len() + a.max(b).max(c).min(0.)
    }
    pub fn first(self, ray: Ray) -> Option<Iv> {
        let range = Iv { lo: 0., hi: FAR };
        let V(x, y, z) = self.frame.to_local(ray.o);
        let V(dx, dy, dz) = self.frame.to_local(ray.d);
        let half = 0.5 * self.width;
        match self.kind {
            Scene::Plate => range
                .clip(Iv::slab(x, dx, 1.5)?)?
                .clip(Iv::slab(y, dy, 1.)?)?
                .clip(Iv::slab(z, dz, half)?),
            Scene::Ring => {
                let a = dx * dx + dy * dy;
                let b = x * dx + y * dy;
                let disk = |r: f64| Iv::quad(a, b, x * x + y * y - r * r);
                let outer = range
                    .clip(Iv::slab(z, dz, HALF_HEIGHT)?)?
                    .clip(disk(R + half)?)?;
                // Subtract the *open* bore, retaining the first material segment.
                if a < 1e-28 {
                    return (x * x + y * y >= (R - half).powi(2)).then_some(outer);
                }
                match disk(R - half) {
                    Some(inner)
                        if inner.lo < inner.hi && outer.lo > inner.lo && outer.lo < inner.hi =>
                    {
                        (inner.hi <= outer.hi).then_some(Iv {
                            lo: inner.hi,
                            hi: outer.hi,
                        })
                    }
                    Some(inner) if inner.lo < inner.hi && outer.lo <= inner.lo => Some(Iv {
                        lo: outer.lo,
                        hi: outer.hi.min(inner.lo),
                    }),
                    _ => Some(outer),
                }
            }
            Scene::Bead => range.clip(Iv::quad(
                ray.d.dot(ray.d),
                ray.o.dot(ray.d),
                ray.o.dot(ray.o) - half * half,
            )?),
        }
    }
}

pub struct SplitMix(pub u64);
impl SplitMix {
    pub fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        ((z ^ (z >> 31)) >> 11) as f64 / 9007199254740992.
    }
}
pub fn offsets() -> [V; PHASES] {
    let mut r = SplitMix(SEED);
    std::array::from_fn(|_| V(r.uniform(), r.uniform(), r.uniform()))
}
pub fn rays(n: usize, angle: u32, jitter: bool) -> Vec<Ray> {
    let frame = Frame::new();
    let mut r = SplitMix(SEED ^ 1);
    let mut sensor =
        |i| ((i as f64 + if jitter { r.uniform() } else { 0.5 }) / n as f64 - 0.5) * 3.5;
    (0..n * n)
        .map(|i| frame.ray(sensor(i % n), sensor(i / n), angle))
        .collect()
}
