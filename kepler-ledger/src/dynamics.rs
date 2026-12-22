use std::f64::consts::{PI, TAU};
use std::ops::{Add, Mul, Sub};

#[derive(Clone, Copy, Default, Debug)]
pub struct Vec2(pub f64, pub f64);
impl Vec2 {
    pub fn dot(self, b: Self) -> f64 {
        self.0 * b.0 + self.1 * b.1
    }
    pub fn cross(self, b: Self) -> f64 {
        self.0 * b.1 - self.1 * b.0
    }
    pub fn len(self) -> f64 {
        self.dot(self).sqrt()
    }
    pub fn angle_to(self, b: Self) -> f64 {
        self.cross(b).atan2(self.dot(b))
    }
}
impl Add for Vec2 {
    type Output = Vec2;
    fn add(self, b: Vec2) -> Vec2 {
        Vec2(self.0 + b.0, self.1 + b.1)
    }
}
impl Sub for Vec2 {
    type Output = Vec2;
    fn sub(self, b: Vec2) -> Vec2 {
        Vec2(self.0 - b.0, self.1 - b.1)
    }
}
impl Mul<f64> for Vec2 {
    type Output = Vec2;
    fn mul(self, b: f64) -> Vec2 {
        Vec2(self.0 * b, self.1 * b)
    }
}
#[derive(Clone, Copy, Default, Debug)]
pub struct State {
    pub q: Vec2,
    pub v: Vec2,
}
impl State {
    pub fn energy(self) -> f64 {
        0.5 * self.v.dot(self.v) - 1.0 / self.q.len()
    }
    pub fn angular(self) -> f64 {
        self.q.cross(self.v)
    }
    pub fn distance(self, b: Self) -> f64 {
        let dq = self.q - b.q;
        let dv = self.v - b.v;
        (dq.dot(dq) + dv.dot(dv)).sqrt()
    }
}
/// Dimensionless reference. All calls here have 0 <= e < 1, m >= 0.
/// Reduce the mean anomaly before solving the monotone scalar equation.
pub fn kepler(e: f64, m: f64) -> (State, f64, f64) {
    let rev = (m / TAU).floor();
    let red = m - rev * TAU;
    let mut lo = 0.0;
    let mut hi = TAU;
    for _ in 0..64 {
        let mid = 0.5 * (lo + hi);
        if mid - e * mid.sin() < red {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let u = if red == 0.0 { 0.0 } else { 0.5 * (lo + hi) };
    let (s, c) = u.sin_cos();
    let beta = (1.0 - e * e).sqrt();
    let q = Vec2(c - e, beta * s);
    let v = Vec2(-s, beta * c) * (1.0 / (1.0 - e * c));
    let mut theta = q.1.atan2(q.0);
    if theta < 0.0 {
        theta += TAU;
    }
    (State { q, v }, theta + rev * TAU, u)
}
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Method {
    Explicit,
    Symplectic,
    Verlet,
    Rk4,
}
pub const METHODS: [Method; 4] = [
    Method::Explicit,
    Method::Symplectic,
    Method::Verlet,
    Method::Rk4,
];
impl Method {
    pub fn name(self) -> &'static str {
        match self {
            Self::Explicit => "explicit",
            Self::Symplectic => "symplectic",
            Self::Verlet => "verlet",
            Self::Rk4 => "rk4",
        }
    }
    pub fn steps(self, work: bool, budget: usize) -> usize {
        match (self, work) {
            (Self::Verlet, true) => budget - 1,
            (Self::Rk4, true) => {
                assert_eq!(budget % 4, 0);
                budget / 4
            }
            _ => budget,
        }
    }
    pub fn cost(self, n: usize) -> usize {
        match self {
            Self::Rk4 => 4 * n,
            Self::Verlet => n + 1,
            _ => n,
        }
    }
}
/// Evaluations are charged here only. The independent reference and
/// diagnostics never participate in the numerical time step.
pub struct Stepper {
    pub method: Method,
    pub calls: usize,
    pub h: f64,
    cache: Vec2,
}
impl Stepper {
    pub fn new(method: Method, h: f64, start: State) -> Self {
        let mut s = Self {
            method,
            h,
            calls: 0,
            cache: Vec2::default(),
        };
        if method == Method::Verlet {
            s.cache = s.force(start.q);
        }
        s
    }
    fn force(&mut self, q: Vec2) -> Vec2 {
        self.calls += 1;
        let r2 = q.dot(q);
        q * (-1.0 / (r2 * r2.sqrt()))
    }
    #[inline]
    pub fn step(&mut self, s: State) -> State {
        let h = self.h;
        let q = s.q;
        let v = s.v;
        match self.method {
            Method::Explicit => State {
                q: q + v * h,
                v: v + self.force(q) * h,
            },
            Method::Symplectic => {
                let vn = v + self.force(q) * h;
                State {
                    q: q + vn * h,
                    v: vn,
                }
            }
            Method::Verlet => {
                let half = v + self.cache * (0.5 * h);
                let qn = q + half * h;
                self.cache = self.force(qn);
                State {
                    q: qn,
                    v: half + self.cache * (0.5 * h),
                }
            }
            Method::Rk4 => {
                let a1 = self.force(q);
                let v2 = v + a1 * (0.5 * h);
                let a2 = self.force(q + v * (0.5 * h));
                let v3 = v + a2 * (0.5 * h);
                let a3 = self.force(q + v2 * (0.5 * h));
                let v4 = v + a3 * h;
                let a4 = self.force(q + v3 * h);
                State {
                    q: q + (v + (v2 + v3) * 2.0 + v4) * (h / 6.0),
                    v: v + (a1 + (a2 + a3) * 2.0 + a4) * (h / 6.0),
                }
            }
        }
    }
}
/// Interpolation for measurements only, never for evolution.
pub fn hermite(a: State, b: State, h: f64, u: f64) -> Vec2 {
    let w = 1.0 - u;
    a.q * (w * w * (1.0 + 2.0 * u))
        + b.q * (u * u * (1.0 + 2.0 * w))
        + (a.v * w - b.v * u) * (h * u * w)
}
/// First descending crossing of the negative x half-axis, localized
/// on the cubic position interpolant by a sign-bracketed scalar solve.
pub fn crossing(method: Method, n: usize, start: State) -> Option<f64> {
    let h = TAU / n as f64;
    let mut z = start;
    let mut solver = Stepper::new(method, h, z);
    for i in 0..n {
        let next = solver.step(z);
        if z.q.1 > 0.0 && next.q.1 <= 0.0 {
            let mut lo = 0.0;
            let mut hi = 1.0;
            for _ in 0..55 {
                let u = 0.5 * (lo + hi);
                if hermite(z, next, h, u).1 > 0.0 {
                    lo = u;
                } else {
                    hi = u;
                }
            }
            let u = 0.5 * (lo + hi);
            if hermite(z, next, h, u).0 < 0.0 {
                return Some((i as f64 + u) * h);
            }
        }
        z = next;
    }
    None
}
/// Endpoint guard. The local angular criterion is conservative and
/// cannot certify the intermediate substeps of an under-resolved path.
pub fn guard(s: State, h: f64, delta: f64) -> &'static str {
    if !s.q.0.is_finite() || !s.q.1.is_finite() || !s.v.0.is_finite() || !s.v.1.is_finite() {
        return "nonfinite";
    }
    let r2 = s.q.dot(s.q);
    if r2 == 0.0 {
        return "singular";
    }
    if !s.energy().is_finite() || !s.angular().is_finite() || !r2.is_finite() {
        return "nonfinite";
    }
    if s.energy() >= 0.0 {
        return "nonnegative_energy";
    }
    if s.angular() <= 0.0 {
        return "orientation";
    }
    if h * s.angular() / r2 >= PI * 0.5 {
        return "rate";
    }
    if delta.abs() >= PI * 0.5 {
        return "angle";
    }
    "ok"
}
