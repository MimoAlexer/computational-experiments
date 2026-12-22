//! Dense samples and the cell-wise reference for the reconstructed zero set.
use crate::model::{Ray, Shape, EPS, FAR, V};

pub struct Grid {
    pub h: f64,
    origin: V,
    n: usize,
    data: Vec<f64>,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Roots {
    pub zero: Option<f64>,
    pub epsilon: Option<f64>,
    pub near: bool,
}

fn lerp(a: f64, b: f64, t: f64) -> f64 {
    a + (b - a) * t
}

impl Grid {
    pub fn new(shape: Shape, h: f64, offset: V) -> Self {
        // Rays stay in a ball of radius sqrt(3^2 + 2*1.75^2) < 4.
        let k = (4. / h).ceil() as usize + 1;
        let n = 2 * k + 1;
        let origin = (offset - V(k as f64, k as f64, k as f64)) * h;
        let mut data = Vec::with_capacity(n * n * n);
        for z in 0..n {
            for y in 0..n {
                for x in 0..n {
                    let p = origin + V(x as f64, y as f64, z as f64) * h;
                    data.push(shape.distance(p));
                }
            }
        }
        Self { h, origin, n, data }
    }
    pub fn nodes(&self) -> usize {
        self.data.len()
    }
    fn corners(&self, [x, y, z]: [usize; 3]) -> [f64; 8] {
        let n = self.n;
        assert!(
            x + 1 < n && y + 1 < n && z + 1 < n,
            "ray outside sampled grid"
        );
        let i = (z * n + y) * n + x;
        let j = i + n * n;
        let a = &self.data;
        [
            a[i],
            a[i + 1],
            a[i + n],
            a[i + n + 1],
            a[j],
            a[j + 1],
            a[j + n],
            a[j + n + 1],
        ]
    }
    pub fn at(&self, p: V) -> f64 {
        let V(x, y, z) = (p - self.origin) * (1. / self.h);
        assert!(x >= 0. && y >= 0. && z >= 0.);
        let a = self.corners([x as usize, y as usize, z as usize]);
        let (x, y, z) = (x.fract(), y.fract(), z.fract());
        lerp(
            lerp(lerp(a[0], a[1], x), lerp(a[2], a[3], x), y),
            lerp(lerp(a[4], a[5], x), lerp(a[6], a[7], x), y),
            z,
        )
    }
    /// Visit intervals between grid planes. The polynomial inside each is cubic
    /// even though interpolation is linear in each individual coordinate.
    pub fn roots(&self, ray: Ray) -> Roots {
        let p = ((ray.o - self.origin) * (1. / self.h)).components();
        let d = (ray.d * (1. / self.h)).components();
        let mut cell = p.map(|x| x.floor() as usize);
        let boundary = |j: usize, c: usize| -> f64 {
            if d[j] == 0. {
                return f64::INFINITY;
            }
            let plane = c + usize::from(d[j] > 0.);
            (plane as f64 - p[j]) / d[j]
        };
        let mut exits: [f64; 3] = std::array::from_fn(|j| boundary(j, cell[j]));
        let mut left = 0.;
        let mut result = Roots::default();
        for _ in 0..(3 * self.n + 3) {
            let right = exits[0].min(exits[1]).min(exits[2]).min(FAR);
            if right > left {
                let a = self.corners(cell);
                // A trilinear value is a convex combination of these eight nodes.
                if a.iter().any(|&v| v <= EPS + 1e-12) {
                    let frac = |t: f64| {
                        std::array::from_fn(|j| (p[j] + d[j] * t - cell[j] as f64).clamp(0., 1.))
                    };
                    let poly = Cubic::segment(a, frac(left), frac(right));
                    poly.search(left, right, &mut result);
                    if result.zero.is_some() {
                        return result;
                    }
                }
            }
            if right >= FAR {
                return result;
            }
            for j in 0..3 {
                if exits[j] <= right {
                    if d[j] > 0. {
                        cell[j] += 1;
                    } else {
                        cell[j] -= 1;
                    }
                    exits[j] = boundary(j, cell[j]);
                }
            }
            left = right;
        }
        panic!("grid traversal failed to terminate");
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Cubic(pub [f64; 4]);
impl Cubic {
    /// Coefficients in increasing powers of s, 0 <= s <= 1.
    fn blend(a: Self, b: Self, lo: f64, hi: f64) -> Self {
        Self(std::array::from_fn(|i| {
            let carry = if i == 0 {
                0.
            } else {
                (b.0[i - 1] - a.0[i - 1]) * (hi - lo)
            };
            lerp(a.0[i], b.0[i], lo) + carry
        }))
    }
    pub fn segment(a: [f64; 8], lo: [f64; 3], hi: [f64; 3]) -> Self {
        let f = a.map(|v| Self([v, 0., 0., 0.]));
        let x = |i| Self::blend(f[i], f[i + 1], lo[0], hi[0]);
        let y = |i| Self::blend(x(i), x(i + 2), lo[1], hi[1]);
        Self::blend(y(0), y(4), lo[2], hi[2])
    }
    pub fn eval(self, s: f64) -> f64 {
        let [a, b, c, d] = self.0;
        ((d * s + c) * s + b) * s + a
    }
    /// Positive interior derivative roots, sorted, followed by 1.
    fn cuts(self) -> ([f64; 3], usize) {
        let [_, c, b, a] = self.0;
        let (a, b) = (3. * a, 2. * b);
        let mut cuts = [1.; 3];
        let mut n = 0;
        let mut insert = |x: f64| {
            if x > 0. && x < 1. {
                cuts[n] = x;
                n += 1;
            }
        };
        if a == 0. {
            if b != 0. {
                insert(-c / b);
            }
        } else {
            let disc = b * b - 4. * a * c;
            if disc >= 0. {
                let q = -0.5 * (b + disc.sqrt().copysign(b));
                if q != 0. {
                    insert(q / a);
                    insert(c / q);
                } else {
                    insert(-b / (2. * a));
                }
            }
        }
        if n == 2 && cuts[0] > cuts[1] {
            cuts.swap(0, 1);
        }
        (cuts, n + 1)
    }
    /// First point of a monotone interval at or below a threshold.
    fn solve(self, mut a: f64, mut b: f64, level: f64) -> f64 {
        if self.eval(a) <= level {
            return a;
        }
        // A tangent at the right endpoint can round to zero early under bisection.
        if self.eval(b) == level {
            return b;
        }
        for _ in 0..48 {
            let mid = 0.5 * (a + b);
            if self.eval(mid) <= level {
                b = mid;
            } else {
                a = mid;
            }
        }
        b
    }
    pub fn search(self, left: f64, right: f64, result: &mut Roots) {
        let (cuts, n) = self.cuts();
        let mut a = 0.;
        let mut va = self.eval(0.);
        let near = |v: f64| v.abs() <= 1e-12 || (v - EPS).abs() <= 1e-12;
        result.near |= near(va);
        for &b in &cuts[..n] {
            let vb = self.eval(b);
            result.near |= near(vb);
            if va.min(vb) <= EPS && result.epsilon.is_none() {
                result.epsilon = Some(lerp(left, right, self.solve(a, b, EPS)));
            }
            if va.min(vb) <= 0. {
                result.zero = Some(lerp(left, right, self.solve(a, b, 0.)));
                return;
            }
            a = b;
            va = vb;
        }
    }
}
