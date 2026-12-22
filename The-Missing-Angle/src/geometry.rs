//! Exact forbidden-interior predicates. Only metric evaluations use floats.
use std::cmp::{max, min};
pub const UNIT: i32 = 240;
pub const WIDTH: i32 = 24;
pub const HEIGHT: i32 = 18;
pub const SIZES: [usize; 4] = [4, 8, 16, 32];
pub const SCALES: [i32; 5] = [1, 2, 4, 8, 16];

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Pt(pub i32, pub i32);
impl Pt {
    pub fn minus(self, b: Self) -> Self {
        Pt(self.0 - b.0, self.1 - b.1)
    }
    pub fn det(self, b: Self) -> i32 {
        self.0 * b.1 - self.1 * b.0
    }
    pub fn dot(self, b: Self) -> i32 {
        self.0 * b.0 + self.1 * b.1
    }
    pub fn len(self) -> f64 {
        (self.dot(self) as f64).sqrt()
    }
    pub fn inside_box(self) -> bool {
        (0..=WIDTH * UNIT).contains(&self.0) && (0..=HEIGHT * UNIT).contains(&self.1)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Rect(pub Pt, pub Pt);
#[derive(Clone, Copy, Debug)]
struct Frac(i32, i32);
impl Frac {
    fn lt(self, b: Self) -> bool {
        (self.0 as i64) * (b.1 as i64) < (self.1 as i64) * (b.0 as i64)
    }
}
impl Rect {
    pub fn corners(self) -> [Pt; 4] {
        let Rect(Pt(x, y), Pt(xx, yy)) = self;
        [Pt(x, y), Pt(x, yy), Pt(xx, y), Pt(xx, yy)]
    }
    pub fn excludes(self, p: Pt) -> bool {
        self.0 .0 < p.0 && p.0 < self.1 .0 && self.0 .1 < p.1 && p.1 < self.1 .1
    }
    pub fn disjoint(self, r: Self) -> bool {
        self.1 .0 < r.0 .0 || r.1 .0 < self.0 .0 || self.1 .1 < r.0 .1 || r.1 .1 < self.0 .1
    }
    // t lies in [0,1]. Each nonconstant coordinate clips to an OPEN
    // interval. A positive-width intersection is necessary and sufficient
    // for an interior hit. On a constant coordinate the rejection is strict.
    pub fn hits(self, a: Pt, b: Pt) -> bool {
        let Rect(Pt(x0, y0), Pt(x1, y1)) = self;
        if max(a.0, b.0) <= x0 || min(a.0, b.0) >= x1 || max(a.1, b.1) <= y0 || min(a.1, b.1) >= y1
        {
            return false;
        }
        let mut l = Frac(0, 1);
        let mut h = Frac(1, 1);
        for (p, z, lo, hi) in [(a.0, b.0, x0, x1), (a.1, b.1, y0, y1)] {
            if z == p {
                continue;
            } // strictly inside this slab after rejection above
            let (u, v) = if p < z {
                (Frac(lo - p, z - p), Frac(hi - p, z - p))
            } else {
                (Frac(p - hi, p - z), Frac(p - lo, p - z))
            };
            if l.lt(u) {
                l = u
            };
            if v.lt(h) {
                h = v
            };
        }
        l.lt(h)
    }
}

pub struct Case {
    pub name: String,
    pub start: Pt,
    pub end: Pt,
    pub rects: Vec<Rect>,
}
impl Case {
    pub fn clear(&self, a: Pt, b: Pt) -> bool {
        !self.rects.iter().any(|r| r.hits(a, b))
    }
}
fn ticks(s: &str) -> i32 {
    let (a, b) = s.split_once('.').unwrap_or((s, ""));
    let d = 10_i32.pow(b.len() as u32);
    let num = a.parse::<i32>().unwrap() * d
        + if b.is_empty() {
            0
        } else {
            b.parse::<i32>().unwrap()
        };
    assert!(num >= 0 && num * UNIT % d == 0);
    num * UNIT / d
}
pub fn load_cases(input: &str, panel: &str) -> Vec<Case> {
    let mut cases = Vec::new();
    assert_eq!(
        input.lines().next(),
        Some("id,split,sx,sy,gx,gy,rectangles")
    );
    for line in input.lines().skip(1) {
        let ts: Vec<&str> = line.split(',').collect();
        assert_eq!(ts.len(), 7);
        assert!(matches!(ts[1], "control" | "phase" | "held"));
        if (panel == "held") != (ts[1] == "held") {
            continue;
        }
        let start = Pt(ticks(ts[2]), ticks(ts[3]));
        let end = Pt(ticks(ts[4]), ticks(ts[5]));
        assert_ne!(start, end);
        let mut rects = Vec::new();
        for rs in ts[6].split('|').filter(|s| !s.is_empty()) {
            let v: Vec<_> = rs.split_whitespace().map(ticks).collect();
            assert_eq!(v.len(), 4);
            assert!(0 < v[0] && v[0] < v[2] && v[2] < WIDTH * UNIT);
            assert!(0 < v[1] && v[1] < v[3] && v[3] < HEIGHT * UNIT);
            let r = Rect(Pt(v[0], v[1]), Pt(v[2], v[3]));
            assert!(rects.iter().all(|&other| r.disjoint(other)));
            rects.push(r);
        }
        for p in [start, end] {
            assert!(p.inside_box() && p.0 % UNIT == 0 && p.1 % UNIT == 0);
            assert!(rects.iter().all(|r| !r.excludes(p)));
        }
        cases.push(Case {
            name: ts[0].to_string(),
            start,
            end,
            rects,
        });
    }
    cases
}

pub fn turns(path: &[Pt]) -> usize {
    path.windows(3)
        .filter(|w| {
            let u = w[1].minus(w[0]);
            let v = w[2].minus(w[1]);
            u.det(v) != 0 || u.dot(v) <= 0
        })
        .count()
}
pub fn euclidean(path: &[Pt]) -> f64 {
    path.windows(2).map(|w| w[1].minus(w[0]).len()).sum::<f64>() / UNIT as f64
}

fn gcd(mut a: i32, mut b: i32) -> i32 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}
pub fn directions(k: usize) -> Vec<Pt> {
    let r = match k {
        4 | 8 => 1,
        16 => 2,
        32 => 3,
        _ => panic!("unsupported k"),
    };
    let mut v = Vec::new();
    for y in -r..=r {
        for x in -r..=r {
            if gcd(i32::abs(x), i32::abs(y)) == 1 && (k != 4 || x * y == 0) {
                v.push(Pt(x, y));
            }
        }
    }
    assert_eq!(v.len(), k);
    v
}
// In a quadrant every adjacent pair has determinant one. If d=a*u+b*v,
// det(d,v)=a and det(u,d)=b. The polygonal norm extends step costs to
// arbitrary continuous displacements. Here d is measured in integer ticks.
pub fn norm(d: Pt, k: usize) -> f64 {
    if k == 0 {
        return d.len();
    }
    let d = Pt(d.0.abs(), d.1.abs());
    let mut rays: Vec<Pt> = directions(k)
        .into_iter()
        .filter(|p| p.0 >= 0 && p.1 >= 0)
        .collect();
    rays.sort_by(|a, b| b.det(*a).cmp(&0));
    for e in rays.windows(2) {
        let (u, v) = (e[0], e[1]);
        assert_eq!(u.det(v), 1);
        let (a, b) = (d.det(v), u.det(d));
        if a >= 0 && b >= 0 {
            return a as f64 * u.len() + b as f64 * v.len();
        }
    }
    unreachable!()
}
