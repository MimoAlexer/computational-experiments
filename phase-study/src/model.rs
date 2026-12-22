use crate::rng::{block, Stream};
use std::f64::consts::PI;
use std::io::{self, Write};

pub const SIDES: [usize; 9] = [10, 15, 20, 25, 30, 40, 50, 75, 100];
pub const SHIFTS: usize = 2048;
pub const FIXED_TRIALS: usize = 1024;
pub const FIXED_N: usize = 25;
pub const METHODS: [&str; 3] = ["grid", "iid", "jitter"];

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[repr(u8)]
pub enum Stage {
    Main = 1,
    Holdout = 2,
}

impl Stage {
    pub fn name(self) -> &'static str {
        match self {
            Self::Main => "main",
            Self::Holdout => "holdout",
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub enum Shape {
    Disk {
        radius: f64,
    },
    Rectangle {
        width: f64,
        height: f64,
        angle_deg: f64,
    },
    Stripe {
        a: usize,
        b: usize,
        percent: usize,
    },
    Annulus {
        outer: f64,
        inner: f64,
    },
}

impl Shape {
    pub fn family(self) -> &'static str {
        match self {
            Self::Disk { .. } => "disk",
            Self::Rectangle { .. } => "rectangle",
            Self::Stripe { .. } => "stripe",
            Self::Annulus { .. } => "annulus",
        }
    }

    /// Truth is evaluated without drawing any points or calling the classifier.
    pub fn area(self) -> f64 {
        match self {
            Self::Disk { radius } => PI * radius * radius,
            Self::Rectangle { width, height, .. } => width * height,
            Self::Stripe { percent, .. } => percent as f64 / 100.0,
            Self::Annulus { outer, inner } => PI * (outer - inner) * (outer + inner),
        }
    }

    pub fn validate(self) {
        match self {
            Self::Disk { radius } => assert!(radius > 0.0 && radius < 0.4),
            Self::Rectangle { width, height, .. } => {
                assert!(width > 0.0 && height > 0.0 && 0.5 * width.hypot(height) < 0.4)
            }
            Self::Stripe { a, percent, .. } => assert!(a > 0 && percent > 0 && percent < 100),
            Self::Annulus { outer, inner } => assert!(outer < 0.4 && inner > 0.0 && inner < outer),
        }
    }

    /// Geometry and membership only. No area oracle is passed to a sampler.
    pub fn place(self, s: Scene) -> Placed {
        let (cx, cy) = (0.5 + s.dx, 0.5 + s.dy);
        match self {
            Self::Disk { radius } => Placed::Disk {
                cx,
                cy,
                r2: radius * radius,
            },
            Self::Annulus { outer, inner } => Placed::Annulus {
                cx,
                cy,
                r2: outer * outer,
                q2: inner * inner,
            },
            Self::Rectangle {
                width,
                height,
                angle_deg,
            } => {
                let (sn, cs) = angle_deg.to_radians().sin_cos();
                Placed::Rectangle {
                    cx,
                    cy,
                    sn,
                    cs,
                    hw: 0.5 * width,
                    hh: 0.5 * height,
                }
            }
            Self::Stripe { a, b, percent } => Placed::Stripe {
                a: a as f64,
                b: b as f64,
                duty: percent as f64 / 100.0,
                phase: s.phase,
            },
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub enum Placed {
    Disk {
        cx: f64,
        cy: f64,
        r2: f64,
    },
    Rectangle {
        cx: f64,
        cy: f64,
        sn: f64,
        cs: f64,
        hw: f64,
        hh: f64,
    },
    Stripe {
        a: f64,
        b: f64,
        duty: f64,
        phase: f64,
    },
    Annulus {
        cx: f64,
        cy: f64,
        r2: f64,
        q2: f64,
    },
}

impl Placed {
    #[inline(always)]
    pub fn inside(self, x: f64, y: f64) -> bool {
        match self {
            Self::Disk { cx, cy, r2 } => (x - cx) * (x - cx) + (y - cy) * (y - cy) < r2,
            Self::Annulus { cx, cy, r2, q2 } => {
                let rr = (x - cx) * (x - cx) + (y - cy) * (y - cy);
                rr >= q2 && rr < r2
            }
            Self::Rectangle {
                cx,
                cy,
                sn,
                cs,
                hw,
                hh,
            } => {
                let (dx, dy) = (x - cx, y - cy);
                (dx * cs + dy * sn).abs() < hw && (dy * cs - dx * sn).abs() < hh
            }
            Self::Stripe { a, b, duty, phase } => {
                let z = a * x + b * y + phase;
                z - z.floor() < duty
            }
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Scene {
    pub dx: f64,
    pub dy: f64,
    pub phase: f64,
}
impl Scene {
    pub fn random(stage: Stage, trial: usize, seed: u64) -> Self {
        let mut r = Stream::new(seed, block(stage as u8, 0, 0, 0, trial));
        Self {
            dx: 0.2 * (r.unit() - 0.5),
            dy: 0.2 * (r.unit() - 0.5),
            phase: r.unit(),
        }
    }
    pub fn fixed(index: usize) -> Self {
        Self {
            dx: 0.0,
            dy: 0.0,
            phase: [0.037, 0.637][index],
        }
    }
}

#[derive(Debug, Clone)]
pub struct Case {
    pub id: u8,
    pub name: String,
    pub shape: Shape,
}

impl Case {
    pub fn record(&self, w: &mut impl Write) -> io::Result<()> {
        let (r, ri, x, y, angle, a, b, d) = match self.shape {
            Shape::Disk { radius } => (radius, 0.0, 0.0, 0.0, 0.0, 0, 0, 0.0),
            Shape::Annulus { outer, inner } => (outer, inner, 0.0, 0.0, 0.0, 0, 0, 0.0),
            Shape::Rectangle {
                width,
                height,
                angle_deg,
            } => (0.0, 0.0, width, height, angle_deg, 0, 0, 0.0),
            Shape::Stripe { a, b, percent } => {
                (0.0, 0.0, 0.0, 0.0, 0.0, a, b, percent as f64 / 100.0)
            }
        };
        writeln!(
            w,
            "{},{},{r},{ri},{x},{y},{angle},{a},{b},{d},{:.17},{}",
            self.name,
            self.shape.family(),
            self.shape.area(),
            self.id
        )
    }
}

pub fn cases(stage: Stage) -> Vec<Case> {
    let mut cases = Vec::new();
    let mut add = |name: String, shape: Shape| {
        shape.validate();
        let id = u8::try_from(cases.len() + 1).unwrap();
        cases.push(Case { id, name, shape });
    };
    if stage == Stage::Main {
        for (k, radius) in [0.103, 0.207, 0.337].into_iter().enumerate() {
            add(format!("disk_{}", k + 1), Shape::Disk { radius });
        }
        for (k, (width, height)) in [(0.214, 0.083), (0.418, 0.153), (0.661, 0.239)]
            .into_iter()
            .enumerate()
        {
            for deg in [0, 1, 15, 30, 45] {
                add(
                    format!("rect_{}_{deg:02}", k + 1),
                    Shape::Rectangle {
                        width,
                        height,
                        angle_deg: deg as f64,
                    },
                );
            }
        }
        for a in [5, 10, 15, 20, 24, 25, 26, 30, 40, 50, 75, 100] {
            add(
                format!("stripe_{a}_0_20"),
                Shape::Stripe {
                    a,
                    b: 0,
                    percent: 20,
                },
            );
        }
        for (a, b, percent) in [
            (24, 7, 20),
            (20, 15, 20),
            (25, 1, 20),
            (25, 0, 37),
            (24, 7, 37),
            (20, 15, 37),
        ] {
            add(
                format!("stripe_{a}_{b}_{percent}"),
                Shape::Stripe { a, b, percent },
            );
        }
    } else {
        for (k, outer) in [0.143, 0.243, 0.343].into_iter().enumerate() {
            add(
                format!("ring_{}", k + 1),
                Shape::Annulus {
                    outer,
                    inner: outer * 0.8,
                },
            );
        }
    }
    cases
}

/// For grid pass method 0 with a dummy (unused) stream. Monomorphization
/// removes the per-point callback in the benchmark. This same iterator is
/// used to export the points in the visual examples and to run counting tests.
pub fn visit<const METHOD: usize>(n: usize, mut r: Stream, mut f: impl FnMut(f64, f64)) {
    assert!(METHOD < 3 && n > 0 && n <= 100);
    let nf = n as f64;
    for j in 0..n {
        for i in 0..n {
            let (x, y) = match METHOD {
                0 => ((i as f64 + 0.5) / nf, (j as f64 + 0.5) / nf),
                1 => (r.unit(), r.unit()),
                2 => ((i as f64 + r.unit()) / nf, (j as f64 + r.unit()) / nf),
                _ => unreachable!(),
            };
            f(x, y)
        }
    }
}

pub fn count<const METHOD: usize>(p: Placed, n: usize, seed: u64, base: u64) -> u32 {
    let mut hits = 0;
    visit::<METHOD>(n, Stream::new(seed, base), |x, y| {
        hits += p.inside(x, y) as u32
    });
    hits
}

pub fn gcd(mut a: usize, mut b: usize) -> usize {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

#[derive(Clone, Copy, Debug)]
pub struct StripeLaw {
    pub m: usize,
    pub low_hits: usize,
    pub high_hits: usize,
    pub prob_high: f64,
    pub rmse: f64,
}

/// An independent prediction for the lattice. Integer arithmetic handles
/// the cases where d*m is exactly integral. No point iteration is used.
pub fn stripe_law(n: usize, a: usize, b: usize, percent: usize) -> StripeLaw {
    let m = n / gcd(n, gcd(a, b));
    let low = percent * m / 100;
    let rem = percent * m % 100;
    let t = rem as f64 / 100.0;
    let repeats = n * n / m;
    StripeLaw {
        m,
        low_hits: low * repeats,
        high_hits: (low + usize::from(rem > 0)) * repeats,
        prob_high: t,
        rmse: (t * (1.0 - t)).sqrt() / m as f64,
    }
}
