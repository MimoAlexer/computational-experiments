//! Identical termination policy for the four distance estimators.
use crate::grid::Grid;
use crate::model::{Ray, Shape, EPS, FAR, LIMIT};
use std::fmt;

pub const ROOT_TOL: f64 = 1e-8;
pub const SQRT3: f64 = 1.732_050_807_568_877_2;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Method {
    Exact,
    Unit,
    Divided,
    Guard,
}
pub const METHODS: [Method; 4] = [Method::Exact, Method::Unit, Method::Divided, Method::Guard];
impl Method {
    pub fn name(self) -> &'static str {
        match self {
            Self::Exact => "exact",
            Self::Unit => "unit",
            Self::Divided => "divided",
            Self::Guard => "guard",
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum End {
    Hit,
    Exit,
    Cap,
}
impl fmt::Display for End {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Hit => "H",
            Self::Exit => "E",
            Self::Cap => "C",
        })
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Outcome {
    pub t: Option<f64>,
    pub end: End,
    pub grid: u16,
    pub exact: u16,
    pub crossed: bool,
    pub skipped: bool,
    pub negative: bool,
}
impl Default for Outcome {
    fn default() -> Self {
        Self {
            t: None,
            end: End::Cap,
            grid: 0,
            exact: 0,
            crossed: false,
            skipped: false,
            negative: false,
        }
    }
}

pub struct Tracer<'a> {
    pub shape: Shape,
    pub grid: &'a Grid,
}

impl Tracer<'_> {
    pub fn run(&self, ray: Ray, method: Method, reference: Option<f64>) -> Outcome {
        self.trace(ray, method, reference, LIMIT, EPS, |_, _, _, _| {})
    }
    /// The reference is used for audit flags only. It has no influence on steps,
    /// hit decisions or exit conditions. A timed run passes None.
    pub fn trace(
        &self,
        ray: Ray,
        method: Method,
        reference: Option<f64>,
        cap: u16,
        eps: f64,
        mut log: impl FnMut(u16, f64, f64, f64),
    ) -> Outcome {
        let mut out = Outcome::default();
        let mut t = 0.;
        let root = reference.unwrap_or(f64::INFINITY);
        let b = SQRT3 * self.grid.h * 0.5;
        for i in 0..cap {
            let p = ray.at(t);
            let (value, step) = match method {
                Method::Exact => {
                    out.exact += 1;
                    let d = self.shape.distance(p);
                    (d, d)
                }
                Method::Unit | Method::Divided => {
                    out.grid += 1;
                    let v = self.grid.at(p);
                    (v, if method == Method::Unit { v } else { v / SQRT3 })
                }
                Method::Guard => {
                    out.grid += 1;
                    let v = self.grid.at(p);
                    if v > 2. * b + eps {
                        (v - b, v - b)
                    } else {
                        out.exact += 1;
                        let d = self.shape.distance(p);
                        (d, d)
                    }
                }
            };
            assert!(value.is_finite() && step.is_finite());
            log(i, t, value, step);
            if t > root + ROOT_TOL && !out.crossed {
                out.crossed = true;
                out.skipped = value > 0.;
            }
            if value <= eps {
                out.t = Some(t);
                out.end = End::Hit;
                out.negative = value < -1e-10;
                return out;
            }
            t += step;
            if t > FAR {
                if !out.crossed && FAR > root + ROOT_TOL {
                    // Record the sign at the clipped endpoint. This diagnostic
                    // is outside the marcher's counted work and timed runs.
                    out.crossed = true;
                    out.skipped = self.grid.at(ray.at(FAR)) > 0.;
                }
                out.end = End::Exit;
                return out;
            }
        }
        // A final proposed step need not have been evaluated before the cap.
        // Distinguish a bound violation from a demonstrated positive landing.
        if t > root + ROOT_TOL {
            out.crossed = true;
        }
        out
    }
}
