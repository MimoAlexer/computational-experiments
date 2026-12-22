//! Thin-object experiment. CSV to stdout, diagnostics to stderr.
mod grid;
mod march;
mod model;
#[cfg(test)]
mod tests;

use grid::{Grid, Roots};
use march::{End, Method, Outcome, Tracer, METHODS, ROOT_TOL};
use model::{offsets, rays, Iv, Ray, Scene, Shape, ANGLES, EPS, H, N, RATIOS, V};
use std::{
    env,
    hint::black_box,
    io::{self, Write},
    time::Instant,
};

struct Observation {
    truth: Option<Iv>,
    roots: Roots,
    out: [Outcome; 4],
}
fn observe(tr: &Tracer, ray: Ray) -> Observation {
    let truth = tr.shape.first(ray);
    let roots = tr.grid.roots(ray);
    let entry = truth.map(|iv| iv.lo);
    if let Some(t) = roots.zero {
        assert!(roots.epsilon.is_some_and(|e| e <= t + 1e-10));
        assert!(tr.grid.at(ray.at(t)).abs() < 1e-9, "interpolated residual");
        if tr.shape.kind == Scene::Plate {
            assert!(
                entry.is_some_and(|e| e <= t + ROOT_TOL),
                "impossible hit on convex plate"
            );
        }
    }
    if let Some(t) = roots.epsilon {
        assert!(
            (tr.grid.at(ray.at(t)) - EPS).abs() < 1e-9,
            "threshold residual"
        );
    }
    if let Some(iv) = truth {
        assert!(tr.shape.distance(ray.at(iv.lo)).abs() < 1e-9);
        assert!(tr.shape.distance(ray.at(iv.hi)).abs() < 1e-9);
    }
    let out = METHODS.map(|method| {
        let root = match method {
            Method::Unit | Method::Divided => roots.zero,
            _ => entry,
        };
        let result = tr.run(ray, method, root);
        if method != Method::Unit {
            assert!(
                !result.crossed,
                "unsafe {method:?} step {ray:?} {root:?} {result:?}"
            );
            assert!(!result.negative, "negative conservative landing");
        }
        if matches!(method, Method::Unit | Method::Divided) && result.end == End::Hit {
            assert!(
                roots.epsilon.is_some_and(|t| t <= result.t.unwrap() + 1e-8),
                "missed threshold reference"
            );
        }
        if root.is_some() && result.end == End::Exit {
            assert!(
                method == Method::Unit && result.skipped,
                "unexplained exit {result:?}"
            );
        }
        result
    });
    Observation { truth, roots, out }
}

struct Optional(Option<f64>);
impl std::fmt::Display for Optional {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if let Some(t) = self.0 {
            write!(f, "{t:.12}")
        } else {
            Ok(())
        }
    }
}
fn sweep(w: &mut impl Write, kind: Scene) -> io::Result<()> {
    write!(
        w,
        "scene,h,ratio,phase,angle,x,y,true_t,true_end,grid_t,eps_t,near"
    )?;
    for m in METHODS {
        let k = m.name();
        write!(
            w,
            ",{k}_t,{k}_status,{k}_grid,{k}_exact,{k}_cross,{k}_skip,{k}_neg"
        )?;
    }
    writeln!(w)?;
    let sensors = ANGLES.map(|a| (a, rays(N, a, true)));
    let mut count = 0;
    for h in H {
        for ratio in RATIOS {
            let shape = Shape::new(kind, ratio * h);
            for (phase, delta) in offsets().into_iter().enumerate() {
                let grid = Grid::new(shape, h, delta);
                let tr = Tracer { shape, grid: &grid };
                for (angle, sensor) in &sensors {
                    for (i, &ray) in sensor.iter().enumerate() {
                        let Observation { truth, roots, out } = observe(&tr, ray);
                        write!(
                            w,
                            "{},{h},{ratio},{phase},{angle},{},{},{},{},{},{},{}",
                            kind.name(),
                            i % N,
                            i / N,
                            Optional(truth.map(|iv| iv.lo)),
                            Optional(truth.map(|iv| iv.hi)),
                            Optional(roots.zero),
                            Optional(roots.epsilon),
                            u8::from(roots.near)
                        )?;
                        for o in out {
                            write!(
                                w,
                                ",{},{},{},{},{},{},{}",
                                Optional(o.t),
                                o.end,
                                o.grid,
                                o.exact,
                                u8::from(o.crossed),
                                u8::from(o.skipped),
                                u8::from(o.negative)
                            )?;
                        }
                        writeln!(w)?;
                        count += 1;
                    }
                }
            }
        }
        eprintln!("{}: h={h} complete, {count} rays", kind.name());
    }
    Ok(())
}

fn maps(w: &mut impl Write, kind: Scene) -> io::Result<()> {
    // A separate sensor, never pooled with the jittered sweep.
    const SIDE: usize = 320;
    let angle = if kind == Scene::Plate { 0 } else { 60 };
    let shape = Shape::new(kind, 0.0625);
    let grid = Grid::new(shape, 0.125, offsets()[0]);
    let tr = Tracer { shape, grid: &grid };
    writeln!(
        w,
        "x,y,true_t,true_end,grid_t,eps_t,exact_t,unit_t,divided_t,guard_t,unit_skip"
    )?;
    for (i, ray) in rays(SIDE, angle, false).into_iter().enumerate() {
        let Observation { truth, roots, out } = observe(&tr, ray);
        writeln!(
            w,
            "{},{},{},{},{},{},{},{},{},{},{}",
            i % SIDE,
            i / SIDE,
            Optional(truth.map(|iv| iv.lo)),
            Optional(truth.map(|iv| iv.hi)),
            Optional(roots.zero),
            Optional(roots.epsilon),
            Optional(out[0].t),
            Optional(out[1].t),
            Optional(out[2].t),
            Optional(out[3].t),
            u8::from(out[1].skipped)
        )?;
    }
    Ok(())
}

fn timing(w: &mut impl Write, kind: Scene) -> io::Result<()> {
    const REPEAT: usize = 16;
    let h = 0.125;
    writeln!(w,"scene,h,ratio,phase,angle,nodes,round,slot,method,rays,elapsed_ns,hits,grid_calls,exact_calls")?;
    for ratio in [0.5, 2.] {
        let shape = Shape::new(kind, h * ratio);
        let grid = Grid::new(shape, h, offsets()[0]);
        let tr = Tracer { shape, grid: &grid };
        for angle in ANGLES {
            let sensor = rays(N, angle, true);
            let pass = |m: Method| {
                let mut totals = [0u64; 3];
                for &ray in black_box(&sensor) {
                    let o = black_box(tr.run(ray, m, None));
                    totals[0] += u64::from(o.t.is_some());
                    totals[1] += u64::from(o.grid);
                    totals[2] += u64::from(o.exact);
                }
                totals
            };
            let expected = METHODS.map(pass);
            for round in 0..8 {
                for slot in 0..4 {
                    let k = (slot + round) % 4;
                    let m = METHODS[k];
                    let mut counts = [0u64; 3];
                    let start = Instant::now();
                    for _ in 0..REPEAT {
                        for (a, v) in counts.iter_mut().zip(pass(m)) {
                            *a += v;
                        }
                    }
                    let elapsed = start.elapsed().as_nanos();
                    assert_eq!(counts, expected[k].map(|v| v * REPEAT as u64));
                    writeln!(
                        w,
                        "{},{h},{ratio},0,{angle},{},{round},{slot},{},{},{elapsed},{},{},{}",
                        kind.name(),
                        grid.nodes(),
                        m.name(),
                        N * N * REPEAT,
                        counts[0],
                        counts[1],
                        counts[2]
                    )?;
                }
            }
        }
    }
    Ok(())
}

fn controls(w: &mut impl Write) -> io::Result<()> {
    writeln!(w, "ratio,phases,absent,predicted")?;
    for r in RATIOS {
        let phases = 4096;
        let absent = (0..phases)
            .filter(|&i| {
                let off = (i as f64 + 0.5) / phases as f64;
                // For a linear interpolant the minimum on a cell is at a node.
                (-4..=4).all(|k| (k as f64 + off).abs() - 0.5 * r > 0.)
            })
            .count();
        let predicted = ((1. - r).max(0.) * phases as f64).round() as usize;
        assert_eq!(absent, predicted);
        writeln!(w, "{r},{phases},{absent},{predicted}")?;
    }
    Ok(())
}

fn witness(w: &mut impl Write) -> io::Result<()> {
    let shape = Shape::new(Scene::Bead, 0.04);
    let grid = Grid::new(shape, 1., V::default());
    let tr = Tracer { shape, grid: &grid };
    let ray = Ray {
        o: V(-0.25, -0.25, -0.25),
        d: V(1., 1., 1.) * (1. / march::SQRT3),
    };
    let obs = observe(&tr, ray);
    let root = obs.roots.zero.unwrap();
    let back = 0.5 * march::SQRT3 - root;
    assert!(obs.out[1].skipped && obs.out[1].end == End::Exit);
    assert!(obs.out[2].end == End::Hit && !obs.out[2].crossed);
    assert!(grid.at(ray.o) > back && grid.at(ray.at(back)).abs() < 1e-10);
    writeln!(
        w,
        "method,i,t,value,step,grid_entry,grid_exit,true_entry,true_exit"
    )?;
    let iv = obs.truth.unwrap();
    for m in METHODS {
        let mut events = Vec::new();
        tr.trace(ray, m, None, model::LIMIT, EPS, |i, t, d, step| {
            events.push((i, t, d, step))
        });
        for (i, t, d, step) in events {
            writeln!(
                w,
                "{},{i},{t:.12},{d:.12},{step:.12},{root:.12},{back:.12},{:.12},{:.12}",
                m.name(),
                iv.lo,
                iv.hi
            )?;
        }
    }
    Ok(())
}

fn settings(w: &mut impl Write) -> io::Result<()> {
    writeln!(w, "phase,fraction_x,fraction_y,fraction_z")?;
    for (i, V(x, y, z)) in offsets().into_iter().enumerate() {
        writeln!(w, "{i},{x:.17},{y:.17},{z:.17}")?;
    }
    Ok(())
}
fn main() -> io::Result<()> {
    let args: Vec<_> = env::args().skip(1).collect();
    let mut w = io::BufWriter::with_capacity(1 << 18, io::stdout().lock());
    match args.as_slice() {
        [a] if a == "controls" => controls(&mut w)?,
        [a] if a == "witness" => witness(&mut w)?,
        [a] if a == "settings" => settings(&mut w)?,
        [a, s]
            if (s == "plate" || s == "ring") && ["sweep", "map", "time"].contains(&a.as_str()) =>
        {
            let kind = if s == "plate" {
                Scene::Plate
            } else {
                Scene::Ring
            };
            match a.as_str() {
                "sweep" => sweep(&mut w, kind)?,
                "map" => maps(&mut w, kind)?,
                _ => timing(&mut w, kind)?,
            }
        }
        _ => {
            eprintln!("usage: thin-sdf controls | witness | settings | (sweep | map | time) (plate | ring)");
            std::process::exit(2)
        }
    }
    w.flush()
}
