//! Graph construction is completed before any event acquires a timestamp.
use std::cmp::max;

pub const NODES: usize = 4;
pub const TRANSACTIONS: usize = 48;
pub const MAX_EVENTS: usize = 4 * TRANSACTIONS;
pub type Time = i64;
pub type Vector = [u32; NODES];
pub type Hybrid = (Time, u32);

#[derive(Copy, Clone, Debug, Default)]
pub struct Factors {
    pub seed: u64,
    pub skew: i64,  // ms
    pub drift: i64, // ppm
    pub cal: i64,   // signed ms
    pub link: i64,  // ms
    pub burst: usize,
    pub step: i64, // ms
}

#[derive(Clone, Debug)]
pub struct Spec {
    pub name: String,
    pub split: &'static str,
    pub factors: Factors,
}

pub fn design() -> Vec<Spec> {
    let mut v = Vec::new();
    for name in ["twin", "step", "tie"] {
        v.push(Spec {
            name: name.into(),
            split: "exact",
            factors: Factors::default(),
        });
    }
    for (prefix, split, seeds) in [
        ("d", "development", 1..=16),
        ("h", "fresh", 1001..=1008),
        ("x", "shifted", 2001..=2008),
    ] {
        let shifted = prefix == "x";
        let mut index = 0;
        let ss: &[i64] = if shifted { &[24] } else { &[0, 12, 60] };
        let ds: &[i64] = if shifted { &[250] } else { &[0, 100, 500] };
        let cs: &[i64] = if shifted { &[-5, 5] } else { &[-8, 0, 8] };
        let ls: &[i64] = if shifted { &[5] } else { &[0, 8] };
        let bs: &[usize] = if shifted { &[4] } else { &[1, 8] };
        let js: &[i64] = if shifted {
            &[-20, 0, 20]
        } else {
            &[-40, 0, 40]
        };
        for seed in seeds {
            for &skew in ss {
                for &drift in ds {
                    for &cal in cs {
                        for &link in ls {
                            for &burst in bs {
                                for &step in js {
                                    let factors = Factors {
                                        seed,
                                        skew,
                                        drift,
                                        cal,
                                        link,
                                        burst,
                                        step,
                                    };
                                    v.push(Spec {
                                        name: format!("{prefix}{index:05}"),
                                        split,
                                        factors,
                                    });
                                    index += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    v
}

// SplitMix64, explicit wrapping for identical debug and optimized runs.
// Modulo reduction has at most one extra value per 2^64 inputs for a residue.
struct Rng(u64);
impl Rng {
    fn draw(&mut self, n: u64) -> usize {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut x = self.0;
        x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
        ((x ^ (x >> 31)) % n) as usize
    }
    fn permute(&mut self, mut xs: [i64; NODES]) -> [i64; NODES] {
        for i in (1..NODES).rev() {
            xs.swap(i, self.draw((i + 1) as u64));
        }
        xs
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Clock {
    pub offset: Time,
    pub ppm: i64,
    pub inbound: Time,
    pub outbound: Time,
    pub step_at: Time,
    pub step: Time,
}
impl Clock {
    pub fn wall(self, t: Time) -> Time {
        t + self.offset + t * self.ppm / 1_000_000 + if t >= self.step_at { self.step } else { 0 }
    }
    pub fn estimate(self) -> Time {
        // Reference sent at -inbound and heard the echo at +outbound.
        assert_eq!((self.outbound - self.inbound) % 2, 0);
        self.wall(0) - (self.outbound - self.inbound) / 2
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Event {
    pub tx: usize,
    pub phase: usize,
    pub node: usize,
    pub seq: usize,
    pub t: Time,
    pub local: Option<usize>,
    pub msg: Option<usize>,
}

pub struct Trace {
    pub events: Vec<Event>,
    pub clocks: [Clock; NODES],
}

fn transaction(rows: &mut Vec<Event>, a: usize, b: usize, times: [Time; 4]) {
    assert_ne!(a, b);
    assert!(times.windows(2).all(|w| w[0] < w[1]));
    let tx = rows.len() / 4;
    for (phase, (&node, &t)) in [a, b, b, a].iter().zip(times.iter()).enumerate() {
        rows.push(Event {
            tx,
            phase,
            node,
            seq: 0,
            t,
            local: None,
            msg: None,
        });
    }
}

fn connect(mut rows: Vec<Event>) -> Vec<Event> {
    assert!(rows.len() <= MAX_EVENTS);
    // Array order is a convenient topological traversal. It is NEVER a display key.
    rows.sort_unstable_by_key(|e| (e.t, e.tx, e.phase));
    let mut last = [None; NODES];
    let mut seq = [0; NODES];
    let mut send = [[None; 2]; TRANSACTIONS];
    for (id, e) in rows.iter_mut().enumerate() {
        e.local = last[e.node].replace(id);
        seq[e.node] += 1;
        e.seq = seq[e.node];
        let slot = &mut send[e.tx][e.phase / 2];
        if e.phase % 2 == 0 {
            assert!(slot.replace(id).is_none());
        } else {
            e.msg = Some(slot.take().expect("missing send"));
        }
    }
    assert!(send.iter().flatten().all(Option::is_none));
    rows
}

pub fn build(s: &Spec) -> Trace {
    if s.split == "exact" {
        return fixture(&s.name);
    }
    let f = s.factors;
    let mut rng = Rng(f.seed);
    let ranks = rng.permute([0, 1, 2, 3]);
    let mut rows = Vec::with_capacity(MAX_EVENTS);
    for tx in 0..TRANSACTIONS {
        let a = rng.draw(4);
        let b0 = rng.draw(3);
        let b = b0 + usize::from(b0 >= a);
        let start =
            (tx / f.burst * f.burst) as Time * 1_000_000 + 500_000 + rng.draw(20_000) as Time;
        let base = 10_000 + rng.draw(2000) as Time;
        let service = 500 + rng.draw(3000) as Time;
        let diff = if ranks[a] < ranks[b] {
            f.link * 1000
        } else {
            -f.link * 1000
        };
        let receive = start + base + diff;
        let reply = receive + service;
        transaction(
            &mut rows,
            a,
            b,
            [start, receive, reply, reply + base - diff],
        );
    }
    let events = connect(rows);
    let target = events.iter().find(|e| e.tx == 24 && e.phase == 1).unwrap();
    let offsets = rng.permute([-f.skew, -f.skew / 2, f.skew / 2, f.skew]);
    let ppms = rng.permute([-f.drift, -f.drift / 2, f.drift / 2, f.drift]);
    let signs = rng.permute([-1, -1, 1, 1]);
    let clocks = std::array::from_fn(|i| Clock {
        offset: 1000 * offsets[i],
        ppm: ppms[i],
        inbound: 1000 * (10 + signs[i] * f.cal),
        outbound: 1000 * (10 - signs[i] * f.cal),
        step_at: target.t + 1,
        step: if i == target.node { 1000 * f.step } else { 0 },
    });
    Trace { events, clocks }
}

fn fixture(name: &str) -> Trace {
    let mut rows = Vec::new();
    let mut clocks = [Clock {
        offset: 0,
        ppm: 0,
        inbound: 5000,
        outbound: 5000,
        step_at: 0,
        step: 0,
    }; 4];
    let times = [10_000, 12_000, 13_000, 15_000];
    match name {
        "twin" => {
            transaction(&mut rows, 0, 1, times);
            transaction(&mut rows, 2, 3, [11_000, 17_000, 18_000, 20_000]);
            clocks[1].inbound = 9000;
            clocks[1].outbound = 1000;
        }
        "step" => {
            transaction(&mut rows, 0, 1, times);
            clocks[1].step_at = 12_500;
            clocks[1].step = -40_000;
        }
        "tie" => {
            transaction(&mut rows, 3, 0, times);
            clocks[0].offset = -2000;
        }
        _ => panic!("unknown fixture"),
    }
    Trace {
        events: connect(rows),
        clocks,
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Stamp {
    pub raw: Time,
    pub corrected: Time,
    pub lamport: u32,
    pub hlc: Hybrid,
    pub raw_hlc: Hybrid,
    pub vector: Vector,
}

/// Missing dependencies do not act as a zero-time clamp. This matters if
/// the first wall reading is negative. A strictly leading wall resets to 0.
pub fn hybrid(wall: Time, prev: Option<Hybrid>, msg: Option<Hybrid>) -> Hybrid {
    match max(prev, msg) {
        Some((p, c)) if p >= wall => (p, c + 1),
        _ => (wall, 0),
    }
}

pub fn stamp(trace: &Trace) -> Vec<Stamp> {
    let mut stamps: Vec<Stamp> = Vec::with_capacity(trace.events.len());
    for e in &trace.events {
        // Only local history and actually received metadata are visible here.
        let prev = e.local.map(|i| stamps[i]);
        let msg = e.msg.map(|i| stamps[i]);
        let clock = trace.clocks[e.node];
        let raw = clock.wall(e.t);
        let corrected = raw - clock.estimate();
        let mut vector = prev.map_or([0; NODES], |s| s.vector);
        if let Some(m) = msg {
            for (v, incoming) in vector.iter_mut().zip(m.vector) {
                *v = max(*v, incoming);
            }
        }
        vector[e.node] += 1;
        let lamport = 1 + max(prev.map_or(0, |s| s.lamport), msg.map_or(0, |s| s.lamport));
        let hlc = hybrid(corrected, prev.map(|s| s.hlc), msg.map(|s| s.hlc));
        let raw_hlc = hybrid(raw, prev.map(|s| s.raw_hlc), msg.map(|s| s.raw_hlc));
        stamps.push(Stamp {
            raw,
            corrected,
            lamport,
            hlc,
            raw_hlc,
            vector,
        });
    }
    stamps
}
