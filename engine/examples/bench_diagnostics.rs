//! scalar spin diagnostics. times exclude process startup and use the
//! same sweep and observables as scripts/bench-diagnostics.mjs.
use qm3d::diagnostics::spin_models::{flux_loop, precess, spin_pair, split_beam};
use std::hint::black_box;
use std::time::Instant;

fn timing(name: &str, f: impl Fn(f64) -> f64) {
    let mut samples = Vec::new();
    let mut sum = 0.;
    for r in -4..11 {
        let start = Instant::now();
        sum = 0.;
        for i in 0..16384 {
            sum += black_box(f(black_box(i as f64 / 16384.)));
        }
        let ms = start.elapsed().as_secs_f64() * 1000.;
        if r >= 0 {
            samples.push(ms);
        }
    }
    samples.sort_by(f64::total_cmp);
    println!("{name},{},{sum}", samples[5]);
}

fn main() {
    timing("precession", |t| {
        let s = precess(1.2, -0.42, 0.7, 4.2, t);
        s.vector[0] + s.vector[1] + s.vector[2] + s.up[0] + s.down[1]
    });
    timing("beam", |t| {
        let beam = split_beam(1.3, 3., 0.7, 1.1, 0.75, t).unwrap();
        let [a, b] = beam.density(0.32);
        a + b + beam.centre + beam.width
    });
    timing("loop", |t| {
        let ring = flux_loop(t, 1.4, 2, 0.45).unwrap();
        ring.bright + ring.energy + ring.momentum + ring.phase + ring.potential
    });
    timing("pair", |t| {
        let p = spin_pair(0.73, 0.15, 0.9, 0.7, t, 0.36, 0.52).unwrap();
        p.correlation + p.purity + p.concurrence + p.outcomes[0] + p.coherence[1]
    });
}
