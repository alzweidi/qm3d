//! local error control by step doubling, with extra sampling for driven fields
use crate::fields::{Field, MODEL_SIZE};
use crate::simulation::{Config, Simulation};
use std::cell::RefCell;

#[derive(Debug, Clone, Copy)]
pub struct Trial {
    pub h: f64,
    pub error: f64,
    pub accepted: bool,
    pub doubled: f64,
    pub checked: f64,
    pub uneven: f64,
}

#[derive(Debug, Default)]
pub struct AdaptiveResult {
    pub trials: Vec<Trial>,
    pub rejected: usize,
    pub peak: f64,
    pub suspect: bool,
    pub min_step: f64,
    pub max_step: f64,
}

fn difference(a: &Simulation, b: &Simulation) -> f64 {
    let mut sum = 0.;
    for j in 0..a.real().len() {
        sum += (a.real()[j] - b.real()[j]).powi(2) + (a.imag()[j] - b.imag()[j]).powi(2);
    }
    sum.sqrt()
}

struct Driver {
    full: Simulation,
    half: Simulation,
    thirds: Option<Simulation>,
    uneven: Option<Simulation>,
    real: Vec<f64>,
    imag: Vec<f64>,
    elapsed: f64,
    duration: f64,
    start: f64,
    h: f64,
    dt: f64,
    norm: f64,
    tolerance: f64,
    budget: usize,
    result: AdaptiveResult,
}

impl Driver {
    fn new(sim: Simulation, steps: usize, tolerance: f64, budget: usize) -> Result<Self, String> {
        let dt = sim.config().dt;
        let duration = steps as f64 * dt;
        let start = sim.time();
        if steps == 0 || dt <= 0. || !(start + duration).is_finite() || start + dt / 10. == start {
            return Err("invalid duration or time step below numerical precision".into());
        }
        if !(tolerance > 0. && tolerance.is_finite()) {
            return Err("choose a positive local tolerance".into());
        }
        let norm = sim
            .real()
            .iter()
            .zip(sim.imag())
            .map(|(x, y)| x * x + y * y)
            .sum::<f64>()
            .sqrt();
        if !(norm > 0. && norm.is_finite()) {
            return Err("prepare a non-zero wave".into());
        }
        let driven = sim.field().dynamic();
        Ok(Self {
            real: sim.real().to_vec(),
            imag: sim.imag().to_vec(),
            half: sim.clone(),
            thirds: driven.then(|| sim.clone()),
            uneven: driven.then(|| sim.clone()),
            full: sim,
            elapsed: 0.,
            duration,
            start,
            h: dt,
            dt,
            norm,
            tolerance,
            budget,
            result: AdaptiveResult {
                min_step: f64::INFINITY,
                ..Default::default()
            },
        })
    }

    fn trial(&mut self) -> Result<(), String> {
        if self.budget == 0 {
            return Err(if self.result.suspect {
                "step budget reached. the drive may be under-resolved. reduce Δt and rerun a shorter interval."
            } else {"step budget reached. reduce the duration or loosen the tolerance."}.into());
        }
        self.budget -= 1;
        let remaining = self.duration - self.elapsed;
        if remaining - self.h <= 8. * f64::EPSILON * self.duration {
            self.h = remaining;
        }
        let h = self.h;
        let t = self.start + self.elapsed;
        let divisor = if self.thirds.is_some() { 10. } else { 2. };
        if t + h / divisor == t || self.elapsed + h == self.elapsed {
            return Err("time step below numerical precision".into());
        }
        let order = self.full.config().order as i32;
        let advance = |sim: &mut Simulation, dt: f64, n: usize| -> Result<(), String> {
            sim.reset(&self.real, &self.imag, t)?;
            if sim.config().dt != dt {
                sim.set_dt(dt)?;
            }
            sim.advance(n)
        };
        advance(&mut self.full, h, 1)?;
        advance(&mut self.half, h / 2., 2)?;
        let doubled = difference(&self.full, &self.half) / (self.norm * (2f64.powi(order) - 1.));
        let (mut checked, mut uneven) = (0., 0.);
        if let (Some(thirds), Some(other)) = (&mut self.thirds, &mut self.uneven) {
            advance(thirds, h / 3., 3)?;
            checked =
                difference(&self.half, thirds) / (self.norm * (1. - (2.0_f64 / 3.).powi(order)));
            // for a midpoint split, a³ + (1−a)³ = 1/2. the difference from two
            // equal halves estimates their error and samples a different drive phase.
            let a = (1. - 1. / 3.0_f64.sqrt()) / 2.;
            advance(other, a * h, 1)?;
            other.set_dt((1. - a) * h)?;
            other.advance(1)?;
            uneven = difference(&self.half, other) / self.norm;
            self.result.suspect |= checked.max(uneven) > 1e-11_f64.max(4. * doubled);
        }
        if ![doubled, checked, uneven].iter().all(|e| e.is_finite()) {
            return Err("non-finite local error estimate".into());
        }
        let error = doubled.max(checked).max(uneven);
        let accepted = error <= self.tolerance;
        self.result.trials.push(Trial {
            h,
            error,
            accepted,
            doubled,
            checked,
            uneven,
        });
        if accepted {
            self.elapsed = if h == remaining {
                self.duration
            } else {
                self.elapsed + h
            };
            self.real.copy_from_slice(self.half.real());
            self.imag.copy_from_slice(self.half.imag());
            self.result.peak = self.result.peak.max(error);
            self.result.min_step = self.result.min_step.min(h);
            self.result.max_step = self.result.max_step.max(h);
        } else {
            self.result.rejected += 1;
        }
        let factor = 0.9 * (self.tolerance / error).powf(1. / f64::from(order + 1));
        if !accepted || factor > 1.25 {
            self.h = (4. * self.dt).min(h * factor.clamp(0.2, 2.));
        }
        Ok(())
    }
}

/// commit only after reaching the requested endpoint. the step size in the
/// simulation's configuration stays unchanged, including on a failed run.
pub fn adaptive(
    sim: &mut Simulation,
    steps: usize,
    tolerance: f64,
    max_attempts: usize,
) -> Result<AdaptiveResult, String> {
    let mut run = Driver::new(sim.clone(), steps, tolerance, max_attempts)?;
    while run.elapsed < run.duration {
        run.trial()?;
    }
    sim.reset(&run.real, &run.imag, run.start + run.duration)?;
    Ok(run.result)
}

thread_local! {
    static RUN: RefCell<Option<(usize,Driver)>> = const { RefCell::new(None) };
}

#[no_mangle]
pub extern "C" fn adaptive_begin(
    n: usize,
    length: f64,
    mass: f64,
    dt: f64,
    order: usize,
    absorb_width: f64,
    absorb_strength: f64,
    hard: usize,
    time: f64,
    steps: usize,
    tolerance: f64,
    budget: usize,
    ptr: *mut f64,
    count: usize,
) -> i32 {
    if n > 64 || count != MODEL_SIZE + 2 * n.pow(3) || hard > 1 {
        return -1;
    }
    crate::with_buffer(ptr, count, |data| {
        let config = Config {
            n,
            length,
            mass,
            dt,
            order,
            absorb_width,
            absorb_strength,
            hard_wall: hard == 1,
        };
        let Ok(field) = Field::unpack(data) else {
            return -2;
        };
        let (real, imag) = data[MODEL_SIZE..].split_at(n.pow(3));
        let run = Simulation::new(config, field, real.to_vec(), imag.to_vec(), time)
            .and_then(|sim| Driver::new(sim, steps, tolerance, budget));
        let Ok(driver) = run else {
            return -2;
        };
        RUN.with_borrow_mut(|slot| {
            if slot.is_some() {
                return -3;
            }
            *slot = Some((ptr as usize, driver));
            0
        })
    })
}

#[no_mangle]
pub extern "C" fn adaptive_step(ptr: *mut f64, count: usize) -> i32 {
    crate::with_buffer(ptr, count, |data| {
        RUN.with_borrow_mut(|slot| {
            let Some((key, run)) = slot else {
                return -1;
            };
            let size = run.real.len();
            if *key != ptr as usize || count != MODEL_SIZE + 2 * size {
                return -1;
            }
            if let Err(error) = run.trial() {
                data[..MODEL_SIZE].fill(0.);
                for (v, c) in data[..MODEL_SIZE - 1].iter_mut().zip(error.chars()) {
                    *v = f64::from(c as u32);
                }
                return -2;
            }
            let result = &run.result;
            let trial = result.trials.last().unwrap();
            data[..12].copy_from_slice(&[
                run.elapsed / run.duration,
                trial.h,
                trial.error,
                f64::from(trial.accepted),
                trial.doubled,
                trial.checked,
                trial.uneven,
                f64::from(result.suspect),
                result.rejected as f64,
                result.peak,
                result.min_step,
                result.max_step,
            ]);
            if run.elapsed == run.duration {
                data[MODEL_SIZE..MODEL_SIZE + size].copy_from_slice(&run.real);
                data[MODEL_SIZE + size..].copy_from_slice(&run.imag);
                *slot = None;
                1
            } else {
                0
            }
        })
    })
}

#[no_mangle]
pub extern "C" fn adaptive_end(ptr: *mut f64) {
    RUN.with_borrow_mut(|slot| {
        if slot.as_ref().is_some_and(|(key, _)| *key == ptr as usize) {
            *slot = None;
        }
    });
}
