//! two resident solvers cover the live comparison and full/half-step runs.
//! each batch imports the caller's wave, including any edits since the last frame.
use super::*;
use crate::{fields::MODEL_SIZE, with_buffer};
use std::cell::RefCell;
use std::collections::VecDeque;

const SETTINGS: usize = MODEL_SIZE + 7;
const HEADER: usize = SETTINGS + 1;

struct Session {
    settings: Vec<f64>,
    simulation: Simulation,
}
thread_local! {
    static CACHE: RefCell<VecDeque<Session>> = const { RefCell::new(VecDeque::new()) };
}

fn batch(n: usize, steps: usize, data: &mut [f64]) -> Result<(), String> {
    let size = n.pow(3);
    let (header, planes) = data.split_at_mut(HEADER);
    let (settings, clock) = header.split_at_mut(SETTINGS);
    let (real, rest) = planes.split_at_mut(size);
    let (imag, out) = rest.split_at_mut(size);
    let previous = CACHE.with_borrow_mut(|cache| {
        let index = cache
            .iter()
            .position(|s| s.simulation.config().n == n && s.settings == settings)?;
        cache.remove(index)
    });
    let mut session = if let Some(mut s) = previous {
        s.simulation.reset(real, imag, clock[0])?;
        s
    } else {
        let field = Field::unpack(&settings[..MODEL_SIZE])?;
        let p = &settings[MODEL_SIZE..];
        if !matches!(p[3], 2. | 4.) || !matches!(p[6], 0. | 1.) {
            return Err("invalid solver options".into());
        }
        let config = Config {
            n,
            length: p[0],
            dt: p[1],
            mass: p[2],
            order: p[3] as usize,
            absorb_width: p[4],
            absorb_strength: p[5],
            hard_wall: p[6] == 1.,
        };
        CACHE.with_borrow_mut(|cache| {
            // retain at most one large grid in this worker.
            cache.retain(|s| n <= 64 && s.simulation.config().n <= 64);
            cache.truncate(1);
        });
        let simulation = Simulation::new(config, field, real.to_vec(), imag.to_vec(), clock[0])?;
        Session {
            settings: settings.to_vec(),
            simulation,
        }
    };
    let sim = &mut session.simulation;
    sim.advance(steps)?;
    real.copy_from_slice(sim.real());
    imag.copy_from_slice(sim.imag());
    if !out.is_empty() {
        out.copy_from_slice(sim.potential());
    }
    clock[0] = sim.time();
    CACHE.with_borrow_mut(|cache| cache.push_front(session));
    Ok(())
}

#[no_mangle]
pub extern "C" fn evolve(n: usize, steps: usize, ptr: *mut f64, count: usize) -> i32 {
    if !(2..=128).contains(&n)
        || !n.is_power_of_two()
        || !(1..=8192).contains(&steps)
        || (count != HEADER + 2 * n.pow(3) && count != HEADER + 3 * n.pow(3))
    {
        return -2;
    }
    with_buffer(ptr, count, |data| {
        match batch(n, steps, data) {
            Ok(()) => 0,
            Err(message) => {
                // on failure only the header changes, so both wave planes remain intact.
                data[..HEADER].fill(0.);
                for (slot, ch) in data[..HEADER - 1].iter_mut().zip(message.chars()) {
                    *slot = ch as u32 as f64;
                }
                -3
            }
        }
    })
}
