//! normal-incidence reflection test on one separable axis of the quartic absorber.

use crate::periodic::Plan;
use std::f64::consts::TAU;

#[derive(Debug)]
pub struct Trial {
    pub backward: f64,
    pub forward: f64,
    pub ambiguous: f64,
    pub steps: usize,
}

impl Trial {
    pub fn surviving(&self) -> f64 {
        self.backward + self.forward + self.ambiguous
    }
}

pub fn trial(
    n: usize,
    length: f64,
    mass: f64,
    dt: f64,
    mode: usize,
    width: f64,
    strength: f64,
) -> Result<Trial, &'static str> {
    if !n.is_power_of_two()
        || !(4..=128).contains(&n)
        || mode == 0
        || mode >= n / 2
        || ![length, mass, dt].into_iter().all(super::positive)
        || !(0.0..=0.5).contains(&width)
        || !strength.is_finite()
        || strength < 0.
    {
        return Err("invalid absorber grid, mode or layer");
    }
    let k = TAU * mode as f64 / length;
    let steps = (length * mass / (k * dt)).ceil();
    if !(1.0..=u32::MAX as f64).contains(&steps) {
        return Err("invalid propagation time step");
    }
    let steps = steps as usize;
    match n {
        4 => propagate::<4>(length, mass, dt, k, width, strength, steps),
        8 => propagate::<8>(length, mass, dt, k, width, strength, steps),
        16 => propagate::<16>(length, mass, dt, k, width, strength, steps),
        32 => propagate::<32>(length, mass, dt, k, width, strength, steps),
        64 => propagate::<64>(length, mass, dt, k, width, strength, steps),
        128 => propagate::<128>(length, mass, dt, k, width, strength, steps),
        _ => unreachable!(),
    }
}

fn propagate<const N: usize>(
    length: f64,
    mass: f64,
    dt: f64,
    k: f64,
    width: f64,
    strength: f64,
    steps: usize,
) -> Result<Trial, &'static str> {
    let plan = Plan::new(N);
    let n = N as f64;
    let dx = length / n;
    let mut spectrum = [(0., 0.); N];
    let mut wave = spectrum;
    let mut phase = spectrum;
    let mut mask = [0.; N];
    let ramp = |j: usize| {
        let distance = j.min(N - 1 - j) as f64 + 0.5;
        if width > 0. {
            (1. - distance / (width * n)).max(0.).powi(4)
        } else {
            0.
        }
    };
    for i in 0..N {
        let x = (-length / 2. + dx / 2.) + i as f64 * dx;
        let envelope = (-0.25 * (x / (0.07 * length)).powi(2)).exp();
        let (s, c) = (k * x).sin_cos();
        spectrum[plan.reversed[i]] = (envelope * c, envelope * s);
        let momentum = TAU / length * i.min(N - i) as f64;
        let (s, c) = (-dt * momentum.powi(2) / (2. * mass)).sin_cos();
        phase[i] = (c, s);
        mask[i] = (-dt * strength * (ramp(i) + 2. * ramp(N / 2)) / 2.).exp();
    }
    // keep only resolved positive momenta. the zero and nyquist bins have no direction.
    plan.butterflies::<N>(&mut spectrum);
    for (i, &(a, b)) in spectrum.iter().enumerate().take(N / 2).skip(1) {
        wave[plan.reversed[i]] = (a, -b);
    }
    plan.butterflies::<N>(&mut wave);
    let norm = wave.iter().map(|(x, y)| x * x + y * y).sum::<f64>() * dx;
    if !super::positive(norm) {
        return Err("empty or non-finite incident pulse");
    }
    let scale = norm.sqrt().recip();
    for (x, y) in &mut wave {
        *x *= scale;
        *y *= -scale;
    }

    for _ in 0..steps {
        for i in 0..N {
            let (a, b) = wave[i];
            spectrum[plan.reversed[i]] = (mask[i] * a, mask[i] * b);
        }
        plan.butterflies::<N>(&mut spectrum);
        for i in 0..N {
            let (a, b) = spectrum[i];
            let (c, s) = phase[i];
            wave[plan.reversed[i]] = (c * a - s * b, -s * a - c * b);
        }
        plan.butterflies::<N>(&mut wave);
        for i in 0..N {
            wave[i].0 *= mask[i] / n;
            wave[i].1 *= -mask[i] / n;
        }
    }
    for i in 0..N {
        spectrum[plan.reversed[i]] = wave[i];
    }
    plan.butterflies::<N>(&mut spectrum);
    let mut result = Trial {
        backward: 0.,
        forward: 0.,
        ambiguous: 0.,
        steps,
    };
    for (i, (a, b)) in spectrum.into_iter().enumerate() {
        let p = (a * a + b * b) * dx / n;
        if i == 0 || i == N / 2 {
            result.ambiguous += p;
        } else if i < N / 2 {
            result.forward += p;
        } else {
            result.backward += p;
        }
    }
    if !result.surviving().is_finite() {
        return Err("non-finite absorber result");
    }
    Ok(result)
}

#[no_mangle]
pub extern "C" fn absorber_trial(n: usize, mode: usize, ptr: *mut f64) -> i32 {
    crate::with_buffer(ptr, 5, |data| {
        match trial(n, data[0], data[1], data[2], mode, data[3], data[4]) {
            Ok(t) => {
                data[..3].copy_from_slice(&[t.backward, t.forward, t.ambiguous]);
                0
            }
            Err(_) => -2,
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn normal_incidence() {
        for n in [4, 8, 16, 32, 64, 128] {
            let mode = n / 4;
            let free = trial(n, 12., 1., 0.02, mode, 0., 0.).unwrap();
            assert!((free.forward - 1.).abs() < 1e-12);
            assert!(free.backward + free.ambiguous < 1e-24);
            let layer = trial(n, 12., 1., 0.02, mode, 0.25, 6.).unwrap();
            assert!(layer.surviving() < 1.);
            assert_eq!(layer.steps, free.steps);
        }
        assert!(trial(8, 1., 1., 0., 1, 0., 0.).is_err());
        assert!(trial(8, 1., 1., 1e-18, 1, 0., 0.).is_err());
        let ptr = crate::alloc(5);
        assert_eq!(absorber_trial(8, 1, ptr), -2);
        crate::with_buffer(ptr, 5, |values| {
            values.copy_from_slice(&[12., 1., 0.02, 0.2, 4.]);
            0
        });
        assert_eq!(absorber_trial(8, 1, ptr), 0);
        crate::release(ptr, 5);
    }
}
