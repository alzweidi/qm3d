//! closed-form spin models in units with ħ = 1. angles in radians.
use super::spin::Layer;
use std::f64::consts::{FRAC_PI_2, TAU};

#[derive(Debug)]
pub struct Spinor {
    pub up: [f64; 2],
    pub down: [f64; 2],
    pub vector: [f64; 3],
}

pub fn precess(theta: f64, phi: f64, tilt: f64, omega: f64, t: f64) -> Spinor {
    let (radius, a) = (theta / 2.).sin_cos();
    let (b, c) = (radius * phi.cos(), radius * phi.sin());
    let (s, u) = (omega * t / 2.).sin_cos();
    let (x, z) = (s * tilt.sin(), s * tilt.cos());
    let (r, i) = (u * a + x * c, -z * a - x * b);
    let (p, q) = (u * b - z * c, u * c + z * b - x * a);
    Spinor {
        up: [r, i],
        down: [p, q],
        vector: [
            2. * (r * p + i * q),
            2. * (r * q - i * p),
            r * r + i * i - p * p - q * q,
        ],
    }
}

#[derive(Debug)]
pub struct Beam {
    pub centre: f64,
    pub width: f64,
    pub up: f64,
}

pub fn split_beam(
    theta: f64,
    force: f64,
    duration: f64,
    mass: f64,
    sigma: f64,
    t: f64,
) -> Result<Beam, &'static str> {
    if !super::positive(mass)
        || !super::positive(sigma)
        || ![theta, force, duration, t].iter().all(|v| v.is_finite())
        || t < 0.
        || duration < 0.
    {
        return Err("invalid beam parameters");
    }
    let elapsed = t.min(duration);
    Ok(Beam {
        centre: force * elapsed * (t - elapsed / 2.) / mass,
        width: sigma.hypot(t / (2. * mass * sigma)),
        up: (theta / 2.).cos().powi(2),
    })
}

impl Beam {
    pub fn density(&self, z: f64) -> [f64; 2] {
        let gaussian = |x: f64| (-0.5 * (x / self.width).powi(2)).exp() / (TAU.sqrt() * self.width);
        [
            self.up * gaussian(z - self.centre),
            (1. - self.up) * gaussian(z + self.centre),
        ]
    }
}

#[derive(Debug)]
pub struct Loop {
    pub phase: f64,
    pub potential: f64,
    pub momentum: f64,
    pub energy: f64,
    pub bright: f64,
}

pub fn flux_loop(flux: f64, radius: f64, mode: i32, offset: f64) -> Result<Loop, &'static str> {
    if !super::positive(radius) || !flux.is_finite() || !offset.is_finite() {
        return Err("invalid ring parameters");
    }
    let phase = TAU * flux;
    let momentum = (mode as f64 - flux) / radius;
    Ok(Loop {
        phase,
        potential: flux / radius,
        momentum,
        energy: momentum * momentum / 2.,
        bright: ((phase + offset) / 2.).cos().powi(2),
    })
}

/// the only non-zero elements are ρ₀₀, ρ₁₁ = ρ₂₂, ρ₃₃, ρ₀₃ and its conjugate.
#[derive(Debug)]
pub struct Pair {
    pub diagonal: [f64; 4],
    pub coherence: [f64; 2],
    pub outcomes: [f64; 4],
    pub correlation: f64,
    pub purity: f64,
    pub concurrence: f64,
    alpha: f64,
    pure_if_observed: bool,
    noiseless: bool,
}

pub fn spin_pair(
    theta: f64,
    phi: f64,
    visibility: f64,
    rate: f64,
    t: f64,
    alpha: f64,
    beta: f64,
) -> Result<Pair, &'static str> {
    if !(0.0..=1.).contains(&visibility)
        || rate < 0.
        || t < 0.
        || ![theta, phi, rate, t, alpha, beta]
            .iter()
            .all(|v| v.is_finite())
    {
        return Err("invalid pair parameters");
    }
    let noise = (1. - visibility) / 4.;
    let (s, c) = theta.sin_cos();
    let first = noise + visibility * c.powi(2);
    let last = noise + visibility * s.powi(2);
    let magnitude = visibility * c * s * (-2. * rate * t).exp();
    let (re, im) = (magnitude * phi.cos(), -magnitude * phi.sin());
    let a = (first - last) * alpha.cos();
    let b = (first - last) * beta.cos();
    let correlation = visibility * alpha.cos() * beta.cos() + 2. * re * alpha.sin() * beta.sin();
    let joint = |x: f64, y: f64| ((1. + x * a + y * b + x * y * correlation) / 4.).clamp(0., 1.);
    Ok(Pair {
        diagonal: [first, noise, noise, last],
        coherence: [re, im],
        outcomes: [
            joint(1., 1.),
            joint(1., -1.),
            joint(-1., 1.),
            joint(-1., -1.),
        ],
        correlation,
        purity: first * first + last * last + 2. * (noise * noise + magnitude * magnitude),
        concurrence: (2. * (magnitude.abs() - noise)).clamp(0., 1.),
        alpha,
        pure_if_observed: rate * t == 0. || theta == 0. || theta == FRAC_PI_2,
        noiseless: visibility == 1.,
    })
}

impl Pair {
    /// conditional state of B, selection probability and whether B is pure.
    pub fn condition(&self, plus: bool) -> Option<(Layer, f64, bool)> {
        let (s, c) = (self.alpha / 2.).sin_cos();
        let (a, b) = if plus { (c, s) } else { (-s, c) };
        let [first, noise, _, last] = self.diagonal;
        let up = a * a * first + b * b * noise;
        let down = a * a * noise + b * b * last;
        let selected = up + down;
        if selected <= 1e-12 {
            return None;
        }
        let factor = a * b / selected;
        let pure = self.noiseless && (self.pure_if_observed || (a * b).abs() < f64::EPSILON);
        Some((
            Layer {
                up: up / selected,
                down: down / selected,
                re: factor * self.coherence[0],
                im: factor * self.coherence[1],
            },
            selected,
            pure,
        ))
    }
}
