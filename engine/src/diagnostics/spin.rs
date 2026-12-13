//! gradient pulses on a scalar orbital. the two kicked branches can drift
//! independently under the same scalar Hamiltonian.
use super::{positive, valid_grid, Plan, TAU};
use crate::periodic::lines::{lanes::*, Wave};

#[derive(Debug, Clone, Copy, Default)]
pub struct Layer {
    pub up: f64,
    pub down: f64,
    pub re: f64,
    pub im: f64,
}

#[derive(Debug)]
pub struct Pulse {
    pub initial: f64,
    pub limit: [f64; 2],
}

fn limit<const M: usize>(n: usize, real: &[f64], imag: &[f64], shift: i32) -> [f64; 2] {
    let plan = Plan::new(M);
    let delta = shift * (M / n) as i32;
    let half = (M / 2) as i32;
    let mut total = 0.;
    let mut up = 0.;
    let mut down = 0.;
    let plane = n * n;
    for i in (0..plane).step_by(2) {
        // extend hard-wall waves with zeros to avoid a periodic seam.
        let spectrum = plan.paired::<M>(|z| {
            if z >= n {
                return Wave(splat(0.), splat(0.));
            }
            let j = i + z * plane;
            Wave(pair(real[j], real[j + 1]), pair(imag[j], imag[j + 1]))
        });
        for (k, Wave(a, b)) in spectrum.iter().copied().enumerate() {
            let [x, y] = unpack(add(mul(a, a), mul(b, b)));
            let p = x + y;
            total += p;
            let q = super::mode(k, M) as i32;
            if k == M / 2 || (q + delta).abs() >= half {
                up += p;
            }
            if k == M / 2 || (q - delta).abs() >= half {
                down += p;
            }
        }
    }
    [up / total, down / total]
}

/// input in the first two volumes. output in four consecutive volumes,
/// real and imaginary planes for ↑ then ↓. shift is in units of 2π/L.
pub fn pulse(
    n: usize,
    length: f64,
    shift: i32,
    confined: bool,
    wave: &mut [f64],
) -> Result<Pulse, &'static str> {
    if !valid_grid(n)
        || !positive(length)
        || shift.unsigned_abs() as usize > n / 4
        || wave.len() != 4 * n.pow(3)
    {
        return Err("invalid pulse grid");
    }
    let dx = length / n as f64;
    let size = n.pow(3);
    let (real, rest) = wave.split_at_mut(size);
    let (imag, rest) = rest.split_at_mut(size);
    let (down_re, down_im) = rest.split_at_mut(size);
    let initial = real
        .iter()
        .zip(imag.iter())
        .map(|(x, y)| x * x + y * y)
        .sum::<f64>()
        * dx.powi(3);
    if initial <= 1e-12 || !initial.is_finite() {
        return Err("insufficient probability");
    }
    let m = if confined { 2 * n } else { n };
    let limit = match m {
        256 => limit::<256>(n, real, imag, shift),
        128 => limit::<128>(n, real, imag, shift),
        64 => limit::<64>(n, real, imag, shift),
        32 => limit::<32>(n, real, imag, shift),
        16 => limit::<16>(n, real, imag, shift),
        8 => limit::<8>(n, real, imag, shift),
        4 => limit::<4>(n, real, imag, shift),
        _ => limit::<2>(n, real, imag, shift),
    };
    let q = TAU * shift as f64 / length;
    for z in 0..n {
        let coordinate = -length * 0.5 + dx * 0.5 + z as f64 * dx;
        let (s, c) = (q * coordinate).sin_cos();
        for i in z * n * n..(z + 1) * n * n {
            let (x, y) = (real[i], imag[i]);
            real[i] = c * x - s * y;
            imag[i] = c * y + s * x;
            down_re[i] = c * x + s * y;
            down_im[i] = c * y - s * x;
        }
    }
    Ok(Pulse { initial, limit })
}

/// partial trace over x and y. the coherence is u times the conjugate of d.
pub fn layers(n: usize, dx: f64, wave: &[f64]) -> Result<Vec<Layer>, &'static str> {
    if !valid_grid(n) || !positive(dx) || wave.len() != 4 * n.pow(3) {
        return Err("invalid layer grid");
    }
    let size = n.pow(3);
    let (x, rest) = wave.split_at(size);
    let (y, rest) = rest.split_at(size);
    let (u, v) = rest.split_at(size);
    let dv = dx.powi(3);
    let mut cells = Vec::with_capacity(n);
    for z in 0..n {
        let mut a = Layer::default();
        for i in z * n * n..(z + 1) * n * n {
            a.up += x[i] * x[i] + y[i] * y[i];
            a.down += u[i] * u[i] + v[i] * v[i];
            a.re += x[i] * u[i] + y[i] * v[i];
            a.im += y[i] * u[i] - x[i] * v[i];
        }
        cells.push(Layer {
            up: a.up * dv,
            down: a.down * dv,
            re: a.re * dv,
            im: a.im * dv,
        });
    }
    Ok(cells)
}

/// project a pure spin preparation using two complex coefficients.
/// on success the first two volumes hold the normalised selected wave.
pub fn project(dx: f64, coefficients: [f64; 4], wave: &mut [f64]) -> Result<(), &'static str> {
    if !positive(dx) || wave.is_empty() || !wave.len().is_multiple_of(4) {
        return Err("invalid projection");
    }
    let size = wave.len() / 4;
    let [a, b, c, d] = coefficients;
    let (x, rest) = wave.split_at_mut(size);
    let (y, rest) = rest.split_at_mut(size);
    let (u, v) = rest.split_at_mut(size);
    let mut norm = 0.;
    for i in 0..size {
        let (r, s) = (x[i], y[i]);
        x[i] = a * r - b * s + c * u[i] - d * v[i];
        y[i] = a * s + b * r + c * v[i] + d * u[i];
        norm += x[i] * x[i] + y[i] * y[i];
    }
    let scale = (norm * dx.powi(3)).sqrt();
    if !positive(scale) {
        return Err("vanishing projection");
    }
    for t in &mut wave[..2 * size] {
        *t /= scale;
    }
    Ok(())
}

// the initial pulse and z profile share a buffer when there is no drift.
#[no_mangle]
pub extern "C" fn spin_pulse(
    n: usize,
    length: f64,
    shift: i32,
    confined: bool,
    drift: bool,
    ptr: *mut f64,
    count: usize,
) -> i32 {
    if !valid_grid(n) || count != 4 * n.pow(3) + 3 + 4 * n {
        return -2;
    }
    crate::with_buffer(ptr, count, |data| {
        let (wave, out) = data.split_at_mut(4 * n.pow(3));
        let Ok(p) = pulse(n, length, shift, confined, wave) else {
            return -3;
        };
        out[..3].copy_from_slice(&[p.initial, p.limit[0], p.limit[1]]);
        if !drift && write_layers(n, length / n as f64, wave, &mut out[3..]).is_err() {
            return -4;
        }
        0
    })
}

fn write_layers(n: usize, dx: f64, wave: &[f64], out: &mut [f64]) -> Result<(), &'static str> {
    for (a, b) in layers(n, dx, wave)?.iter().zip(out.as_chunks_mut::<4>().0) {
        b.copy_from_slice(&[a.up, a.down, a.re, a.im]);
    }
    Ok(())
}

#[no_mangle]
pub extern "C" fn spin_layers(n: usize, dx: f64, ptr: *mut f64, count: usize) -> i32 {
    if !valid_grid(n) || count != 4 * n.pow(3) + 3 + 4 * n {
        return -2;
    }
    crate::with_buffer(ptr, count, |data| {
        let (wave, out) = data.split_at_mut(4 * n.pow(3));
        if write_layers(n, dx, wave, &mut out[3..]).is_ok() {
            0
        } else {
            -3
        }
    })
}

#[no_mangle]
pub extern "C" fn spin_project(
    dx: f64,
    a: f64,
    b: f64,
    c: f64,
    d: f64,
    ptr: *mut f64,
    count: usize,
) -> i32 {
    crate::with_buffer(ptr, count, |data| {
        if project(dx, [a, b, c, d], data).is_ok() {
            0
        } else {
            -2
        }
    })
}

#[derive(Debug)]
pub struct Analysis {
    pub reduced: Layer,
    pub purity: f64,
    pub entropy: f64,
    pub overlap: Option<f64>,
    pub at_limit: f64,
    pub survival: f64,
    pub plus: f64,
    pub minus: f64,
    /// probability densities per unit z for +, − and the unobserved beam
    pub profile: Vec<[f64; 3]>,
}

/// condition on survival after the common drift. entropy is in bits.
pub fn analyse(
    pulse: &Pulse,
    cells: &[Layer],
    dx: f64,
    spin: Layer,
    angle: f64,
) -> Option<Analysis> {
    let (b, a) = (angle * 0.5).sin_cos();
    let mut sum = Layer::default();
    let mut profile = Vec::with_capacity(cells.len());
    let (mut plus, mut minus) = (0., 0.);
    for c in cells {
        sum.up += c.up;
        sum.down += c.down;
        sum.re += c.re;
        sum.im += c.im;
        let (x, y) = (spin.up * c.up, spin.down * c.down);
        let cross = 2. * a * b * (spin.re * c.re - spin.im * c.im);
        let p = (a * a * x + b * b * y + cross).max(0.);
        let m = (b * b * x + a * a * y - cross).max(0.);
        plus += p;
        minus += m;
        profile.push([p, m, x + y]);
    }
    let total = spin.up * sum.up + spin.down * sum.down;
    if total <= 1e-12 || !total.is_finite() || !positive(dx) || !angle.is_finite() {
        return None;
    }
    for row in &mut profile {
        for x in row {
            *x /= total * dx;
        }
    }
    let reduced = Layer {
        up: spin.up * sum.up / total,
        down: spin.down * sum.down / total,
        re: (spin.re * sum.re - spin.im * sum.im) / total,
        im: (spin.im * sum.re + spin.re * sum.im) / total,
    };
    let length = (2. * reduced.re.hypot(reduced.im))
        .hypot(reduced.up - reduced.down)
        .clamp(0., 1.);
    let s = (1. - length) * 0.5;
    let entropy = if s == 0. {
        0.
    } else {
        -s * s.log2() - (1. - s) * (1. - s).log2()
    };
    let overlap = (sum.up > 1e-12 && sum.down > 1e-12)
        .then(|| (sum.re.hypot(sum.im) / (sum.up * sum.down).sqrt()).clamp(0., 1.));
    Some(Analysis {
        reduced,
        profile,
        entropy,
        overlap,
        purity: (1. + length * length) / 2.,
        at_limit: spin.up * pulse.limit[0] + spin.down * pulse.limit[1],
        survival: total / pulse.initial,
        plus: (plus / total).clamp(0., 1.),
        minus: (minus / total).clamp(0., 1.),
    })
}

/// coefficients for a selected pure orbital. a mixed preparation can only
/// give a scalar state at zero kick or when the analyser selects one branch.
pub fn coefficients(
    spin: Layer,
    pure: bool,
    shift: i32,
    angle: f64,
    plus: bool,
) -> Option<[f64; 4]> {
    let (s, c) = (angle * 0.5).sin_cos();
    let (a, b) = if plus { (c, s) } else { (-s, c) };
    if !pure {
        if shift != 0 && (a * b).abs() >= f64::EPSILON {
            return None;
        }
        let x = if shift == 0 || a.abs() > b.abs() {
            1.
        } else {
            0.
        };
        return Some([x, 0., 1. - x, 0.]);
    }
    if spin.up >= spin.down {
        let pivot = spin.up.sqrt();
        Some([a * pivot, 0., b * spin.re / pivot, -b * spin.im / pivot])
    } else {
        let pivot = spin.down.sqrt();
        Some([a * spin.re / pivot, a * spin.im / pivot, b * pivot, 0.])
    }
}
