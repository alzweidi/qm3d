//! cell-centred position, momentum and energy statistics. ħ = 1.
use crate::periodic::{fft3d, Plan};
use std::f64::consts::{PI, TAU};

pub mod absorber;
pub mod detector;
pub mod spin;
pub mod spin_models;

#[derive(Debug, PartialEq)]
pub struct Observables {
    pub probability: f64,
    pub kinetic: f64,
    pub potential: f64,
    pub energy: f64,
    pub high_k: f64,
    pub position: [f64; 3],
    pub momentum: [f64; 3],
    pub sigma_x: [f64; 3],
    pub sigma_p: [f64; 3],
}

fn valid_grid(n: usize) -> bool {
    (2..=128).contains(&n) && n.is_power_of_two()
}

fn positive(x: f64) -> bool {
    x.is_finite() && x > 0.
}

fn mode(j: usize, n: usize) -> f64 {
    if j < n / 2 {
        j as f64
    } else {
        j as f64 - n as f64
    }
}

#[derive(Default)]
struct Moments {
    total: f64,
    potential: f64,
    edge: f64,
    mean: [f64; 3],
    sigma: [f64; 3],
}

fn moments<const SPECTRAL: bool>(
    n: usize,
    length: f64,
    real: &[f64],
    imag: &[f64],
    field: Option<&[f64]>,
) -> Moments {
    let mut m = Moments::default();
    let mut weights = [[0.; 128]; 3];
    let dx = length / n as f64;
    let mut coordinate = [0.; 128];
    let mut edge = [false; 128];
    for j in 0..n {
        let k = mode(j, n);
        edge[j] = k.abs() >= 0.4 * n as f64;
        coordinate[j] = if !SPECTRAL {
            (j as f64 + 0.5 - n as f64 / 2.) * dx
        } else if j == n / 2 {
            0.
        } else {
            k * (TAU / length)
        };
    }
    let mut i = 0;
    for z in 0..n {
        let mut plane = 0.;
        for y in 0..n {
            let mut row = 0.;
            let near_limit = edge[z] || edge[y];
            for x in 0..n {
                let w = real[i] * real[i] + imag[i] * imag[i];
                row += w;
                weights[0][x] += w;
                if let Some(v) = field {
                    m.potential += v[i] * w;
                }
                if SPECTRAL && (near_limit || edge[x]) {
                    m.edge += w;
                }
                i += 1;
            }
            weights[1][y] += row;
            plane += row;
        }
        weights[2][z] = plane;
        m.total += plane;
    }
    if m.total > 0. {
        m.potential /= m.total;
        for (d, w) in weights.iter().enumerate() {
            let pairs = w[..n].iter().zip(&coordinate);
            let centre = pairs.clone().map(|(w, x)| w * x).sum::<f64>() / m.total;
            // split the Nyquist bin between signs, retaining k². centre first
            // so a narrow peak around non-zero momentum keeps its variance.
            let extra = if SPECTRAL {
                w[n / 2] * (PI / dx).powi(2)
            } else {
                0.
            };
            let variance = pairs.fold(extra, |sum, (w, x)| sum + w * (x - centre).powi(2));
            m.mean[d] = centre;
            m.sigma[d] = (variance / m.total).sqrt();
        }
    }
    m
}

/// periodic kinetic energy. for a confined state this describes sudden release.
pub fn measure(
    n: usize,
    length: f64,
    mass: f64,
    real: &[f64],
    imaginary: &[f64],
    potential: Option<&[f64]>,
) -> Result<Option<Observables>, &'static str> {
    if !valid_grid(n)
        || !positive(length)
        || !positive(mass)
        || real.len() != n.pow(3)
        || imaginary.len() != real.len()
        || potential.is_some_and(|v| v.len() != real.len())
    {
        return Err("invalid measurement grid");
    }
    measure_in_place(
        n,
        length,
        mass,
        &mut real.to_vec(),
        &mut imaginary.to_vec(),
        potential,
    )
}

fn measure_in_place(
    n: usize,
    length: f64,
    mass: f64,
    real: &mut [f64],
    imag: &mut [f64],
    potential: Option<&[f64]>,
) -> Result<Option<Observables>, &'static str> {
    let space = moments::<false>(n, length, real, imag, potential);
    if space.total == 0. {
        return Ok(None);
    }
    fft3d(real, imag, n, false);
    let p = moments::<true>(n, length, real, imag, None);
    let p2 = (0..3)
        .map(|j| p.mean[j].powi(2) + p.sigma[j].powi(2))
        .sum::<f64>();
    let kinetic = p2 / (2. * mass);
    let probability = space.total * (length / n as f64).powi(3);
    let energy = kinetic + space.potential;
    if !positive(p.total) || !positive(probability) || !energy.is_finite() {
        return Err("non-finite observable");
    }
    Ok(Some(Observables {
        probability,
        kinetic,
        potential: space.potential,
        energy,
        high_k: (p.edge / p.total).min(1.),
        position: space.mean,
        momentum: p.mean,
        sigma_x: space.sigma,
        sigma_p: p.sigma,
    }))
}

#[no_mangle]
pub extern "C" fn observables(
    n: usize,
    length: f64,
    mass: f64,
    ptr: *mut f64,
    count: usize,
) -> i32 {
    if !valid_grid(n)
        || !positive(length)
        || !positive(mass)
        || count < 17
        || (count != 2 * n.pow(3) && count != 3 * n.pow(3))
    {
        return -2;
    }
    crate::with_buffer(ptr, count, |data| {
        let (real, rest) = data.split_at_mut(n.pow(3));
        let (imag, v) = rest.split_at_mut(n.pow(3));
        match measure_in_place(n, length, mass, real, imag, (!v.is_empty()).then_some(v)) {
            Ok(None) => 1,
            Err(_) => -3,
            Ok(Some(m)) => {
                data[..5].copy_from_slice(&[
                    m.probability,
                    m.kinetic,
                    m.potential,
                    m.energy,
                    m.high_k,
                ]);
                data[5..8].copy_from_slice(&m.position);
                data[8..11].copy_from_slice(&m.momentum);
                data[11..14].copy_from_slice(&m.sigma_x);
                data[14..17].copy_from_slice(&m.sigma_p);
                0
            }
        }
    })
}

// spectral momentum operator on each periodic line. swap the planes
// and permute while multiplying by k for the inverse transform.
fn periodic_current<const N: usize>(
    length: f64,
    mass: f64,
    real: &[f64],
    imag: &[f64],
    out: &mut [f64],
) {
    let plan = Plan::new(N);
    let scale = TAU / (length * mass * N as f64);
    let mut k = [0.; N];
    for (j, q) in k.iter_mut().enumerate() {
        if j != N / 2 {
            *q = mode(j, N);
        }
    }
    use crate::periodic::lines::{lanes::*, Wave};
    let scale = splat(scale);
    for (component, stride) in out.chunks_exact_mut(N.pow(3)).zip([1, N, N * N]) {
        let next = if stride == 1 { N } else { 1 };
        for line in (0..N * N).step_by(2) {
            let base = line % stride + line / stride * stride * N;
            let load = |j| {
                let i = base + j * stride;
                Wave(pair(real[i], real[i + next]), pair(imag[i], imag[i + next]))
            };
            let x = plan.paired::<N>(load);
            let y = plan.paired::<N>(|j| {
                let p = splat(k[j]);
                Wave(mul(p, x[j].1), mul(p, x[j].0))
            });
            for (j, &Wave(b, a)) in y.iter().enumerate() {
                let i = base + j * stride;
                let Wave(re, im) = load(j);
                [component[i], component[i + next]] =
                    unpack(mul(scale, add(mul(re, a), mul(im, b))));
            }
        }
    }
}

/// probability current j in three consecutive x, y and z volumes.
pub fn current(
    n: usize,
    length: f64,
    mass: f64,
    real: &[f64],
    imag: &[f64],
    out: &mut [f64],
) -> Result<(), &'static str> {
    if !valid_grid(n)
        || !positive(length)
        || !positive(mass)
        || real.len() != n.pow(3)
        || imag.len() != real.len()
        || out.len() != 3 * real.len()
    {
        return Err("invalid current grid");
    }
    match n {
        128 => periodic_current::<128>(length, mass, real, imag, out),
        64 => periodic_current::<64>(length, mass, real, imag, out),
        32 => periodic_current::<32>(length, mass, real, imag, out),
        16 => periodic_current::<16>(length, mass, real, imag, out),
        8 => periodic_current::<8>(length, mass, real, imag, out),
        4 => periodic_current::<4>(length, mass, real, imag, out),
        _ => periodic_current::<2>(length, mass, real, imag, out),
    }
    Ok(())
}

/// recover face flux from the discrete continuity equation for each
/// connected segment, with zero flux through hard boundaries. average
/// the two faces for cell-centred display.
pub fn confined_current(
    n: usize,
    length: f64,
    mass: f64,
    mask: &[f64],
    boxed: bool,
    (real, imag): (&[f64], &[f64]),
    out: &mut [f64],
) -> Result<(), &'static str> {
    let h = crate::methods::Hamiltonian::new(n, length, mass, if boxed { 1 } else { 2 }, mask)?;
    if out.len() != 3 * mask.len() {
        return Err("invalid output size");
    }
    let dx = length / n as f64;
    let mut re = vec![0.; mask.len()];
    let mut im = vec![0.; mask.len()];
    for (axis, component) in out.chunks_exact_mut(mask.len()).enumerate() {
        h.apply_axis(axis, real, imag, &mut re, &mut im)?;
        let stride = n.pow(axis as u32);
        for line in 0..n * n {
            let mut i = line % stride + line / stride * stride * n;
            let mut left = 0.;
            for j in 0..n {
                let edge = j == n - 1 || mask[i] != 0. || mask[i + stride] != 0.;
                let right = if edge {
                    0.
                } else {
                    left - 2. * dx * (real[i] * im[i] - imag[i] * re[i])
                };
                component[i] = (left + right) * 0.5;
                left = right;
                i += stride;
            }
        }
    }
    Ok(())
}

#[no_mangle]
pub extern "C" fn probability_current(
    n: usize,
    length: f64,
    mass: f64,
    ptr: *mut f64,
    count: usize,
    boundary: usize,
) -> i32 {
    if !valid_grid(n) || boundary > 2 || count != (if boundary == 0 { 5 } else { 6 }) * n.pow(3) {
        return -2;
    }
    crate::with_buffer(ptr, count, |data| {
        let (real, rest) = data.split_at_mut(n.pow(3));
        let (imag, rest) = rest.split_at_mut(n.pow(3));
        let (out, mask) = rest.split_at_mut(3 * n.pow(3));
        let result = if boundary == 0 {
            current(n, length, mass, real, imag, out)
        } else {
            confined_current(n, length, mass, mask, boundary == 1, (real, imag), out)
        };
        if result.is_ok() {
            0
        } else {
            -3
        }
    })
}

#[cfg(test)]
mod tests;
