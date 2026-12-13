//! repeatable off-grid checks on user-defined potentials
use crate::fields::{Field, MODEL_SIZE};

#[derive(Debug)]
pub struct Probe {
    pub sample_time: f64,
    pub count: usize,
    pub invalid: usize,
    pub peak: f64,
    pub rms: Option<f64>,
    pub suspect: bool,
}

fn fractions() -> impl FnMut() -> f64 {
    let mut seed = 1947u32;
    move || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        (f64::from(seed) + 0.5) / 4294967296.
    }
}

/// compare one point inside each cube with trilinear interpolation of its corners
pub fn probe_potential(
    n: usize,
    length: f64,
    dt: f64,
    time: f64,
    field: &Field,
    real: &[f64],
    imag: &[f64],
) -> Result<Probe, String> {
    let sample_time = time + (std::f64::consts::SQRT_2 - 1.) * dt;
    if !(2..=128).contains(&n)
        || real.len() != n.pow(3)
        || real.len() != imag.len()
        || !(length > 0. && length.is_finite() && dt > 0. && sample_time.is_finite())
    {
        return Err("invalid probe grid or time".into());
    }
    let count = (n - 1).pow(3);
    let dx = length / n as f64;
    let coord: Vec<_> = (0..n)
        .map(|i| (-length / 2. + dx / 2.) + i as f64 * dx)
        .collect();
    let mut points: [Vec<f64>; 3] = std::array::from_fn(|_| Vec::with_capacity(count));
    let mut rand = fractions();
    for z in &coord[..n - 1] {
        for y in &coord[..n - 1] {
            for x in &coord[..n - 1] {
                points[0].push(x + dx * rand());
                points[1].push(y + dx * rand());
                points[2].push(z + dx * rand());
            }
        }
    }
    let mut grid = vec![0.; real.len()];
    let mut exact = vec![0.; count];
    field.probe_values(
        &coord,
        sample_time,
        points.each_ref().map(Vec::as_slice),
        &mut grid,
        &mut exact,
    )?;
    // test the samples before averaging. a large corner can be hidden by
    // its neighbours, and rounding can lift a valid average above the limit.
    for v in &mut grid {
        if v.abs() > 1e6 {
            *v = f64::NAN;
        }
    }
    // replay the sequence rather than recovering the weights from rounded coordinates
    let mut rand = fractions();
    let (mut sum, mut weight, mut peak, mut invalid) = (0., 0., 0.0_f64, 0);
    let mut p = 0;
    for k in 0..n - 1 {
        for j in 0..n - 1 {
            for i in 0..n - 1 {
                let (a, b, c) = (rand(), rand(), rand());
                let (mut value, mut density) = (0., 0.);
                let base = i + n * (j + n * k);
                for mask in 0..8 {
                    let (x, y, z) = (mask & 1, (mask >> 1) & 1, mask >> 2);
                    let w = [1. - a, a][x] * [1. - b, b][y] * [1. - c, c][z];
                    let m = base + x + n * (y + n * z);
                    value += w * grid[m];
                    density += w * (real[m] * real[m] + imag[m] * imag[m]);
                }
                let v = exact[p];
                p += 1;
                let phase = (v - value).abs() * dt;
                if !phase.is_finite() || v.abs() > 1e6 || !density.is_finite() {
                    invalid += 1;
                    continue;
                }
                sum += density * phase * phase;
                weight += density;
                peak = peak.max(phase);
            }
        }
    }
    let rms = (weight > 0.).then(|| (sum / weight).sqrt());
    Ok(Probe {
        sample_time,
        count,
        invalid,
        peak,
        rms,
        suspect: invalid > 0 || rms.is_some_and(|v| v >= 0.01),
    })
}

#[no_mangle]
pub extern "C" fn probe_field(
    n: usize,
    length: f64,
    dt: f64,
    time: f64,
    ptr: *mut f64,
    count: usize,
) -> i32 {
    if !(2..=128).contains(&n) || count != MODEL_SIZE + 2 * n.pow(3) {
        return -1;
    }
    crate::with_buffer(ptr, count, |data| {
        let Ok(field) = Field::unpack(data) else {
            return -2;
        };
        let (x, y) = data[MODEL_SIZE..].split_at(n.pow(3));
        let Ok(p) = probe_potential(n, length, dt, time, &field, x, y) else {
            return -2;
        };
        data[..6].copy_from_slice(&[
            p.sample_time,
            p.count as f64,
            p.invalid as f64,
            p.peak,
            p.rms.unwrap_or(-1.),
            f64::from(p.suspect),
        ]);
        0
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn trilinear_fields_and_poles_between_nodes() {
        let run = |source| {
            probe_potential(
                8,
                10.,
                0.125,
                3.,
                &Field::new("custom", &[], [0.; 3], source).unwrap(),
                &[1.; 512],
                &[0.; 512],
            )
            .unwrap()
        };
        let clear = run("x*y*z-t");
        assert!(clear.rms.unwrap() < 1e-14 && !clear.suspect);
        assert_eq!(clear.count, 343);
        assert!(run("sqrt(x^2-0.1)").invalid > 0);
        assert!(run("sin(64*pi*x/10)").suspect);
        assert_eq!(run("1/0").rms, None);
        assert_eq!(run("1e6").invalid, 0);
        // only the two outer x planes exceed the limit at |x| = 4.375
        assert_eq!(run("228572*x").invalid, 2 * 7 * 7);
    }
    #[test]
    fn valid_buffers_and_zero_weight() {
        let count = MODEL_SIZE + 128;
        let ptr = crate::alloc(count);
        crate::with_buffer(ptr, count, |data| {
            data[0] = 17.;
            data[10] = f64::from(b'r');
            0
        });
        assert_eq!(probe_field(4, 4., 0.5, 0., ptr, count), 0);
        crate::with_buffer(ptr, count, |data| {
            assert_eq!(data[4], -1.);
            0
        });
        assert_eq!(probe_field(4, 4., 0.5, 0., ptr, count - 1), -1);
        crate::release(ptr, count);
    }
}
