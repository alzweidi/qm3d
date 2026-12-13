//! 3d evolution with Dirichlet boundaries. the mask may be off-centre
//! or asymmetric. it is uniform along the final axis, so the parallel
//! kinetic energy commutes with both transverse operators.
use crate::aperture::{Complex, Line};
use crate::periodic::box_drift;

fn slit_drift(n: usize, normal: usize, a: f64, real: &mut [f64], imag: &mut [f64], mask: &[f64]) {
    let mut input = vec![Complex::default(); n];
    let mut scratch = input.clone();
    // disconnected intervals of equal length share a factorisation for each substep size
    let mut factors: [Vec<Option<Line>>; 2] =
        std::array::from_fn(|_| (0..=n).map(|_| None).collect());
    for index in [0, 1, 0, 2] {
        let stride = n.pow(((normal + index) % 3) as u32);
        let half = index == 0;
        for line in 0..n * n {
            let base = line % stride + (line / stride) * stride * n;
            let mut j = 0;
            while j < n {
                let start = j;
                while j < n {
                    let i = base + j * stride;
                    if mask[i] != 0.0 {
                        break;
                    }
                    input[j - start] = Complex(real[i], imag[i]);
                    j += 1;
                }
                if j > start {
                    let len = j - start;
                    let plan = factors[usize::from(half)][len]
                        .get_or_insert_with(|| Line::new(len, if half { a / 2. } else { a }));
                    plan.apply(&mut input[..len], &mut scratch);
                    for (s, v) in input[..len].iter().enumerate() {
                        let i = base + (start + s) * stride;
                        real[i] = v.0;
                        imag[i] = v.1;
                    }
                }
                j += 1;
            }
        }
    }
}

// axis 3 denotes an empty hard box. otherwise it gives the wall normal.
// the final plane stores half-step attenuation, or one without an absorber.
#[no_mangle]
pub extern "C" fn confined(n: usize, axis: usize, lambda: f64, ptr: *mut f64, count: usize) -> i32 {
    if !(2..=64).contains(&n)
        || !n.is_power_of_two()
        || axis > 3
        || !lambda.is_finite()
        || count != 4 * n.pow(3)
    {
        return -2;
    }
    crate::with_buffer(ptr, count, |data| {
        let size = n.pow(3);
        let (real, rest) = data.split_at_mut(size);
        let (imag, rest) = rest.split_at_mut(size);
        let (mask, cap) = rest.split_at(size);
        for i in 0..size {
            if mask[i] != 0. && (axis == 3 || real[i] != 0. || imag[i] != 0.) {
                return -3;
            }
            real[i] *= cap[i];
            imag[i] *= cap[i];
        }
        if axis == 3 {
            box_drift(n, real, imag, lambda);
        } else {
            slit_drift(n, axis, lambda, real, imag, mask);
        }
        for i in 0..size {
            real[i] *= cap[i];
            imag[i] *= cap[i];
            if !real[i].is_finite() || !imag[i].is_finite() {
                return -4;
            }
        }
        0
    })
}

#[cfg(test)]
mod tests {
    use super::confined;
    use crate::{alloc, release, with_buffer};
    use std::f64::consts::PI;

    const N: usize = 8;
    const SIZE: usize = N * N * N;
    const LAMBDA: f64 = 0.037;

    fn step(data: &mut [f64], axis: usize, lambda: f64) -> i32 {
        let count = data.len();
        let ptr = alloc(count);
        assert_eq!(
            with_buffer(ptr, count, |a| {
                a.copy_from_slice(data);
                0
            }),
            0
        );
        let result = confined(N, axis, lambda, ptr, count);
        assert_eq!(
            with_buffer(ptr, count, |a| {
                data.copy_from_slice(a);
                0
            }),
            0
        );
        release(ptr, count);
        result
    }

    #[test]
    fn box_mode_has_the_exact_phase_and_two_half_step_losses() {
        let k = PI / N as f64;
        let sine = |j: usize, m: f64| (k * m * (j as f64 + 0.5)).sin();
        let mut data = vec![0.; 4 * SIZE];
        let mode = |i| sine(i % N, 1.) * sine(i / N % N, 2.) * sine(i / (N * N), 3.);
        for (i, value) in data[..SIZE].iter_mut().enumerate() {
            *value = mode(i);
        }
        data[3 * SIZE..].fill(0.875);
        assert_eq!(step(&mut data, 3, LAMBDA), 0);
        let (s, c) = (-2. * LAMBDA * k * k * (1. + 4. + 9.)).sin_cos();
        for i in 0..SIZE {
            let amplitude = mode(i) * 0.875_f64.powi(2);
            assert!((data[i] - c * amplitude).hypot(data[SIZE + i] - s * amplitude) < 1e-13);
        }
    }

    #[test]
    fn a_closed_wall_separates_both_regions_on_each_axis() {
        for (axis, stride) in [1, N, N * N].into_iter().enumerate() {
            let mut data = vec![0.; 4 * SIZE];
            data[0] = 0.6;
            data[SIZE] = 0.8;
            data[3 * SIZE..].fill(1.);
            for i in 0..SIZE {
                if i / stride % N == 3 {
                    data[2 * SIZE + i] = 1.;
                }
            }
            let start = data.clone();
            assert_eq!(step(&mut data, axis, LAMBDA), 0);
            assert!(data[stride].hypot(data[SIZE + stride]) > 0.01);
            for i in 0..SIZE {
                if i / stride % N >= 3 {
                    assert_eq!((data[i], data[SIZE + i]), (0., 0.));
                }
            }
            let norm = data[..2 * SIZE].iter().map(|x| x * x).sum::<f64>();
            assert!((norm - 1.).abs() < 1e-13);
            assert_eq!(step(&mut data, axis, -LAMBDA), 0);
            assert!(data.iter().zip(start).all(|(x, y)| (x - y).abs() < 1e-13));
        }
    }

    #[test]
    fn rejects_invalid_geometry_and_nonfinite_output() {
        let mut data = vec![0.; 4 * SIZE];
        data[3 * SIZE..].fill(1.);
        assert_eq!(step(&mut data, 4, LAMBDA), -2);
        assert_eq!(step(&mut data, 0, f64::NAN), -2);
        assert_eq!(step(&mut data[1..], 0, LAMBDA), -2);
        data[2 * SIZE] = 1.;
        assert_eq!(step(&mut data, 3, LAMBDA), -3);
        data[SIZE] = 1.;
        assert_eq!(step(&mut data, 0, LAMBDA), -3);
        data[2 * SIZE] = 0.;
        data[3 * SIZE] = f64::NAN;
        assert_eq!(step(&mut data, 0, LAMBDA), -4);
    }
}
