//! 3d evolution with Dirichlet boundaries. the mask may be off-centre
//! or asymmetric. it is uniform along the final axis, so the parallel
//! kinetic energy commutes with both transverse operators.
use crate::aperture::{Complex, Line};
use crate::periodic::{
    box_drift,
    lines::{lanes::*, Wave},
};

// independent Dirichlet intervals of equal length share the same tridiagonal solve.
// keep each pair in lockstep through both sweeps. the final interval can occupy both lanes.
#[derive(Clone)]
struct Band {
    starts: Vec<usize>,
    stride: usize,
    line: Line,
}

impl Band {
    fn apply(&self, real: &mut [f64], imag: &mut [f64]) {
        let zero = splat(0.);
        let mut tmp = [Wave(zero, zero); 128];
        let factors = &self.line.factors;
        let dt = splat(2. * self.line.a);
        for starts in self.starts.chunks(2) {
            let a = starts[0];
            let b = *starts.last().unwrap();
            let load = |d: usize| {
                Wave(
                    pair(real[a + d], real[b + d]),
                    pair(imag[a + d], imag[b + d]),
                )
            };
            let mut mid = load(0);
            let mut left = Wave(sub(zero, mid.0), sub(zero, mid.1));
            let mut last = Wave(zero, zero);
            for (j, &(Complex(r, s), Complex(u, v))) in factors.iter().enumerate() {
                let right = if j + 1 < factors.len() {
                    load((j + 1) * self.stride)
                } else {
                    Wave(sub(zero, mid.0), sub(zero, mid.1))
                };
                let d = Wave(
                    sub(sub(add(mid.0, mid.0), left.0), right.0),
                    sub(sub(add(mid.1, mid.1), left.1), right.1),
                );
                let p = d.rotate((r, s));
                let q = last.rotate((u, v));
                last = Wave(add(p.0, q.0), add(p.1, q.1));
                tmp[j] = last;
                left = mid;
                mid = right;
            }
            last = Wave(zero, zero);
            for j in (0..factors.len()).rev() {
                let Complex(u, v) = factors[j].1;
                let q = last.rotate((u, v));
                last = Wave(add(tmp[j].0, q.0), add(tmp[j].1, q.1));
                let d = j * self.stride;
                let (i, k) = (a + d, b + d);
                [real[i], real[k]] = unpack(add(pair(real[i], real[k]), mul(dt, last.1)));
                [imag[i], imag[k]] = unpack(sub(pair(imag[i], imag[k]), mul(dt, last.0)));
            }
        }
    }
}

#[derive(Clone)]
pub(crate) struct Boundary {
    n: usize,
    lambda: f64,
    slit: Option<[Vec<Band>; 3]>,
}

impl Boundary {
    pub(crate) fn new(n: usize, normal: usize, lambda: f64, mask: &[f64]) -> Self {
        let slit = (normal != 3).then(|| {
            std::array::from_fn(|axis| {
                let stride = n.pow(((normal + axis) % 3) as u32);
                let mut groups = vec![vec![]; n + 1];
                for line in 0..n * n {
                    let base = line % stride + line / stride * stride * n;
                    let mut start = 0;
                    for j in 0..=n {
                        if j == n || mask[base + j * stride] != 0. {
                            if j > start {
                                groups[j - start].push(base + start * stride);
                            }
                            start = j + 1;
                        }
                    }
                }
                groups
                    .into_iter()
                    .enumerate()
                    .filter(|(_, starts)| !starts.is_empty())
                    .map(|(len, starts)| Band {
                        starts,
                        stride,
                        line: Line::new(len, if axis == 0 { lambda / 2. } else { lambda }),
                    })
                    .collect()
            })
        });
        Self { n, lambda, slit }
    }

    pub(crate) fn step(&self, real: &mut [f64], imag: &mut [f64], decay: &[f64]) {
        fn damp(real: &mut [f64], imag: &mut [f64], decay: &[f64]) {
            for ((x, y), d) in real.iter_mut().zip(imag).zip(decay) {
                *x *= d;
                *y *= d;
            }
        }
        damp(real, imag, decay);
        if let Some(axes) = &self.slit {
            for k in [0, 1, 0, 2] {
                for band in &axes[k] {
                    band.apply(real, imag);
                }
            }
        } else {
            box_drift(self.n, real, imag, self.lambda);
        }
        damp(real, imag, decay);
    }
}

// the last sweep can only be moved past the transverse half steps if
// every line parallel to the slits is either completely open or blocked.
pub(crate) fn valid_mask(n: usize, axis: usize, mask: &[f64]) -> bool {
    if axis == 3 {
        return mask.iter().all(|v| *v == 0.);
    }
    let stride = n.pow(((axis + 2) % 3) as u32);
    mask.iter().enumerate().all(|(i, &v)| {
        (v == 0. || v == 1.) && ((i / stride).is_multiple_of(n) || v == mask[i - stride])
    })
}

pub(crate) fn valid_scale(axis: usize, lambda: f64) -> bool {
    // a box needs a finite nyquist phase. the slit solve squares pivots
    // with an imaginary part as large as 4λ on a single-cell interval.
    if axis == 3 {
        (2. * lambda * std::f64::consts::PI * std::f64::consts::PI).is_finite()
    } else {
        (16. * lambda * lambda).is_finite()
    }
}

// axis 3 denotes an empty hard box. otherwise it gives the wall normal.
// the final plane stores half-step attenuation, or one without an absorber.
#[no_mangle]
pub extern "C" fn confined(n: usize, axis: usize, lambda: f64, ptr: *mut f64, count: usize) -> i32 {
    if !(2..=128).contains(&n)
        || !n.is_power_of_two()
        || axis > 3
        || !valid_scale(axis, lambda)
        || count != 4 * n.pow(3)
    {
        return -2;
    }
    crate::with_buffer(ptr, count, |data| {
        let size = n.pow(3);
        let (real, rest) = data.split_at_mut(size);
        let (imag, rest) = rest.split_at_mut(size);
        let (mask, cap) = rest.split_at(size);
        if !valid_mask(n, axis, mask) {
            return -3;
        }
        for i in 0..size {
            if mask[i] != 0. && (real[i] != 0. || imag[i] != 0.) {
                return -3;
            }
        }
        Boundary::new(n, axis, lambda, mask).step(real, imag, cap);
        if real.iter().chain(imag.iter()).all(|x| x.is_finite()) {
            0
        } else {
            -4
        }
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
        assert_eq!(step(&mut data, 0, LAMBDA), -3);
        for z in 0..N {
            data[2 * SIZE + z * N * N] = 1.;
        }
        data[SIZE] = 1.;
        assert_eq!(step(&mut data, 0, LAMBDA), -3);
        data[2 * SIZE..3 * SIZE].fill(0.);
        data[2 * SIZE] = 0.;
        data[3 * SIZE] = f64::NAN;
        assert_eq!(step(&mut data, 0, LAMBDA), -4);
    }
}
