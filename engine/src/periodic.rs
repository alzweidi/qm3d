//! symmetric split step on a periodic cell-centred grid
//! the caller supplies the half-kicks and drift factors so both engines
//! use the same field samples, absorption and signed substeps
use std::f64::consts::TAU;

const MAX: usize = 128;

struct Plan {
    n: usize,
    reversed: [usize; MAX],
    roots: [(f64, f64); MAX / 2],
}

impl Plan {
    fn new(n: usize) -> Self {
        let mut reversed = [0; MAX];
        for (i, index) in reversed[..n].iter_mut().enumerate() {
            *index = i.reverse_bits() >> (usize::BITS - n.ilog2());
        }
        let mut roots = [(0., 0.); MAX / 2];
        for (i, z) in roots[..n / 2].iter_mut().enumerate() {
            let (s, c) = (-TAU * i as f64 / n as f64).sin_cos();
            *z = (c, s);
        }
        Self { n, reversed, roots }
    }
    #[inline(always)]
    fn stage<const HALF: usize, const N: usize>(&self, x: &mut [(f64, f64)]) {
        let step = N / (2 * HALF);
        for block in x.chunks_exact_mut(2 * HALF) {
            let (left, right) = block.split_at_mut(HALF);
            for j in 0..HALF {
                let (a, b) = (&mut left[j], &mut right[j]);
                let (c, s) = self.roots[j * step];
                let u = b.0 * c - b.1 * s;
                let v = b.0 * s + b.1 * c;
                *b = (a.0 - u, a.1 - v);
                *a = (a.0 + u, a.1 + v);
            }
        }
    }
    #[inline(always)]
    fn butterflies<const N: usize>(&self, x: &mut [(f64, f64)]) {
        let n = N;
        // fixed stage widths let the compiler remove the block divisions
        for pair in x[..n].as_chunks_mut::<2>().0 {
            let (a, b) = (pair[0], pair[1]);
            pair[0] = (a.0 + b.0, a.1 + b.1);
            pair[1] = (a.0 - b.0, a.1 - b.1);
        }
        if n >= 4 {
            self.stage::<2, N>(&mut x[..n]);
        }
        if n >= 8 {
            self.stage::<4, N>(&mut x[..n]);
        }
        if n >= 16 {
            self.stage::<8, N>(&mut x[..n]);
        }
        if n >= 32 {
            self.stage::<16, N>(&mut x[..n]);
        }
        if n >= 64 {
            self.stage::<32, N>(&mut x[..n]);
        }
        if n >= 128 {
            self.stage::<64, N>(&mut x[..n]);
        }
    }
    fn transform(&self, real: &mut [f64], imag: &mut [f64], inverse: bool) {
        match self.n {
            64 => self.transform_n::<64>(real, imag, inverse),
            32 => self.transform_n::<32>(real, imag, inverse),
            16 => self.transform_n::<16>(real, imag, inverse),
            8 => self.transform_n::<8>(real, imag, inverse),
            4 => self.transform_n::<4>(real, imag, inverse),
            2 => self.transform_n::<2>(real, imag, inverse),
            _ => unreachable!(),
        }
    }
    fn transform_n<const N: usize>(&self, real: &mut [f64], imag: &mut [f64], inverse: bool) {
        let n = N;
        let mut x = [(0., 0.); MAX];
        let sign = if inverse { -1. } else { 1. };
        let scale = if inverse { 1. / n as f64 } else { 1. };
        for stride in [1, n, n * n] {
            for line in 0..n * n {
                let start = line % stride + (line / stride) * n * stride;
                // gather in bit-reversed order. inverse lines use conj(FFT(conj(x)))/n
                for (j, &k) in self.reversed[..n].iter().enumerate() {
                    let i = start + stride * j;
                    x[k] = (real[i], sign * imag[i]);
                }
                self.butterflies::<N>(&mut x);
                for (j, &(a, b)) in x[..n].iter().enumerate() {
                    let i = start + stride * j;
                    real[i] = a * scale;
                    imag[i] = b * (sign * scale);
                }
            }
        }
    }
}

// the odd extension puts a zero on each face. conjugate on the way
// back while permuting the samples.
pub(super) fn box_drift(n: usize, real: &mut [f64], imag: &mut [f64], lambda: f64) {
    match n {
        64 => box_lines::<128>(real, imag, lambda),
        32 => box_lines::<64>(real, imag, lambda),
        16 => box_lines::<32>(real, imag, lambda),
        8 => box_lines::<16>(real, imag, lambda),
        4 => box_lines::<8>(real, imag, lambda),
        2 => box_lines::<4>(real, imag, lambda),
        _ => unreachable!(),
    }
}
fn box_lines<const M: usize>(real: &mut [f64], imag: &mut [f64], lambda: f64) {
    let n = M / 2;
    let plan = Plan::new(M);
    let mut x = [(0., 0.); M];
    let mut y = x;
    let mut phase = x;
    // lambda = Δt/(4m Δx²), k_j = πj/L.
    for (j, factor) in phase.iter_mut().enumerate() {
        let k = std::f64::consts::PI * j.min(M - j) as f64 / n as f64;
        let (s, c) = (-2. * lambda * k * k).sin_cos();
        *factor = (c, s);
    }
    for stride in [1, n, n * n] {
        for line in 0..n * n {
            let start = line % stride + (line / stride) * n * stride;
            for j in 0..n {
                let i = start + j * stride;
                x[plan.reversed[j]] = (real[i], imag[i]);
                x[plan.reversed[M - 1 - j]] = (-real[i], -imag[i]);
            }
            plan.butterflies::<M>(&mut x);
            for j in 0..M {
                let (a, b) = x[j];
                let (c, s) = phase[j];
                y[plan.reversed[j]] = (a * c - b * s, -a * s - b * c);
            }
            plan.butterflies::<M>(&mut y);
            for (j, &(a, b)) in y[..n].iter().enumerate() {
                let i = start + j * stride;
                real[i] = a / M as f64;
                imag[i] = -b / M as f64;
            }
        }
    }
}

fn multiply(real: &mut [f64], imag: &mut [f64], factors: &[f64]) {
    for ((a, b), c) in real.iter_mut().zip(imag).zip(factors.as_chunks::<2>().0) {
        (*a, *b) = (*a * c[0] - *b * c[1], *a * c[1] + *b * c[0]);
    }
}

fn split_step(n: usize, data: &mut [f64]) -> i32 {
    let size = n * n * n;
    let (real, rest) = data.split_at_mut(size);
    let (imag, rest) = rest.split_at_mut(size);
    let (kick, drift) = rest.split_at(2 * size);
    let plan = Plan::new(n);
    multiply(real, imag, kick);
    plan.transform(real, imag, false);
    multiply(real, imag, drift);
    plan.transform(real, imag, true);
    multiply(real, imag, kick);
    if real.iter().chain(imag.iter()).all(|x| x.is_finite()) {
        0
    } else {
        -3
    }
}

#[no_mangle]
pub extern "C" fn periodic(n: usize, ptr: *mut f64, count: usize) -> i32 {
    if !(2..=64).contains(&n) || !n.is_power_of_two() || count != 6 * n.pow(3) {
        return -2;
    }
    crate::with_buffer(ptr, count, |data| split_step(n, data))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn box_modes_keep_their_shape_and_pick_up_the_exact_phase() {
        let lambda = 0.037;
        for n in [2usize, 4, 8, 16, 32, 64] {
            let modes = [1, n / 2, n];
            let angle = std::f64::consts::PI / n as f64;
            let samples: Vec<_> = (0..n.pow(3))
                .map(|i| {
                    modes
                        .iter()
                        .zip([1, n, n * n])
                        .map(|(&mode, stride)| {
                            (angle * mode as f64 * ((i / stride % n) as f64 + 0.5)).sin()
                        })
                        .product::<f64>()
                })
                .collect();
            let mut real = samples.clone();
            let mut imag: Vec<_> = samples.iter().map(|x| -0.5 * x).collect();
            box_drift(n, &mut real, &mut imag, lambda);
            let k2 = angle.powi(2) * modes.iter().map(|j| j * j).sum::<usize>() as f64;
            let (s, c) = (-2. * lambda * k2).sin_cos();
            for (i, x) in samples.iter().enumerate() {
                let err = (real[i] - x * (c + 0.5 * s)).hypot(imag[i] - x * (s - 0.5 * c));
                assert!(err < 1e-12, "n={n}, cell={i}, error={err}");
            }
        }
    }

    #[test]
    fn periodic_phase_ramp_translates_a_complex_pulse_between_distinct_kicks() {
        for n in [2usize, 4, 8, 16, 32, 64] {
            let size = n.pow(3);
            let count = 6 * size;
            let handle = crate::alloc(count);
            let from = n - 1 + n * n;
            let to = (2 % n) * n;
            crate::with_buffer(handle, count, |a| {
                a[from] = 3.;
                a[size + from] = 4.;
                for i in 0..size {
                    a[2 * size + 2 * i] = 1.;
                    // a Fourier phase ramp translates by (+1, +2, −1) cells
                    let dot = i % n + 2 * (i / n % n) + n - i / (n * n);
                    let j = 4 * size + 2 * i;
                    (a[j + 1], a[j]) = (-TAU * dot as f64 / n as f64).sin_cos();
                }
                let kick = &mut a[2 * size..4 * size];
                (kick[2 * from], kick[2 * from + 1]) = (0., 0.5);
                (kick[2 * to], kick[2 * to + 1]) = (0.8, -0.6);
                0
            });
            assert_eq!(periodic(n, handle, count), 0);
            crate::with_buffer(handle, count, |a| {
                for i in 0..size {
                    let (r, b) = if i == to { (-0.7, 2.4) } else { (0., 0.) };
                    assert!((a[i] - r).hypot(a[size + i] - b) < 1e-13);
                }
                0
            });
            crate::release(handle, count);
        }
    }

    #[test]
    fn periodic_rejects_invalid_grids_buffers_and_nonfinite_results() {
        let count = 6 * 2usize.pow(3);
        let handle = crate::alloc(count);
        assert_eq!(periodic(3, handle, 6 * 27), -2);
        assert_eq!(periodic(128, handle, 6 * 128usize.pow(3)), -2);
        assert_eq!(periodic(2, handle, count - 1), -2);
        assert_eq!(periodic(2, std::ptr::null_mut(), count), -1);
        crate::with_buffer(handle, count, |data| {
            data[0] = f64::NAN;
            0
        });
        assert_eq!(periodic(2, handle, count), -3);
        crate::release(handle, count);
        assert_eq!(periodic(2, handle, count), -1);
    }

    #[test]
    fn signed_nyquist_and_nontrivial_modes_match_direct_transform() {
        let n = 8;
        let mut r: Vec<_> = (0..n * n * n).map(|i| (i as f64 * 0.85).cos()).collect();
        let mut b: Vec<_> = (0..n * n * n).map(|i| (i as f64 * 0.97).sin()).collect();
        let (re, im) = (r.clone(), b.clone());
        let plan = Plan::new(n);
        plan.transform(&mut r, &mut b, false);
        for k in 0..r.len() {
            let mut sum = (0., 0.);
            for i in 0..r.len() {
                let dot: usize = [1, n, n * n]
                    .iter()
                    .map(|d| (i / d % n) * (k / d % n))
                    .sum();
                let (s, c) = (-TAU * (dot % n) as f64 / n as f64).sin_cos();
                sum.0 += c * re[i] - s * im[i];
                sum.1 += c * im[i] + s * re[i];
            }
            assert!((r[k] - sum.0).hypot(b[k] - sum.1) < 1e-12);
        }
        plan.transform(&mut r, &mut b, true);
        for i in 0..r.len() {
            assert!((r[i] - re[i]).hypot(b[i] - im[i]) < 2e-15);
        }
    }

    #[test]
    fn repeated_free_plane_wave_advances_phase_without_rescaling() {
        let n = 8usize;
        let size = n.pow(3);
        let mut a = vec![0.; 6 * size];
        let phase = -0.027;
        for i in 0..size {
            let j = (i % n + 2 * (i / n % n) + 4 * (i / n / n)) % n;
            let (s, c) = (TAU * j as f64 / n as f64).sin_cos();
            a[i] = c;
            a[i + size] = s;
            a[2 * size + 2 * i] = 1.;
            a[4 * size + 2 * i] = 1.;
        }
        let bin = 4 * size + 2 * (1 + 2 * n + 4 * n * n);
        (a[bin + 1], a[bin]) = f64::sin_cos(phase);
        let start = a.clone();
        for _ in 0..1024 {
            assert_eq!(split_step(n, &mut a), 0);
        }
        let (s, c) = (phase * 1024.).sin_cos();
        for i in 0..size {
            let err = (a[i] - c * start[i] + s * start[i + size])
                .hypot(a[i + size] - s * start[i] - c * start[i + size]);
            assert!(err < 2e-12, "{err}");
        }
    }
}
