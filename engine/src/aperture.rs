//! Hard-slit reference calculation for the fixed incident packet.
//! The wall is invariant in z and W = Wx + Wy + Wz. The exact factorisation
//! ψ(x,y,z) = u(x,y) v(z) is preserved by every discrete substep as well.
use std::f64::consts::PI;

#[derive(Clone, Copy, Default)]
pub(super) struct Complex(pub f64, pub f64);
impl Complex {
    fn norm(self) -> f64 {
        self.0 * self.0 + self.1 * self.1
    }
    fn times(self, b: Self) -> Self {
        Self(self.0 * b.0 - self.1 * b.1, self.0 * b.1 + self.1 * b.0)
    }
    fn scale(&mut self, k: f64) {
        self.0 *= k;
        self.1 *= k;
    }
}

// D has diagonal 2 inside a segment, plus 1 for each adjacent hard face.
// The tridiagonal factors solve (I + (-1/12 + ia)D) w = Dψ, then
// ψ ← ψ - 2ia w. Each connected line has zero flux at its two end faces.
pub(super) struct Line {
    a: f64,
    factors: Vec<(Complex, Complex)>,
}

impl Line {
    pub(super) fn new(len: usize, a: f64) -> Self {
        let mut factors = Vec::with_capacity(len);
        let b = Complex(-1.0 / 12.0, a);
        let mut p = Complex::default();
        for j in 0..len {
            let diag = 2.0 + (j == 0) as u8 as f64 + (j + 1 == len) as u8 as f64;
            let mut d = b.times(Complex(diag - p.0, -p.1));
            d.0 += 1.;
            let inv = Complex(d.0 / d.norm(), -d.1 / d.norm());
            p = b.times(inv);
            factors.push((inv, p));
        }
        Self { a, factors }
    }
    pub(super) fn apply(&self, u: &mut [Complex], w: &mut [Complex]) {
        debug_assert_eq!(u.len(), self.factors.len());
        let mut last = Complex::default();
        for (j, &(r, t)) in self.factors.iter().enumerate() {
            let mid = u[j];
            let left = if j == 0 {
                Complex(-mid.0, -mid.1)
            } else {
                u[j - 1]
            };
            let right = if j + 1 == u.len() {
                Complex(-mid.0, -mid.1)
            } else {
                u[j + 1]
            };
            let a = r.times(Complex(
                2. * mid.0 - left.0 - right.0,
                2. * mid.1 - left.1 - right.1,
            ));
            let b = t.times(last);
            last = Complex(a.0 + b.0, a.1 + b.1);
            w[j] = last;
        }
        last = Complex::default();
        for j in (0..u.len()).rev() {
            let b = self.factors[j].1.times(last);
            last = Complex(w[j].0 + b.0, w[j].1 + b.1);
            u[j].0 += 2. * self.a * last.1;
            u[j].1 -= 2. * self.a * last.0;
        }
    }
}

fn normalise(u: &mut [Complex]) {
    // Store square roots of cell probabilities, including quadrature weights.
    let scale = u.iter().map(|z| z.norm()).sum::<f64>().sqrt().recip();
    u.iter_mut().for_each(|z| z.scale(scale));
}

#[derive(Debug)]
pub struct Reading {
    pub probability: f64,
    pub beyond: f64,
    pub solid: f64,
    pub screen: Vec<f64>,
}

/// Mask bits 0 and 1 open the negative and positive slits respectively.
/// The aperture and incident packet are fixed in physical units. Each time
/// mesh ends at t = 7/4. L can be extended with the cap thickness held fixed.
pub fn calculate(
    n: usize,
    length: usize,
    openings: usize,
    halves: usize,
    strength: f64,
) -> Option<Reading> {
    if !matches!(length, 16 | 24 | 32)
        || !n.is_multiple_of(length * 2)
        || n / length < 4
        || n > 512
        || openings > 3
        || halves > 2
        || !matches!(strength, 0.0 | 4.0 | 8.0 | 16.0)
    {
        return None;
    }
    let unit = n / length;
    let dx = 1. / unit as f64;
    let steps = 14 * unit * unit * (1 << halves);
    let dt = 1.75 / steps as f64;
    let x = |i: usize| (i as f64 + 0.5) * dx - length as f64 / 2.;
    let edge: Vec<f64> = (0..n)
        .map(|i| {
            let d = length as f64 / 2. - x(i).abs();
            (-0.5 * strength * dt * (1. - d / 3.84).max(0.).powi(4)).exp()
        })
        .collect();
    let mut z: Vec<_> = (0..n)
        .map(|i| Complex((-0.25 * (x(i) / 1.2).powi(2)).exp(), 0.))
        .collect();
    let mut u = vec![Complex::default(); n * n];
    let mut cap = vec![0.; n * n];
    for j in 0..n {
        for i in 0..n {
            let h = x(i) + 3.5;
            let taper = (PI * (-0.5 - x(i)).clamp(0., 0.5)).sin().powi(2);
            let magnitude = taper * (-0.25 * ((x(j) / 2.).powi(2) + (h / 0.85).powi(2))).exp();
            u[j * n + i] = Complex(magnitude * (4. * h).cos(), magnitude * (4. * h).sin());
            cap[j * n + i] = edge[j] * edge[i];
        }
    }
    normalise(&mut u);
    normalise(&mut z);
    let left = (n - unit) / 2;
    let right = left + unit;
    let intervals: Vec<_> = [n / 2 - 2 * unit, n / 2 + unit]
        .into_iter()
        .enumerate()
        .filter_map(|(j, start)| (openings & (1 << j) != 0).then_some(start..start + unit))
        .collect();
    let open: Vec<_> = (0..n)
        .map(|j| intervals.iter().any(|s| s.contains(&j)))
        .collect();
    let a = dt / (4. * dx * dx);
    let full_x = Line::new(n, a / 2.);
    let part_x = Line::new(left, a / 2.);
    let full_yz = Line::new(n, a);
    let slit_y = Line::new(unit, a);
    let mut w = vec![Complex::default(); n];
    let mut col = w.clone();
    let along_x = |u: &mut [Complex], w: &mut [Complex]| {
        for (row, &through) in u.chunks_exact_mut(n).zip(&open) {
            if through {
                full_x.apply(row, w);
            } else {
                part_x.apply(&mut row[..left], w);
                part_x.apply(&mut row[right..], w);
            }
        }
    };
    let damp = |u: &mut [Complex], z: &mut [Complex]| {
        for (v, &k) in u.iter_mut().zip(&cap) {
            v.scale(k);
        }
        for (v, &k) in z.iter_mut().zip(&edge) {
            v.scale(k);
        }
    };
    for _ in 0..steps {
        damp(&mut u, &mut z);
        along_x(&mut u, &mut w);
        for i in 0..n {
            for (j, row) in u.chunks_exact(n).enumerate() {
                col[j] = row[i];
            }
            if i < left || i >= right {
                full_yz.apply(&mut col, &mut w);
            } else {
                for range in &intervals {
                    slit_y.apply(&mut col[range.clone()], &mut w);
                }
            }
            for (j, row) in u.chunks_exact_mut(n).enumerate() {
                row[i] = col[j];
            }
        }
        along_x(&mut u, &mut w);
        full_yz.apply(&mut z, &mut w);
        damp(&mut u, &mut z);
    }
    let z_weight = z.iter().map(|v| v.norm()).sum::<f64>();
    let mut result = Reading {
        probability: 0.,
        beyond: 0.,
        solid: 0.,
        screen: Vec::with_capacity(n),
    };
    // Compare profiles at the same physical plane as the 64³ app, even if it
    // falls halfway between two refined cells. Interpolate the density only.
    let plane = (3.625 + length as f64 / 2.) / dx - 0.5;
    let k = plane.floor() as usize;
    let f = plane.fract();
    for (row, &through) in u.chunks_exact(n).zip(&open) {
        for (i, v) in row.iter().enumerate() {
            let p = v.norm() * z_weight;
            result.probability += p;
            if i >= right {
                result.beyond += p;
            } else if i >= left && !through {
                result.solid += p;
            }
        }
        result
            .screen
            .push(z_weight * ((1. - f) * row[k].norm() + f * row[k + 1].norm()) / (dx * dx));
    }
    Some(result)
}

#[no_mangle]
pub extern "C" fn aperture(
    n: usize,
    length: usize,
    openings: usize,
    halves: usize,
    strength: f64,
    ptr: *mut f64,
    count: usize,
) -> i32 {
    if n > 512 || count != 3 + n {
        return -2;
    }
    crate::with_buffer(ptr, count, |out| {
        let Some(r) = calculate(n, length, openings, halves, strength) else {
            return -3;
        };
        if !(r.probability > 0.
            && r.probability <= 1. + 1e-9
            && r.beyond <= r.probability
            && r.solid == 0.)
        {
            return -4;
        }
        out[..3].copy_from_slice(&[r.probability, r.beyond, r.solid]);
        out[3..].copy_from_slice(&r.screen);
        0
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_misalignment_bad_masks_and_small_buffers() {
        assert!(calculate(70, 16, 3, 0, 8.).is_none());
        assert!(calculate(64, 0, 3, 0, 8.).is_none());
        assert!(calculate(64, 16, 4, 0, 8.).is_none());
        assert!(calculate(64, 16, 3, 0, f64::NAN).is_none());
        assert_eq!(aperture(64, 16, 3, 0, 8., std::ptr::null_mut(), 66), -2);
        assert_eq!(aperture(64, 16, 3, 0, 8., std::ptr::null_mut(), 67), -1);
    }

    #[test]
    fn matches_independent_sine_diagonalisation_including_loss() {
        let r = calculate(64, 16, 3, 0, 8.).unwrap();
        assert!((r.beyond - 0.2956827917548014).abs() < 1e-12);
        assert!((r.probability - 0.974981524396).abs() < 1e-12);
        assert_eq!(r.solid, 0.);
        assert!(r
            .screen
            .iter()
            .zip(r.screen.iter().rev())
            .all(|(a, b)| (a - b).abs() < 2e-14));
    }

    #[test]
    fn two_disjoint_halves_cannot_exchange_mass() {
        let r = calculate(64, 16, 0, 0, 0.).unwrap();
        assert!((r.probability - 1.).abs() < 1e-12);
        assert_eq!(r.beyond, 0.);
        assert_eq!(r.solid, 0.);
        assert!(r.screen.iter().all(|v| *v == 0.));
    }
}
