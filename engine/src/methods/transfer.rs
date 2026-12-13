//! cell-centred Fourier interpolation and its adjoint
use super::{Error, Plan, PI};
use std::f64::consts::FRAC_1_SQRT_2;

fn valid(from: usize, to: usize) -> bool {
    let n = from.min(to);
    n.is_power_of_two() && (4..=64).contains(&n) && from.max(to) == 2 * n
}

fn transfer(x: &mut [f64], y: &mut [f64], from: usize, re: &mut [f64], im: &mut [f64], to: usize) {
    Plan::new(from).transform(x, y, false);
    let n = from.min(to);
    let scale = (to as f64 / from as f64).powi(3);
    let delta = PI * (1. / to as f64 - 1. / from as f64);
    // both Nyquist partners share the same coarse index. the 1/√2 weights
    // preserve probability even at the corners of the Fourier cube.
    let modes: Vec<_> = (0..=n)
        .map(|k| {
            let src = (from + k - n / 2) % from;
            let dst = (to + k - n / 2) % to;
            let weight = if k == 0 || k == n { FRAC_1_SQRT_2 } else { 1. };
            (src, dst, weight)
        })
        .collect();
    let phases: Vec<_> = (0..=3 * n)
        .map(|k| ((k as f64 - 1.5 * n as f64) * delta).sin_cos())
        .collect();
    re.fill(0.);
    im.fill(0.);
    for (k, &(a, b, w)) in modes.iter().enumerate() {
        for (j, &(c, d, v)) in modes.iter().enumerate() {
            let source = from * (c + from * a);
            let dest = to * (d + to * b);
            let row = scale * w * v;
            for (i, &(p, q, u)) in modes.iter().enumerate() {
                let (s, cos) = phases[i + j + k];
                let (r, t) = (x[source + p], y[source + p]);
                re[dest + q] += row * u * (cos * r - s * t);
                im[dest + q] += row * u * (s * r + cos * t);
            }
        }
    }
    Plan::new(to).transform(re, im, true);
}

/// transfer a periodic wave between adjacent power-of-two grids at the same physical length
pub fn resize_wave(
    x: &[f64],
    y: &[f64],
    from: usize,
    to: usize,
) -> Result<(Vec<f64>, Vec<f64>), Error> {
    if !valid(from, to)
        || x.len() != from.pow(3)
        || y.len() != x.len()
        || !x.iter().chain(y).all(|v| v.is_finite())
    {
        return Err("expected a finite periodic wave and adjacent grids from 4³ to 128³");
    }
    let (mut re, mut im) = (vec![0.; to.pow(3)], vec![0.; to.pow(3)]);
    transfer(&mut x.to_vec(), &mut y.to_vec(), from, &mut re, &mut im, to);
    Ok((re, im))
}

#[no_mangle]
pub extern "C" fn resample(from: usize, to: usize, ptr: *mut f64, count: usize) -> i32 {
    if !valid(from, to) || count != 2 * (from.pow(3) + to.pow(3)) {
        return -1;
    }
    crate::with_buffer(ptr, count, |data| {
        let (source, dest) = data.split_at_mut(2 * from.pow(3));
        if !source.iter().all(|v| v.is_finite()) {
            return -2;
        }
        let (x, y) = source.split_at_mut(from.pow(3));
        let (re, im) = dest.split_at_mut(to.pow(3));
        transfer(x, y, from, re, im, to);
        0
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn nyquist_corner_round_trip_and_invalid_grids() {
        let x: [f64; 64] = std::array::from_fn(|i| {
            if (i + i / 4 + i / 16) % 2 == 0 {
                1.
            } else {
                -1.
            }
        });
        let y: [f64; 64] = std::array::from_fn(|i| (i as f64).sin());
        let (a, b) = resize_wave(&x, &y, 4, 8).unwrap();
        let (r, s) = resize_wave(&a, &b, 8, 4).unwrap();
        for i in 0..64 {
            assert!((r[i] - x[i]).hypot(s[i] - y[i]) < 1e-14);
        }
        assert!(resize_wave(&x, &y, 4, 16).is_err());
        let count = 2 * (64 + 512);
        let ptr = crate::alloc(count);
        assert_eq!(resample(4, 8, ptr, count), 0);
        assert_eq!(resample(4, 8, ptr, count - 1), -1);
        crate::release(ptr, count);
    }
}
