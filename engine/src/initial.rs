//! discrete L² normalisation, coherent packets and example states (ħ = 1).

use crate::fields::Field;
use std::f64::consts::{PI, SQRT_2};

pub const EXAMPLES: [&str; 6] = [
    "trefoil",
    "linked",
    "vortex",
    "orbital",
    "collision",
    "gaussian",
];

fn check(real: &[f64], imaginary: &[f64], coord: &[f64], length: f64) -> Result<f64, String> {
    let n = coord.len();
    let dv = (length / n as f64).powi(3);
    if n < 2
        || !dv.is_finite()
        || dv <= 0.
        || n.checked_pow(3) != Some(real.len())
        || imaginary.len() != real.len()
        || !coord.iter().all(|x| x.is_finite())
    {
        return Err("invalid initial grid".into());
    }
    Ok(dv)
}

fn norm(real: &[f64], imaginary: &[f64], dv: f64) -> f64 {
    real.iter()
        .zip(imaginary)
        .map(|(x, y)| x * x + y * y)
        .sum::<f64>()
        * dv
}

fn normalise(real: &mut [f64], imaginary: &mut [f64], probability: f64) -> Result<(), String> {
    if !probability.is_finite() || probability <= 0. {
        return Err("invalid or empty initial wave".into());
    }
    let scale = 1. / probability.sqrt();
    for x in real.iter_mut().chain(imaginary) {
        *x *= scale;
    }
    Ok(())
}

#[inline]
fn sq(x: f64) -> f64 {
    x * x
}

fn fill(
    real: &mut [f64],
    imaginary: &mut [f64],
    coord: &[f64],
    f: impl Fn(f64, f64, f64) -> (f64, f64),
) {
    let n = coord.len();
    for (i, (a, b)) in real
        .chunks_exact_mut(n)
        .zip(imaginary.chunks_exact_mut(n))
        .enumerate()
    {
        let (y, z) = (coord[i % n], coord[i / n]);
        for ((re, im), &x) in a.iter_mut().zip(b).zip(coord) {
            (*re, *im) = f(x, y, z);
        }
    }
}

pub fn seed(
    kind: &str,
    real: &mut [f64],
    imaginary: &mut [f64],
    coord: &[f64],
    length: f64,
) -> Result<(), String> {
    let dv = check(real, imaginary, coord, length)?;
    let scaled = coord.iter().map(|x| x / length).collect::<Vec<_>>();
    match kind {
        "orbital" => fill(real, imaginary, coord, |x, y, z| {
            let r2 = x * x + z * z;
            let e = (r2 - 6. * y * y) * (-0.5 * (r2 + y * y)).exp();
            (e * (z * z - x * x), e * z * x)
        }),
        "linked" => fill(real, imaginary, &scaled, |x, y, z| {
            let radial = (sq(0.234) + sq(0.05)).sqrt();
            let a = (sq(x + 0.117) + y * y + sq(0.05)).sqrt() - radial;
            let b = (sq(x - 0.117) + z * z + sq(0.05)).sqrt() - radial;
            let (d1, d2, w) = (a * a + z * z, b * b + y * y, sq(0.041));
            let e =
                (-0.5 * d1 / w).exp() / (d2 + w).sqrt() + (-0.5 * d2 / w).exp() / (d1 + w).sqrt();
            (e * (a * b - z * y), e * (a * y + z * b))
        }),
        "trefoil" => {
            // ψ(x,−y,−z) = ψ*(x,y,z). only mirror paired cell centres.
            let mirrored = scaled.len().is_multiple_of(2)
                && scaled
                    .iter()
                    .zip(scaled.iter().rev())
                    .all(|(&u, &v)| u == -v);
            let end = if mirrored { real.len() / 2 } else { real.len() };
            fill(
                &mut real[..end],
                &mut imaginary[..end],
                &scaled,
                |x, y, z| {
                    // inverse stereographic map onto the unit sphere in C²
                    let a = 0.235;
                    let r2 = x * x + y * y + z * z;
                    let d = r2 + a * a;
                    let (ur, ui, vr, vi) = (
                        2. * a * x / d,
                        2. * a * y / d,
                        (r2 - a * a) / d,
                        2. * a * z / d,
                    );
                    let c = 2. / (3. * 3_f64.sqrt());
                    let re = c * ur * (ur * ur - 3. * ui * ui) - (vr * vr - vi * vi);
                    let im = c * ui * (3. * ur * ur - ui * ui) - 2. * vr * vi;
                    let offset = d * (1. - (4. / 3.) * (ur * ur + ui * ui));
                    let e = (-0.5 * sq(offset / 0.0235)).exp() * (0.125 + re * re + im * im);
                    (e * re, e * im)
                },
            );
            if mirrored {
                let n = coord.len();
                let (left, right) = real.split_at_mut(end);
                for (a, b) in left.chunks_exact(n).zip(right.chunks_exact_mut(n).rev()) {
                    b.copy_from_slice(a);
                }
                let (left, right) = imaginary.split_at_mut(end);
                for (a, b) in left.chunks_exact(n).zip(right.chunks_exact_mut(n).rev()) {
                    for (v, &u) in b.iter_mut().zip(a) {
                        *v = -u;
                    }
                }
            }
        }
        "vortex" => fill(real, imaginary, &scaled, |x, y, z| {
            let (u, v) = (x * x - y * y, 2. * x * y);
            let e = (-0.5 * ((x * x + y * y) / sq(0.16) + sq(z / 0.25))).exp();
            let (sa, ca) = (12.5 * z + 1.45).sin_cos();
            let (sb, cb) = (-12.5 * z + 1.45).sin_cos();
            (
                e * (u * ca - v * sa + 0.73 * (u * cb + v * sb)),
                e * (u * sa + v * ca + 0.73 * (u * sb - v * cb)),
            )
        }),
        "collision" => {
            let beams: Vec<_> = scaled
                .iter()
                .map(|x| {
                    let left = (-0.5 * sq((x + 0.2) / 0.12)).exp();
                    let right = (-0.5 * sq((x - 0.2) / 0.12)).exp();
                    (
                        (left + right) * (24. * x).cos(),
                        (left - right) * (24. * x).sin(),
                    )
                })
                .collect();
            let n = coord.len();
            for (i, (a, b)) in real
                .chunks_exact_mut(n)
                .zip(imaginary.chunks_exact_mut(n))
                .enumerate()
            {
                let e = (-0.5 * (sq(scaled[i % n]) + sq(scaled[i / n])) / sq(0.16)).exp();
                for ((x, y), (r, s)) in a.iter_mut().zip(b).zip(&beams) {
                    *x = e * r;
                    *y = e * s;
                }
            }
        }
        "gaussian" => gaussian(
            real,
            imaginary,
            &scaled,
            [0.; 3],
            [0.205, 0.13, 0.205],
            [3.2, -3.5, -1.25],
        ),
        _ => return Err(format!("unknown initial state {kind}")),
    }
    normalise(real, imaginary, norm(real, imaginary, dv))
}

fn gaussian(
    real: &mut [f64],
    imaginary: &mut [f64],
    coord: &[f64],
    centre: [f64; 3],
    widths: [f64; 3],
    k: [f64; 3],
) {
    // each complex factor is separable, including its phase
    let modes: [Vec<_>; 3] = std::array::from_fn(|j| {
        coord
            .iter()
            .map(|x| {
                let u = x - centre[j];
                let e = (-sq(u) / (2. * sq(widths[j]))).exp();
                let (s, c) = (k[j] * u).sin_cos();
                (e * c, e * s)
            })
            .collect()
    });
    let n = coord.len();
    for (i, (a, b)) in real
        .chunks_exact_mut(n)
        .zip(imaginary.chunks_exact_mut(n))
        .enumerate()
    {
        let ((yr, yi), (zr, zi)) = (modes[1][i % n], modes[2][i / n]);
        let (r, s) = (yr * zr - yi * zi, yr * zi + yi * zr);
        for ((x, y), (re, im)) in a.iter_mut().zip(b).zip(&modes[0]) {
            *x = r * re - s * im;
            *y = r * im + s * re;
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Packet {
    pub centre: [f64; 3],
    pub widths: [f64; 3],
    pub k: [f64; 3],
    pub amplitude: f64,
    pub phase: f64,
}

impl Packet {
    /// returns false without changing the wave if the mask or cancellation leaves too little probability.
    pub fn inject(
        &self,
        real: &mut [f64],
        imaginary: &mut [f64],
        coord: &[f64],
        length: f64,
        blocked: Option<&[f64]>,
    ) -> Result<bool, String> {
        let dv = check(real, imaginary, coord, length)?;
        if !self.widths.iter().all(|x| x.is_finite() && *x > 0.)
            || !self.centre.iter().chain(&self.k).all(|x| x.is_finite())
            || !self.amplitude.is_finite()
            || !self.phase.is_finite()
            || blocked.is_some_and(|mask| mask.len() != real.len())
        {
            return Err("invalid packet parameters or mask".into());
        }
        let mut a = vec![0.; real.len()];
        let mut b = vec![0.; real.len()];
        gaussian(
            &mut a,
            &mut b,
            coord,
            self.centre,
            self.widths.map(|s| SQRT_2 * s),
            self.k,
        );
        if let Some(mask) = blocked {
            for (i, &v) in mask.iter().enumerate() {
                if v != 0. {
                    a[i] = 0.;
                    b[i] = 0.;
                }
            }
        }
        let p = norm(&a, &b, dv);
        if p == 0. || (blocked.is_some() && p < 1e-24) {
            return Ok(false);
        }
        normalise(&mut a, &mut b, p)?;
        let (c, s) = (
            self.amplitude * self.phase.cos(),
            self.amplitude * self.phase.sin(),
        );
        for i in 0..a.len() {
            let (x, y) = (a[i], b[i]);
            a[i] = real[i] + c * x - s * y;
            b[i] = imaginary[i] + c * y + s * x;
        }
        let p = norm(&a, &b, dv);
        if p <= 1e-24 {
            return Ok(false);
        }
        normalise(&mut a, &mut b, p)?;
        real.copy_from_slice(&a);
        imaginary.copy_from_slice(&b);
        Ok(true)
    }
}

pub fn confine_incident(
    real: &mut [f64],
    imaginary: &mut [f64],
    coord: &[f64],
    length: f64,
    field: &Field,
) -> Result<(), String> {
    let dv = check(real, imaginary, coord, length)?;
    let (axis, edge) = field
        .slit_edge()
        .ok_or("the incident taper needs a double slit")?;
    let window: Vec<_> = coord
        .iter()
        .map(|x| sq((PI * (edge - x).clamp(0., 0.5)).sin()))
        .collect();
    let stride = coord.len().pow(axis as u32);
    for i in 0..real.len() {
        let w = window[i / stride % coord.len()];
        real[i] *= w;
        imaginary[i] *= w;
    }
    normalise(real, imaginary, norm(real, imaginary, dv))
}

pub fn oscillator(
    real: &mut [f64],
    imaginary: &mut [f64],
    coord: &[f64],
    mass: f64,
    field: &Field,
    numbers: [usize; 3],
) -> Result<(f64, f64), String> {
    let (centre, frequencies) = field.trap().ok_or("choose the harmonic potential first")?;
    let n = coord.len();
    check(real, imaginary, coord, 1.)?;
    let dx = (coord[n - 1] - coord[0]) / (n - 1) as f64;
    if !dx.is_finite()
        || dx <= 0.
        || !coord
            .iter()
            .enumerate()
            .all(|(i, x)| (x - coord[0] - i as f64 * dx).abs() <= 1e-6 * n as f64 * dx)
    {
        return Err("use a uniformly spaced coordinate grid".into());
    }
    if !mass.is_finite()
        || mass <= 0.
        || numbers.iter().any(|&k| k > 6)
        || frequencies.iter().any(|&w| w <= 0.)
    {
        return Err(
            "choose positive mass and frequencies, with quantum numbers from 0 to 6".into(),
        );
    }
    let (mut energy, mut retained) = (0., 1.);
    let modes: [Vec<_>; 3] = std::array::from_fn(|axis| {
        let mw = mass * frequencies[axis];
        let amplitude = (mw / PI).powf(0.25);
        let order = numbers[axis];
        let mode: Vec<_> = coord
            .iter()
            .map(|x| {
                let u = (x - centre[axis]) * mw.sqrt();
                let (mut prev, mut current) = (0., amplitude * (-0.5 * u * u).exp());
                for j in 1..=order {
                    let k = j as f64;
                    (prev, current) = (
                        current,
                        (2. / k).sqrt() * u * current - ((k - 1.) / k).sqrt() * prev,
                    );
                }
                current
            })
            .collect();
        energy += (order as f64 + 0.5) * frequencies[axis];
        retained *= dx * mode.iter().map(|x| x * x).sum::<f64>();
        mode
    });
    if !retained.is_finite() || retained < 1e-12 {
        return Err("unresolved oscillator mode on this grid".into());
    }
    let scale = 1. / retained.sqrt();
    for (i, row) in real.chunks_exact_mut(n).enumerate() {
        let yz = scale * modes[2][i / n] * modes[1][i % n];
        for (v, x) in row.iter_mut().zip(&modes[0]) {
            *v = yz * x;
        }
    }
    imaginary.fill(0.);
    Ok((energy, retained))
}

#[no_mangle]
pub extern "C" fn prepare_wave(
    kind: usize,
    n: usize,
    scale: f64,
    ptr: *mut f64,
    count: usize,
) -> i32 {
    if !(2..=128).contains(&n) || kind > 7 {
        return -1;
    }
    let size = n.pow(3);
    if count != n + 11 + 2 * size && !(kind == 6 && count == n + 11 + 3 * size) {
        return -1;
    }
    crate::with_buffer(ptr, count, |buf| {
        let (coord, rest) = buf.split_at_mut(n);
        let (p, rest) = rest.split_at_mut(11);
        let (a, rest) = rest.split_at_mut(size);
        let (b, mask) = rest.split_at_mut(size);
        let result = match kind {
            6 => {
                let packet = Packet {
                    centre: [p[0], p[1], p[2]],
                    widths: [p[3], p[4], p[5]],
                    k: [p[6], p[7], p[8]],
                    amplitude: p[9],
                    phase: p[10],
                };
                packet.inject(a, b, coord, scale, (!mask.is_empty()).then_some(&*mask))
            }
            7 => {
                if !p[6..9]
                    .iter()
                    .all(|v| (0.0..=6.).contains(v) && v.fract() == 0.)
                {
                    return -2;
                }
                Field::new(
                    "harmonic",
                    &[("omegaX", p[3]), ("omegaY", p[4]), ("omegaZ", p[5])],
                    [p[0], p[1], p[2]],
                    "",
                )
                .and_then(|field| {
                    let numbers = [p[6] as usize, p[7] as usize, p[8] as usize];
                    oscillator(a, b, coord, scale, &field, numbers).map(|(energy, retained)| {
                        p[0] = energy;
                        p[1] = retained;
                        true
                    })
                })
            }
            _ => seed(EXAMPLES[kind], a, b, coord, scale).map(|_| true),
        };
        match result {
            Ok(true) => 0,
            Ok(false) => 1,
            Err(_) => -2,
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn states() {
        let coord = [-1.5, -0.5, 0.5, 1.5];
        let (mut a, mut b) = ([0.; 64], [0.; 64]);
        for name in EXAMPLES {
            seed(name, &mut a, &mut b, &coord, 4.).unwrap();
            assert!((norm(&a, &b, 1.) - 1.).abs() < 1e-14);
        }
        assert!(seed("", &mut a, &mut b, &coord, 4.).is_err());
        assert!(seed("vortex", &mut a, &mut b, &coord, 0.).is_err());
        let slit = Field::new("doubleSlit", &[], [0.; 3], "").unwrap();
        confine_incident(&mut a, &mut b, &coord, 4., &slit).unwrap();
        assert!(a.chunks(4).all(|row| row[1..] == [0.; 3]));
        let harmonic = Field::new("harmonic", &[], [0.; 3], "").unwrap();
        let (energy, _) = oscillator(&mut a, &mut b, &coord, 1., &harmonic, [1, 2, 3]).unwrap();
        assert_eq!(energy, 7.5);
        assert!(oscillator(&mut a, &mut b, &coord, 1., &harmonic, [7; 3]).is_err());
        assert!(oscillator(&mut a, &mut b, &[0.; 4], 1., &harmonic, [1; 3]).is_err());
        assert!(oscillator(&mut a, &mut b, &coord, 1e5, &harmonic, [1; 3]).is_err());
    }
    #[test]
    fn packets() {
        let coord = [-0.5, 0.5];
        let (mut a, mut b) = ([0.; 8], [0.; 8]);
        let mut packet = Packet {
            centre: [0.; 3],
            widths: [1.; 3],
            k: [1.; 3],
            amplitude: 1.,
            phase: 0.,
        };
        assert!(packet.inject(&mut a, &mut b, &coord, 2., None).unwrap());
        let saved = a;
        packet.amplitude = -1.;
        assert!(!packet.inject(&mut a, &mut b, &coord, 2., None).unwrap());
        assert!(!packet
            .inject(&mut a, &mut b, &coord, 2., Some(&[1.; 8]))
            .unwrap());
        assert_eq!(saved, a);
        packet.widths[0] = 0.;
        assert!(packet.inject(&mut a, &mut b, &coord, 2., None).is_err());
    }
    #[test]
    fn abi() {
        let count = 2 + 11 + 16;
        let ptr = crate::alloc(count);
        crate::with_buffer(ptr, count, |data| {
            data[0] = -0.5;
            data[1] = 0.5;
            data[5..8].fill(1.);
            data[11] = 1.;
            0
        });
        for kind in 0..=7 {
            assert_eq!(prepare_wave(kind, 2, 2., ptr, count), 0);
        }
        assert_eq!(prepare_wave(9, 2, 2., ptr, count), -1);
        assert_eq!(prepare_wave(0, 3, 2., ptr, count), -1);
        crate::release(ptr, count);
    }
}
