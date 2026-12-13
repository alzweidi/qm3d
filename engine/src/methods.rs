//! static hamiltonians, time integration and stationary states

use crate::periodic::Plan;
use std::f64::consts::{PI, TAU};

mod adaptive;
pub mod probe;
mod spectrum;
mod transfer;
pub use adaptive::{adaptive, AdaptiveResult, Trial};
pub use spectrum::State;
pub use transfer::resize_wave;

type Input<'a> = (&'a [f64], &'a [f64]);
type Output<'a> = (&'a mut [f64], &'a mut [f64]);
type Error = &'static str;
const DEGREE: usize = 26;

struct Segment {
    start: usize,
    len: usize,
}

struct Compact {
    segments: [Vec<Segment>; 3],
    factors: Vec<Vec<(f64, f64)>>,
    scale: f64,
}

impl Compact {
    fn new(n: usize, mask: &[f64], scale: f64) -> Self {
        let segments = std::array::from_fn(|axis| {
            let stride = n.pow(axis as u32);
            let mut spans = Vec::new();
            for line in 0..n * n {
                let first = line % stride + (line / stride) * stride * n;
                let mut len = 0;
                for j in 0..=n {
                    if j < n && mask[first + j * stride] == 0. {
                        len += 1;
                    } else if len > 0 {
                        spans.push(Segment {
                            start: first + (j - len) * stride,
                            len,
                        });
                        len = 0;
                    }
                }
            }
            spans
        });
        // factor I − D/12 once per length. each adjacent hard face adds 1 to diag(D).
        let factors = (0..=n)
            .map(|len| {
                let mut last = 0.;
                (0..len)
                    .map(|j| {
                        let d = 2. + f64::from(j == 0) + f64::from(j + 1 == len);
                        let r = 1. / (1. - (d - last) / 12.);
                        last = -r / 12.;
                        (r, last)
                    })
                    .collect()
            })
            .collect();
        Self {
            segments,
            factors,
            scale,
        }
    }

    fn add(&self, axis: usize, stride: usize, (x, y): Input, (re, im): Output) {
        let mut tmp = [(0., 0.); 128];
        for &Segment { start, len } in &self.segments[axis] {
            let factors = &self.factors[len];
            let mut prev = (-x[start], -y[start]);
            let mut last = (0., 0.);
            for (j, &(r, t)) in factors.iter().enumerate() {
                let k = start + j * stride;
                let next = if j + 1 < len {
                    (x[k + stride], y[k + stride])
                } else {
                    (-x[k], -y[k])
                };
                last = (
                    r * (2. * x[k] - prev.0 - next.0) + t * last.0,
                    r * (2. * y[k] - prev.1 - next.1) + t * last.1,
                );
                tmp[j] = last;
                prev = (x[k], y[k]);
            }
            last = (0., 0.);
            for j in (0..len).rev() {
                let k = start + j * stride;
                let t = factors[j].1;
                last = (tmp[j].0 + t * last.0, tmp[j].1 + t * last.1);
                re[k] += self.scale * last.0;
                im[k] += self.scale * last.1;
            }
        }
    }
}

struct Sine {
    plan: Plan,
    kinetic: Vec<f64>,
}

impl Sine {
    // odd reflections put the two Dirichlet faces halfway between samples
    fn add<const M: usize>(&self, stride: usize, (x, y): Input, (re, im): Output) {
        let n = M / 2;
        let mut a = [(0., 0.); M];
        let mut b = a;
        let rev = &self.plan.reversed;
        for line in 0..n * n {
            let first = line % stride + (line / stride) * n * stride;
            for j in 0..n {
                let k = first + j * stride;
                a[rev[j]] = (x[k], y[k]);
                a[rev[M - j - 1]] = (-x[k], -y[k]);
            }
            self.plan.butterflies::<M>(&mut a);
            for j in 0..M {
                b[rev[j]] = (a[j].0 * self.kinetic[j], -a[j].1 * self.kinetic[j]);
            }
            self.plan.butterflies::<M>(&mut b);
            for (j, &(r, s)) in b[..n].iter().enumerate() {
                let k = first + j * stride;
                re[k] += r;
                im[k] -= s;
            }
        }
    }
}

enum Boundary {
    Periodic,
    Boxed(Box<Sine>),
    Slits(Compact),
}

pub struct Hamiltonian {
    n: usize,
    dx: f64,
    mass: f64,
    plan: Box<Plan>,
    boundary: Boundary,
    field: Vec<f64>,
    kinetic: Vec<f64>,
    low: f64,
    high: f64,
}

fn kinetic(n: usize, length: f64, mass: f64) -> Vec<f64> {
    let k: Vec<_> = (0..n)
        .map(|j| (TAU * j.min(n - j) as f64 / length).powi(2) / (2. * mass))
        .collect();
    let mut energies = Vec::with_capacity(n.pow(3));
    for z in &k {
        for y in &k {
            for x in &k {
                energies.push(x + y + z);
            }
        }
    }
    energies
}

fn fourier(x: &mut [f64], y: &mut [f64], plan: &Plan, filter: &[f64]) {
    plan.transform(x, y, false);
    for ((r, s), k) in x.iter_mut().zip(y.iter_mut()).zip(filter) {
        *r *= k;
        *s *= k;
    }
    plan.transform(x, y, true);
}

impl Hamiltonian {
    /// boundary 0 takes V, 1 takes an empty box, 2 takes a binary wall mask.
    pub fn new(
        n: usize,
        length: f64,
        mass: f64,
        boundary: usize,
        field: &[f64],
    ) -> Result<Self, Error> {
        let dx = length / n as f64;
        let scale = 1. / (2. * mass * dx * dx);
        if !n.is_power_of_two()
            || !(2..=128).contains(&n)
            || field.len() != n.pow(3)
            || !(dx > 0. && scale > 0. && (scale * 30.).is_finite())
        {
            return Err("invalid grid, length or mass");
        }
        let (mut low, mut high) = (field[0], field[0]);
        for &v in field {
            if !v.is_finite() || (boundary != 0 && !(v == 0. || (v == 1. && boundary == 2))) {
                return Err("expected a finite potential or binary mask");
            }
            low = low.min(v);
            high = high.max(v);
        }
        let mut energies = Vec::new();
        let boundary = match boundary {
            0 => {
                energies = kinetic(n, length, mass);
                Boundary::Periodic
            }
            1 => {
                let kinetic = (0..2 * n)
                    .map(|j| {
                        (PI * j.min(2 * n - j) as f64 / length).powi(2)
                            / (2. * mass * (2 * n) as f64)
                    })
                    .collect();
                Boundary::Boxed(Box::new(Sine {
                    plan: Plan::new(2 * n),
                    kinetic,
                }))
            }
            2 => Boundary::Slits(Compact::new(n, field, scale)),
            _ => return Err("unknown boundary"),
        };
        Ok(Self {
            n,
            dx,
            mass,
            plan: Box::new(Plan::new(n)),
            field: field.to_vec(),
            kinetic: energies,
            boundary,
            low,
            high,
        })
    }

    fn check(&self, (x, y): Input, (re, im): Input) -> Result<(), Error> {
        if [x, y, re, im].iter().any(|v| v.len() != self.field.len()) {
            return Err("wrong wave length");
        }
        if !x.iter().chain(y).all(|v| v.is_finite()) {
            return Err("non-finite wave");
        }
        if matches!(self.boundary, Boundary::Slits(_))
            && self
                .field
                .iter()
                .enumerate()
                .any(|(j, &v)| v != 0. && (x[j] != 0. || y[j] != 0.))
        {
            return Err("the hard wall overlaps the wave");
        }
        Ok(())
    }

    fn add_axis(&self, axis: usize, input: Input, out: Output) {
        let stride = self.n.pow(axis as u32);
        match &self.boundary {
            Boundary::Periodic => unreachable!(),
            Boundary::Slits(c) => c.add(axis, stride, input, out),
            Boundary::Boxed(b) => match self.n {
                2 => b.add::<4>(stride, input, out),
                4 => b.add::<8>(stride, input, out),
                8 => b.add::<16>(stride, input, out),
                16 => b.add::<32>(stride, input, out),
                32 => b.add::<64>(stride, input, out),
                64 => b.add::<128>(stride, input, out),
                128 => b.add::<256>(stride, input, out),
                _ => unreachable!(),
            },
        }
    }

    pub fn apply_axis(
        &self,
        axis: usize,
        x: &[f64],
        y: &[f64],
        re: &mut [f64],
        im: &mut [f64],
    ) -> Result<(), Error> {
        if axis >= 3 || matches!(self.boundary, Boundary::Periodic) {
            return Err("choose a confined axis");
        }
        self.check((x, y), (re, im))?;
        re.fill(0.);
        im.fill(0.);
        self.add_axis(axis, (x, y), (re, im));
        Ok(())
    }

    fn drift(&self, (x, y): Input, (re, im): Output) {
        if matches!(self.boundary, Boundary::Periodic) {
            re.copy_from_slice(x);
            im.copy_from_slice(y);
            fourier(re, im, &self.plan, &self.kinetic);
        } else {
            re.fill(0.);
            im.fill(0.);
            for axis in 0..3 {
                self.add_axis(axis, (x, y), (re, im));
            }
        }
    }

    pub fn apply(&self, x: &[f64], y: &[f64], re: &mut [f64], im: &mut [f64]) -> Result<(), Error> {
        self.check((x, y), (re, im))?;
        self.drift((x, y), (re, im));
        if matches!(self.boundary, Boundary::Periodic) {
            for (j, &v) in self.field.iter().enumerate() {
                re[j] += v * x[j];
                im[j] += v * y[j];
            }
        }
        Ok(())
    }

    /// expectation per surviving particle, independent of wave normalisation
    pub fn energy(&self, real: &[f64], imag: &[f64]) -> Result<f64, Error> {
        let size = self.field.len();
        let (mut re, mut im) = (vec![0.; size], vec![0.; size]);
        self.apply(real, imag, &mut re, &mut im)?;
        let (mut norm, mut sum) = (0., 0.);
        for j in 0..size {
            norm += real[j] * real[j] + imag[j] * imag[j];
            sum += real[j] * re[j] + imag[j] * im[j];
        }
        let value = sum / norm;
        if !value.is_finite() {
            return Err("expected a non-zero wave and finite energy");
        }
        Ok(value)
    }

    /// propagate a static, closed system by expanding exp(−iHt) on [−1,1].
    pub fn chebyshev(
        &self,
        real: &mut [f64],
        imag: &mut [f64],
        duration: f64,
    ) -> Result<(), Error> {
        self.check((real, imag), (real, imag))?;
        let (min, max) = if matches!(self.boundary, Boundary::Periodic) {
            (self.low, self.high)
        } else {
            (0., 0.)
        };
        let upper = if matches!(self.boundary, Boundary::Slits(_)) {
            6.
        } else {
            PI * PI
        };
        let radius = (3. * upper / (2. * self.mass * self.dx.powi(2)) + (max - min)) / 2.;
        let pieces = (duration.abs() * radius / 4.).ceil() as usize;
        if pieces == 0 || pieces > 131072 / DEGREE || !duration.is_finite() {
            return Err("invalid or excessive propagation interval");
        }
        let dt = duration / pieces as f64;
        let coeff = coefficients(dt * radius);
        let (s, c) = ((min + radius) * dt).sin_cos();
        let size = real.len();
        let shift: Vec<_> = if matches!(self.boundary, Boundary::Periodic) {
            self.field.iter().map(|v| (v - min) - radius).collect()
        } else {
            vec![-radius; size]
        };
        let wave = || (vec![0.; size], vec![0.; size]);
        let (mut prev, mut now, mut next) = (wave(), wave(), wave());
        for _ in 0..pieces {
            now.0.copy_from_slice(real);
            now.1.copy_from_slice(imag);
            prev.0.fill(0.);
            prev.1.fill(0.);
            for v in real.iter_mut().chain(imag.iter_mut()) {
                *v *= coeff[0];
            }
            for (k, &w) in coeff.iter().enumerate().skip(1) {
                self.drift((&now.0, &now.1), (&mut next.0, &mut next.1));
                let a = (if k == 1 { 1. } else { 2. }) / radius;
                for j in 0..size {
                    let x = a * (next.0[j] + shift[j] * now.0[j]) - prev.0[j];
                    let y = a * (next.1[j] + shift[j] * now.1[j]) - prev.1[j];
                    next.0[j] = x;
                    next.1[j] = y;
                    let (u, v) = if k & 1 == 1 { (y, -x) } else { (x, y) };
                    real[j] += w * u;
                    imag[j] += w * v;
                }
                (prev, now, next) = (now, next, prev);
            }
            for (x, y) in real.iter_mut().zip(imag.iter_mut()) {
                (*x, *y) = (c * *x + s * *y, c * *y - s * *x);
            }
        }
        self.check((real, imag), (real, imag))
    }
}

// real weights include the sign from (−i)^k. |alpha| ≤ 4 per piece.
fn coefficients(alpha: f64) -> [f64; DEGREE + 1] {
    let mut first = 1.;
    std::array::from_fn(|n| {
        if n > 0 {
            first *= alpha / (2 * n) as f64;
        }
        let (mut term, mut sum) = (first, first);
        for k in 1..=24 {
            term *= -alpha * alpha / (4 * k * (k + n)) as f64;
            sum += term;
        }
        if n == 0 {
            sum
        } else if n & 2 == 0 {
            2. * sum
        } else {
            -2. * sum
        }
    })
}

#[no_mangle]
pub extern "C" fn chebyshev(
    n: usize,
    length: f64,
    mass: f64,
    boundary: usize,
    duration: f64,
    ptr: *mut f64,
    count: usize,
) -> i32 {
    if n > 64 || count != 3 * n.pow(3) {
        return -1;
    }
    crate::with_buffer(ptr, count, |data| {
        let (real, tail) = data.split_at_mut(n.pow(3));
        let (imag, field) = tail.split_at_mut(n.pow(3));
        match Hamiltonian::new(n, length, mass, boundary, field)
            .and_then(|h| h.chebyshev(real, imag, duration))
        {
            Ok(()) => 0,
            Err(_) => -2,
        }
    })
}

#[no_mangle]
pub extern "C" fn apply_hamiltonian(
    n: usize,
    length: f64,
    mass: f64,
    boundary: usize,
    ptr: *mut f64,
    count: usize,
) -> i32 {
    if n > 64 || count != 5 * n.pow(3) {
        return -1;
    }
    crate::with_buffer(ptr, count, |data| {
        let (input, output) = data.split_at_mut(3 * n.pow(3));
        let (x, tail) = input.split_at(n.pow(3));
        let (y, field) = tail.split_at(n.pow(3));
        let (re, im) = output.split_at_mut(n.pow(3));
        match Hamiltonian::new(n, length, mass, boundary, field).and_then(|h| h.apply(x, y, re, im))
        {
            Ok(()) => 0,
            Err(_) => -2,
        }
    })
}

#[no_mangle]
pub extern "C" fn hamiltonian_energy(
    n: usize,
    length: f64,
    mass: f64,
    boundary: usize,
    ptr: *mut f64,
    count: usize,
) -> i32 {
    if n > 64 || count != 3 * n.pow(3) {
        return -1;
    }
    crate::with_buffer(ptr, count, |data| {
        let (x, tail) = data.split_at(n.pow(3));
        let (y, field) = tail.split_at(n.pow(3));
        match Hamiltonian::new(n, length, mass, boundary, field).and_then(|h| h.energy(x, y)) {
            Ok(value) => {
                data[0] = value;
                0
            }
            Err(_) => -2,
        }
    })
}

#[cfg(test)]
mod tests;
