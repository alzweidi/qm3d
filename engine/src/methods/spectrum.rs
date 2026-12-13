//! locally optimal block preconditioned conjugate gradients on real modes
use super::{fourier, kinetic, Boundary, Error, Hamiltonian, PI};
use std::cell::RefCell;
use std::collections::BTreeMap;

type Vector = Vec<f64>;
type Basis = Vec<Vector>;

pub struct State {
    pub energy: f64,
    pub residual: f64,
    pub values: Vector,
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn add(x: &mut [f64], a: f64, y: &[f64]) {
    for (u, v) in x.iter_mut().zip(y) {
        *u += a * v;
    }
}

fn append(basis: &mut Basis, mut x: Vector) {
    let initial = dot(&x, &x).sqrt();
    for _ in 0..2 {
        for y in basis.iter() {
            let a = -dot(&x, y);
            add(&mut x, a, y);
        }
    }
    let norm = dot(&x, &x).sqrt();
    if norm > 1e-10 * initial {
        for v in &mut x {
            *v *= norm.recip();
        }
        basis.push(x);
    }
}

fn initial(h: &Hamiltonian, count: usize) -> Basis {
    let mut seed = 127u32;
    let mut basis = Vec::new();
    let n = h.n;
    let modes = [
        [1, 1, 1],
        [2, 1, 1],
        [1, 2, 1],
        [1, 1, 2],
        [2, 2, 1],
        [2, 1, 2],
        [1, 2, 2],
    ];
    for (i, mode) in modes[..count].iter().enumerate() {
        let mut x = vec![0.; h.field.len()];
        let angle = |k: usize| PI * ((k % n) as f64 + 0.5) / n as f64;
        let stride = n.pow((i.saturating_sub(1) / 2) as u32);
        for (k, v) in x.iter_mut().enumerate() {
            if !matches!(h.boundary, Boundary::Periodic) {
                if h.field[k] != 0. {
                    continue;
                }
                if h.low == h.high {
                    *v = [k, k / n, k / (n * n)]
                        .iter()
                        .zip(mode)
                        .map(|(&j, m)| (angle(j) * f64::from(*m)).sin())
                        .product();
                    continue;
                }
            }
            let theta = 2. * angle(k / stride);
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            // a small reproducible perturbation admits several modes of the same parity
            let noise = if h.low == h.high {
                0.
            } else {
                0.1 * (f64::from(seed) / 4294967296. - 0.5)
            };
            *v = (if i == 0 {
                1.
            } else if i % 2 == 1 {
                theta.sin()
            } else {
                theta.cos()
            }) + noise;
        }
        append(&mut basis, x);
    }
    basis
}

fn ritz(mut matrix: Vector, d: usize) -> Result<Basis, Error> {
    // the rotation threshold has units of energy. an absolute floor can
    // discard every off-diagonal element after a change of energy scale.
    let scale = matrix.iter().fold(0.0_f64, |a, x| a.max(x.abs()));
    let vectors = crate::many::jacobi(&mut matrix, d, 2. * f64::EPSILON * scale)
        .map_err(|_| "the projected eigensolver did not converge")?;
    let mut pairs: Vec<_> = vectors
        .into_iter()
        .enumerate()
        .map(|(i, v)| (matrix[i * d + i], v))
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(pairs.into_iter().map(|(_, v)| v).collect())
}

struct Block {
    x: Basis,
    previous: Basis,
    weights: Vector,
    inverse: Vector,
    energies: Vector,
    residuals: Vector,
    tolerance: f64,
    remaining: usize,
    done: bool,
}

impl Block {
    fn new(
        h: &Hamiltonian,
        count: usize,
        tolerance: f64,
        iterations: usize,
    ) -> Result<Self, Error> {
        if !(4..=64).contains(&h.n)
            || !(1..=7).contains(&count)
            || iterations == 0
            || !(tolerance > 0. && tolerance.is_finite())
        {
            return Err("invalid eigensolver settings");
        }
        let x = initial(h, count);
        if x.len() != count {
            return Err("too few accessible cells on this grid");
        }
        let length = h.dx * h.n as f64;
        let mut inverse = if h.kinetic.is_empty() {
            kinetic(h.n, length, h.mass)
        } else {
            h.kinetic.clone()
        };
        let shift = inverse[1].max(1.0_f64.min((h.high - h.low) / 10.));
        let weights = h
            .field
            .iter()
            .map(|&v| {
                if !matches!(h.boundary, Boundary::Periodic) && v != 0. {
                    0.
                } else {
                    1. / (1. + (v - h.low) / (shift + inverse[h.n / 2])).sqrt()
                }
            })
            .collect();
        for v in &mut inverse {
            *v = 1. / (shift + *v);
        }
        Ok(Self {
            x,
            previous: vec![],
            weights,
            inverse,
            energies: vec![0.; count],
            residuals: vec![0.; count],
            tolerance,
            remaining: iterations,
            done: false,
        })
    }

    // a real, even operator treats the two components as independent vectors
    fn apply(h: &Hamiltonian, x: &[Vector]) -> Basis {
        let size = h.field.len();
        let mut images = Vec::with_capacity(x.len());
        for pair in x.chunks(2) {
            let (mut a, mut b) = (vec![0.; size], vec![0.; size]);
            let pad;
            let y = if pair.len() == 2 {
                &pair[1]
            } else {
                pad = vec![0.; size];
                &pad
            };
            h.drift((&pair[0], y), (&mut a, &mut b));
            if matches!(h.boundary, Boundary::Periodic) {
                for (j, &v) in h.field.iter().enumerate() {
                    a[j] += v * pair[0][j];
                    b[j] += v * y[j];
                }
            }
            images.push(a);
            if pair.len() == 2 {
                images.push(b);
            }
        }
        images
    }

    fn precondition(&self, h: &Hamiltonian, residuals: &mut Basis) {
        let weight = |x: &mut [f64]| {
            for (a, w) in x.iter_mut().zip(&self.weights) {
                *a *= w;
            }
        };
        for pair in residuals.chunks_mut(2) {
            let (x, rest) = pair.split_first_mut().unwrap();
            let mut pad;
            let y = if let Some(y) = rest.first_mut() {
                y
            } else {
                pad = vec![0.; x.len()];
                &mut pad
            };
            weight(x);
            weight(y);
            fourier(x, y, &h.plan, &self.inverse);
            weight(x);
            weight(y);
        }
    }

    fn iterate(&mut self, h: &Hamiltonian) -> Result<bool, Error> {
        if self.done {
            return Ok(true);
        }
        let count = self.x.len();
        let mut images = Self::apply(h, &self.x);
        let mut w = images.clone();
        for (i, (image, x)) in w.iter_mut().zip(&self.x).enumerate() {
            self.energies[i] = dot(x, image);
            add(image, -self.energies[i], x);
            self.residuals[i] = dot(image, image).sqrt();
            if !self.residuals[i].is_finite() {
                return Err("non-finite residual");
            }
        }
        if self.remaining == 0 || self.residuals.iter().all(|r| *r <= self.tolerance) {
            let scale = h.dx.powf(-1.5);
            for x in &mut self.x {
                let peak = x
                    .iter()
                    .fold(0.0_f64, |a, &v| if a.abs() < v.abs() { v } else { a });
                for v in x {
                    *v *= scale.copysign(peak);
                }
            }
            self.done = true;
            return Ok(true);
        }
        self.remaining -= 1;
        self.precondition(h, &mut w);
        let mut basis = std::mem::take(&mut self.x);
        for (x, &r) in w.into_iter().zip(&self.residuals) {
            if r > self.tolerance * 0.01 {
                append(&mut basis, x);
            }
        }
        for p in self.previous.drain(..) {
            append(&mut basis, p);
        }
        images.extend(Self::apply(h, &basis[count..]));
        let d = basis.len();
        let mut matrix = vec![0.; d * d];
        for i in 0..d {
            for j in 0..=i {
                let v = dot(&basis[i], &images[j]);
                matrix[i * d + j] = v;
                matrix[j * d + i] = v;
            }
        }
        drop(images);
        let lowest = ritz(matrix, d)?;
        for coeff in lowest.iter().take(count) {
            let mut p = vec![0.; h.field.len()];
            for j in count..d {
                add(&mut p, coeff[j], &basis[j]);
            }
            let mut x = p.clone();
            for j in 0..count {
                add(&mut x, coeff[j], &basis[j]);
            }
            self.previous.push(p);
            self.x.push(x);
        }
        Ok(false)
    }
}

impl Hamiltonian {
    /// check each returned residual against tolerance, including at the iteration limit
    pub fn spectrum(
        &self,
        count: usize,
        tolerance: f64,
        iterations: usize,
    ) -> Result<Vec<State>, Error> {
        let mut block = Block::new(self, count, tolerance, iterations)?;
        while !block.iterate(self)? {}
        let mut states: Vec<_> = block
            .x
            .into_iter()
            .enumerate()
            .map(|(i, values)| State {
                values,
                energy: block.energies[i],
                residual: block.residuals[i],
            })
            .collect();
        states.sort_by(|a, b| a.energy.total_cmp(&b.energy));
        Ok(states)
    }
}

// keep large vectors in the worker's heap between progress messages. each
// solve owns one registered buffer, reused to read one mode at a time.
thread_local! {
    static RUNS: RefCell<BTreeMap<usize,(Hamiltonian,Block)>> = const { RefCell::new(BTreeMap::new()) };
}

#[no_mangle]
pub extern "C" fn spectrum_begin(
    n: usize,
    length: f64,
    mass: f64,
    boundary: usize,
    levels: usize,
    tolerance: f64,
    iterations: usize,
    ptr: *mut f64,
    size: usize,
) -> i32 {
    if !(4..=64).contains(&n) || size != n.pow(3) {
        return -1;
    }
    crate::with_buffer(ptr, size, |field| {
        let Ok(h) = Hamiltonian::new(n, length, mass, boundary, field) else {
            return -2;
        };
        let Ok(block) = Block::new(&h, levels, tolerance, iterations) else {
            return -3;
        };
        RUNS.with_borrow_mut(|runs| runs.insert(ptr as usize, (h, block)));
        0
    })
}

#[no_mangle]
pub extern "C" fn spectrum_step(ptr: *mut f64, size: usize) -> i32 {
    crate::with_buffer(ptr, size, |data| {
        RUNS.with_borrow_mut(|runs| {
            let Some((h, block)) = runs.get_mut(&(ptr as usize)) else {
                return -1;
            };
            if size != h.field.len() {
                return -1;
            }
            let Ok(done) = block.iterate(h) else {
                return -2;
            };
            let count = block.x.len();
            data[..count].copy_from_slice(&block.energies);
            data[count..2 * count].copy_from_slice(&block.residuals);
            i32::from(done)
        })
    })
}

#[no_mangle]
pub extern "C" fn spectrum_state(ptr: *mut f64, size: usize, i: usize) -> i32 {
    crate::with_buffer(ptr, size, |data| {
        RUNS.with_borrow(|runs| {
            let Some((h, block)) = runs.get(&(ptr as usize)) else {
                return -1;
            };
            if size != h.field.len() || !block.done || i >= block.x.len() {
                return -1;
            }
            data.copy_from_slice(&block.x[i]);
            0
        })
    })
}

#[no_mangle]
pub extern "C" fn spectrum_end(ptr: *mut f64) {
    RUNS.with_borrow_mut(|runs| runs.remove(&(ptr as usize)));
}
