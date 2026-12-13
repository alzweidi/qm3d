// the two lanes hold the same frequency on separate lines of the cube
#[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
pub(crate) mod lanes {
    use core::arch::wasm32::*;
    pub type Pair = v128;
    pub use core::arch::wasm32::{
        f64x2 as pair, f64x2_add as add, f64x2_mul as mul, f64x2_splat as splat, f64x2_sub as sub,
    };
    #[inline(always)]
    pub fn unpack(a: Pair) -> [f64; 2] {
        [f64x2_extract_lane::<0>(a), f64x2_extract_lane::<1>(a)]
    }
}
#[cfg(not(all(target_arch = "wasm32", target_feature = "simd128")))]
pub(crate) mod lanes {
    pub type Pair = [f64; 2];
    #[inline(always)]
    pub fn pair(a: f64, b: f64) -> Pair {
        [a, b]
    }
    #[inline(always)]
    pub fn unpack(a: Pair) -> Pair {
        a
    }
    #[inline(always)]
    pub fn splat(a: f64) -> Pair {
        [a, a]
    }
    #[inline(always)]
    pub fn add(a: Pair, b: Pair) -> Pair {
        [a[0] + b[0], a[1] + b[1]]
    }
    #[inline(always)]
    pub fn sub(a: Pair, b: Pair) -> Pair {
        [a[0] - b[0], a[1] - b[1]]
    }
    #[inline(always)]
    pub fn mul(a: Pair, b: Pair) -> Pair {
        [a[0] * b[0], a[1] * b[1]]
    }
}
use super::Plan;
use lanes::*;

#[derive(Clone, Copy)]
pub(crate) struct Wave(pub(crate) Pair, pub(crate) Pair);
impl Wave {
    #[inline(always)]
    pub(crate) fn rotate(self, (c, s): (f64, f64)) -> Self {
        let (c, s) = (splat(c), splat(s));
        Self(
            sub(mul(c, self.0), mul(s, self.1)),
            add(mul(s, self.0), mul(c, self.1)),
        )
    }
}

// binary reversal puts the four shorter transforms in order 0, 2, 1, 3
#[inline(always)]
fn four(a: Wave, b: Wave, c: Wave, d: Wave) -> [Wave; 4] {
    let u = Wave(add(a.0, b.0), add(a.1, b.1));
    let v = Wave(sub(a.0, b.0), sub(a.1, b.1));
    let p = Wave(add(c.0, d.0), add(c.1, d.1));
    let q = Wave(sub(c.0, d.0), sub(c.1, d.1));
    [
        Wave(add(u.0, p.0), add(u.1, p.1)),
        Wave(add(v.0, q.1), sub(v.1, q.0)),
        Wave(sub(u.0, p.0), sub(u.1, p.1)),
        Wave(sub(v.0, q.1), add(v.1, q.0)),
    ]
}

#[inline(always)]
fn stage<const H: usize, const N: usize>(x: &mut [Wave; N], plan: &Plan) {
    let step = N / (4 * H);
    for block in x.chunks_exact_mut(4 * H) {
        let (ab, cd) = block.split_at_mut(H * 2);
        let (a, b) = ab.split_at_mut(H);
        let (c, d) = cd.split_at_mut(H);
        for j in 0..H {
            let k = step * j;
            [a[j], b[j], c[j], d[j]] = four(
                a[j],
                b[j].rotate(plan.roots[2 * k]),
                c[j].rotate(plan.roots[k]),
                d[j].rotate(plan.roots[3 * k]),
            );
        }
    }
}

impl Plan {
    #[inline(always)]
    pub(crate) fn paired<const N: usize>(&self, load: impl Fn(usize) -> Wave) -> [Wave; N] {
        let mut x = [Wave(splat(0.), splat(0.)); N];
        if N.ilog2() % 2 == 1 {
            for (j, out) in x.as_chunks_mut::<2>().0.iter_mut().enumerate() {
                let i = self.reversed[j * 2];
                let a = load(i);
                let b = load(i + N / 2);
                out[0] = Wave(add(a.0, b.0), add(a.1, b.1));
                out[1] = Wave(sub(a.0, b.0), sub(a.1, b.1));
            }
            if N >= 8 {
                stage::<2, N>(&mut x, self)
            }
            if N >= 32 {
                stage::<8, N>(&mut x, self)
            }
            if N >= 128 {
                stage::<32, N>(&mut x, self)
            }
        } else {
            for (j, out) in x.as_chunks_mut::<4>().0.iter_mut().enumerate() {
                let i = self.reversed[j * 4];
                let h = N / 4;
                *out = four(load(i), load(i + 2 * h), load(i + h), load(i + 3 * h));
            }
            if N >= 16 {
                stage::<4, N>(&mut x, self)
            }
            if N >= 64 {
                stage::<16, N>(&mut x, self)
            }
            if N >= 256 {
                stage::<64, N>(&mut x, self)
            }
        }
        x
    }

    #[inline(always)]
    fn transform_pair<const N: usize>(
        &self,
        real: &mut [f64],
        imag: &mut [f64],
        start: usize,
        stride: usize,
        next: usize,
        scale: f64,
    ) {
        let x = self.paired::<N>(|j| {
            let i = start + j * stride;
            Wave(pair(real[i], real[i + next]), pair(imag[i], imag[i + next]))
        });
        for (j, v) in x.iter().enumerate() {
            let i = start + j * stride;
            [real[i], real[i + next]] = unpack(mul(v.0, splat(scale)));
            [imag[i], imag[i + next]] = unpack(mul(v.1, splat(scale)));
        }
    }

    // keep the last transform in registers or line scratch through the kinetic rotation.
    // the inverse starts on z, so neither intermediate cube goes back to memory.
    fn kinetic<const N: usize>(&self, real: &mut [f64], imag: &mut [f64], drift: &[f64]) {
        self.planes::<N>(real, imag, 1.);
        let scale = splat(1. / N as f64);
        for xy in (0..N * N).step_by(2) {
            let x = self.paired::<N>(|j| {
                let i = xy + j * N * N;
                Wave(pair(real[i], real[i + 1]), pair(imag[i], imag[i + 1]))
            });
            let y = self.paired::<N>(|j| {
                let i = 2 * (xy + j * N * N);
                let c = pair(drift[i], drift[i + 2]);
                let s = pair(drift[i + 1], drift[i + 3]);
                let Wave(a, b) = x[j];
                Wave(add(mul(a, s), mul(b, c)), sub(mul(a, c), mul(b, s)))
            });
            for (j, v) in y.iter().enumerate() {
                let i = xy + j * N * N;
                [real[i], real[i + 1]] = unpack(mul(v.1, scale));
                [imag[i], imag[i + 1]] = unpack(mul(v.0, scale));
            }
        }
        self.planes::<N>(imag, real, 1. / N as f64);
    }

    pub(super) fn drift(&self, real: &mut [f64], imag: &mut [f64], factors: &[f64]) {
        match self.n {
            2 => self.kinetic::<2>(real, imag, factors),
            4 => self.kinetic::<4>(real, imag, factors),
            8 => self.kinetic::<8>(real, imag, factors),
            16 => self.kinetic::<16>(real, imag, factors),
            32 => self.kinetic::<32>(real, imag, factors),
            64 => self.kinetic::<64>(real, imag, factors),
            128 => self.kinetic::<128>(real, imag, factors),
            _ => unreachable!(),
        }
    }

    fn planes<const N: usize>(&self, a: &mut [f64], b: &mut [f64], scale: f64) {
        for z in 0..N {
            let plane = z * N * N;
            for y in (0..N).step_by(2) {
                self.transform_pair::<N>(a, b, plane + y * N, 1, N, scale);
            }
            for x in (0..N).step_by(2) {
                self.transform_pair::<N>(a, b, plane + x, N, 1, scale);
            }
        }
    }

    pub(super) fn cube<const N: usize>(&self, real: &mut [f64], imag: &mut [f64], inverse: bool) {
        let scale = if inverse { 1. / N as f64 } else { 1. };
        // swapping the planes before and after the forward FFT gives the inverse
        let (a, b) = if inverse { (imag, real) } else { (real, imag) };
        self.planes::<N>(a, b, scale);
        for xy in (0..N * N).step_by(2) {
            self.transform_pair::<N>(a, b, xy, N * N, 1, scale);
        }
    }
}
