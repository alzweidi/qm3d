//! Full 3D real-time evolution on Dirichlet domains. The mask need not be
//! centred or symmetric. It is extruded along the final direction, so the
//! parallel kinetic energy commutes with the two transverse operators.
use crate::aperture::{Complex, Line};
use crate::periodic::box_drift;

fn slit_drift(n: usize, normal: usize, a: f64, real: &mut [f64], imag: &mut [f64], mask: &[f64]) {
    let mut input = vec![Complex::default(); n];
    let mut scratch = input.clone();
    // Distinct disconnected intervals can have the same length. Pre-factor
    // only lengths present in this geometry, separately for each substep size.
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

// axis 3 denotes an empty infinite cube. Otherwise it is the wall normal.
// The last plane holds the half-step attenuation, or one with no absorber.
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
