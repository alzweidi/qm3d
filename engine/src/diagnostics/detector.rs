//! finite screens. each pixel carries unconditional probability per trial.
use super::{valid_grid, PI, TAU};

const NODES: [f64; 4] = [
    0.1834346424956498,
    0.525532409916329,
    0.7966664774136267,
    0.9602898564975363,
];
const WEIGHTS: [f64; 4] = [
    0.362683783378362,
    0.3137066458778873,
    0.2223810344533745,
    0.1012285362903763,
];

// integrate each pixel separately using eight-point Gauss–Legendre quadrature.
fn integrate(count: usize, span: f64, f: impl Fn(f64) -> f64) -> Vec<f64> {
    let h = span / (2 * count) as f64;
    (0..count)
        .map(|i| {
            let x = ((2 * i + 1) as f64 - count as f64) * h;
            let mut s = 0.;
            for j in 0..4 {
                let d = h * NODES[j];
                s += WEIGHTS[j] * (f(x + d) + f(x - d));
            }
            h * s
        })
        .collect()
}

fn envelope(u: f64) -> f64 {
    let t = PI * u;
    if t == 0. {
        1.
    } else {
        (t.sin() / t).powi(2)
    }
}

/// two non-overlapping rectangular apertures. separation in slit widths,
/// phase in radians, horizontal and vertical spans 2.4 and 1.8 in λz/a.
pub fn diffraction(
    columns: usize,
    separation: f64,
    phase: f64,
    contrast: f64,
    out: &mut [f64],
) -> Result<(), &'static str> {
    if !(2..=4096).contains(&columns)
        || !columns.is_multiple_of(2)
        || out.len() != columns * columns / 2
        || !(1.0..=10.).contains(&separation)
        || !phase.is_finite()
        || !(0.0..=1.).contains(&contrast)
    {
        return Err("invalid diffraction screen");
    }
    let px = integrate(columns, 2.4, |u| {
        envelope(u) * (1. + contrast * (TAU * separation * u - phase).cos())
    });
    let py = integrate(columns / 2, 1.8, envelope);
    for (row, y) in out.chunks_exact_mut(columns).zip(py) {
        for (p, x) in row.iter_mut().zip(&px) {
            *p = x * y;
        }
    }
    Ok(())
}

/// axes are horizontal, vertical and normal in that order. the denominator
/// includes cells outside the chosen slice, so a particle can miss.
pub fn position(
    n: usize,
    real: &[f64],
    imag: &[f64],
    axes: [usize; 3],
    slice: Option<usize>,
    resolution: usize,
    out: &mut [f64],
) -> Result<(), &'static str> {
    let mut sorted = axes;
    sorted.sort_unstable();
    if !valid_grid(n)
        || real.len() != n.pow(3)
        || imag.len() != real.len()
        || sorted != [0, 1, 2]
        || slice.is_some_and(|s| s >= n)
        || resolution == 0
        || !n.is_multiple_of(resolution)
        || out.len() != resolution * resolution
    {
        return Err("invalid detector grid");
    }
    let [h, v, w] = axes.map(|j| n.pow(j as u32));
    let shift = (n / resolution).ilog2();
    let mut total = 0.;
    out.fill(0.);
    for z in 0..n {
        let inside = slice.is_none_or(|s| s == z);
        for y in 0..n {
            let mut i = y * v + z * w;
            let row = resolution * (y >> shift);
            for x in 0..n {
                let p = real[i] * real[i] + imag[i] * imag[i];
                total += p;
                if inside {
                    out[row + (x >> shift)] += p;
                }
                i += h;
            }
        }
    }
    if !total.is_finite() {
        return Err("invalid wave");
    }
    if total > 0. {
        for p in out {
            *p /= total;
        }
    }
    Ok(())
}

#[derive(Debug, PartialEq)]
pub struct Batch {
    pub state: u32,
    pub hits: usize,
    pub latest: Option<usize>,
}

fn draw(state: &mut u32) -> f64 {
    *state = state.wrapping_add(0x6d2b79f5);
    let mut t = (*state ^ (*state >> 15)).wrapping_mul(*state | 1);
    t ^= t.wrapping_add((t ^ (t >> 7)).wrapping_mul(t | 61));
    ((t ^ (t >> 14)) as f64 + 0.5) / 4294967296.
}

/// add counts to the existing run. the full Mulberry32 state is retained
/// between batches, including draws that missed the detector.
pub fn fire(
    cumulative: &[f64],
    counts: &mut [f64],
    marginal: &mut [f64],
    state: u32,
    efficiency: f64,
    shots: usize,
) -> Result<Batch, &'static str> {
    let columns = marginal.len();
    if columns == 0
        || counts.len() != cumulative.len()
        || !counts.len().is_multiple_of(columns)
        || cumulative.is_empty()
        || !(0.0..=1.).contains(&efficiency)
        || shots > 1_000_000
        || cumulative[0] < 0.
        || !cumulative.is_sorted()
        || !cumulative[counts.len() - 1].is_finite()
    {
        return Err("invalid detector run");
    }
    let threshold = efficiency * cumulative[counts.len() - 1].min(1.);
    let mut run = Batch {
        state,
        hits: 0,
        latest: None,
    };
    for _ in 0..shots {
        let u = draw(&mut run.state);
        if u >= threshold {
            continue;
        }
        let target = u / efficiency;
        let i = cumulative[..counts.len() - 1].partition_point(|&x| x <= target);
        counts[i] += 1.;
        marginal[i % columns] += 1.;
        run.hits += 1;
        run.latest = Some(i);
    }
    Ok(run)
}

#[no_mangle]
pub extern "C" fn screen_diffraction(
    res: usize,
    sep: f64,
    phase: f64,
    contrast: f64,
    ptr: *mut f64,
    count: usize,
) -> i32 {
    crate::with_buffer(ptr, count, |data| {
        if diffraction(res, sep, phase, contrast, data).is_ok() {
            0
        } else {
            -2
        }
    })
}

#[no_mangle]
pub extern "C" fn screen_position(
    n: usize,
    h: usize,
    v: usize,
    w: usize,
    slice: i32,
    res: usize,
    ptr: *mut f64,
    count: usize,
) -> i32 {
    if !valid_grid(n) || slice < -1 || res > n || count != 2 * n.pow(3) + res * res {
        return -2;
    }
    crate::with_buffer(ptr, count, |data| {
        let (real, rest) = data.split_at_mut(n.pow(3));
        let (imag, out) = rest.split_at_mut(n.pow(3));
        if position(
            n,
            real,
            imag,
            [h, v, w],
            usize::try_from(slice).ok(),
            res,
            out,
        )
        .is_ok()
        {
            0
        } else {
            -3
        }
    })
}

#[no_mangle]
pub extern "C" fn screen_fire(
    columns: usize,
    pixels: usize,
    state: u32,
    efficiency: f64,
    shots: usize,
    ptr: *mut f64,
    count: usize,
) -> i32 {
    if pixels > 65536 || columns > pixels || count != 2 * pixels + columns + 3 {
        return -2;
    }
    crate::with_buffer(ptr, count, |data| {
        let (cumulative, rest) = data.split_at_mut(pixels);
        let (counts, rest) = rest.split_at_mut(pixels);
        let (marginal, out) = rest.split_at_mut(columns);
        match fire(cumulative, counts, marginal, state, efficiency, shots) {
            Ok(batch) => {
                out[0] = batch.state as f64;
                out[1] = batch.hits as f64;
                out[2] = batch.latest.map_or(-1., |n| n as f64);
                0
            }
            Err(_) => -3,
        }
    })
}

#[derive(Debug)]
pub struct SlitReading {
    pub beyond: f64,
    pub inside: f64,
    pub screen: Option<f64>,
    pub values: Option<Vec<f64>>,
}

/// instantaneous line density at the existing probe plane. integrate the
/// two volume probabilities independently of whether a screen fits.
pub fn slits(
    coord: &[f64],
    field: &crate::fields::Field,
    real: &[f64],
    imag: &[f64],
) -> Result<SlitReading, &'static str> {
    let n = coord.len();
    if !valid_grid(n)
        || real.len() != n.pow(3)
        || imag.len() != real.len()
        || !coord.iter().all(|v| v.is_finite())
        || coord[1] <= coord[0]
    {
        return Err("invalid slit grid");
    }
    let (q, centre, half) = field.slit_geometry().ok_or("expected double slit")?;
    let (u, v) = ((q + 1) % 3, (q + 2) % 3);
    let stride = [1, n, n * n];
    let dx = coord[1] - coord[0];
    let target = centre[q] + 0.22 * n as f64 * dx;
    // match Math.round at a half-cell tie, including the left face of the box.
    let offset = (target - coord[0]) / dx;
    let lower = offset.floor();
    let plane = (lower + f64::from(offset - lower >= 0.5)) as isize;
    let screen = coord
        .get(plane as usize)
        .copied()
        .filter(|&x| x - centre[q] >= half);
    let mut values = screen.map(|_| vec![0.; n]);
    // for an x-facing wall, sum whole contiguous xy planes in z order.
    // taking one z line at a time would stride through all the planes per pixel.
    let projected = (q == 0).then(|| {
        let mut xy = vec![0.; n * n];
        for (r, i) in real.chunks_exact(n * n).zip(imag.chunks_exact(n * n)) {
            for ((p, &x), &y) in xy.iter_mut().zip(r).zip(i) {
                *p += x * x + y * y;
            }
        }
        xy
    });
    let (mut inside, mut beyond) = (0., 0.);
    for (i, &x) in coord.iter().enumerate() {
        let distance = x - centre[q];
        if distance <= -half {
            continue;
        }
        let downstream = distance >= half;
        for (j, &y) in coord.iter().enumerate() {
            if !downstream && field.slit_value(distance, y - centre[u]) == 0. {
                continue;
            }
            let mut idx = i * stride[q] + j * stride[u];
            let line = if let Some(xy) = &projected {
                xy[idx]
            } else {
                let mut line = 0.;
                for _ in 0..n {
                    line += real[idx] * real[idx] + imag[idx] * imag[idx];
                    idx += stride[v];
                }
                line
            };
            if downstream {
                beyond += line;
            } else {
                inside += line;
            }
            if let Some(profile) = &mut values {
                if i == plane as usize {
                    profile[j] = line * dx;
                }
            }
        }
    }
    Ok(SlitReading {
        beyond: beyond * dx.powi(3),
        inside: inside * dx.powi(3),
        screen,
        values,
    })
}

#[no_mangle]
pub extern "C" fn slit_measure(n: usize, ptr: *mut f64, count: usize) -> i32 {
    use crate::fields::{Field, MODEL_SIZE};
    if !valid_grid(n) || count != MODEL_SIZE + n + 2 * n.pow(3) {
        return -2;
    }
    crate::with_buffer(ptr, count, |data| {
        let (model, rest) = data.split_at_mut(MODEL_SIZE);
        let (coord, rest) = rest.split_at(n);
        let (real, imag) = rest.split_at(n.pow(3));
        let Ok(field) = Field::unpack(model) else {
            return -3;
        };
        let Ok(m) = slits(coord, &field, real, imag) else {
            return -4;
        };
        model[0] = m.beyond;
        model[1] = m.inside;
        if let (Some(screen), Some(values)) = (m.screen, m.values) {
            model[2] = screen;
            model[3..3 + n].copy_from_slice(&values);
            0
        } else {
            1
        }
    })
}
