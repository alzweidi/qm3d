//! Fixed-number, single-band Bose–Hubbard chain, open ends, ħ = 1.
//! The entire occupation sector is retained. Time evolution uses all
//! eigenvectors of the static post-quench Hamiltonian, without a timestep.
use std::collections::BTreeMap;
use std::f64::consts::FRAC_PI_2;

const SITES: usize = 8;
const LIMIT: usize = 210;
const MAX_INTERVALS: usize = 512;
const HEADER: usize = 14;
type State = [u8; SITES];

#[derive(Clone, Copy)]
struct Setup {
    sites: usize,
    particles: usize,
    hopping: f64,
    interaction: f64,
    adjacent: f64,
    tilt: f64,
    duration: f64,
    // Fock basis index or LIMIT for a quench from a ground state.
    initial: usize,
    initial_u: f64,
}

fn dimension(sites: usize, particles: usize) -> usize {
    if !(2..=SITES).contains(&sites) || !(1..=8).contains(&particles) {
        return 0;
    }
    let d = (1..sites).fold(1, |x, i| x * (particles + i) / i);
    if d <= LIMIT {
        d
    } else {
        0
    }
}

fn occupations(setup: Setup) -> Vec<State> {
    fn visit(mut state: State, i: usize, sites: usize, left: u8, out: &mut Vec<State>) {
        if i + 1 == sites {
            state[i] = left;
            out.push(state);
        } else {
            for n in (0..=left).rev() {
                state[i] = n;
                visit(state, i + 1, sites, left - n, out);
            }
        }
    }
    let mut out = vec![];
    visit([0; SITES], 0, setup.sites, setup.particles as u8, &mut out);
    out
}

// Keep the original sparse operator separate from the eigensolver. Use it
// again for the residuals and <H> at every recorded time.
struct Hamiltonian {
    rows: Vec<Vec<(usize, f64)>>,
    scale: f64,
}

impl Hamiltonian {
    fn new(setup: Setup, basis: &[State]) -> Self {
        let index: BTreeMap<_, _> = basis.iter().enumerate().map(|(i, &n)| (n, i)).collect();
        let mut rows = Vec::with_capacity(basis.len());
        let mut scale: f64 = 0.0;
        for (i, &state) in basis.iter().enumerate() {
            let mut diagonal = 0.0;
            let mut row = vec![];
            for site in 0..setup.sites {
                let n = state[site] as f64;
                let x = site as f64 - 0.5 * (setup.sites - 1) as f64;
                diagonal += (0.5 * setup.interaction * (n - 1.0) + setup.tilt * x) * n;
                if site > 0 {
                    diagonal += setup.adjacent * n * state[site - 1] as f64;
                }
                if n == 0.0 {
                    continue;
                }
                for neighbour in [site.wrapping_sub(1), site + 1] {
                    if neighbour >= setup.sites {
                        continue;
                    }
                    let mut moved = state;
                    moved[site] -= 1;
                    moved[neighbour] += 1;
                    let hop = -setup.hopping * (n * moved[neighbour] as f64).sqrt();
                    row.push((index[&moved], hop));
                }
            }
            row.push((i, diagonal));
            scale = scale.max(row.iter().map(|(_, a)| a.abs()).sum());
            rows.push(row);
        }
        Self { rows, scale }
    }

    fn apply(&self, v: &[f64], i: usize) -> f64 {
        self.rows[i].iter().map(|&(j, a)| a * v[j]).sum()
    }

    fn energy(&self, v: &[f64]) -> f64 {
        v.iter()
            .enumerate()
            .map(|(i, a)| a * self.apply(v, i))
            .sum()
    }

    fn residual(&self, v: &[f64], e: f64) -> f64 {
        (0..v.len())
            .map(|k| (self.apply(v, k) - e * v[k]).powi(2))
            .sum::<f64>()
            .sqrt()
    }
}

struct Spectrum {
    values: Vec<f64>,
    vectors: Vec<Vec<f64>>,
    residuals: Vec<f64>,
    orthogonality: f64,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

// Cyclic symmetric Jacobi rotations. Row p of vectors stores eigenvector p.
// The stopping criterion controls entries. Certify against the original
// operator separately so a small off-diagonal alone cannot pass the check.
fn diagonalise(h: &Hamiltonian) -> Result<Spectrum, i32> {
    let d = h.rows.len();
    let mut a = vec![0.0; d * d];
    let mut vectors = vec![vec![0.0; d]; d];
    for (p, row) in h.rows.iter().enumerate() {
        vectors[p][p] = 1.0;
        for &(q, value) in row {
            a[p * d + q] = value;
        }
    }
    let tol = 2.0 * f64::EPSILON * h.scale;
    let mut converged = false;
    for _ in 0..64 {
        let mut rotations = 0;
        for p in 0..d {
            for q in p + 1..d {
                let (r, s) = (p * d, q * d);
                let b = a[r + q];
                if b.abs() <= tol {
                    continue;
                }
                let tau = (a[s + q] - a[r + p]) / (2.0 * b);
                let t = tau.signum() / (tau.abs() + (1.0 + tau * tau).sqrt());
                let cosine = 1.0 / (1.0 + t * t).sqrt();
                let sine = t * cosine;
                let rotate = |x, y| (cosine * x - sine * y, sine * x + cosine * y);
                a[r + p] -= t * b;
                a[s + q] += t * b;
                a[r + q] = 0.0;
                a[s + p] = 0.0;
                for k in 0..d {
                    if k != p && k != q {
                        let (x, y) = rotate(a[r + k], a[s + k]);
                        a[r + k] = x;
                        a[s + k] = y;
                        a[k * d + p] = x;
                        a[k * d + q] = y;
                    }
                    let (x, y) = rotate(vectors[p][k], vectors[q][k]);
                    vectors[p][k] = x;
                    vectors[q][k] = y;
                }
                rotations += 1;
            }
        }
        if rotations == 0 {
            converged = true;
            break;
        }
    }
    if !converged {
        return Err(2);
    }
    let mut eigenpairs: Vec<_> = vectors
        .into_iter()
        .map(|mut v| {
            let norm = dot(&v, &v).sqrt();
            for x in &mut v {
                *x /= norm;
            }
            (h.energy(&v), v)
        })
        .collect();
    eigenpairs.sort_by(|left, right| left.0.total_cmp(&right.0));
    let mut spec = Spectrum {
        values: vec![],
        vectors: vec![],
        residuals: vec![],
        orthogonality: 0.0,
    };
    for (e, v) in eigenpairs {
        let residual = h.residual(&v, e);
        if !residual.is_finite() || residual > 1e-11 * h.scale {
            return Err(2);
        }
        spec.orthogonality = spec.orthogonality.max((dot(&v, &v) - 1.0).abs());
        for w in &spec.vectors {
            spec.orthogonality = spec.orthogonality.max(dot(&v, w).abs());
        }
        spec.values.push(e);
        spec.residuals.push(residual);
        spec.vectors.push(v);
    }
    if spec.orthogonality > 1e-11 {
        return Err(2);
    }
    Ok(spec)
}

fn frame_size(d: usize, sites: usize) -> usize {
    5 + sites + sites * sites + 2 * d
}

#[no_mangle]
pub extern "C" fn many_count(sites: usize, particles: usize) -> usize {
    let d = dimension(sites, particles);
    if d == 0 {
        return 0;
    }
    HEADER + (2 + sites) * d + (MAX_INTERVALS + 1) * frame_size(d, sites)
}

fn solve(setup: Setup, out: &mut [f64]) -> Result<(), i32> {
    let Setup {
        sites,
        particles,
        hopping,
        interaction,
        adjacent,
        tilt,
        duration,
        initial,
        initial_u,
    } = setup;
    let d = dimension(sites, particles);
    if d == 0
        || out.len() != many_count(sites, particles)
        || !(0.0..=4.0).contains(&hopping)
        || !(-8.0..=8.0).contains(&interaction)
        || !(-8.0..=8.0).contains(&adjacent)
        || !(-8.0..=8.0).contains(&initial_u)
        || !(-4.0..=4.0).contains(&tilt)
        || !(0.0..=24.0).contains(&duration)
        || (initial >= d && initial != LIMIT)
    {
        return Err(1);
    }
    let basis = occupations(setup);
    let h = Hamiltonian::new(setup, &basis);
    let spec = diagonalise(&h)?;
    let mut start = vec![0.0; d];
    let mut prep_gap = 0.0;
    let mut prep_residual = 0.0;
    if initial == LIMIT {
        let h0 = Hamiltonian::new(
            Setup {
                interaction: initial_u,
                ..setup
            },
            &basis,
        );
        let mut s0 = diagonalise(&h0)?;
        prep_gap = s0.values[1] - s0.values[0];
        // The selected ground vector is ill-conditioned near degeneracy.
        if prep_gap <= 1e-10 * h0.scale || s0.residuals[0] > 1e-7 * prep_gap {
            return Err(3);
        }
        start = std::mem::take(&mut s0.vectors[0]);
        if tilt == 0.0 {
            // Nonpositive hopping matrix elements mean taking |v| cannot
            // raise its energy. A unique ground state can thus be chosen
            // nonnegative and must be even under reflection. Remove the
            // spurious odd admixture that can survive a tiny residual if
            // the lowest pair is closely spaced.
            for (i, &state) in basis.iter().enumerate() {
                let mut mirror = state;
                mirror[..sites].reverse();
                let j = basis
                    .binary_search_by(|other| mirror.cmp(other))
                    .map_err(|_| 2)?;
                if i < j {
                    let average = 0.5 * (start[i] + start[j]);
                    start[i] = average;
                    start[j] = average;
                }
            }
            let norm = dot(&start, &start).sqrt();
            if !norm.is_finite() || norm < 1.0 - 1e-10 {
                return Err(3);
            }
            for x in &mut start {
                *x /= norm;
            }
        }
        prep_residual = h0.residual(&start, h0.energy(&start));
        if !prep_residual.is_finite() || prep_residual > 1e-7 * prep_gap {
            return Err(3);
        }
    } else {
        start[initial] = 1.0;
    }

    let energy = h.energy(&start);
    let spread = (0..d)
        .map(|i| (h.apply(&start, i) - energy * start[i]).powi(2))
        .sum::<f64>()
        .sqrt();
    let weights: Vec<_> = spec.vectors.iter().map(|v| dot(&start, v)).collect();
    // With exact scalar arithmetic, unitarity and the triangle inequality
    // bound the propagated state error by the initial reconstruction
    // mismatch plus t times this weighted sum of eigenpair residuals.
    let defect_rate: f64 = weights
        .iter()
        .zip(&spec.residuals)
        .map(|(w, r)| w.abs() * r)
        .sum();
    let bandwidth = spec.values[d - 1] - spec.values[0];
    let intervals = ((duration * bandwidth / FRAC_PI_2).ceil() as usize).clamp(96, MAX_INTERVALS);
    let max_residual = spec.residuals.iter().copied().fold(0.0, f64::max);
    let (header, rest) = out.split_at_mut(HEADER);
    header.copy_from_slice(&[
        d as f64,
        intervals as f64,
        max_residual,
        spec.orthogonality,
        0.0,
        0.0,
        0.0,
        energy,
        spread,
        prep_gap,
        prep_residual,
        h.scale,
        defect_rate,
        0.0,
    ]);
    rest[..d].copy_from_slice(&spec.values);
    rest[d..2 * d].copy_from_slice(&spec.residuals);
    let data = &mut rest[2 * d..];
    for (b, state) in basis.iter().enumerate() {
        for i in 0..sites {
            data[b * sites + i] = state[i] as f64;
        }
    }

    for (index, frame) in data[sites * d..]
        .chunks_exact_mut(frame_size(d, sites))
        .take(intervals + 1)
        .enumerate()
    {
        let time = duration * index as f64 / intervals as f64;
        frame.fill(0.0);
        let (stats, fields) = frame.split_at_mut(5);
        let (mean, fields) = fields.split_at_mut(sites);
        let (cov, fields) = fields.split_at_mut(sites * sites);
        let (re, im) = fields.split_at_mut(d);
        for ((&e, v), &a) in spec.values.iter().zip(&spec.vectors).zip(&weights) {
            let (s, c) = (-e * time).sin_cos();
            for k in 0..d {
                re[k] += a * c * v[k];
                im[k] += a * s * v[k];
            }
        }
        if index == 0 {
            header[13] = re
                .iter()
                .zip(&start)
                .map(|(x, y)| (x - y).powi(2))
                .sum::<f64>()
                .sqrt();
        }
        let norm = dot(re, re) + dot(im, im);
        let measured = (h.energy(re) + h.energy(im)) / norm;
        let survival = (dot(&start, re).powi(2) + dot(&start, im).powi(2)) / norm;
        let mut pairs = 0.0;
        for (k, state) in basis.iter().enumerate() {
            let prob = (re[k] * re[k] + im[k] * im[k]) / norm;
            for i in 0..sites {
                let n = state[i] as f64;
                if n == 0.0 {
                    continue;
                }
                mean[i] += n * prob;
                pairs += 0.5 * n * (n - 1.0) * prob;
                for j in 0..sites {
                    cov[i * sites + j] += n * (state[j] as f64) * prob;
                }
            }
        }
        for i in 0..sites {
            for j in 0..sites {
                cov[i * sites + j] -= mean[i] * mean[j];
            }
        }
        stats.copy_from_slice(&[time, norm, measured, survival, pairs]);
        header[4] = header[4].max((norm - 1.0).abs());
        header[5] = header[5].max((measured - energy).abs());
        header[6] = header[6].max((mean.iter().sum::<f64>() - particles as f64).abs());
        if !frame.iter().all(|x| x.is_finite()) {
            return Err(2);
        }
    }
    if header[4] > 1e-10 || header[5] > 1e-10 * h.scale || header[6] > 1e-10 {
        return Err(2);
    }
    Ok(())
}

#[no_mangle]
pub extern "C" fn many(
    sites: usize,
    particles: usize,
    hopping: f64,
    interaction: f64,
    adjacent: f64,
    tilt: f64,
    duration: f64,
    initial: usize,
    initial_u: f64,
    ptr: *mut f64,
    count: usize,
) -> i32 {
    let setup = Setup {
        sites,
        particles,
        hopping,
        interaction,
        adjacent,
        tilt,
        duration,
        initial,
        initial_u,
    };
    crate::with_buffer(ptr, count, |out| solve(setup, out).err().unwrap_or(0))
}

#[cfg(test)]
mod tests {
    use super::*;

    const DIMER: Setup = Setup {
        particles: 2,
        sites: 2,
        hopping: 1.0,
        interaction: 3.0,
        adjacent: 0.0,
        initial: 0,
        initial_u: 0.0,
        tilt: 0.0,
        duration: 1.25,
    };
    fn run(s: Setup) -> Vec<f64> {
        let mut data = vec![0.0; many_count(s.sites, s.particles)];
        solve(s, &mut data).unwrap();
        data
    }
    fn frames(s: Setup, data: &[f64]) -> impl Iterator<Item = &[f64]> {
        let d = data[0] as usize;
        data[HEADER + (s.sites + 2) * d..]
            .chunks_exact(frame_size(d, s.sites))
            .take(data[1] as usize + 1)
    }
    fn close(actual: f64, expected: f64) {
        assert!((actual - expected).abs() < 1e-11, "{actual} vs {expected}");
    }

    #[test]
    fn diagonalises_interacting_dimer_for_attractive_and_repulsive_bosons() {
        // Antisymmetric doublon has eigenvalue U. The symmetric doublon
        // couples to |11> by -2J. The two-state block has a closed solution.
        for u in [-8.0, -0.25, 0.0, 3.0, 8.0] {
            let s = Setup {
                interaction: u,
                initial: 1,
                ..DIMER
            };
            let data = run(s);
            let omega = (u * u + 16.0 * s.hopping * s.hopping).sqrt();
            close(data[HEADER], (u - omega) / 2.0);
            close(data[HEADER + 1], u);
            close(data[HEADER + 2], (u + omega) / 2.0);
            close(data[7], 0.0);
            close(data[8], 2.0 * s.hopping);
            for frame in frames(s, &data) {
                let pairs = (4.0 * s.hopping / omega * (0.5 * omega * frame[0]).sin()).powi(2);
                close(frame[3], 1.0 - pairs);
                close(frame[4], pairs);
                close(frame[5], 1.0);
                close(frame[6], 1.0);
                close(frame[7], pairs);
                close(frame[8], -pairs);
                close(frame[9], -pairs);
                close(frame[10], pairs);
            }
        }
    }

    #[test]
    fn adjacent_interaction_has_expected_dimer_splitting() {
        let s = Setup {
            adjacent: -1.2,
            initial: 1,
            ..DIMER
        };
        let data = run(s);
        let omega = ((s.interaction - s.adjacent).powi(2) + 16.0).sqrt();
        close(data[7], s.adjacent);
        close(data[HEADER], (s.interaction + s.adjacent - omega) / 2.0);
        for frame in frames(s, &data) {
            let pairs = (4.0 / omega * (0.5 * omega * frame[0]).sin()).powi(2);
            close(frame[4], pairs);
        }
    }

    #[test]
    fn noninteracting_transfer_agrees_with_binomial_law_and_complex_phase() {
        for n in 1..=8 {
            let s = Setup {
                particles: n,
                interaction: 0.0,
                duration: FRAC_PI_2,
                ..DIMER
            };
            let data = run(s);
            for frame in frames(s, &data) {
                let (sn, cs) = frame[0].sin_cos();
                close(frame[6], n as f64 * sn * sn);
                close(frame[7], n as f64 * (cs * sn).powi(2));
                let mut binom = 1.0_f64;
                for k in 0..=n {
                    let z = binom.sqrt() * cs.powi((n - k) as i32) * sn.powi(k as i32);
                    let (re, im) = match k % 4 {
                        0 => (z, 0.0),
                        1 => (0.0, z),
                        2 => (-z, 0.0),
                        _ => (0.0, -z),
                    };
                    close(frame[11 + k], re);
                    close(frame[11 + n + 1 + k], im);
                    binom *= (n - k) as f64 / (k + 1) as f64;
                }
            }
        }
    }

    #[test]
    fn no_hopping_has_only_the_expected_phase_from_tilt_and_pairs() {
        let s = Setup {
            sites: 5,
            particles: 4,
            hopping: 0.0,
            tilt: 1.5,
            ..DIMER
        };
        let data = run(s);
        let e = 6.0 * s.interaction - 8.0 * s.tilt;
        close(data[7], e);
        let d = data[0] as usize;
        for frame in frames(s, &data) {
            close(frame[35], (e * frame[0]).cos());
            close(frame[35 + d], -(e * frame[0]).sin());
            close(frame[4], 6.0);
            close(frame[3], 1.0);
        }
    }

    #[test]
    fn verifies_preparation_and_interaction_quench() {
        let s = Setup {
            initial: LIMIT,
            initial_u: 0.0,
            ..DIMER
        };
        let data = run(s);
        close(data[7], -2.0 + 0.5 * s.interaction);
        close(data[9], 2.0);
        close(frames(s, &data).next().unwrap()[4], 0.5);
        let s = Setup {
            initial_u: s.interaction,
            ..s
        };
        let static_data = run(s);
        close(static_data[7], static_data[HEADER]);
        for f in frames(s, &static_data) {
            close(f[3], 1.0);
        }
        let mut buf = vec![0.0; data.len()];
        assert_eq!(
            solve(
                Setup {
                    hopping: 0.0,
                    initial_u: 0.0,
                    ..s
                },
                &mut buf
            ),
            Err(3)
        );
    }

    #[test]
    fn attractive_quench_respects_reflection_even_with_a_small_gap() {
        let s = Setup {
            particles: 8,
            hopping: 1.1,
            initial: LIMIT,
            initial_u: -4.,
            interaction: 2.,
            duration: 6.,
            ..DIMER
        };
        let data = run(s);
        assert!(data[9] > 0.0 && data[9] < 1e-6);
        for frame in frames(s, &data) {
            close(frame[5], 4.);
            close(frame[6], 4.);
        }
        // A tilted chain has no such symmetry.
        let asymmetric = Setup { tilt: 0.1, ..s };
        let data = run(asymmetric);
        assert!(frames(asymmetric, &data).next().unwrap()[5] > 7.9);
    }

    #[test]
    fn verifies_complete_basis_and_fails_closed_on_oversized_or_nonfinite_inputs() {
        for sites in 2..=8 {
            for particles in 1..=8 {
                let states = occupations(Setup {
                    sites,
                    particles,
                    ..DIMER
                });
                let len = dimension(sites, particles);
                if states.len() > LIMIT {
                    assert_eq!(len, 0);
                    continue;
                }
                assert_eq!(states.len(), len);
                assert!(states.windows(2).all(|a| a[0] > a[1]));
                assert!(states
                    .iter()
                    .all(|x| x.iter().sum::<u8>() == particles as u8));
            }
        }
        assert_eq!(many_count(8, 8), 0);
        assert_eq!(many_count(9, 1), 0);
        assert_eq!(many_count(2, 0), 0);
        assert_eq!(solve(DIMER, &mut []), Err(1));
        let mut buf = vec![0.0; many_count(2, 2)];
        assert_eq!(
            solve(
                Setup {
                    interaction: f64::NAN,
                    ..DIMER
                },
                &mut buf
            ),
            Err(1)
        );
        assert_eq!(
            solve(
                Setup {
                    initial: 3,
                    ..DIMER
                },
                &mut buf
            ),
            Err(1)
        );
    }

    #[test]
    fn retains_dimension_210_and_conserves_number_under_tilt() {
        let s = Setup {
            sites: 5,
            particles: 6,
            tilt: 1.25,
            initial: 13,
            duration: 24.0,
            ..DIMER
        };
        let data = run(s);
        assert_eq!(data[0], 210.0);
        assert_eq!(data[1], MAX_INTERVALS as f64);
        for value in &data[2..7] {
            assert!(*value < 1e-10);
        }
        for f in frames(s, &data) {
            for row in f[10..35].chunks_exact(s.sites) {
                close(row.iter().sum(), 0.0);
            }
        }
    }
}
