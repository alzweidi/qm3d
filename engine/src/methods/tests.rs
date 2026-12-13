use super::spectrum::{spectrum_begin, spectrum_end, spectrum_state, spectrum_step};
use super::*;
use crate::{alloc, release, with_buffer};

fn norm_sq(x: &[f64]) -> f64 {
    x.iter().map(|v| v * v).sum()
}

#[test]
fn rejects_nonphysical_inputs() {
    let mut mask = [0.; 64];
    for (n, l, m, b) in [
        (3, 4., 1., 0),
        (4, -1., 1., 0),
        (4, 4., 0., 0),
        (4, 4., 1., 3),
    ] {
        assert!(Hamiltonian::new(n, l, m, b, &mask).is_err());
    }
    for v in [1., f64::NAN] {
        mask[0] = v;
        assert!(Hamiltonian::new(4, 4., 1., 1, &mask).is_err());
    }
    mask[0] = 1.;
    let h = Hamiltonian::new(4, 4., 1., 2, &mask).unwrap();
    assert!(h.apply(&mask, &mask, &mut [0.; 64], &mut [0.; 64]).is_err());
    assert!(h.apply(&[], &[], &mut [], &mut []).is_err());
    assert!(h.apply_axis(3, &[], &[], &mut [], &mut []).is_err());
    assert!(h.spectrum(8, 1e-7, 100).is_err());
    assert!(h.chebyshev(&mut [0.; 64], &mut [0.; 64], 1e7).is_err());
    assert!(h.chebyshev(&mut [f64::NAN; 64], &mut [0.; 64], 1.).is_err());
}

#[test]
fn sine_modes_include_nyquist_and_cell_centre_phase() {
    for n in [2usize, 4, 8, 16, 32] {
        let size = n.pow(3);
        let empty = vec![0.; size];
        let h = Hamiltonian::new(n, 3., 2., 1, &empty).unwrap();
        let (mut re, mut im) = (empty.clone(), empty.clone());
        let mut y = empty.clone();
        let mut x = empty.clone();
        for j in 0..size {
            let a = PI * ((j / n % n) as f64 + 0.5) / n as f64;
            x[j] = a.sin();
            y[j] = (a * n as f64).sin();
        }
        h.apply_axis(1, &x, &y, &mut re, &mut im).unwrap();
        for j in 0..size {
            assert!((re[j] - PI * PI / 36. * x[j]).abs() < 1e-11);
            assert!((im[j] - PI * PI / 36. * (n * n) as f64 * y[j]).abs() < 1e-11);
        }
    }
}

#[test]
fn compact_single_cell_and_disconnected_segments() {
    let mut mask = [1.; 64];
    mask[0] = 0.;
    mask[62] = 0.;
    mask[63] = 0.;
    let h = Hamiltonian::new(4, 4., 1., 2, &mask).unwrap();
    let (mut x, mut y) = ([0.; 64], [0.; 64]);
    x[0] = 1.;
    y[62] = 1.;
    let (mut re, mut im) = ([0.; 64], [0.; 64]);
    h.apply(&x, &y, &mut re, &mut im).unwrap();
    assert!((re[0] - 9.).abs() < 1e-14);
    assert_eq!(re[62], 0.);
    assert!(im[63] < 0.);
    h.chebyshev(&mut x, &mut y, 1.1).unwrap();
    assert!((x[0] - (9.9_f64).cos()).abs() < 1e-13);
    assert!((norm_sq(&x) + norm_sq(&y) - 2.).abs() < 1e-13);
    h.chebyshev(&mut x, &mut y, -1.1).unwrap();
    assert!((x[0] - 1.).abs().max((y[62] - 1.).abs()) < 1e-13);
}

#[test]
fn plane_wave_with_signed_energy_and_constant_shift() {
    let h = Hamiltonian::new(4, 4., 1., 0, &[-3.; 64]).unwrap();
    let mut x: [f64; 64] = std::array::from_fn(|j| (PI * 0.5 * (j % 4) as f64).cos());
    let mut y = std::array::from_fn::<_, 64, _>(|j| (PI * 0.5 * (j % 4) as f64).sin());
    let energy = PI * PI / 8. - 3.;
    let (mut re, mut im) = ([0.; 64], [0.; 64]);
    h.apply(&x, &y, &mut re, &mut im).unwrap();
    assert!((re[0] - energy).abs().max((im[1] - energy).abs()) < 1e-14);
    h.chebyshev(&mut x, &mut y, 2.).unwrap();
    for j in 0..64 {
        let angle = PI * 0.5 * (j % 4) as f64 - 2. * energy;
        assert!((x[j] - angle.cos()).abs().max((y[j] - angle.sin()).abs()) < 1e-13);
    }
}

#[test]
fn spectrum_respects_a_change_of_energy_units() {
    let solve = |scale: f64| {
        let field: [f64; 64] = std::array::from_fn(|i| scale * ((i % 4) as f64 - 1.5));
        let h = Hamiltonian::new(4, 4., 1. / scale, 0, &field).unwrap();
        h.spectrum(2, scale * 1e-7, 60).unwrap()
    };
    let scale = 1e-18;
    for (a, b) in solve(1.).iter().zip(solve(scale)) {
        assert!(b.residual <= scale * 1e-7);
        assert!((b.energy / scale - a.energy).abs() < 1e-11);
    }
}

#[test]
fn stationary_states_recheck_residuals_on_the_full_grid() {
    let mut field = [0.; 512];
    for (j, v) in field.iter_mut().enumerate() {
        *v = [j, j / 8, j / 64]
            .iter()
            .map(|k| 0.5 * ((k % 8) as f64 - 3.5).powi(2))
            .sum();
    }
    let h = Hamiltonian::new(8, 8., 1., 0, &field).unwrap();
    let states = h.spectrum(4, 1e-7, 120).unwrap();
    assert!((states[0].energy - 1.5).abs() < 0.01);
    for (i, state) in states.iter().enumerate() {
        let mut re = [0.; 512];
        h.apply(&state.values, &[0.; 512], &mut re, &mut [0.; 512])
            .unwrap();
        for (j, v) in re.iter_mut().enumerate() {
            *v -= state.energy * state.values[j];
        }
        assert!(state.residual < 1e-7);
        assert!((norm_sq(&re).sqrt() - state.residual).abs() < 1e-13);
        assert!((norm_sq(&state.values) - 1.).abs() < 1e-12);
        for other in &states[..i] {
            let overlap: f64 = state
                .values
                .iter()
                .zip(&other.values)
                .map(|(x, y)| x * y)
                .sum();
            assert!(overlap.abs() < 1e-12);
        }
    }
    let box_h = Hamiltonian::new(8, 6., 1., 1, &[0.; 512]).unwrap();
    let states = box_h.spectrum(7, 1e-11, 4).unwrap();
    for (s, k) in states.iter().zip([3., 6., 6., 6., 9., 9., 9.]) {
        assert!((s.energy - PI * PI * k / 72.).abs() < 1e-12);
        assert!(s.residual < 1e-11);
    }
    field.fill(1.);
    field[0] = 0.;
    assert!(Hamiltonian::new(8, 6., 1., 2, &field)
        .unwrap()
        .spectrum(2, 1e-8, 10)
        .is_err());
}

#[test]
fn browser_calls_require_owned_buffers_and_completed_modes() {
    let ptr = alloc(64);
    assert_eq!(spectrum_step(ptr, 64), -1);
    assert_eq!(spectrum_begin(4, 4., 1., 0, 3, 1e-7, 10, ptr, 64), 0);
    assert_eq!(spectrum_state(ptr, 64, 0), -1);
    assert_eq!(spectrum_step(ptr, 64), 1);
    assert_eq!(spectrum_state(ptr, 64, 0), 0);
    assert_eq!(spectrum_state(ptr, 64, 3), -1);
    with_buffer(ptr, 64, |out| {
        assert!((out[0] - 0.125).abs() < 1e-14);
        0
    });
    spectrum_end(ptr);
    assert_eq!(spectrum_step(ptr, 64), -1);
    release(ptr, 64);
    let ptr = alloc(192);
    assert_eq!(chebyshev(4, 4., 1., 0, 0.5, ptr, 192), 0);
    assert_eq!(chebyshev(4, 4., 1., 0, 0.5, ptr, 191), -1);
    release(ptr, 192);
}

use super::adaptive::{adaptive_begin, adaptive_end, adaptive_step};
use crate::fields::{Field, MODEL_SIZE};
use crate::simulation::{Config, Simulation};

fn simulation(field: Field, order: usize) -> Simulation {
    let config = Config {
        n: 4,
        length: 4.,
        mass: 1.,
        dt: 0.125,
        order,
        absorb_width: 0.,
        absorb_strength: 0.,
        hard_wall: false,
    };
    Simulation::new(config, field, vec![0.125; 64], vec![0.; 64], 0.).unwrap()
}

#[test]
fn adaptive_commits_only_successes_and_retains_step_size() {
    let field = Field::new("harmonic", &[], [0.; 3], "").unwrap();
    let mut sim = simulation(field, 4);
    assert!(adaptive(&mut sim, 0, 1e-9, 8).is_err());
    assert!(adaptive(&mut sim, 4, f64::NAN, 8).is_err());
    assert!(adaptive(&mut sim, 4, 1e-9, 1)
        .unwrap_err()
        .contains("budget"));
    assert_eq!(sim.time(), 0.);
    assert_eq!(sim.real(), &[0.125; 64]);
    let result = adaptive(&mut sim, 4, 1e-9, 128).unwrap();
    assert!(result.rejected > 0 && result.peak <= 1e-9 && result.min_step > 0.);
    assert_eq!(sim.time(), 0.5);
    assert_eq!(sim.config().dt, 0.125);
    assert!((norm_sq(sim.real()) + norm_sq(sim.imag()) - 1.).abs() < 1e-12);
    let h = Hamiltonian::new(4, 4., 1., 0, sim.potential()).unwrap();
    let (mut x, mut y) = ([0.125; 64], [0.; 64]);
    h.chebyshev(&mut x, &mut y, 0.5).unwrap();
    for j in 0..64 {
        assert!((x[j] - sim.real()[j]).hypot(y[j] - sim.imag()[j]) < 1e-8);
    }
}

#[test]
fn uneven_drive_check_rejects_an_alias_of_all_regular_substeps() {
    let field = Field::new("custom", &[], [0.; 3], "cos(384*pi*t)").unwrap();
    let mut sim = simulation(field, 2);
    let err = adaptive(&mut sim, 1, 1e-4, 1).unwrap_err();
    assert!(err.contains("under-resolved"), "{err}");
    assert_eq!(sim.time(), 0.);
    let run = adaptive(&mut sim, 1, 1e-4, 1024).unwrap();
    assert!(run.suspect && !run.trials[0].accepted && run.trials[0].uneven > 1e-3);
    assert!(run.trials.iter().any(|t| t.checked > 1e-5));
}

#[test]
fn adaptive_abi_releases_sessions_after_success_or_cancellation() {
    let size = MODEL_SIZE + 128;
    let ptr = alloc(size);
    let start = |attempts| {
        with_buffer(ptr, size, |data| {
            data.fill(0.);
            data[MODEL_SIZE..MODEL_SIZE + 64].fill(0.125);
            0
        });
        adaptive_begin(
            4, 4., 1., 0.125, 2, 0., 0., 0, 0., 4, 1e-7, attempts, ptr, size,
        )
    };
    assert_eq!(start(0), 0);
    assert_eq!(adaptive_step(ptr, size), -2);
    adaptive_end(ptr);
    assert_eq!(adaptive_step(ptr, size), -1);
    assert_eq!(start(8), 0);
    assert_eq!(adaptive_step(ptr, size), 0);
    assert_eq!(adaptive_step(ptr, size), 0);
    assert_eq!(adaptive_step(ptr, size), 1);
    with_buffer(ptr, size, |data| {
        assert_eq!(data[0], 1.);
        assert_eq!(data[MODEL_SIZE], 0.125);
        0
    });
    assert_eq!(adaptive_step(ptr, size), -1);
    release(ptr, size);
}

#[test]
fn action_and_expectation_use_the_same_field() {
    let size = 64;
    let ptr = alloc(5 * size);
    with_buffer(ptr, 5 * size, |data| {
        data[..size].fill(0.1);
        data[2 * size..3 * size].fill(-3.);
        0
    });
    assert_eq!(apply_hamiltonian(4, 3., 1., 0, ptr, 5 * size), 0);
    with_buffer(ptr, 5 * size, |data| {
        assert!((data[3 * size] + 0.3).abs() < 1e-14);
        0
    });
    release(ptr, 5 * size);
    let ptr = alloc(3 * size);
    assert_eq!(hamiltonian_energy(4, 3., 1., 0, ptr, 3 * size), -2);
    with_buffer(ptr, 3 * size, |data| {
        data[..size].fill(0.1);
        data[2 * size..].fill(-3.);
        0
    });
    assert_eq!(hamiltonian_energy(4, 3., 1., 0, ptr, 3 * size), 0);
    with_buffer(ptr, 3 * size, |data| {
        assert!((data[0] + 3.).abs() < 1e-14);
        0
    });
    release(ptr, 3 * size);
}
