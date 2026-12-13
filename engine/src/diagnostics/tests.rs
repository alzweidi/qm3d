use super::*;
use crate::{alloc, release, with_buffer};

const N: usize = 8;
const S: usize = N * N * N;
const L: f64 = N as f64;

fn buffer(data: &mut [f64], run: impl FnOnce(*mut f64, usize) -> i32) -> i32 {
    let count = data.len();
    let ptr = alloc(count);
    assert_eq!(
        with_buffer(ptr, count, |a| {
            a.copy_from_slice(data);
            0
        }),
        0
    );
    let status = run(ptr, count);
    assert_eq!(
        with_buffer(ptr, count, |a| {
            data.copy_from_slice(a);
            0
        }),
        0
    );
    release(ptr, count);
    status
}

#[test]
fn running_wave_has_exact_energy_and_flux() {
    let k = TAU / L;
    let mut data = vec![0.; 5 * S];
    for i in 0..S {
        (data[S + i], data[i]) = (k * i as f64).sin_cos();
    }
    let result = measure(N, L, 2., &data[..S], &data[S..2 * S], None)
        .unwrap()
        .unwrap();
    assert!((result.kinetic - k * k / 4.).abs() < 1e-14);
    assert!((result.momentum[0] - k).abs() < 1e-14);
    assert!(result.sigma_p[0] < 1e-13);
    assert_eq!(
        buffer(&mut data, |p, c| probability_current(N, L, 2., p, c, 0)),
        0
    );
    assert!(data[2 * S..3 * S]
        .iter()
        .all(|j| (j - k / 2.).abs() < 1e-13));
    assert!(data[3 * S..].iter().all(|j| j.abs() < 1e-13));
    data[2 * S..3 * S].fill(-2.);
    assert_eq!(
        buffer(&mut data[..3 * S], |p, c| observables(N, L, 2., p, c)),
        0
    );
    assert_eq!(data[0], S as f64);
    assert!((data[3] - result.kinetic + 2.).abs() < 1e-14);
}

#[test]
fn nyquist_is_even_in_energy_and_odd_in_current() {
    let mut data = vec![0.; 5 * S];
    for (i, x) in data[..S].iter_mut().enumerate() {
        *x = if i % 2 == 0 { 1. } else { -1. };
    }
    let result = measure(N, L, 1., &data[..S], &data[S..2 * S], None)
        .unwrap()
        .unwrap();
    assert_eq!(result.momentum, [0.; 3]);
    assert_eq!(result.sigma_p, [PI, 0., 0.]);
    assert_eq!(result.high_k, 1.);
    assert_eq!(
        buffer(&mut data, |p, c| probability_current(N, L, 1., p, c, 0)),
        0
    );
    assert!(data[2 * S..].iter().all(|&j| j == 0.));
}

#[test]
fn real_orbitals_do_not_flow_through_confined_faces() {
    for boundary in [1, 2] {
        let mut data = vec![0.; 6 * S];
        for i in 0..S {
            if boundary == 2 && i % N == 4 {
                data[5 * S + i] = 1.;
            } else {
                data[i] = (i as f64).cos();
            }
        }
        assert_eq!(
            buffer(&mut data, |p, c| probability_current(
                N, L, 1., p, c, boundary
            )),
            0
        );
        assert!(data[2 * S..5 * S].iter().all(|j| j.abs() < 1e-13));
    }
}

#[test]
fn missing_mass_and_invalid_buffers() {
    let mut data = vec![0.; 2 * S];
    assert_eq!(buffer(&mut data, |p, c| observables(N, L, 1., p, c)), 1);
    data[0] = f64::NAN;
    assert_eq!(buffer(&mut data, |p, c| observables(N, L, 1., p, c)), -3);
    assert!(measure(0, L, 2., &[], &[], None).is_err());
    assert!(current(N, L, 1., &[], &[], &mut []).is_err());
    assert_eq!(observables(128, L, 1., std::ptr::null_mut(), 0), -2);
    assert_eq!(
        probability_current(usize::MAX, L, 1., std::ptr::null_mut(), 0, 2),
        -2
    );
}

#[test]
fn pixel_integral_counts_misses_and_preserves_symmetry() {
    let mut data = vec![0.; 2 * S + 16];
    data[..S].fill(1.);
    assert_eq!(
        buffer(&mut data, |p, c| detector::screen_position(
            N, 2, 0, 1, 1, 4, p, c
        )),
        0
    );
    assert_eq!(&data[2 * S..], &[1. / 128.; 16]);
    assert_eq!(
        buffer(&mut data, |p, c| detector::screen_position(
            N, 2, 0, 2, 1, 4, p, c
        )),
        -3
    );
    assert_eq!(
        buffer(&mut data, |p, c| detector::screen_position(
            N, 2, 0, 1, -2, 4, p, c
        )),
        -2
    );
    data[0] = f64::INFINITY;
    assert_eq!(
        buffer(&mut data, |p, c| detector::screen_position(
            N, 2, 0, 1, -1, 4, p, c
        )),
        -3
    );
    let mut screen = vec![0.; 512];
    assert_eq!(
        buffer(&mut screen, |p, c| detector::screen_diffraction(
            32, 4., 0., 1., p, c
        )),
        0
    );
    assert!(screen.iter().sum::<f64>() < 1.);
    assert!(screen.iter().eq(screen.iter().rev()));
    assert_eq!(
        buffer(&mut screen, |p, c| detector::screen_diffraction(
            32, 0., 0., 1., p, c
        )),
        -2
    );
}

#[test]
fn replaying_batches_preserves_counts_and_rng_state() {
    let mut run = vec![0.; 13];
    run[..4].copy_from_slice(&[0.1, 0.2, 0.5, 0.9]);
    let mut split = run.clone();
    let fire = |data: &mut [f64], state, shots| {
        buffer(data, |p, c| {
            detector::screen_fire(2, 4, state, 0.75, shots, p, c)
        })
    };
    assert_eq!(fire(&mut run, 7, 1000), 0);
    assert_eq!(fire(&mut split, 7, 100), 0);
    let state = split[10] as u32;
    assert_eq!(fire(&mut split, state, 900), 0);
    assert_eq!(run[..11], split[..11]);
    assert_eq!(run[11], run[8] + run[9]);
    run[0] = 1.;
    assert_eq!(fire(&mut run, 7, 1), -3);
    assert_eq!(
        detector::screen_fire(0, usize::MAX, 0, 1., 1, std::ptr::null_mut(), 0),
        -2
    );
}

#[test]
fn opposite_impulses_are_orthogonal_on_a_uniform_wave() {
    let mut wave = vec![0.; 4 * S + 3 + 4 * N];
    wave[..S].fill(1.);
    assert_eq!(
        buffer(&mut wave, |p, c| spin::spin_pulse(
            N, L, 1, false, false, p, c
        )),
        0
    );
    assert_eq!(wave[4 * S], S as f64);
    assert_eq!(wave[4 * S + 1..4 * S + 3], [0., 0.]);
    let cells = wave[4 * S + 3..].to_vec();
    assert!(
        cells
            .as_chunks::<4>()
            .0
            .iter()
            .map(|a| a[2])
            .sum::<f64>()
            .abs()
            < 1e-12
    );
    assert!(
        cells
            .as_chunks::<4>()
            .0
            .iter()
            .map(|a| a[3])
            .sum::<f64>()
            .abs()
            < 1e-12
    );
    wave[4 * S + 3..].fill(0.);
    assert_eq!(buffer(&mut wave, |p, c| spin::spin_layers(N, 1., p, c)), 0);
    assert_eq!(wave[4 * S + 3..], cells);
    assert_eq!(
        buffer(&mut wave[..4 * S], |p, c| spin::spin_project(
            1., 1., 0., 1., 0., p, c
        )),
        0
    );
    assert!((wave[..2 * S].iter().map(|x| x * x).sum::<f64>() - 1.).abs() < 1e-13);
    let result = spin::pulse(N, L, 1, true, &mut wave[..4 * S]).unwrap();
    assert!(result.limit[0] > 0. && result.limit[1] > 0.);
}

#[test]
fn vanishing_pulse_and_invalid_projection_are_rejected() {
    let mut wave = vec![0.; 4 * S + 3 + 4 * N];
    assert_eq!(
        buffer(&mut wave, |p, c| spin::spin_pulse(
            N, L, 1, false, false, p, c
        )),
        -3
    );
    assert_eq!(buffer(&mut wave, |p, c| spin::spin_layers(N, 0., p, c)), -3);
    assert_eq!(
        buffer(&mut wave[..4 * S], |p, c| spin::spin_project(
            1., 1., 0., 1., 0., p, c
        )),
        -2
    );
    assert!(spin::project(1., [0.; 4], &mut []).is_err());
    assert!(spin::pulse(N, L, i32::MIN, false, &mut wave[..4 * S]).is_err());
    assert_eq!(spin::spin_layers(0, L, std::ptr::null_mut(), 0), -2);
    assert_eq!(
        spin::spin_pulse(0, L, 1, false, false, std::ptr::null_mut(), 0),
        -2
    );
}

#[test]
fn precession_and_conditional_bell_pair() {
    use spin_models::*;
    let state = precess(0., 0., PI / 2., PI, 1.);
    assert!((state.vector[2] + 1.).abs() < 1e-15);
    assert!((state.down[1] + 1.).abs() < 1e-15);
    let bell = spin_pair(PI / 4., 0., 1., 0., 1., PI / 2., PI / 2.).unwrap();
    assert!((bell.concurrence - 1.).abs() < 1e-15);
    assert!((bell.correlation - 1.).abs() < 1e-15);
    assert!((bell.purity - 1.).abs() < 1e-15);
    assert!(bell.outcomes[1] < 1e-15 && bell.outcomes[2] < 1e-15);
    let (plus, p, pure) = bell.condition(true).unwrap();
    assert!(pure);
    assert!((p - 0.5).abs() < 1e-15 && (plus.re - 0.5).abs() < 1e-15);
    assert!((bell.condition(false).unwrap().0.re + 0.5).abs() < 1e-15);
    assert!(spin_pair(0., 0., 1., 0., 1., 0., 0.)
        .unwrap()
        .condition(false)
        .is_none());
    assert!(spin_pair(0., 0., 1.1, 0., 1., 0., 0.).is_err());
}

#[test]
fn gaussian_beam_and_ring() {
    use spin_models::*;
    let beam = split_beam(PI / 2., 2., 1., 2., 0.5, 2.).unwrap();
    assert_eq!(beam.centre, 1.5);
    assert!((beam.width * beam.width - 1.25).abs() < 1e-15);
    let [a, b] = beam.density(0.);
    assert!((a - b).abs() < 1e-15);
    assert!(split_beam(0., 1., 1., 0., 1., 0.).is_err());
    let ring = flux_loop(0.5, 2., 1, 0.).unwrap();
    assert_eq!(ring.phase, PI);
    assert_eq!(ring.energy, 1. / 32.);
    assert!(ring.bright < 1e-15);
    assert!(flux_loop(0., 0., 0, 0.).is_err());
}

#[test]
fn spin_trace_entropy_and_postselection() {
    let mut wave = vec![0.; 4 * S];
    wave[..S].fill(1.);
    let pulse = spin::pulse(N, L, 1, false, &mut wave).unwrap();
    let cells = spin::layers(N, 1., &wave).unwrap();
    let spin = spin::Layer {
        up: 0.5,
        down: 0.5,
        re: 0.5,
        im: 0.,
    };
    let result = spin::analyse(&pulse, &cells, 1., spin, PI / 2.).unwrap();
    assert!((result.entropy - 1.).abs() < 1e-15);
    assert!(result.overlap.unwrap() < 1e-15);
    assert!((result.plus - 0.5).abs() < 1e-15 && (result.minus - 0.5).abs() < 1e-15);
    assert!(spin::analyse(&pulse, &[], 1., spin, PI / 2.).is_none());
    assert!(spin::coefficients(spin, false, 1, PI / 2., true).is_none());
    assert_eq!(
        spin::coefficients(spin, false, 1, 0., false),
        Some([0., 0., 1., 0.])
    );
    let coeff = spin::coefficients(spin, true, 1, PI / 2., true).unwrap();
    spin::project(1., coeff, &mut wave).unwrap();
    for (z, row) in result.profile.iter().enumerate() {
        let density = wave[z * N * N..(z + 1) * N * N]
            .iter()
            .map(|x| x * x)
            .sum::<f64>();
        assert!((density - row[0] / result.plus).abs() < 1e-15);
    }
    let down = spin::Layer {
        up: 0.,
        down: 1.,
        re: 0.,
        im: 0.,
    };
    assert_eq!(spin::coefficients(down, true, 1, 0., false).unwrap()[2], 1.);
}

#[test]
fn slit_probe_includes_no_hidden_renormalisation() {
    use crate::fields::{Field, MODEL_SIZE};
    let field = Field::new("doubleSlit", &[], [0.; 3], "").unwrap();
    let coord: Vec<_> = (0..8).map(|i| i as f64 * 0.5 - 1.75).collect();
    let mut data = vec![0.; MODEL_SIZE + N + 2 * S];
    data[MODEL_SIZE..MODEL_SIZE + N].copy_from_slice(&coord);
    data[MODEL_SIZE + N..MODEL_SIZE + N + S].fill(1.);
    let result = detector::slits(&coord, &field, &[1.; S], &[0.; S]).unwrap();
    assert_eq!(
        (result.beyond, result.inside, result.screen),
        (24., 8., Some(0.75))
    );
    assert_eq!(result.values.unwrap(), vec![4.; 8]);
    assert!(detector::slits(&coord, &field, &[], &[]).is_err());
    let measure = |data: &mut [f64]| buffer(data, |p, c| detector::slit_measure(N, p, c));
    assert_eq!(measure(&mut data), -4);
    data[0] = -1.;
    assert_eq!(measure(&mut data), -3);
    assert_eq!(detector::slit_measure(0, std::ptr::null_mut(), 0), -2);
    // locate the slit model independently of the preset order
    data[4..10].copy_from_slice(&[0., 3., 30., 1., 1., 2.]);
    for i in 1..32 {
        data[0] = i as f64;
        if measure(&mut data) == 0 {
            assert_eq!(data[..3], [24., 8., 0.75]);
            data[..4].copy_from_slice(&[i as f64, 1.5, 0., 0.]);
            data[4..10].copy_from_slice(&[0., 3., 30., 1., 1., 2.]);
            assert_eq!(measure(&mut data), 1);
            return;
        }
    }
    panic!("no packed slit model");
}
