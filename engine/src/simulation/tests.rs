use super::*;
use crate::{alloc, fields::MODEL_SIZE, release, with_buffer};

const BASE: Config = Config {
    n: 8,
    length: 8.,
    mass: 1.,
    dt: 0.125,
    order: 2,
    absorb_width: 0.,
    absorb_strength: 0.,
    hard_wall: false,
};
fn field(id: &str) -> Field {
    Field::new(id, &[], [0.; 3], "").unwrap()
}
fn wave(config: Config, field: Field) -> Result<Simulation, String> {
    Simulation::new(config, field, vec![1.; 512], vec![0.; 512], 0.)
}

#[test]
fn constant_field_matches_exact_uniform_phase_across_order_changes() {
    let mut sim = wave(BASE, field("constant")).unwrap();
    sim.advance(3).unwrap();
    sim.set_order(4).unwrap();
    sim.advance(1).unwrap();
    assert_eq!(sim.time(), 0.5);
    assert_eq!(sim.config().order, 4);
    assert!(!sim.field().dynamic());
    assert!((sim.real()[0] - 1f64.cos()).abs() < 1e-14);
    assert!((sim.imag()[0] + 1f64.sin()).abs() < 1e-14);
    sim.set_dt(-BASE.dt).unwrap();
    sim.advance(4).unwrap();
    assert!(sim.real().iter().all(|v| (v - 1.).abs() < 1e-14));
    assert!(sim.imag().iter().all(|v| v.abs() < 1e-14));
}

#[test]
fn driven_midpoint_and_rejected_endpoint_keep_last_successful_state() {
    let model = Field::new("custom", &[], [0.; 3], "1/(0.25-t)").unwrap();
    let mut sim = wave(BASE, model).unwrap();
    assert!(sim.advance(2).is_err());
    assert_eq!(sim.time(), 0.125);
    assert_eq!(sim.potential()[0], 8.);
    assert!((sim.real()[0] - (2f64 / 3.).cos()).abs() < 1e-14);
    let before = sim.real().to_vec();
    assert!(sim.reset(&[0.; 512], &[1.; 512], 0.25).is_err());
    assert_eq!(sim.real(), before);
    sim.reset(&[0.; 512], &[1.; 512], 0.).unwrap();
    assert_eq!(sim.potential()[0], 4.);
    assert!(sim.set_order(4).is_err());
    sim.set_dt(0.5).unwrap();
    assert!(sim.advance(1).is_err());
    assert_eq!(sim.imag()[0], 1.);
    assert_eq!(sim.time(), 0.);
}

#[test]
fn driven_steps_require_a_distinct_midpoint() {
    let model = Field::new("custom", &[], [0.; 3], "sin(t)").unwrap();
    let mut sim = wave(Config { dt: 1., ..BASE }, model).unwrap();
    let t = 2_f64.powi(52);
    sim.reset(&[1.; 512], &[0.; 512], t).unwrap();
    assert!(sim.advance(1).unwrap_err().contains("representable"));
    assert_eq!(sim.time(), t);
    assert_eq!(sim.real(), &[1.; 512]);
}

#[test]
fn absorption_cannot_run_backwards_or_through_negative_stages() {
    let mut sim = wave(
        Config {
            absorb_width: 0.25,
            absorb_strength: 3.,
            ..BASE
        },
        field("free"),
    )
    .unwrap();
    assert!(sim.set_dt(-0.1).is_err());
    assert!(sim.set_order(4).is_err());
    sim.advance(2).unwrap();
    let norm: f64 = sim.real().iter().chain(sim.imag()).map(|v| v * v).sum();
    assert!(norm > 0. && norm < 512.);
    assert_eq!(sim.time(), 0.25);
}

#[test]
fn wall_cells_and_nonfinite_values_are_never_imported() {
    let config = Config {
        hard_wall: true,
        ..BASE
    };
    let wall = Field::new(
        "doubleSlit",
        &[("width", 2.), ("openings", 0.)],
        [0.; 3],
        "",
    )
    .unwrap();
    assert!(wave(config, wall.clone()).is_err());
    let mut sim = Simulation::new(config, wall, vec![0.; 512], vec![0.; 512], 0.).unwrap();
    assert!(sim.set_dt(1e200).is_err());
    assert_eq!(sim.config().dt, BASE.dt);
    assert!(wave(
        Config {
            dt: 1e308,
            ..config
        },
        field("free")
    )
    .is_err());
    let mut pulse = [0.; 512];
    pulse[1] = 1.;
    sim.reset(&pulse, &[0.; 512], 0.).unwrap();
    sim.advance(5).unwrap();
    for i in 0..512 {
        if i % 8 >= 3 {
            assert_eq!((sim.real()[i], sim.imag()[i]), (0., 0.));
        }
    }
    pulse[0] = f64::NAN;
    assert!(sim.reset(&pulse, &[0.; 512], 0.).is_err());
    pulse[0] = f64::MAX;
    assert!(sim.reset(&pulse, &[0.; 512], 0.).is_err());
    assert!(sim.reset(&[], &[], 0.).is_err());
    assert_eq!(sim.time(), 0.625);
    assert!(wave(Config { n: 7, ..BASE }, field("free")).is_err());
    let mut sim = wave(BASE, field("free")).unwrap();
    assert!(sim.set_dt(0.).is_err());
    sim.reset(&[1.; 512], &[0.; 512], 1e20).unwrap();
    assert!(sim.advance(1).is_err());
}

#[test]
fn batch_cache_respects_wave_edits_parameters_and_buffer_lifetimes() {
    use super::browser::evolve;
    let h = MODEL_SIZE + 8;
    let count = h + 3 * 8;
    let ptr = alloc(count);
    assert_eq!(evolve(3, 1, ptr, count), -2);
    assert_eq!(evolve(2, 0, ptr, count), -2);
    for dt in [0.1, 0.1, 0.2, 0.3, 0.1] {
        with_buffer(ptr, count, |data| {
            data[..MODEL_SIZE].fill(0.);
            data[MODEL_SIZE..h].copy_from_slice(&[2., dt, 1., 2., 0., 0., 0., 0.]);
            data[h..h + 8].fill(dt);
            0
        });
        assert_eq!(evolve(2, 3, ptr, count), 0);
        with_buffer(ptr, count, |data| {
            assert_eq!(data[h - 1], dt * 3.);
            assert_eq!(data[h], dt);
            assert_eq!(data[h + 16], 0.);
            data[MODEL_SIZE + 3] = 3.;
            0
        });
        assert_eq!(evolve(2, 1, ptr, count), -3);
    }
    release(ptr, count);
    assert_eq!(evolve(2, 1, ptr, count), -1);
}

#[test]
fn doubled_lines_resolve_the_highest_sine_mode_at_128_cells() {
    let plan = Plan::new(256);
    let mut values = [(0., 0.); 256];
    for j in 0..256 {
        values[plan.reversed[j]] = (if j % 2 == 0 { 1. } else { -1. }, 0.);
    }
    plan.butterflies::<256>(&mut values);
    assert_eq!(values[128], (256., 0.));
    assert_eq!(values.iter().filter(|x| x.0 != 0.).count(), 1);
}

#[test]
fn reject_unresolved_absorbers_and_non_extruded_walls() {
    for (absorb_width, absorb_strength) in [(0., 4.), (0.01, 8.), (0.25, 0.), (0.6, 3.)] {
        assert!(Config {
            absorb_width,
            absorb_strength,
            ..BASE
        }
        .validate(&field("free"))
        .is_err());
    }
    let mut mask = vec![0.; 512];
    mask[0] = 1.;
    for axis in 0..3 {
        let wall = Field::sampled(mask.clone(), Some(axis));
        assert!(wall.hard_mask(&[0.; 8], &mut [0.; 512]).is_err());
    }
}

#[test]
fn hard_box_uses_sine_energy_for_a_confined_eigenstate() {
    let config = Config {
        hard_wall: true,
        ..BASE
    };
    let mut sim = wave(config, field("free")).unwrap();
    let ground: Vec<_> = (0..512)
        .map(|i| {
            [1, 8, 64]
                .into_iter()
                .map(|d| (std::f64::consts::PI * (f64::from(i / d % 8) + 0.5) / 8.).sin())
                .product()
        })
        .collect();
    sim.reset(&ground, &[0.; 512], 0.).unwrap();
    sim.advance(4).unwrap();
    let m = sim.measure().unwrap().unwrap();
    let expected = 1.5 * (std::f64::consts::PI / 8.).powi(2);
    assert!((m.energy - expected).abs() < 1e-12);
    assert_eq!(m.energy, m.kinetic);
    sim.reset(&[0.; 512], &[0.; 512], 0.).unwrap();
    assert!(sim.measure().unwrap().is_none());
}
