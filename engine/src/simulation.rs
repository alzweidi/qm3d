//! double-precision, cell-centred evolution with ħ = 1. all times are absolute.
use crate::{confined, diagnostics, fields::Field, methods::Hamiltonian, periodic::Plan};
use std::f64::consts::TAU;

#[derive(Debug, Clone, Copy)]
pub struct Config {
    pub n: usize,
    pub length: f64,
    pub dt: f64,
    pub mass: f64,
    pub order: usize,
    pub absorb_width: f64,
    pub absorb_strength: f64,
    pub hard_wall: bool,
}

impl Config {
    pub fn validate(self, field: &Field) -> Result<(), String> {
        if !(2..=128).contains(&self.n)
            || !self.n.is_power_of_two()
            || !(self.length > 0. && self.mass > 0.)
            || self.dt == 0.
            || self.absorb_strength < 0.
            || self.absorb_width < 0.
            || ![
                self.length,
                self.mass,
                self.dt,
                self.absorb_width,
                self.absorb_strength,
            ]
            .iter()
            .all(|v| v.is_finite())
        {
            return Err("invalid grid, length, time step, mass or absorber".into());
        }
        if (self.absorb_width != 0. || self.absorb_strength != 0.)
            && (!self.absorbing()
                || self.n < 4
                || self.absorb_width > 0.5
                || self.absorb_width * self.n as f64 <= 0.5)
        {
            return Err("the absorbing layer needs positive strength and at least one cell centre within its width".into());
        }
        if self.absorbing() && self.dt < 0. {
            return Err("backward evolution would amplify the absorbing layer".into());
        }
        match self.order {
            2 => Ok(()),
            4 if !(field.dynamic() || self.hard_wall || self.absorbing()) => Ok(()),
            _ => Err("choose second order, or fourth order for static periodic fields".into()),
        }
    }
    fn absorbing(self) -> bool {
        self.absorb_width > 0. && self.absorb_strength > 0.
    }
    fn decay(self) -> Vec<f64> {
        let n = self.n;
        if !self.absorbing() {
            return vec![];
        }
        let width = self.absorb_width * n as f64;
        let ramp: Vec<_> = (0..n)
            .map(|i| {
                let distance = i.min(n - 1 - i) as f64 + 0.5;
                (1. - distance / width).max(0.).powi(4)
            })
            .collect();
        let mut out = Vec::with_capacity(n.pow(3));
        for z in &ramp {
            for y in &ramp {
                for x in &ramp {
                    out.push((-0.5 * self.absorb_strength * (x + (y + z)) * self.dt).exp());
                }
            }
        }
        out
    }
}

#[derive(Clone)]
struct Stage {
    dt: f64,
    kick: Vec<f64>,
    drift: Vec<f64>,
}

impl Stage {
    fn new(config: Config, dt: f64, samples: &[f64], decay: &[f64]) -> Result<Self, String> {
        let Config {
            n, length, mass, ..
        } = config;
        let mut drift = Vec::with_capacity(2 * samples.len());
        // opposite frequencies have identical phases, including the Nyquist mode.
        let half = n / 2;
        let k: Vec<_> = (0..=half)
            .map(|j| (TAU / length * j as f64).powi(2))
            .collect();
        let mut octant = Vec::with_capacity((half + 1).pow(3));
        for z in &k {
            for y in &k {
                for x in &k {
                    let angle = -0.5 * (x + y + z) * dt / mass;
                    if !angle.is_finite() {
                        return Err("invalid kinetic phase".into());
                    }
                    let (s, c) = angle.sin_cos();
                    octant.push([c, s]);
                }
            }
        }
        for z in 0..n {
            for y in 0..n {
                let start = (z.min(n - z) * k.len() + y.min(n - y)) * k.len();
                let row = &octant[start..start + k.len()];
                drift.extend_from_slice(row.as_flattened());
                for pair in row[1..half].iter().rev() {
                    drift.extend_from_slice(pair);
                }
            }
        }
        let mut stage = Self {
            dt,
            drift,
            kick: vec![0.; 2 * samples.len()],
        };
        stage.update(samples, decay)?;
        Ok(stage)
    }
    fn update(&mut self, samples: &[f64], decay: &[f64]) -> Result<(), String> {
        let half = -0.5 * self.dt;
        for (i, (&v, pair)) in samples
            .iter()
            .zip(self.kick.as_chunks_mut::<2>().0)
            .enumerate()
        {
            let angle = half * v;
            if !angle.is_finite() {
                return Err("invalid potential phase".into());
            }
            let (s, c) = angle.sin_cos();
            let d = decay.get(i).copied().unwrap_or(1.);
            *pair = [c * d, s * d];
        }
        Ok(())
    }
}

#[derive(Clone)]
struct Operators {
    decay: Vec<f64>,
    stages: Vec<Stage>,
    boundary: Option<confined::Boundary>,
}

impl Operators {
    fn new(config: Config, samples: &[f64], axis: Option<usize>) -> Result<Self, String> {
        let dx = config.length / config.n as f64;
        let lambda = config.dt / (4. * config.mass * dx * dx);
        if !lambda.is_finite() || axis.is_some_and(|a| !confined::valid_scale(a, lambda)) {
            return Err("invalid grid spacing or time step".into());
        }
        let decay = config.decay();
        let mut stages = vec![];
        if !config.hard_wall {
            let a = if config.order == 4 {
                1. / (2. - 2f64.cbrt())
            } else {
                1.
            };
            stages.push(Stage::new(config, a * config.dt, samples, &decay)?);
            if config.order == 4 {
                stages.push(Stage::new(
                    config,
                    (1. - 2. * a) * config.dt,
                    samples,
                    &decay,
                )?);
            }
        }
        Ok(Self {
            decay,
            stages,
            boundary: axis.map(|a| confined::Boundary::new(config.n, a, lambda, samples)),
        })
    }
}

/// a simulation owns its wave, field samples and factors. no browser or global state is needed.
///
/// a uniform state in a constant potential acquires only a phase.
/// ```
/// use qm3d::{fields::Field, simulation::{Config, Simulation}};
/// # fn main() -> Result<(), String> {
/// let config = Config {
///     n: 8, length: 4., mass: 1., dt: 0.125, order: 2,
///     absorb_width: 0., absorb_strength: 0., hard_wall: false,
/// };
/// let field = Field::new("constant", &[("offset", 2.)], [0.; 3], "")?;
/// let mut sim = Simulation::new(config, field, vec![0.125; 512], vec![0.; 512], 0.)?;
/// sim.advance(4)?;
/// let result = sim.measure()?.unwrap();
/// assert!((result.energy - 2.).abs() < 1e-12);
/// assert!((result.probability - 1.).abs() < 1e-12);
/// assert!((sim.imag()[0] + 0.125 * 1f64.sin()).abs() < 1e-12);
/// # Ok(()) }
/// ```
#[derive(Clone)]
pub struct Simulation {
    config: Config,
    field: Field,
    coord: Vec<f64>,
    potential: Vec<f64>,
    work: Vec<f64>,
    real: Vec<f64>,
    imag: Vec<f64>,
    time: f64,
    axis: Option<usize>,
    plan: Box<Plan>,
    ops: Operators,
}

fn check_wave(
    real: &[f64],
    imag: &[f64],
    time: f64,
    values: &[f64],
    hard: bool,
) -> Result<(), String> {
    if real.len() != values.len() || imag.len() != values.len() || !time.is_finite() {
        return Err("invalid wave size or time".into());
    }
    for i in 0..real.len() {
        if !(real[i] * real[i] + imag[i] * imag[i]).is_finite() {
            return Err("non-finite wave density".into());
        }
        if hard && values[i] != 0. && (real[i] != 0. || imag[i] != 0.) {
            return Err("the new hard wall overlaps the wave. launch a fresh beam".into());
        }
    }
    Ok(())
}

impl Simulation {
    pub fn new(
        config: Config,
        field: Field,
        real: Vec<f64>,
        imag: Vec<f64>,
        time: f64,
    ) -> Result<Self, String> {
        let dynamic = field.dynamic();
        config.validate(&field)?;
        let n = config.n;
        let dx = config.length / n as f64;
        let off = -config.length / 2. + dx / 2.;
        let coord: Vec<_> = (0..n).map(|i| off + i as f64 * dx).collect();
        let mut potential = vec![0.; n.pow(3)];
        let axis = if config.hard_wall {
            Some(field.hard_mask(&coord, &mut potential)?)
        } else {
            field.sample(&coord, config.mass, time, &mut potential)?;
            None
        };
        check_wave(&real, &imag, time, &potential, config.hard_wall)?;
        let work = if dynamic {
            vec![0.; potential.len()]
        } else {
            vec![]
        };
        let ops = Operators::new(config, &potential, axis)?;
        Ok(Self {
            config,
            field,
            coord,
            potential,
            work,
            real,
            imag,
            time,
            axis,
            plan: Box::new(Plan::new(n)),
            ops,
        })
    }
    pub fn config(&self) -> Config {
        self.config
    }
    pub fn field(&self) -> &Field {
        &self.field
    }
    pub fn real(&self) -> &[f64] {
        &self.real
    }
    pub fn imag(&self) -> &[f64] {
        &self.imag
    }
    pub fn time(&self) -> f64 {
        self.time
    }
    /// hard walls return a binary exclusion mask, never a finite barrier.
    pub fn potential(&self) -> &[f64] {
        &self.potential
    }

    /// energy uses the active boundary conditions. momentum statistics describe
    /// the released state when the wave is confined. an empty wave gives None.
    pub fn measure(&self) -> Result<Option<diagnostics::Observables>, String> {
        let Config {
            n, length, mass, ..
        } = self.config;
        let potential = self.axis.is_none().then_some(self.potential());
        let mut result =
            diagnostics::measure(n, length, mass, self.real(), self.imag(), potential)?;
        if let (Some(axis), Some(m)) = (self.axis, &mut result) {
            let boundary = if axis == 3 { 1 } else { 2 };
            let h = Hamiltonian::new(n, length, mass, boundary, self.potential())?;
            m.kinetic = h.energy(self.real(), self.imag())?;
            m.energy = m.kinetic;
        }
        Ok(result)
    }

    pub fn reset(&mut self, real: &[f64], imag: &[f64], time: f64) -> Result<(), String> {
        check_wave(real, imag, time, &self.potential, self.config.hard_wall)?;
        if self.field.dynamic() && self.time != time {
            self.field
                .sample(&self.coord, self.config.mass, time, &mut self.work)?;
            std::mem::swap(&mut self.work, &mut self.potential);
        }
        self.real.copy_from_slice(real);
        self.imag.copy_from_slice(imag);
        self.time = time;
        Ok(())
    }
    fn change(&mut self, config: Config) -> Result<(), String> {
        config.validate(&self.field)?;
        self.ops = Operators::new(config, &self.potential, self.axis)?;
        self.config = config;
        Ok(())
    }
    pub fn set_dt(&mut self, dt: f64) -> Result<(), String> {
        self.change(Config { dt, ..self.config })
    }
    pub fn set_order(&mut self, order: usize) -> Result<(), String> {
        self.change(Config {
            order,
            ..self.config
        })
    }
    pub fn advance(&mut self, steps: usize) -> Result<(), String> {
        let Config { dt, mass, .. } = self.config;
        for _ in 0..steps {
            let end = self.time + dt;
            if !end.is_finite() || end == self.time {
                return Err("time step outside representable range".into());
            }
            if let Some(boundary) = &self.ops.boundary {
                boundary.step(&mut self.real, &mut self.imag, &self.ops.decay);
            } else {
                let stages = &mut self.ops.stages;
                let dynamic = self.field.dynamic();
                if dynamic {
                    // validate the midpoint and the diagnostic endpoint before changing ψ.
                    let midpoint = self.time + dt / 2.;
                    if midpoint == self.time || midpoint == end {
                        return Err("time step outside representable range".into());
                    }
                    self.field
                        .sample(&self.coord, mass, midpoint, &mut self.work)?;
                    stages[0].update(&self.work, &self.ops.decay)?;
                    self.field.sample(&self.coord, mass, end, &mut self.work)?;
                }
                // S₂(a h) S₂((1−2a) h) S₂(a h) reuses the outer factors.
                let mut apply = |stage: &Stage| {
                    self.plan
                        .step(&mut self.real, &mut self.imag, &stage.kick, &stage.drift);
                };
                apply(&stages[0]);
                if let Some(middle) = stages.get(1) {
                    apply(middle);
                    apply(&stages[0]);
                }
            }
            if !self.real.iter().chain(&self.imag).all(|x| x.is_finite()) {
                return Err("non-finite wave after propagation".into());
            }
            if self.field.dynamic() {
                std::mem::swap(&mut self.potential, &mut self.work);
            }
            self.time = end;
        }
        Ok(())
    }
}

mod browser;
#[cfg(test)]
mod tests;
