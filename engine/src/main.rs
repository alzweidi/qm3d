#[cfg(target_arch = "wasm32")]
fn main() {}

#[cfg(not(target_arch = "wasm32"))]
fn main() {
    if let Err(error) = cli::run() {
        eprintln!("qm3d-cli: {error}");
        std::process::exit(2);
    }
}

#[cfg(not(target_arch = "wasm32"))]
mod cli {
    use qm3d::{
        fields::Field,
        initial::{self, Packet},
        methods::Hamiltonian,
        simulation::{Config, Simulation},
    };
    use serde::{Deserialize, Serialize};
    use serde_json::{json, Value};
    use std::{
        fmt,
        io::{self, Read, Write},
        time::Instant,
    };

    #[derive(Deserialize)]
    #[serde(default, deny_unknown_fields, rename_all = "camelCase")]
    struct Model {
        id: String,
        #[serde(deserialize_with = "read_params")]
        params: Vec<(String, Value)>,
        centre: [f64; 3],
        source: String,
        hard_wall: bool,
    }

    // keep repeated keys so Field::new can reject conflicting parameters.
    fn read_params<'de, D: serde::Deserializer<'de>>(
        deserializer: D,
    ) -> Result<Vec<(String, Value)>, D::Error> {
        struct Params;
        impl<'de> serde::de::Visitor<'de> for Params {
            type Value = Vec<(String, Value)>;

            fn expecting(&self, fmt: &mut fmt::Formatter<'_>) -> fmt::Result {
                fmt.write_str("a potential parameter object")
            }

            fn visit_map<A: serde::de::MapAccess<'de>>(
                self,
                mut map: A,
            ) -> Result<Self::Value, A::Error> {
                let mut params = Vec::new();
                while let Some(entry) = map.next_entry()? {
                    params.push(entry);
                }
                Ok(params)
            }
        }
        deserializer.deserialize_map(Params)
    }

    impl Default for Model {
        fn default() -> Self {
            Self {
                id: "free".into(),
                params: Vec::new(),
                centre: [0.; 3],
                source: String::new(),
                hard_wall: false,
            }
        }
    }

    impl Model {
        fn field(&self) -> Result<Field, String> {
            let mut params = Vec::new();
            for (key, value) in &self.params {
                let choices: &[&str] = match key.as_str() {
                    "axis" => &["x", "y", "z"],
                    "axes" => &["", "x", "y", "xy", "z", "xz", "yz", "xyz"],
                    "openings" => &["closed", "negative", "positive", "both"],
                    _ => &[],
                };
                let x = if choices.is_empty() {
                    value.as_f64()
                } else {
                    choices
                        .iter()
                        .position(|&s| Some(s) == value.as_str())
                        .map(|i| i as f64)
                }
                .ok_or_else(|| format!("invalid {key}"))?;
                params.push((key.as_str(), x));
            }
            if self.id == "custom" && self.centre != [0.; 3] {
                return Err("custom expressions use box coordinates".into());
            }
            Field::new(&self.id, &params, self.centre, &self.source)
        }
        fn boundary(&self) -> usize {
            if !self.hard_wall {
                0
            } else if self.id == "free" {
                1
            } else {
                2
            }
        }
    }

    #[derive(Serialize, Deserialize)]
    #[serde(deny_unknown_fields)]
    struct Wave {
        real: Vec<f64>,
        imaginary: Vec<f64>,
    }

    #[derive(Deserialize)]
    #[serde(tag = "kind", rename_all = "camelCase", deny_unknown_fields)]
    enum Initial {
        Gaussian {},
        Trefoil {},
        Vortex {},
        Linked {},
        Orbital {},
        Collision {},
        Oscillator {
            numbers: [usize; 3],
        },
        Packet {
            centre: [f64; 3],
            widths: [f64; 3],
            k: [f64; 3],
            #[serde(default)]
            phase: f64,
        },
    }

    #[derive(Deserialize, PartialEq)]
    #[serde(rename_all = "camelCase")]
    enum Method {
        Split,
        Chebyshev,
        Spectrum,
        Adaptive,
    }

    // an omitted state selects the example, but a null checkpoint must not restart it.
    fn supplied<'de, T: Deserialize<'de>, D: serde::Deserializer<'de>>(
        input: D,
    ) -> Result<Option<T>, D::Error> {
        T::deserialize(input).map(Some)
    }

    #[derive(Deserialize)]
    #[serde(default, deny_unknown_fields, rename_all = "camelCase")]
    struct Job {
        n: usize,
        length: f64,
        mass: f64,
        dt: f64,
        time: f64,
        steps: usize,
        order: usize,
        width: f64,
        strength: f64,
        model: Model,
        #[serde(deserialize_with = "supplied")]
        initial: Option<Initial>,
        #[serde(deserialize_with = "supplied")]
        wave: Option<Wave>,
        incident: bool,
        include_wave: bool,
        timing: bool,
        method: Method,
        tolerance: Option<f64>,
        count: Option<usize>,
        max_iterations: Option<usize>,
        max_attempts: Option<usize>,
    }

    impl Default for Job {
        fn default() -> Self {
            Self {
                n: 32,
                length: 12.,
                mass: 1.,
                dt: 0.003,
                time: 0.,
                steps: 1,
                order: 2,
                width: 0.,
                strength: 0.,
                model: Model::default(),
                initial: None,
                wave: None,
                incident: false,
                include_wave: false,
                timing: false,
                method: Method::Split,
                tolerance: None,
                count: None,
                max_iterations: None,
                max_attempts: None,
            }
        }
    }

    #[derive(Serialize)]
    struct Report {
        time: f64,
        #[serde(skip_serializing_if = "Option::is_none")]
        observables: Option<Value>,
        #[serde(skip_serializing_if = "Option::is_none")]
        wave: Option<Wave>,
        #[serde(skip_serializing_if = "Option::is_none")]
        timing: Option<Value>,
        #[serde(skip_serializing_if = "Option::is_none")]
        spectrum: Option<Vec<Mode>>,
        #[serde(skip_serializing_if = "Option::is_none")]
        adaptive: Option<Value>,
    }

    #[derive(Serialize)]
    struct Mode {
        energy: f64,
        residual: f64,
        converged: bool,
        #[serde(skip_serializing_if = "Option::is_none")]
        values: Option<Vec<f64>>,
    }

    fn milliseconds(start: Instant) -> f64 {
        start.elapsed().as_secs_f64() * 1000.
    }

    impl Job {
        fn config(&self, field: &Field) -> Result<Config, String> {
            if !(2..=128).contains(&self.n)
                || !self.n.is_power_of_two()
                || self.length <= 0.
                || self.mass <= 0.
                || self.dt == 0.
            {
                return Err(
                    "use a power of two from 2 to 128, positive length and mass, and nonzero dt"
                        .into(),
                );
            }
            if matches!(self.method, Method::Chebyshev | Method::Spectrum)
                && (field.dynamic() || self.width > 0. || self.order != 2)
            {
                return Err("chebyshev and spectrum need a static, closed system without split-order settings".into());
            }
            if self.method == Method::Spectrum
                && (self.initial.is_some() || self.wave.is_some() || self.incident)
                || self.method != Method::Spectrum
                    && (self.count.is_some() || self.max_iterations.is_some())
                || self.method != Method::Adaptive && self.max_attempts.is_some()
                || !matches!(self.method, Method::Adaptive | Method::Spectrum)
                    && self.tolerance.is_some()
            {
                return Err("these controls do not apply to the selected method".into());
            }
            let config = Config {
                n: self.n,
                length: self.length,
                dt: self.dt,
                mass: self.mass,
                order: self.order,
                absorb_width: self.width,
                absorb_strength: self.strength,
                hard_wall: self.model.hard_wall,
            };
            config.validate(field)?;
            Ok(config)
        }

        fn prepare(&mut self, field: &Field, coord: &[f64]) -> Result<Wave, String> {
            if let Some(wave) = self.wave.take() {
                if self.initial.is_some() || self.incident {
                    return Err("use either a saved wave or a fresh initial state".into());
                }
                return Ok(wave);
            }
            let (mut a, mut b) = (vec![0.; self.n.pow(3)], vec![0.; self.n.pow(3)]);
            match self.initial.take().unwrap_or(Initial::Gaussian {}) {
                Initial::Oscillator { numbers } => {
                    initial::oscillator(&mut a, &mut b, coord, self.mass, field, numbers)?;
                }
                Initial::Packet {
                    centre,
                    widths,
                    k,
                    phase,
                } => {
                    let packet = Packet {
                        centre,
                        widths,
                        k,
                        phase,
                        amplitude: 1.,
                    };
                    let mut mask = None;
                    if self.model.boundary() == 2 {
                        let mut cells = vec![0.; a.len()];
                        field.hard_mask(coord, &mut cells)?;
                        mask = Some(cells);
                    }
                    if !packet.inject(&mut a, &mut b, coord, self.length, mask.as_deref())? {
                        return Err("empty packet on this grid".into());
                    }
                }
                state => {
                    let name = match state {
                        Initial::Gaussian {} => "gaussian",
                        Initial::Trefoil {} => "trefoil",
                        Initial::Vortex {} => "vortex",
                        Initial::Linked {} => "linked",
                        Initial::Orbital {} => "orbital",
                        Initial::Collision {} => "collision",
                        _ => unreachable!(),
                    };
                    initial::seed(name, &mut a, &mut b, coord, self.length)?;
                }
            }
            if self.incident {
                initial::confine_incident(&mut a, &mut b, coord, self.length, field)?;
            }
            Ok(Wave {
                real: a,
                imaginary: b,
            })
        }

        fn hamiltonian(&self, grid: &[f64]) -> Result<Hamiltonian, String> {
            Ok(Hamiltonian::new(
                self.n,
                self.length,
                self.mass,
                self.model.boundary(),
                grid,
            )?)
        }

        fn spectrum(&self, field: &Field, coord: &[f64], start: Instant) -> Result<Report, String> {
            let mut grid = vec![0.; self.n.pow(3)];
            if self.model.hard_wall {
                field.hard_mask(coord, &mut grid)?;
            } else {
                field.sample(coord, self.mass, self.time, &mut grid)?;
            }
            let h = self.hamiltonian(&grid)?;
            let tolerance = self.tolerance.unwrap_or(1e-8);
            let setup = milliseconds(start);
            let solve = Instant::now();
            let states = h.spectrum(
                self.count.unwrap_or(3),
                tolerance,
                self.max_iterations.unwrap_or(150),
            )?;
            let advance = milliseconds(solve);
            let modes = states
                .into_iter()
                .map(|state| Mode {
                    energy: state.energy,
                    residual: state.residual,
                    converged: state.residual <= tolerance,
                    values: self.include_wave.then_some(state.values),
                })
                .collect();
            Ok(Report {
                time: self.time,
                observables: None,
                wave: None,
                adaptive: None,
                spectrum: Some(modes),
                timing: self
                    .timing
                    .then(|| json!({"setupMs":setup,"advanceMs":advance})),
            })
        }

        fn diagnostics(sim: &Simulation) -> Result<Value, String> {
            let Some(m) = sim.measure()? else {
                return Err("empty wave at the measurement time".into());
            };
            Ok(
                json!({"probability":m.probability,"energy":m.energy,"kinetic":m.kinetic,"potential":m.potential,
            "position":m.position,"momentum":m.momentum,"sigmaX":m.sigma_x,"sigmaP":m.sigma_p,"highK":m.high_k}),
            )
        }

        fn execute(mut self) -> Result<Report, String> {
            let start = Instant::now();
            let field = self.model.field()?;
            let config = self.config(&field)?;
            let dx = self.length / self.n as f64;
            let coord: Vec<_> = (0..self.n)
                .map(|j| (-self.length / 2. + dx / 2.) + j as f64 * dx)
                .collect();
            if self.method == Method::Spectrum {
                return self.spectrum(&field, &coord, start);
            }
            let wave = self.prepare(&field, &coord)?;
            let mut sim = Simulation::new(config, field, wave.real, wave.imaginary, self.time)?;
            let setup = milliseconds(start);
            let evolve = Instant::now();
            let mut adaptive = None;
            match self.method {
                Method::Chebyshev if self.steps > 0 => {
                    let duration = self.dt * self.steps as f64;
                    let end = self.time + duration;
                    if !end.is_finite() || end == self.time {
                        return Err("time step outside representable range".into());
                    }
                    let (mut a, mut b) = (sim.real().to_vec(), sim.imag().to_vec());
                    self.hamiltonian(sim.potential())?
                        .chebyshev(&mut a, &mut b, duration)?;
                    sim.reset(&a, &b, end)?;
                }
                Method::Adaptive => {
                    let stats = qm3d::methods::adaptive(
                        &mut sim,
                        self.steps,
                        self.tolerance.unwrap_or(1e-7),
                        self.max_attempts.unwrap_or(10000),
                    )?;
                    adaptive = Some(
                        json!({"attempts":stats.trials.len(),"rejected":stats.rejected,
                    "peak":stats.peak,"suspect":stats.suspect,"minStep":stats.min_step,"maxStep":stats.max_step}),
                    );
                }
                _ => sim.advance(self.steps)?,
            }
            let advance = milliseconds(evolve);
            let diagnose = Instant::now();
            let observables = Self::diagnostics(&sim)?;
            let elapsed = milliseconds(diagnose);
            Ok(Report {
                time: sim.time(),
                observables: Some(observables),
                spectrum: None,
                adaptive,
                wave: self.include_wave.then(|| Wave {
                    real: sim.real().to_vec(),
                    imaginary: sim.imag().to_vec(),
                }),
                timing: self
                    .timing
                    .then(|| json!({"setupMs":setup,"advanceMs":advance,"diagnosticsMs":elapsed})),
            })
        }
    }

    fn process(bytes: &[u8], mut output: impl Write) -> Result<(), String> {
        let batch = bytes.iter().find(|b| !b.is_ascii_whitespace()) == Some(&b'[');
        if batch {
            let jobs: Vec<Job> = serde_json::from_slice(bytes).map_err(|e| e.to_string())?;
            let results = jobs
                .into_iter()
                .enumerate()
                .map(|(i, job)| job.execute().map_err(|e| format!("job {}: {e}", i + 1)))
                .collect::<Result<Vec<_>, _>>()?;
            serde_json::to_writer(&mut output, &results)
        } else {
            let job: Job = serde_json::from_slice(bytes).map_err(|e| e.to_string())?;
            let report = job.execute()?;
            serde_json::to_writer(&mut output, &report)
        }
        .map_err(|e| e.to_string())?;
        writeln!(output).map_err(|e| e.to_string())
    }

    pub fn run() -> Result<(), String> {
        run_with(
            std::env::args_os().skip(1),
            io::stdin().lock(),
            io::BufWriter::new(io::stdout().lock()),
        )
    }

    fn run_with(
        mut args: impl Iterator<Item = std::ffi::OsString>,
        mut input: impl Read,
        mut out: impl Write,
    ) -> Result<(), String> {
        let file = args.next();
        if args.next().is_some() {
            return Err("usage: qm3d-cli [experiment.json | -]".into());
        }
        let bytes = match file {
            Some(path) if path == "--help" || path == "-h" => {
                return writeln!(out,"qm3d-cli [experiment.json | -]\nreads one JSON job or an array from a file or stdin. see engine/README.md").map_err(|e|e.to_string());
            }
            Some(path) if path != "-" => std::fs::read(path).map_err(|e| e.to_string())?,
            _ => {
                let mut bytes = vec![];
                input.read_to_end(&mut bytes).map_err(|e| e.to_string())?;
                bytes
            }
        };
        process(&bytes, &mut out)?;
        out.flush().map_err(|e| e.to_string())
    }

    #[cfg(test)]
    mod tests {
        use super::*;
        fn cli(input: Value) -> Result<Value, String> {
            let mut out = Vec::new();
            process(&serde_json::to_vec(&input).unwrap(), &mut out)?;
            Ok(serde_json::from_slice(&out).unwrap())
        }

        #[test]
        fn arguments_and_files() {
            let command = |args: &[&str]| {
                let mut out = Vec::new();
                run_with(
                    args.iter().map(std::ffi::OsString::from),
                    br#"{"n":4,"steps":0}"#.as_slice(),
                    &mut out,
                )?;
                Ok::<String, String>(String::from_utf8(out).unwrap())
            };
            assert!(command(&["--help"]).unwrap().contains("qm3d-cli"));
            assert!(command(&["one", "two"]).is_err());
            assert!(command(&["missing.json"]).is_err());
            assert_eq!(command(&[]).unwrap(), command(&["-"]).unwrap());
            let sample = command(&["examples/batch.json"]).unwrap();
            let reports: Value = serde_json::from_str(&sample).unwrap();
            assert_eq!(reports[2]["spectrum"].as_array().unwrap().len(), 4);
            for kind in ["vortex", "linked", "collision", "trefoil", "orbital"] {
                let output = cli(json!({"n":8,"initial":{"kind":kind},"steps":0})).unwrap();
                assert!(
                    (output["observables"]["probability"].as_f64().unwrap() - 1.).abs() < 1e-12
                );
            }
        }

        #[test]
        fn resume_exactly() {
            let field = json!({"id":"custom","source":"x^2*cos(10*t)"});
            let mut job = json!({"n":8,"model":field,"time":0.2,"steps":4,"includeWave":true});
            let whole = cli(job.clone()).unwrap();
            job["steps"] = json!(2);
            let first = cli(job.clone()).unwrap();
            job["time"] = first["time"].clone();
            job["wave"] = first["wave"].clone();
            assert_eq!(cli(job).unwrap(), whole);
        }

        #[test]
        fn batch() {
            let reports=cli(json!([
            {"n":8,"initial":{"kind":"oscillator","numbers":[1,0,0]},"model":{"id":"harmonic"},"order":4,"timing":true},
            {"n":8,"method":"chebyshev","model":{"id":"lattice","params":{"axes":"xz"}}},
            {"n":8,"method":"adaptive","model":{"id":"free","hardWall":true}},
            {"n":8,"length":8,"method":"spectrum","model":{"id":"free","hardWall":true},"count":1,"includeWave":true,"timing":true},
            {"n":8,"length":8,"method":"spectrum","count":1},
            {"n":8,"initial":{"kind":"packet","centre":[-3,0,0],"widths":[0.5,1,1],"k":[2,0,0]},"incident":true,
             "model":{"id":"doubleSlit","hardWall":true,"params":{"axis":"x","width":2,"openings":"positive","slitWidth":1.5}}}
        ])).unwrap();
            for i in [0, 1, 2, 5] {
                assert!(
                    (reports[i]["observables"]["probability"].as_f64().unwrap() - 1.).abs() < 1e-10
                );
            }
            assert_eq!(reports[3]["spectrum"][0]["converged"], true);
            let energy = reports[3]["spectrum"][0]["energy"].as_f64().unwrap();
            assert!((energy - 1.5 * (std::f64::consts::PI / 8.).powi(2)).abs() < 1e-10);
        }

        #[test]
        fn rejects_duplicate_parameters() {
            let input = br#"{"n":4,"model":{"id":"constant","params":{"offset":1.5,"offset":8}}}"#;
            assert!(process(input, Vec::new()).unwrap_err().contains("offset"));
        }

        #[test]
        fn rejects_mistakes() {
            for job in [
                json!({"n":3}),
                json!({"n":4,"wave":null}),
                json!({"n":4,"initial":null}),
                json!({"step":4}),
                json!({"width":0.25}),
                json!({"n":8,"method":"chebyshev","time":1e20,"dt":0.01,"steps":1}),
                json!({"count":1}),
                json!({"model":{"id":"force","params":{"axis":"w"}}}),
                json!({"model":{"id":"custom","source":"t","centre":[1,2,3]}}),
                json!({"model":{"id":"custom","source":"t"},"method":"chebyshev"}),
                json!({"wave":{"real":[],"imaginary":[]},"initial":{"kind":"gaussian"}}),
                json!([{"n":8,"model":{"id":"custom","source":"1/0"}}]),
                json!({"n":8,"initial":{"kind":"packet","centre":[50,0,0],"widths":[0.01,1,1],"k":[0,0,0]}}),
            ] {
                assert!(cli(job.clone()).is_err(), "{job}");
            }
        }
    }
}
