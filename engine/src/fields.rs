//! real scalar potentials in cell-centred world coordinates.

#[path = "expression.rs"]
mod expression;
use expression::Expression;
use std::f64::consts::PI;

pub const MODEL_SIZE: usize = 266;
type Parameter = (&'static str, f64, f64, f64);

// key, default, minimum, maximum, in the ABI order used by potentialModels.
// axis is 0..2, axes use one bit per direction, openings use negative=1 and positive=2.
const MODELS: &[(&str, &[Parameter])] = &[
    ("free", &[]),
    ("step", &[("axis", 0., 0., 2.), ("height", 4., -20., 20.)]),
    (
        "barrier",
        &[
            ("axis", 0., 0., 2.),
            ("height", 4., 0., 30.),
            ("width", 1., 0.6, 4.),
        ],
    ),
    (
        "box",
        &[
            ("depth", 6., 0., 20.),
            ("widthX", 4., 0.6, 10.),
            ("widthY", 4., 0.6, 10.),
            ("widthZ", 4., 0.6, 10.),
        ],
    ),
    (
        "sphere",
        &[("depth", 8., 0., 20.), ("radius", 2.5, 0.5, 6.)],
    ),
    (
        "harmonic",
        &[
            ("omegaX", 1., 0., 3.),
            ("omegaY", 1., 0., 3.),
            ("omegaZ", 1., 0., 3.),
        ],
    ),
    (
        "doubleWell",
        &[
            ("axis", 0., 0., 2.),
            ("height", 1., 0., 5.),
            ("separation", 4., 2., 7.),
            ("omega", 1., 0., 3.),
        ],
    ),
    (
        "gaussian",
        &[("amplitude", 5., -20., 20.), ("sigma", 1., 0.25, 4.)],
    ),
    (
        "coulomb",
        &[("coupling", 2., -10., 10.), ("softening", 0.5, 0.1, 2.)],
    ),
    (
        "lattice",
        &[
            ("axes", 7., 1., 7.),
            ("depth", 3., 0., 20.),
            ("period", 2., 1., 6.),
        ],
    ),
    ("force", &[("axis", 0., 0., 2.), ("force", 1., -5., 5.)]),
    (
        "doubleSlit",
        &[
            ("axis", 0., 0., 2.),
            ("openings", 3., 0., 3.),
            ("height", 30., 0., 30.),
            ("width", 1., 0.6, 4.),
            ("slitWidth", 1., 0.6, 2.5),
            ("gap", 2., 0.6, 4.),
        ],
    ),
    (
        "morse",
        &[
            ("depth", 4., 0., 10.),
            ("radius", 1.5, 0.5, 2.),
            ("alpha", 0.8, 0.2, 1.2),
        ],
    ),
    (
        "ring",
        &[
            ("axis", 2., 0., 2.),
            ("radius", 2., 0.5, 5.),
            ("omegaR", 1., 0., 3.),
            ("omegaZ", 1., 0., 3.),
        ],
    ),
    (
        "yukawa",
        &[
            ("coupling", 2., -10., 10.),
            ("softening", 0.5, 0.1, 2.),
            ("kappa", 1., 0., 4.),
        ],
    ),
    (
        "doubleBarrier",
        &[
            ("axis", 0., 0., 2.),
            ("height", 5., 0., 30.),
            ("width", 0.8, 0.6, 4.),
            ("gap", 2., 0.6, 5.),
        ],
    ),
    ("constant", &[("offset", 2., -20., 20.)]),
    ("custom", &[]),
];

#[derive(Clone, Debug)]
pub struct Field {
    id: &'static str,
    values: [f64; 6],
    centre: [f64; 3],
    expr: Option<Expression>,
    samples: Option<(Vec<f64>, Option<usize>)>,
}

fn grid(coord: &[f64], out: &[f64]) -> Result<(), String> {
    if coord.is_empty()
        || coord.len().checked_pow(3) != Some(out.len())
        || !coord.iter().all(|x| x.is_finite())
    {
        return Err("expected finite coordinates and one value per grid cell".into());
    }
    Ok(())
}

#[inline]
fn sq(x: f64) -> f64 {
    x * x
}

fn fill(out: &mut [f64], coord: &[f64], centre: [f64; 3], f: impl Fn(f64, f64, f64) -> f64) {
    let n = coord.len();
    for (i, row) in out.chunks_exact_mut(n).enumerate() {
        let (y, z) = (coord[i % n] - centre[1], coord[i / n] - centre[2]);
        for (v, &x) in row.iter_mut().zip(coord) {
            *v = f(x - centre[0], y, z);
        }
    }
}

impl Field {
    pub fn new(
        id: &str,
        params: &[(&str, f64)],
        centre: [f64; 3],
        source: &str,
    ) -> Result<Self, String> {
        let &(id, spec) = MODELS
            .iter()
            .find(|m| m.0 == id)
            .ok_or_else(|| format!("unknown potential {id}"))?;
        if !centre.iter().all(|v| v.is_finite()) {
            return Err("expected a finite centre".into());
        }
        if id != "custom" && !source.is_empty() {
            return Err("only custom potentials accept a source".into());
        }
        let mut values = [0.; 6];
        for (j, param) in spec.iter().enumerate() {
            values[j] = param.1;
        }
        for (i, &(name, x)) in params.iter().enumerate() {
            let j = spec
                .iter()
                .position(|p| p.0 == name)
                .ok_or_else(|| format!("unknown parameter {name} for {id}"))?;
            let (_, _, lo, hi) = spec[j];
            if !(lo..=hi).contains(&x)
                || (matches!(name, "axis" | "axes" | "openings") && x.fract() != 0.)
                || params[..i].iter().any(|p| p.0 == name)
            {
                return Err(format!("invalid {name} for {id}"));
            }
            values[j] = x;
        }
        let expr = if id == "custom" {
            Some(Expression::compile(source)?)
        } else {
            None
        };
        Ok(Self {
            id,
            values,
            centre,
            expr,
            samples: None,
        })
    }

    pub fn sampled(values: Vec<f64>, hard_axis: Option<usize>) -> Self {
        Self {
            id: "sampled",
            values: [0.; 6],
            centre: [0.; 3],
            expr: None,
            samples: Some((values, hard_axis)),
        }
    }

    pub fn unpack(data: &[f64]) -> Result<Self, String> {
        if data.len() < MODEL_SIZE
            || !(0.0..MODELS.len() as f64).contains(&data[0])
            || data[0].fract() != 0.
        {
            return Err("invalid packed model".into());
        }
        let (id, spec) = MODELS[data[0] as usize];
        let mut source = String::new();
        if id == "custom" {
            for &v in &data[10..MODEL_SIZE] {
                if v == 0. {
                    break;
                }
                if !(0.0..=65535.).contains(&v) || v.fract() != 0. {
                    return Err("invalid character".into());
                }
                source.push(char::from_u32(v as u32).ok_or("invalid unicode")?);
            }
        }
        let mut p = [("", 0.); 6];
        for (i, param) in spec.iter().enumerate() {
            p[i] = (param.0, data[4 + i]);
        }
        Self::new(id, &p[..spec.len()], [data[1], data[2], data[3]], &source)
    }

    pub(crate) fn probe_values(
        &self,
        coord: &[f64],
        time: f64,
        points: [&[f64]; 3],
        grid: &mut [f64],
        off_grid: &mut [f64],
    ) -> Result<(), String> {
        let expr = self
            .expr
            .as_ref()
            .ok_or("the spatial probe needs a custom expression")?;
        expr.evaluate(coord, time, grid, None, false)?;
        expr.evaluate(coord, time, off_grid, Some(points), false)
    }

    pub fn dynamic(&self) -> bool {
        self.expr.as_ref().is_some_and(|e| e.dynamic)
    }

    pub fn trap(&self) -> Option<([f64; 3], [f64; 3])> {
        (self.id == "harmonic").then_some((
            self.centre,
            [self.values[0], self.values[1], self.values[2]],
        ))
    }

    pub(crate) fn slit_geometry(&self) -> Option<(usize, [f64; 3], f64)> {
        (self.id == "doubleSlit").then_some((
            self.values[0] as usize,
            self.centre,
            self.values[3] / 2.,
        ))
    }

    #[inline]
    pub(crate) fn slit_value(&self, q: f64, u: f64) -> f64 {
        let [_, openings, height, width, slit, gap] = self.values;
        let d = u.abs() - gap / 2.;
        let enabled = openings as u8 & (if u < 0. { 1 } else { 2 }) != 0;
        if q.abs() < width / 2. && !(enabled && d >= 0. && d < slit) {
            height
        } else {
            0.
        }
    }

    pub fn slit_edge(&self) -> Option<(usize, f64)> {
        let axis = self.values[0] as usize;
        (self.id == "doubleSlit").then(|| (axis, self.centre[axis] - self.values[3] / 2.))
    }

    pub fn hard_mask(&self, coord: &[f64], out: &mut [f64]) -> Result<usize, String> {
        grid(coord, out)?;
        let axis = match self.id {
            "free" => {
                out.fill(0.);
                3
            }
            "doubleSlit" => {
                let mut wall = self.clone();
                wall.values[2] = 1.;
                wall.sample(coord, 1., 0., out)?;
                self.values[0] as usize
            }
            _ => {
                let Some((mask, Some(axis))) = &self.samples else {
                    return Err("hard boundaries need an empty box or a slit wall".into());
                };
                if *axis > 3
                    || mask.len() != out.len()
                    || !crate::confined::valid_mask(coord.len(), *axis, mask)
                {
                    return Err("invalid hard-wall mask".into());
                }
                out.copy_from_slice(mask);
                *axis
            }
        };
        if axis != 3 && !out.contains(&1.) {
            return Err("no wall cells on this grid".into());
        }
        Ok(axis)
    }

    pub fn sample(&self, coord: &[f64], mass: f64, t: f64, out: &mut [f64]) -> Result<(), String> {
        grid(coord, out)?;
        if !mass.is_finite() || mass <= 0. || !t.is_finite() {
            return Err("expected a positive finite mass and finite time".into());
        }
        if let Some(expr) = &self.expr {
            return expr.sample(coord, t, out);
        }
        if let Some((values, hard_axis)) = &self.samples {
            if hard_axis.is_some()
                || values.len() != out.len()
                || !values.iter().all(|v| v.is_finite())
            {
                return Err("expected one finite potential per cell".into());
            }
            out.copy_from_slice(values);
            return Ok(());
        }
        let centre = self.centre;
        let n = coord.len();
        // select the axial permutation outside the x loop
        macro_rules! axial {
            ($axis:expr, $f:expr) => {{
                let f = $f;
                match $axis as usize {
                    0 => fill(out, coord, centre, f),
                    1 => fill(out, coord, centre, |x, y, z| f(y, z, x)),
                    _ => fill(out, coord, centre, |x, y, z| f(z, x, y)),
                }
            }};
        }
        match (self.id, self.values) {
            ("free", _) => out.fill(0.),
            ("constant", [offset, ..]) => out.fill(offset),
            ("step", [axis, height, ..]) => {
                axial!(axis, |q, _, _| if q > 0. { height } else { 0. })
            }
            ("barrier", [axis, height, width, ..]) => {
                axial!(axis, |q: f64, _, _| if q.abs() < width / 2. {
                    height
                } else {
                    0.
                })
            }
            ("force", [axis, force, ..]) => axial!(axis, |q, _, _| -force * q),
            ("doubleBarrier", [axis, height, width, gap, ..]) => axial!(axis, |q: f64, _, _| {
                let d = q.abs() - gap / 2.;
                if d >= 0. && d < width {
                    height
                } else {
                    0.
                }
            }),
            ("doubleSlit", [axis, ..]) => axial!(axis, |q, u, _| self.slit_value(q, u)),
            ("box", [depth, wx, wy, wz, ..]) => fill(out, coord, centre, |x, y, z| {
                if x.abs() < wx / 2. && y.abs() < wy / 2. && z.abs() < wz / 2. {
                    -depth
                } else {
                    0.
                }
            }),
            ("sphere", [depth, radius, ..]) => fill(out, coord, centre, |x, y, z| {
                if x * x + y * y + z * z < radius * radius {
                    -depth
                } else {
                    0.
                }
            }),
            ("harmonic", [wx, wy, wz, ..]) => fill(out, coord, centre, |x, y, z| {
                0.5 * mass * (sq(wx * x) + sq(wy * y) + sq(wz * z))
            }),
            ("doubleWell", [axis, height, d, w, ..]) => axial!(axis, |q, u, v| height
                * sq(4. * q * q / (d * d) - 1.)
                + 0.5 * mass * w * w * (u * u + v * v)),
            ("ring", [axis, radius, wr, wz, ..]) => axial!(axis, |q: f64, u: f64, v: f64| 0.5
                * mass
                * (sq(wr * ((u * u + v * v).sqrt() - radius)) + sq(wz * q))),
            ("lattice", [axes, depth, period, ..]) => {
                let factors: [Vec<_>; 3] = std::array::from_fn(|j| {
                    let k = if axes as u8 & (1 << j) != 0 {
                        PI / period
                    } else {
                        0.
                    };
                    coord
                        .iter()
                        .map(|&x| sq((k * (x - centre[j])).sin()))
                        .collect()
                });
                for (i, row) in out.chunks_exact_mut(n).enumerate() {
                    let (y, z) = (factors[1][i % n], factors[2][i / n]);
                    for (v, &x) in row.iter_mut().zip(&factors[0]) {
                        *v = depth * (x + y + z);
                    }
                }
            }
            ("gaussian", [height, sigma, ..]) => fill(out, coord, centre, |x, y, z| {
                height * (-(x * x + y * y + z * z) / (2. * sigma * sigma)).exp()
            }),
            ("coulomb", [g, a, ..]) => fill(out, coord, centre, |x, y, z| {
                -g / (x * x + y * y + z * z + a * a).sqrt()
            }),
            ("yukawa", [g, a, k, ..]) => fill(out, coord, centre, |x, y, z| {
                let s = (x * x + y * y + z * z + a * a).sqrt();
                -g * (-k * s).exp() / s
            }),
            ("morse", [depth, radius, alpha, ..]) => fill(out, coord, centre, |x, y, z| {
                let e = (-alpha * ((x * x + y * y + z * z).sqrt() - radius)).exp();
                depth * e * (e - 2.)
            }),
            _ => unreachable!(),
        }
        if out.iter().all(|v| v.is_finite()) {
            Ok(())
        } else {
            Err("potential overflow".into())
        }
    }
}

#[no_mangle]
pub extern "C" fn sample_field(n: usize, mass: f64, t: f64, ptr: *mut f64, count: usize) -> i32 {
    if !(2..=128).contains(&n) || count != n + MODEL_SIZE + n.pow(3) {
        return -1;
    }
    crate::with_buffer(ptr, count, |buf| {
        let (coord, rest) = buf.split_at_mut(n);
        let (model, out) = rest.split_at_mut(MODEL_SIZE);
        match Field::unpack(model).and_then(|field| field.sample(coord, mass, t, out)) {
            Ok(()) => 0,
            Err(_) => -2,
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn defaults_and_masks() {
        let coord = [-1.5, -0.5, 0.5, 1.5];
        let mut out = [0.; 64];
        for (i, &(id, params)) in MODELS.iter().enumerate() {
            let mut packed = [0.; MODEL_SIZE];
            packed[0] = i as f64;
            packed[10] = b't' as f64;
            for (k, p) in params.iter().enumerate() {
                packed[4 + k] = p.1;
            }
            let model = Field::unpack(&packed).unwrap();
            assert_eq!(model.dynamic(), id == "custom");
            model.sample(&coord, 1., 2., &mut out).unwrap();
            assert!(out.iter().all(|v| v.is_finite()));
            if id == "free" {
                assert_eq!(model.hard_mask(&coord, &mut out), Ok(3));
            }
            if id == "doubleSlit" {
                assert!(model.hard_mask(&coord, &mut out).is_err());
            }
        }
        for axis in 0..=2 {
            let m = Field::new(
                "doubleSlit",
                &[
                    ("axis", axis as f64),
                    ("width", 1.1),
                    ("openings", 1.),
                    ("height", 0.),
                ],
                [0.; 3],
                "",
            )
            .unwrap();
            assert_eq!(m.slit_edge(), Some((axis, -0.55)));
            assert_eq!(m.hard_mask(&coord, &mut out), Ok(axis));
            assert_eq!(out.iter().sum::<f64>(), 24.);
            let saved = Field::sampled(out.to_vec(), Some(axis));
            assert_eq!(saved.hard_mask(&coord, &mut out), Ok(axis));
            assert!(saved.sample(&coord, 1., 0., &mut out).is_err());
        }
        let sampled = Field::sampled(vec![1.; 64], None);
        sampled.sample(&coord, 1., 0., &mut out).unwrap();
        assert!(sampled.hard_mask(&coord, &mut out).is_err());
        assert!(Field::sampled(vec![1.; 64], Some(3))
            .hard_mask(&coord, &mut out)
            .is_err());
    }

    #[test]
    fn invalid_inputs() {
        for p in [
            vec![("axis", 0.5)],
            vec![("axis", 1.), ("axis", 1.)],
            vec![("height", f64::NAN)],
            vec![("wat", 0.)],
        ] {
            assert!(Field::new("step", &p, [0.; 3], "").is_err());
        }
        assert!(Field::new("step", &[], [f64::NAN; 3], "").is_err());
        assert!(Field::new("free", &[], [0.; 3], "t").is_err());
        assert!(Field::unpack(&[]).is_err());
        let field = Field::new("free", &[], [0.; 3], "").unwrap();
        assert!(field.sample(&[], 1., 0., &mut []).is_err());
        assert!(field.sample(&[0.], 0., 0., &mut [0.]).is_err());
        let count = MODEL_SIZE + 10;
        let ptr = crate::alloc(count);
        assert_eq!(sample_field(2, 1., 0., ptr, count), 0);
        assert_eq!(sample_field(2, 0., 0., ptr, count), -2);
        assert_eq!(sample_field(0, 1., 0., ptr, count), -1);
        crate::release(ptr, count);
    }
}
