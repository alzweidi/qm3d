//! compile the same restricted arithmetic grammar as physics/expression.js.
//! one stack slot holds a row, so the inner loop has no instruction dispatch.

use std::f64::consts::PI;

#[derive(Clone, Debug)]
enum Op {
    Literal(f64),
    X,
    Y,
    Z,
    T,
    Radius,
    Unary(fn(f64) -> f64),
    Square,
    Binary(Combine),
}

#[derive(Clone, Copy, Debug)]
enum Combine {
    Add,
    Subtract,
    Multiply,
    Divide,
    Power,
    Min,
    Max,
}

fn combine(a: &mut [f64], b: &[f64], f: impl Fn(f64, f64) -> f64) {
    for (x, &y) in a.iter_mut().zip(b) {
        *x = f(*x, y);
    }
}

#[derive(Clone, Debug)]
pub(super) struct Expression {
    code: Vec<Op>,
    depth: usize,
    pub dynamic: bool,
}

fn tokens(source: &str) -> Result<Vec<&str>, String> {
    // the editor's tokeniser accepts a byte-order mark as whitespace, unlike U+0085.
    let whitespace = |c: char| c == '\u{feff}' || (c != '\u{85}' && c.is_whitespace());
    let mut rest = source.trim_start_matches(whitespace);
    let mut result = Vec::new();
    while !rest.is_empty() {
        if result.len() == 96 {
            return Err("simplify the expression".into());
        }
        let bytes = rest.as_bytes();
        let mut i = 1;
        match bytes[0] {
            b'0'..=b'9' | b'.' => {
                i = 0;
                while bytes.get(i).is_some_and(u8::is_ascii_digit) {
                    i += 1;
                }
                if bytes.get(i) == Some(&b'.') {
                    i += 1;
                    while bytes.get(i).is_some_and(u8::is_ascii_digit) {
                        i += 1;
                    }
                }
                if matches!(bytes.get(i), Some(b'e' | b'E')) {
                    i += 1;
                    if matches!(bytes.get(i), Some(b'+' | b'-')) {
                        i += 1;
                    }
                    while bytes.get(i).is_some_and(u8::is_ascii_digit) {
                        i += 1;
                    }
                }
            }
            b'a'..=b'z' | b'A'..=b'Z' | b'_' => {
                while bytes
                    .get(i)
                    .is_some_and(|b| b.is_ascii_alphanumeric() || *b == b'_')
                {
                    i += 1;
                }
            }
            b'+' | b'-' | b'*' | b'/' | b'^' | b'(' | b')' | b',' => {}
            _ => return Err("unrecognised symbol".into()),
        }
        result.push(&rest[..i]);
        rest = rest[i..].trim_start_matches(whitespace);
    }
    Ok(result)
}

struct Parser<'a> {
    input: &'a [&'a str],
    code: Vec<Op>,
}

fn step(u: f64) -> f64 {
    if !u.is_finite() {
        f64::NAN
    } else {
        f64::from(u >= 0.)
    }
}

impl Parser<'_> {
    fn expect(&mut self, symbol: &str) -> Result<(), String> {
        if self.input.first() != Some(&symbol) {
            return Err(format!("expected {symbol}"));
        }
        self.input = &self.input[1..];
        Ok(())
    }

    fn parse(&mut self, min: u8) -> Result<(), String> {
        use Op::*;
        let (&name, tail) = self.input.split_first().ok_or("expected a term")?;
        self.input = tail;
        match name {
            "(" => {
                self.parse(1)?;
                self.expect(")")?;
            }
            "-" | "+" => {
                self.parse(3)?;
                if name == "-" {
                    self.code.push(Unary(|x| -x));
                }
            }
            "min" | "max" => {
                self.expect("(")?;
                self.parse(1)?;
                self.expect(",")?;
                self.parse(1)?;
                self.expect(")")?;
                self.code.push(Binary(if name == "min" {
                    Combine::Min
                } else {
                    Combine::Max
                }));
            }
            "x" => self.code.push(X),
            "y" => self.code.push(Y),
            "z" => self.code.push(Z),
            "t" => self.code.push(T),
            "r" => self.code.push(Radius),
            "pi" => self.code.push(Literal(PI)),
            _ if name.starts_with(['.', '0', '1', '2', '3', '4', '5', '6', '7', '8', '9']) => {
                let x = name.parse::<f64>().map_err(|_| "invalid number")?;
                if !x.is_finite() {
                    return Err("enter a finite number".into());
                }
                self.code.push(Literal(x));
            }
            _ => {
                let f: fn(f64) -> f64 = match name {
                    "exp" => f64::exp,
                    "log" => f64::ln,
                    "sqrt" => f64::sqrt,
                    "abs" => f64::abs,
                    "sin" => f64::sin,
                    "cos" => f64::cos,
                    "tan" => f64::tan,
                    "sinh" => f64::sinh,
                    "cosh" => f64::cosh,
                    "tanh" => f64::tanh,
                    "step" => step,
                    _ => return Err(format!("unknown function or variable {name}")),
                };
                self.expect("(")?;
                self.parse(1)?;
                self.expect(")")?;
                self.code.push(Unary(f));
            }
        }
        while let Some(&symbol) = self.input.first() {
            let (precedence, combine) = match symbol {
                "+" => (1, Combine::Add),
                "-" => (1, Combine::Subtract),
                "*" => (2, Combine::Multiply),
                "/" => (2, Combine::Divide),
                "^" => (3, Combine::Power),
                _ => break,
            };
            if precedence < min {
                break;
            }
            self.input = &self.input[1..];
            let right = self.code.len();
            self.parse(precedence + u8::from(symbol != "^"))?;
            if symbol == "^" && matches!(&self.code[right..], [Literal(2.)]) {
                self.code[right] = Square;
            } else {
                self.code.push(Binary(combine));
            }
        }
        Ok(())
    }
}

impl Expression {
    pub fn compile(source: &str) -> Result<Self, String> {
        if source.encode_utf16().count() > 256 {
            return Err("use at most 256 characters".into());
        }
        let ascii = source.replace('−', "-").replace('π', "pi");
        let input = tokens(&ascii)?;
        let mut parser = Parser {
            input: &input,
            code: Vec::new(),
        };
        parser.parse(1)?;
        if !parser.input.is_empty() {
            return Err("check operators and parentheses".into());
        }
        let (mut depth, mut top) = (0, 0);
        for op in &parser.code {
            match op {
                Op::Unary(_) | Op::Square => {}
                Op::Binary(_) => top -= 1,
                _ => top += 1,
            }
            depth = depth.max(top);
        }
        Ok(Self {
            code: parser.code,
            depth,
            dynamic: input.contains(&"t"),
        })
    }

    pub fn sample(&self, coord: &[f64], t: f64, out: &mut [f64]) -> Result<(), String> {
        self.evaluate(coord, t, out, None, true)
    }

    // probes must count singularities at the interpolation stage, while the
    // propagation path rejects the first unphysical sample immediately.
    pub(super) fn evaluate(
        &self,
        coord: &[f64],
        t: f64,
        out: &mut [f64],
        points: Option<[&[f64]; 3]>,
        strict: bool,
    ) -> Result<(), String> {
        let n = coord.len() - usize::from(points.is_some());
        let mut stack = vec![0.; n * self.depth];
        // a slot independent of x only needs its first value until it meets a row.
        let mut scalar = vec![false; self.depth];
        for (i, row) in out.chunks_exact_mut(n).enumerate() {
            let (y, z) = (coord[i % n], coord[i / n]);
            let locations = points.map(|p| p.map(|a| &a[i * n..(i + 1) * n]));
            let xs = locations.map_or(coord, |p| p[0]);
            let mut top: usize = 0;
            for op in &self.code {
                match *op {
                    Op::Unary(_) | Op::Square => {
                        let start = (top - 1) * n;
                        let values = &mut stack[start..start + if scalar[top - 1] { 1 } else { n }];
                        if let Op::Unary(f) = *op {
                            for x in values {
                                *x = f(*x);
                            }
                        } else {
                            for x in values {
                                *x *= *x;
                            }
                        }
                    }
                    Op::Binary(f) => {
                        top -= 1;
                        let (lhs, rhs) = stack[(top - 1) * n..(top + 1) * n].split_at_mut(n);
                        let single = scalar[top - 1] && scalar[top];
                        if !single {
                            if scalar[top - 1] {
                                lhs.fill(lhs[0]);
                            }
                            if scalar[top] {
                                rhs.fill(rhs[0]);
                            }
                        }
                        scalar[top - 1] = single;
                        let len = if single { 1 } else { n };
                        let (a, b) = (&mut lhs[..len], &rhs[..len]);
                        match f {
                            Combine::Add => combine(a, b, |x, y| x + y),
                            Combine::Subtract => combine(a, b, |x, y| x - y),
                            Combine::Multiply => combine(a, b, |x, y| x * y),
                            Combine::Divide => combine(a, b, |x, y| x / y),
                            Combine::Power => combine(a, b, |x, y| {
                                if y.is_nan() || x.abs() == 1. && y.is_infinite() {
                                    f64::NAN
                                } else {
                                    x.powf(y)
                                }
                            }),
                            // preserve NaNs and the sign of zero, which matters under division.
                            Combine::Min => combine(a, b, |x, y| {
                                if x.is_nan() || y.is_nan() {
                                    f64::NAN
                                } else if x == 0. && y == 0. {
                                    f64::from_bits(x.to_bits() | y.to_bits())
                                } else {
                                    x.min(y)
                                }
                            }),
                            Combine::Max => combine(a, b, |x, y| {
                                if x.is_nan() || y.is_nan() {
                                    f64::NAN
                                } else if x == 0. && y == 0. {
                                    f64::from_bits(x.to_bits() & y.to_bits())
                                } else {
                                    x.max(y)
                                }
                            }),
                        }
                    }
                    _ => {
                        let slot = &mut stack[top * n..(top + 1) * n];
                        scalar[top] = !matches!(op, Op::X | Op::Radius)
                            && !(locations.is_some() && matches!(op, Op::Y | Op::Z));
                        top += 1;
                        match *op {
                            Op::Literal(k) => slot[0] = k,
                            Op::Y if locations.is_some() => {
                                slot.copy_from_slice(locations.unwrap()[1])
                            }
                            Op::Z if locations.is_some() => {
                                slot.copy_from_slice(locations.unwrap()[2])
                            }
                            Op::Y => slot[0] = y,
                            Op::Z => slot[0] = z,
                            Op::T => slot[0] = t,
                            Op::X => slot.copy_from_slice(xs),
                            Op::Radius if locations.is_some() => {
                                let [x, y, z] = locations.unwrap();
                                for j in 0..n {
                                    slot[j] = (x[j] * x[j] + y[j] * y[j] + z[j] * z[j]).sqrt();
                                }
                            }
                            Op::Radius => {
                                for (v, &x) in slot.iter_mut().zip(xs) {
                                    *v = (x * x + y * y + z * z).sqrt();
                                }
                            }
                            _ => unreachable!(),
                        }
                    }
                }
            }
            if scalar[0] {
                row.fill(stack[0]);
            } else {
                row.copy_from_slice(&stack[..n]);
            }
            if !strict {
                continue;
            }
            if let Some(j) = row.iter().position(|v| !v.is_finite() || v.abs() > 1e6) {
                return Err(format!(
                    "invalid V at ({}, {y}, {z}), t = {t}. use finite values within ±10⁶",
                    coord[j]
                ));
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn grammar() {
        let mut out = [0.; 8];
        for (source, value) in [
            ("−2^2 + 2^3^2 - 4^-1", 507.75),
            ("min(1/max(0,-0),1)", 1.),
            ("max(1/min(-0,0),-1)", -1.),
            ("\u{feff}x + \u{feff}1", 2.),
            ("x + y*z - r^2 + π + t", PI - 0.5),
            ("min(2., +.1e1) + max(1, 2) + log(exp(0)) + abs(-1)", 4.),
            (
                "sin(0) + cos(0) + tan(0) + sinh(0) + cosh(0) + tanh(0) + sqrt(4) + step(0)",
                5.,
            ),
        ] {
            let expr = Expression::compile(source).unwrap();
            expr.sample(&[1., 2.], 0.5, &mut out).unwrap();
            assert!((out[0] - value).abs() < 1e-12);
        }
        for source in [
            "",
            "1 2",
            "x + \u{85}1",
            "?",
            "abc",
            ".",
            "3e999",
            "x^",
            "(x",
            "min(2)",
            "sin()",
            "1e+",
            &"+".repeat(100),
            &"x".repeat(257),
        ] {
            assert!(Expression::compile(source).is_err(), "{source}");
        }
        for source in [
            "step(1/0)",
            "1^sqrt(-1)",
            "max(1,sqrt(-2))",
            "min(2,0/0)",
            "2e6",
        ] {
            assert!(Expression::compile(source)
                .unwrap()
                .sample(&[1., 2.], 0., &mut out)
                .is_err());
        }
    }
}
