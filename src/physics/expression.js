// Parse once, then reuse the expression for every lattice point. Only the
// functions and symbols listed here are accessible from a potential.
const unary = {
  exp: Math.exp, log: Math.log, sqrt: Math.sqrt, abs: Math.abs,
  sin: Math.sin, cos: Math.cos, tan: Math.tan,
  sinh: Math.sinh, cosh: Math.cosh, tanh: Math.tanh,
  step: u => Number.isFinite(u) ? Number(u >= 0) : NaN,
};

const binary = { min: Math.min, max: Math.max };
const precedence = { '+': 1, '-': 1, '*': 2, '/': 2, '^': 3 };

function combine(op, left, right) {
  switch (op) {
    case '+': return () => left() + right();
    case '-': return () => left() - right();
    case '*': return () => left() * right();
    case '/': return () => left() / right();
    case '^':
      // Quadratic wells and Gaussian envelopes occur on every sample.
      if (right.value === 2) return () => { const u = left(); return u*u; };
      return () => left() ** right();
  }
}

/**
 * Compile a real scalar potential in box coordinates. Sampling is allocation
 * free. The caller checks the sampled field for singular or excessive values.
 */
export function compilePotential(source) {
  if (typeof source !== 'string' || !source.trim()) throw new Error('enter a potential');
  if (source.length > 256) throw new Error('use at most 256 characters');
  const tokens = source.replaceAll('−', '-').replaceAll('π', 'pi')
    .match(/(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?|[a-zA-Z_][a-zA-Z_0-9]*|\S/g);
  if (tokens.length > 96) throw new Error('simplify the expression');

  const input = new Float64Array(4);
  const variables = {
    x: () => input[0], y: () => input[1], z: () => input[2], t: () => input[3],
    r: () => Math.sqrt(input[0]**2 + input[1]**2 + input[2]**2),
    pi: () => Math.PI,
  };
  let cursor = 0;
  function expect(symbol) {
    if (tokens[cursor++] !== symbol) throw new Error(`expected “${symbol}”`);
  }

  function term() {
    const token = tokens[cursor++];
    if (token === '(') {
      const inside = expression();
      expect(')');
      return inside;
    }
    // Negation binds less tightly than exponentiation, so -x^2 = -(x^2).
    if (token === '-' || token === '+') {
      const arg = expression(precedence['^']);
      return token === '-' ? () => -arg() : arg;
    }
    if (Object.hasOwn(variables, token)) return variables[token];
    if (Object.hasOwn(unary, token) || Object.hasOwn(binary, token)) {
      expect('(');
      const first = expression();
      if (Object.hasOwn(binary, token)) {
        const op = binary[token];
        expect(',');
        const second = expression();
        expect(')');
        return () => op(first(), second());
      }
      const op = unary[token];
      expect(')');
      return () => op(first());
    }
    if (/^[.0-9]/.test(token)) {
      const value = Number(token);
      if (!Number.isFinite(value)) throw new Error('enter a finite number');
      const literal = () => value;
      literal.value = value;
      return literal;
    }
    throw new Error('expected a number, variable or function');
  }

  // The engine visits x fastest. A term without x or r only needs to be
  // calculated once per row, including when the potential changes in time.
  function cacheRow(evaluate) {
    const row = new Float64Array(4);
    let valid = false;
    return () => {
      if (!valid || !Object.is(input[1], row[1]) || !Object.is(input[2], row[2]) || !Object.is(input[3], row[3])) {
        row.set(input);
        row[0] = evaluate();
        valid = true;
      }
      return row[0];
    };
  }

  function expression(min = 1) {
    const start = cursor;
    let left = term();
    while (Object.hasOwn(precedence, tokens[cursor]) && precedence[tokens[cursor]] >= min) {
      const op = tokens[cursor++];
      // Powers group right to left. Other binary operations group left to right.
      const right = expression(precedence[op] + (op === '^' ? 0 : 1));
      left = combine(op, left, right);
    }
    if (cursor - start >= 4 && !tokens.slice(start, cursor).some(t => t === 'x' || t === 'r')) {
      return cacheRow(left);
    }
    return left;
  }

  const evaluate = expression();
  if (cursor !== tokens.length) throw new Error('check operators and parentheses, use * to multiply');
  function sample(x, y, z, t = 0) {
    input[0] = x;
    input[1] = y;
    input[2] = z;
    input[3] = t;
    return evaluate();
  }
  sample.timeDependent = tokens.includes('t');
  return sample;
}
