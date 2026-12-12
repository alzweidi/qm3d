import { describe, expect, it } from 'vitest';
import { compilePotential } from '../../src/physics/expression.js';

describe('custom scalar potentials', () => {
  it('uses box coordinates and radius without leaking values between expressions', () => {
    const oscillator = compilePotential('0.5 * (x^2 + 4*y^2 + 9*z^2)');
    const central = compilePotential('−1 / sqrt(r^2 + 0.25)');
    expect(oscillator.timeDependent).toBe(false);
    expect(central.timeDependent).toBe(false);
    expect(oscillator(1, -2, 3)).toBe(49);
    expect(central(3, 4, 0)).toBeCloseTo(-1 / Math.sqrt(25.25), 13);
    expect(oscillator(0, 0, 0)).toBe(0);
    expect(central(0, 0, 0)).toBe(-2);
  });

  it('detects an explicit time variable and reevaluates at the requested time', () => {
    const drive = compilePotential('sin(2*pi*t) * exp(-(x-t)^2) + cos(π*y)');
    expect(drive.timeDependent).toBe(true);
    expect(drive(0, 1, 0)).toBe(-1);
    expect(drive(0.25, 0, 0, 0.25)).toBe(2);
    expect(drive(0.5, 0, 0, 0.25)).toBeCloseTo(1 + Math.exp(-(0.25 ** 2)), 13);
    expect(compilePotential('tanh(x)').timeDependent).toBe(false);
  });

  it('respects powers, unary signs, scientific notation and associativity', () => {
    expect(compilePotential('2^3^2')()).toBe(512);
    expect(compilePotential('-2^2')()).toBe(-4);
    expect(compilePotential('(-2)^2')()).toBe(4);
    expect(compilePotential('2^-2 * 8')()).toBe(2);
    expect(compilePotential('+2. - 8 / 4 / 2 - .5')()).toBe(0.5);
    expect(compilePotential('2E+2 * 1.25e-2 + 3')()).toBe(5.5);
    expect(compilePotential('x--y')(3, 2)).toBe(5);
  });

  it('updates cached terms at the next row, plane or time and samples r independently', () => {
    const f = compilePotential('r + (y * z + t)');
    for (const t of [0, 1]) for (const z of [-1, 0, 2]) for (const y of [1, 3]) for (const x of [2, 4]) {
      expect(f(x,y,z,t)).toBeCloseTo(Math.hypot(x,y,z) + y*z + t, 12);
    }
    const reciprocal = compilePotential('1 / (y)');
    expect(reciprocal(1, 0, 1)).toBe(Infinity);
    expect(reciprocal(1, -0, 1)).toBe(-Infinity);
  });

  it('supports piecewise potentials and leaves out-of-domain results visible to validation', () => {
    const slab = compilePotential('5*step(.5 - abs(x))');
    expect(slab(0)).toBe(5);
    expect(slab(-0.5)).toBe(5);
    expect(slab(0.51)).toBe(0);
    const clamp = compilePotential('min(2, max(-1, x))');
    expect([-3, 0, 4].map(x => clamp(x))).toEqual([-1, 0, 2]);
    expect(compilePotential('sqrt(-1)')()).toBeNaN();
    expect(compilePotential('step(0/0)')()).toBeNaN();
    expect(compilePotential('1/x')(0)).toBe(Infinity);
  });

  it('rejects malformed syntax, unsupported identifiers and oversized input', () => {
    for (const invalid of [
      null, '', '  ', '.', ')', 'x /', 'x + )', '(', '(y', 'x)', 'x, y', '1.2.3',
      '1e999', '0xff', '2r', 'x y', '() => 1', 'x ** 2', 'sin x', 'cos()', 'min(1)',
      'max(1,2,3)', 'sqrt(x,2)', 'foo(x)', 'constructor', '__proto__', 'toString',
      'Math.sin(x)', 'x[0]', 'x = 0', 'this', 'x; t', 'x'.repeat(257), '-'.repeat(100) + 'x',
    ]) {
      expect(() => compilePotential(invalid)).toThrow();
    }
  });
});
