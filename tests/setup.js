import '@testing-library/jest-dom/vitest';
import seedrandom from 'seedrandom';
import { expect, afterEach } from 'vitest';
import { cleanup } from '@testing-library/react';

// use the same random packets on every run
seedrandom('qm3d-fixed-seed', { global: true });

afterEach(() => {
  cleanup();
});

// compare each element with an absolute tolerance of 10^(-precision)
expect.extend({
  toEqualCloseTo(received, expected, precision = 6) {
    const rec = Array.from(received);
    const exp = Array.from(expected);
    if (rec.length !== exp.length) {
      return {
        pass: false,
        message: () => `length mismatch: got ${rec.length} vs ${exp.length}`,
      };
    }
    const tol = Math.pow(10, -precision);
    for (let i = 0; i < rec.length; i++) {
      if (!Number.isFinite(rec[i]) || !Number.isFinite(exp[i])) {
        if (rec[i] !== exp[i]) {
          return {
            pass: false,
            message: () => `index ${i}: expected ${exp[i]}, received ${rec[i]}`,
          };
        }
      } else if (Math.abs(rec[i] - exp[i]) > tol) {
        return {
          pass: false,
          message: () => `index ${i}: expected ${exp[i]} ± ${tol}, received ${rec[i]}`,
        };
      }
    }
    return { pass: true, message: () => 'arrays are close' };
  },
});
