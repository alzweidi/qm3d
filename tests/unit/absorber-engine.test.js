import { readFileSync } from 'node:fs';
import { afterEach, describe, expect, it } from 'vitest';
import { instantiateEngine } from '../../src/engine/wasm.js';
import { installEngine } from '../../src/engine/periodic.js';
import { absorberTrial } from '../../src/engine/absorber.js';
import { benchmark } from '../../src/lab/numerics/absorber.js';

const wasm = await instantiateEngine(readFileSync('src/engine/qm3d.wasm'));
afterEach(() => installEngine(null));

describe('normal-incidence absorber trials', () => {
  it.each([[8, 2, 0.2, false], [32, 6, 0.23, true], [64, 13, 0.3, false]])(
    'matches the direction bins, best layer and progress on %i cells', (N, mode, maxWidth, absorbing) => {
      const L = 10;
      const snapshot = { N, L, mass:1.25, dt:0.08*(L/N)**2, absorbing, absorbFrac:0.2, absorbStrength:4 };
      const options = { mode, maxWidth };
      const events = [], progress = [];
      const js = benchmark(snapshot, options, event => events.push(event));
      let calls = 0;
      installEngine({ ...wasm, absorber_trial(...args) { calls++; return wasm.absorber_trial(...args); } });
      const result = benchmark(snapshot, options, event => progress.push(event));
      expect(calls).toBe(js.rows.length);
      expect(progress).toEqual(events);
      expect(result.current.id).toBe(js.current.id);
      expect(result.best.id).toBe(js.best.id);
      for (const row of result.rows) {
        const expected = js.rows.find(r => row.id === r.id);
        for (const key of ['backward', 'forward', 'ambiguous', 'surviving', 'absorbed']) {
          expect(row[key]).toBeCloseTo(expected[key], 11);
        }
        expect(row.surviving + row.absorbed).toBeCloseTo(1, 11);
      }
    }
  );

  it('rejects an invalid trial and still allows a fresh run', () => {
    installEngine(wasm);
    const run = absorberTrial({ N:32, L:10, mass:1, dt:0.01 }, 6);
    expect(() => run(0.2, -3)).toThrow(/invalid absorber/);
    expect(run(0, 0).forward).toBeCloseTo(1, 12);
  });
});
