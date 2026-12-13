import { describe, expect, it } from 'vitest';
import {
  detectorCSV, detectorHash, diffraction, emptyRun, fire, positionScreen, readDetectorHash, visibility, waveChecksum,
} from '../../src/lab/detector/model.js';

const setup = {
  resolution: 128, separation: 5, phase: 0, paths: 'both',
  distinguishability: 0, decoherence: 0,
};
const optics = overrides => diffraction({ ...setup, ...overrides });
const wave = () => ({
  N: 4, L: 8, real: new Float64Array(64), imaginary: new Float64Array(64),
});
const project = (snapshot, axis = 'x', slice = null, resolution = 4) =>
  positionScreen(snapshot, { axis, slice, resolution });

describe('two-path experiment', () => {
  it('predicts symmetric fringes and a dark central region at a phase shift of π', () => {
    const coherent = optics();
    const shifted = optics({ phase: Math.PI });
    const single = optics({ paths: 'left' });
    expect(coherent.marginal).toEqualCloseTo(coherent.marginal.slice().reverse(), 12);
    expect(shifted.marginal[64]).toBeLessThan(coherent.marginal[64] * 0.04);
    // Averaging the two opposite phases cancels only the cross term.
    const mixture = coherent.marginal.map((x, i) => (x + shifted.marginal[i]) / 2);
    expect(mixture).toEqualCloseTo(single.marginal, 12);
    const forward = optics({ phase: Math.PI / 2 });
    const reverse = optics({ phase: -Math.PI / 2 });
    expect(forward.marginal[64]).toBeGreaterThan(forward.marginal[63]);
    expect(forward.marginal).toEqualCloseTo(reverse.marginal.slice().reverse(), 12);
  });

  it('recovers a single envelope for orthogonal tags, total dephasing or either slit alone', () => {
    const single = optics({ paths: 'left' });
    for (const settings of [{ paths: 'right' }, { distinguishability: 1 }, { decoherence: 1 }]) {
      expect(optics({ ...settings, phase: 1.2 }).probabilities).toEqual(single.probabilities);
    }
    expect(visibility({ ...setup, distinguishability: 0.6, decoherence: 0.25 })).toBeCloseTo(0.6, 12);
  });

  it('integrates each finite pixel and preserves out-of-frame losses even for close fringes', () => {
    const coarse = optics({ resolution: 32, separation: 10 });
    const fine = optics({ resolution: 128, separation: 10 });
    expect(coarse.acceptance).toBeCloseTo(0.8178594172706, 11);
    expect(coarse.acceptance).toBeCloseTo(fine.acceptance, 12);
    const grouped = new Float64Array(32 * 16);
    fine.probabilities.forEach((p, i) => { grouped[Math.floor(i / 512) * 32 + Math.floor(i % 128 / 4)] += p; });
    expect(grouped).toEqualCloseTo(coarse.probabilities, 12);
  });
});

describe('fixed-time position measurements', () => {
  it('keeps x fastest and assigns each screen its two correct axes', () => {
    const snapshot = wave();
    snapshot.real[1 + 4 * 2 + 16 * 3] = 0.2;
    for (const [axis, layer, pixel, names] of [
      ['x', 1, 2 + 4 * 3, 'yz'], ['y', 2, 1 + 4 * 3, 'xz'], ['z', 3, 1 + 4 * 2, 'xy'],
    ]) {
      const screen = project(snapshot, axis, layer);
      expect(screen.horizontal + screen.vertical).toBe(names);
      expect(screen.probabilities[pixel]).toBe(1);
      expect(project(snapshot, axis, 0).acceptance).toBe(0);
    }
  });

  it('sums real and imaginary contributions, conditions on survival and counts slab misses', () => {
    const snapshot = wave();
    snapshot.real[0] = 3;
    snapshot.imaginary[1] = 4;
    expect(project(snapshot).probabilities[0]).toBe(1);
    expect(project(snapshot, 'x', 1).acceptance).toBeCloseTo(16 / 25);
    const coarse = project(snapshot, 'z', null, 2);
    expect(coarse.probabilities).toEqualCloseTo([1, 0, 0, 0]);
    expect(snapshot.imaginary[1]).toBe(4);
    expect(() => project(snapshot, 'x', 4)).toThrow();
    expect(() => project(snapshot, 'x', 0, 3)).toThrow();
  });

  it('never fabricates hits from an empty wave or an inefficient detector', () => {
    const empty = project(wave());
    expect(fire(empty, emptyRun(empty, 123), 1, 500).hits).toBe(0);
    const detector = optics();
    expect(fire(detector, emptyRun(detector, 123), 0, 500).hits).toBe(0);
  });
});

describe('counting and export', () => {
  it('replays a stream exactly when stepped in different batches', () => {
    const detector = optics({ resolution: 32 });
    const start = emptyRun(detector, 0);
    const many = fire(detector, start, 1, 1000);
    const step = fire(detector, start, 1, 1);
    expect(fire(detector, step, 1, 999)).toEqual(many);
    expect(fire(detector, emptyRun(detector, 1), 1, 1000).counts).not.toEqual(many.counts);
    expect(start.hits).toBe(0);
    expect(start.counts.every(n => n === 0)).toBe(true);
  });

  it('matches per-trial theory with both finite acceptance and imperfect efficiency', () => {
    const detector = optics({ resolution: 32 });
    const result = fire(detector, emptyRun(detector, 123), 0.75, 200000);
    expect(result.hits / result.trials).toBeCloseTo(0.75 * detector.acceptance, 2);
    detector.marginal.forEach((p, i) => {
      expect(Math.abs(result.marginal[i] / result.trials - 0.75 * p)).toBeLessThan(0.003);
    });
    expect(result.counts.reduce((a, b) => a + b)).toBe(result.hits);
  });

  it('exports true cell centres, zero-count pixels and expected counts', () => {
    const snapshot = wave();
    snapshot.real[1 + 4 * 2 + 16 * 3] = 0.01;
    const detector = project(snapshot);
    const run = fire(detector, emptyRun(detector, 94), 1, 10);
    const lines = detectorCSV(detector, run, 1, { axis: 'x' }).split('\r\n');
    expect(lines).toHaveLength(17);
    expect(lines[0]).toBe('y,z,hits,probability_per_trial,expected_hits,seed,trials,efficiency,axis');
    expect(lines[1]).toBe('-3,-3,0,0,0,94,10,1,x');
    expect(lines[15]).toBe('1,3,10,1,10,94,10,1,x');
  });
});

describe('reproducible detector links', () => {
  it('round-trips the controls and produces the identical exposure', () => {
    const settings = { ...setup, separation: 4.25, phase_deg: -25, distinguishability: 0.77, decoherence: 0.2 };
    const hash = detectorHash(settings, 7124, 0.63, 5678);
    const read = readDetectorHash(hash);
    expect(read).toEqual({
      paths: 'both', separation: 4.25, phase: -25, distinguishability: 0.77, decoherence: 0.2,
      resolution: 128, efficiency: 0.63, seed: 7124, trials: 5678,
    });
    const original = diffraction({ ...settings, phase: settings.phase_deg * Math.PI / 180 });
    const restored = diffraction({ ...read, phase: read.phase * Math.PI / 180 });
    expect(fire(restored, emptyRun(restored, read.seed), read.efficiency, read.trials))
      .toEqual(fire(original, emptyRun(original, 7124), 0.63, 5678));
    expect(readDetectorHash(detectorHash(settings, 0, 0, 2000000)).trials).toBe(0);
  });

  it('bounds replay work before instantiating anything and ignores unrelated links', () => {
    expect(readDetectorHash('#setup=123')).toBeNull();
    for (const data of [
      'a'.repeat(97), '', '1,both,5,0,0,0,64,100,0,1000001', '1,both,5,0,0,0,512,100,0,1',
      '1,both,5,2,0,0,64,100,0,1', '1,both,5,0,0,0,64,-1,0,1', '1,both,5,0,0,0,64,100,0,NaN',
    ]) expect(readDetectorHash('#detector=' + data)).toEqual({ invalid: true });
  });

  it('identifies a live wave using both complex components', () => {
    const a = wave(), b = wave();
    expect(waveChecksum(a)).toBe(waveChecksum(b));
    b.imaginary[3] = 1;
    expect(waveChecksum(a)).not.toBe(waveChecksum(b));
    a.real[3] = 1;
    expect(waveChecksum(a)).not.toBe(waveChecksum(b));
  });
});

describe('experiment handoff', () => {
  it('can replay the experiment control grid and previous detector links without quantisation', () => {
    for (const [separation, phase] of [[1, 0], [3.1, -0.31 * 180], [8.9, 178.2], [1.25, -25]]) {
      const settings = { ...setup, separation, phase_deg: phase, distinguishability: 0.36 };
      const read = readDetectorHash(detectorHash(settings, 1947, 1, 1000));
      expect(read.separation).toBe(separation);
      expect(read.phase).toBeCloseTo(phase, 12);
      expect(read.distinguishability).toBe(0.36);
      expect(read.trials).toBe(1000);
    }
    expect(readDetectorHash('#detector=1,both,17,-25,0,0,192,100,1947,1000')).toMatchObject({
      paths: 'both', separation: 4.25, phase: -25, seed: 1947, trials: 1000,
    });
    expect(readDetectorHash('#detector=2,both,19,0,0,0,64,100,0,1')).toEqual({ invalid: true });
    expect(readDetectorHash('#detector=2,both,22,-901,0,0,64,100,0,1')).toEqual({ invalid: true });
  });

  it('sums along the slit length on a y-normal wall, retaining z as the fringe direction', () => {
    const snapshot = { ...wave(), model: { id: 'doubleSlit', params: { axis: 'y' } } };
    snapshot.real[1 + 4 * 2 + 16 * 3] = 3;
    snapshot.imaginary[1 + 4 * 2 + 16] = 4;
    const detector = project(snapshot, 'y', 2);
    expect(detector.horizontal).toBe('z');
    expect(detector.vertical).toBe('x');
    expect(detector.marginal).toEqualCloseTo([0, 16 / 25, 0, 9 / 25], 12);
    const run = fire(detector, emptyRun(detector, 42), 1, 1000);
    expect(run.marginal[0] + run.marginal[2]).toBe(0);
    expect(run.marginal[1] + run.marginal[3]).toBe(1000);
    expect(detectorCSV(detector, run, 1, {})).toMatch(/^z,x,hits/);
  });
});
