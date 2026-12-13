import { describe, it, expect } from 'vitest';
import {
  capabilities, maxSteps, propagateCPU, resultPatch, runSettings, solver, sourceWave,
  comparePrecision, potentialField, collector, tolerance, unstableResult, validateJob,
} from '../../src/lab/compute/propagation.js';
import { kickSampler, factors } from '../../src/lab/compute/webgpu.js';
import { referenceWave } from '../../src/lab/compute/reference.js';
import { propagator } from '../../src/lab/wave.js';
import { injectGaussian } from '../../src/physics/evolution.js';
import { createCoordinateArray } from '../../src/physics/quantum.js';

const job = {
  N: 32, L: 10, mass: 1.75, steps: 4, dtScale: 0.1, time: 0,
  model: { id: 'free' }, source: 'benchmark',
};

describe('compute budgets', () => {
  const adapter = {
    limits: {
      maxStorageBuffersPerShaderStage: 8, maxStorageBufferBindingSize: 2 ** 27, maxBufferSize: 2 ** 28, maxComputeWorkgroupSizeX: 256,
      maxComputeInvocationsPerWorkgroup: 256, maxComputeWorkgroupStorageSize: 16384, maxComputeWorkgroupsPerDimension: 65535,
    },
    info: { isFallbackAdapter: false },
  };
  const desktop = { deviceMemory: 8, hardwareConcurrency: 8 };

  it('keeps a bounded cpu path with no gpu and gates the largest buffer on positive evidence', () => {
    expect(capabilities(null, {})).toEqual({ cpu: [32, 64], gpu: [], software: false });
    expect(capabilities(adapter, desktop).gpu).toEqual([32, 64, 128, 256]);
    expect(capabilities(adapter, desktop).cpu).toEqual([32, 64, 128]);
    expect(capabilities(adapter, {}).gpu).toEqual([32, 64, 128]);
    expect(capabilities({ ...adapter, info: { isFallbackAdapter: true } }, desktop).gpu).not.toContain(256);
    expect(capabilities({ ...adapter, limits: { ...adapter.limits, maxStorageBuffersPerShaderStage: 2 } }, desktop).gpu).toEqual([]);
    expect(capabilities({ ...adapter, limits: { ...adapter.limits, maxStorageBufferBindingSize: 8 * 64 ** 3 } }, desktop).gpu).toEqual([32, 64]);
  });

  it('rejects excessive jobs and invalid static fields before allocating a volume', () => {
    for (const overrides of [
      { N: 512 }, { steps: maxSteps(job.N) + 1 }, { steps: 1.5 }, { source: 'live' },
      { source: 'packet', N: 256, model: { id: 'harmonic' } }, { model: { id: 'constant' } },
      { dtScale: 0 }, { mass: NaN }, { L: Infinity },
    ]) expect(() => validateJob({ ...job, ...overrides })).toThrow();
    expect(() => propagateCPU({ ...job, N: 256 }, () => {})).toThrow(/budget/);
    expect(() => validateJob({ ...job, N: 256, allowLarge: 'yes' })).toThrow(/budget/);
    expect(validateJob({ ...job, N: 256, allowLarge: true })).toBeCloseTo(job.dtScale * (job.L / 256) ** 2, 14);
    expect(potentialField({ model: { id: 'custom', source: 'x+t' } })(1, 2, 3, 4)).toBe(5);
    expect(potentialField({ model: { id: 'custom', source: 'x+y-z' } })(1, 2, 3)).toBe(0);
    expect(() => potentialField({ model: { id: 'custom', source: '1/x' } })(0, 0, 0)).toThrow();
  });
});

describe('hardware precision checks', () => {
  it('uses the final norm, preserves phase and rejects incompatible comparisons', () => {
    const reference = { real: [0.25, 0], imaginary: [0, -0.25], time: 1 };
    const shifted = { real: [0, 0.25], imaginary: [0.25, 0], time: 1 };
    expect(comparePrecision(reference, reference)).toBe(0);
    expect(comparePrecision(shifted, reference)).toBeCloseTo(Math.SQRT2, 14);
    expect(comparePrecision({ ...reference, real: [0.5, 0] }, reference)).toBeCloseTo(Math.SQRT1_2, 14);
    expect(() => comparePrecision({ ...shifted, time: 2 }, reference)).toThrow(/incompatible/);
    expect(() => comparePrecision({ ...shifted, real: [0] }, reference)).toThrow(/incompatible/);
  });

  it('gates by backend precision and handles physical loss separately from reference error', () => {
    const task = { ...job, steps: 64, absorbing: true, absorbStrength: 6, absorbFrac: 0.2 };
    expect(tolerance(task, true)).toBe(64e-6);
    expect(tolerance({ ...task, absorbing: false }, true)).toBe(5e-6);
    expect(tolerance(task, false)).toBe(1e-9);
    const run = { probability: 0.1, initial: 1, tolerance: tolerance(task, true) };
    expect(unstableResult(run, 0.2)).toBe(false);
    expect(unstableResult(run, 0)).toBe(true);
    for (const override of [{ probability: 1.01 }, { error: 1e-4 }, { cpuError: 1e-4 },
      { cpuError: NaN }, { initial: Infinity }, { probability: 0 }]) {
      expect(unstableResult({ ...run, ...override }, 0.2)).toBe(true);
    }
  });
});

describe('split-step worker maths', () => {
  it('recovers the analytic two-mode state, including phase and all three spatial axes', () => {
    const progress = [];
    const result = propagateCPU(job, n => progress.push(n));
    expect(progress).toEqual([1, 2, 3, 4]);
    expect(result.probability).toBeCloseTo(1, 12);
    expect(result.error).toBeLessThan(1e-12);
    const pair = [0, 0], x = 2, y = 4, z = 8;
    sourceWave(job, result.elapsed)(x + 32 * y + 1024 * z, pair);
    const k = 2 * Math.PI / job.L;
    const phase = k * job.L / 32 * (3 * (x - 15.5) - 2 * (y - 15.5) + (z - 15.5)) -
      (3 ** 2 + 2 ** 2 + 1) * k ** 2 * result.elapsed / (2 * job.mass);
    expect(pair).toEqualCloseTo([(1 + Math.cos(phase)) / Math.sqrt(2000), Math.sin(phase) / Math.sqrt(2000)], 13);
  });

  it('precomputes FFT roots and signed-frequency kinetic factors, including Nyquist', () => {
    const dt = validateJob(job);
    const table = factors(job, dt);
    for (let i = 0; i < job.N; i++) {
      const theta = -2 * Math.PI * i / job.N;
      const frequency = (i < job.N / 2 ? i : i - job.N) * 2 * Math.PI / job.L;
      const p = -(frequency ** 2) * dt / (2 * job.mass);
      expect(table.slice(2 * i, 2 * i + 2)).toEqualCloseTo([Math.cos(theta), Math.sin(theta)]);
      expect(table.slice(2 * (i + job.N), 2 * (i + job.N + 1))).toEqualCloseTo([Math.cos(p), Math.sin(p)]);
    }
  });

  it('propagates a unit packet and honours a constant potential on a fresh copy', () => {
    const packet = { ...job, source: 'packet', steps: 1 };
    const { real, imaginary, mean, probability, elapsed } = propagateCPU(packet, () => {});
    expect(probability).toBeCloseTo(1, 12);
    expect(mean).toBeCloseTo(-job.L / 6 + (8 * Math.PI / job.L) * elapsed / job.mass, 4);
    const live = { ...packet, source: 'live', real, imaginary, time: elapsed };
    const free = propagateCPU(live, () => {});
    const model = { id: 'constant', params: { offset: 2 } };
    const shifted = propagateCPU({ ...live, model }, () => {});
    const c = Math.cos(-2 * elapsed), s = Math.sin(-2 * elapsed);
    expect(shifted.real).toEqualCloseTo(free.real.map((a, i) => c * a - s * free.imaginary[i]), 12);
    expect(shifted.imaginary).toEqualCloseTo(free.imaginary.map((b, i) => s * free.real[i] + c * b), 12);
    const i = job.N ** 3 / 2;
    expect(shifted.slice[0]).toBeCloseTo(shifted.real[i] ** 2 + shifted.imaginary[i] ** 2);
  });
});

describe('continuing the simulator wave', () => {
  const snapshot = {
    ...job, dtScale: 0.073, time: 1.87, wave: 'beam', order: 4,
    real: new Float64Array(job.N ** 3).fill(0.02), imaginary: new Float64Array(job.N ** 3),
    model: { id: 'barrier', params: { axis: 'y', height: 6.5, width: 1.5 }, centre: [0, -1, 0] },
    absorbing: true, absorbFrac: 0.24, absorbStrength: 8,
  };
  // Simulate selecting a larger free packet first, then returning to the paused wave.
  const live = { ...runSettings(snapshot, 'live', 'free', 128, 0.01), steps: 3 };

  it.each(['cpu','gpu'])('preserves a saveable clock on %s, including rounding at the upper limit', backend => {
    const task = { ...live, backend, steps: 8, dtScale: 0.08 };
    const dt = validateJob(task);
    expect(validateJob({ ...task, time: 1e8 - dt*task.steps })).toBe(dt);
    expect(() => validateJob({ ...task, time: 1e8 })).toThrow(/notebook/);
    expect(() => validateJob({ ...task, time: -1 })).toThrow(/notebook/);
    const fractional = { ...task, dtScale: 0.001 };
    const time = 1e8 - validateJob(fractional)*fractional.steps;
    expect(time + validateJob(fractional)*fractional.steps).toBe(1e8);
    expect(() => validateJob({ ...fractional, time })).toThrow(/notebook/);
  });

  it.each(['free', 'doubleSlit'])('keeps %s hard walls on the prepared cpu state only', id => {
    const model = { id, hardWall: true };
    const source = { ...snapshot, model, L: 4, absorbing: false };
    const task = { ...runSettings(source, 'live', 'current', 32, 0.1), steps: 8 };
    expect(solver(task)).toMatchObject({ order: 2, gpu: false });
    expect(validateJob(task)).toBe(task.dtScale * (4 / 32) ** 2);
    expect(() => validateJob({ ...task, backend: 'gpu' })).toThrow(/cpu/);
    expect(() => validateJob({ ...task, source: 'packet', order: 2 })).toThrow(/prepared/);
    expect(runSettings(source, 'packet', 'free', 64, 0.08).model).not.toHaveProperty('hardWall');
    expect(runSettings(source, 'benchmark', 'current', 64, 0.08).model).not.toHaveProperty('hardWall');
  });

  it('cannot cross a closed hard wall by wrapping round the domain in the cpu worker', () => {
    const model = {
      id: 'doubleSlit', hardWall: true, centre: [0, 0, 0],
      params: { axis: 'x', openings: 'closed', width: 1, gap: 2, slitWidth: 1, height: 30 },
    };
    const real = live.real.map((v, i) => i % live.N < 12 ? v : 0);
    const task = { ...live, model, real, absorbing: false, steps: 12 };
    const result = propagateCPU(task, () => {});
    expect(result.probability).toBeCloseTo(result.initial, 12);
    expect(result.real.every((v, i) => i % task.N < 14 || (v === 0 && result.imaginary[i] === 0))).toBe(true);
  });

  it.each([true, false])('matches every simulator sample and the end time with absorption %s', absorbing => {
    const task = { ...live, absorbing };
    const dt = snapshot.dtScale * (snapshot.L / snapshot.N) * (snapshot.L / snapshot.N);
    expect(validateJob(task)).toBe(dt);
    expect(solver(task)).toMatchObject({ gpu: absorbing, order: absorbing ? 2 : 4 });
    const engine = propagator({ ...snapshot, dt, absorbing });
    const re = snapshot.real.slice(), im = snapshot.imaginary.slice();
    let time = snapshot.time;
    for (let i = 0; i < task.steps; i++) time = engine.step(re, im, time);
    const result = propagateCPU(task, () => {});
    expect(result.time).toBe(time);
    expect(result.real.every((v, i) => v === re[i] && result.imaginary[i] === im[i])).toBe(true);
    expect(snapshot.real.every((v, i) => v === 0.02 && snapshot.imaginary[i] === 0)).toBe(true);
    expect(resultPatch(task, result)).toEqual({ continuation: true, real: result.real, imaginary: result.imaginary, time });
    expect(result.initial).toBeCloseTo(0.4, 10);
    if (absorbing) expect(result.probability).toBeLessThan(0.395);
    else expect(result.probability).toBeCloseTo(0.4, 10);
    expect(unstableResult(result, solver(task).width)).toBe(false);
    expect(unstableResult({ ...result, probability: 0.42 }, solver(task).width)).toBe(true);
  });

  it('integrates V=t from the paused time and routes only compatible steps to webgpu', () => {
    const model = { id: 'custom', source: 't', dynamic: true };
    const task = { ...live, model, absorbing: false };
    expect(solver(task)).toEqual({ gpu: true, order: 2, width: 0, dynamic: true });
    const result = propagateCPU(task, () => {});
    const angle = (task.time ** 2 - result.time ** 2) / 2;
    expect(result.real[0]).toBeCloseTo(0.02 * Math.cos(angle), 14);
    expect(result.imaginary[0]).toBeCloseTo(0.02 * Math.sin(angle), 14);
    expect(validateJob({ ...task, backend: 'gpu' })).toBe(validateJob(task));
    expect(() => validateJob({ ...live, absorbStrength: 0, backend: 'gpu' })).toThrow(/cpu/);
    expect(solver({ ...live, absorbFrac: 0.5 / live.N }).order).toBe(4);
    expect(() => validateJob({ ...live, absorbFrac: NaN })).toThrow(/absorbing/);
    expect(() => validateJob({ ...live, order: 8 })).toThrow(/integrator/);
  });

  it.each([0, 3.5])('applies both phase and quartic absorption to gpu half steps for V=%s', offset => {
    const model = offset ? { id: 'constant', params: { offset } } : { id: 'free' };
    const task = { ...live, model, backend: 'gpu' };
    const dt = validateJob(task);
    const kick = new Float32Array(2 * task.N ** 3);
    kickSampler(task, dt).sample(kick, 0, task.time, true);
    const { N, absorbFrac, absorbStrength } = live;
    const corner = 3 * (1 - 0.5 / (N * absorbFrac)) ** 4;
    const centre = (1 + N + N ** 2) * N / 2;
    for (const [index, weight] of [[0, corner], [centre, 0]]) {
      const decay = Math.exp(-dt * weight * absorbStrength / 2);
      expect(kick[2 * index]).toBe(Math.fround(decay * Math.cos(-dt * offset / 2)));
      expect(kick[2 * index + 1]).toBeCloseTo(decay * Math.sin(-dt * offset / 2), 8);
    }
    expect(kickSampler({ ...task, model: { id: 'free' }, absorbing: false }, dt)).toBeNull();
  });

  it('reproduces the complex fresh packet from its simulator controls and starts the chosen field at zero time', () => {
    const model = { id: 'custom', source: 't', dynamic: true };
    const settings = runSettings({ ...snapshot, model }, 'packet', 'current', 32, 0.08);
    expect(settings).toMatchObject({ time: 0, order: 2, absorbing: false, model, dtScale: 0.08 });
    expect(solver(settings).gpu).toBe(true);
    const patch = resultPatch(settings, propagateCPU({ ...settings, steps: 1 }, () => {}));
    expect(patch).toMatchObject({ continuation: false, order: 2, absorbing: false, model, widths: null, wave: 'packet' });
    const { N, L, sigma, x0, y0, z0, k0x, k0y, k0z, amp, phase } = patch;
    const re = new Float64Array(N ** 3), im = re.slice();
    injectGaussian(re, im, createCoordinateArray(N, L), L, {
      centre: [x0, y0, z0], k: [k0x, k0y, k0z], widths: [sigma, sigma, sigma],
      amplitude: amp, phase: phase * Math.PI / 180,
    });
    const make = sourceWave(settings), pair = [0, 0];
    let maxError = 0;
    for (let i = 0; i < re.length; i++) {
      make(i, pair);
      maxError = Math.max(maxError, Math.hypot(pair[0] - re[i], pair[1] - im[i]));
    }
    expect(maxError).toBeLessThan(1e-13);
  });
});

describe('large-grid propagation', () => {
  const packet = { ...job, source:'packet', model:{ id:'gaussian' }, backend:'gpu' };

  it('varies spatial samples at fixed physical time without altering a simulator step', () => {
    const task = { ...job, N:128, stepGrid:32, dtScale:0.08, steps:64 };
    expect(validateJob(task) * task.steps).toBe(0.5);
    expect(validateJob({ ...task, N:256, allowLarge:true }) * task.steps).toBe(0.5);
    expect(validateJob({ ...task, N:256, allowLarge:true, stepGrid:64 }) * 256).toBe(0.5);
    expect(() => validateJob({ ...task, N:64 })).toThrow(/time step/);
    expect(() => validateJob({ ...task, stepGrid:1 })).toThrow(/time step/);
    expect(() => validateJob({ ...task, steps:257 })).toThrow(/invalid/);
  });

  it('allows spatial and time-varying potentials only with the large-grid opt-in', () => {
    const grid = { ...packet, N:256 };
    for (const model of [packet.model, { id:'custom', source:'x*y*z+t' }]) {
      expect(() => validateJob({ ...grid, model })).toThrow(/budget/);
      const enabled = { ...grid, model, allowLarge:true };
      expect(validateJob(enabled)).toBe(job.dtScale * (job.L/256)**2);
      expect(() => validateJob({ ...enabled, source:'benchmark' })).toThrow(/field/);
      expect(() => validateJob({ ...enabled, backend:'cpu' })).toThrow(/budget/);
      expect(() => validateJob({ ...enabled, source:'live' })).toThrow(/original grid/);
    }
  });

  it('fills arbitrary slabs on the 256³ grid at the correct midpoint and checks both endpoints', () => {
    const task = { ...packet, N:256, allowLarge:true, model:{ id:'custom', source:'x+10*y-5*z+37*t' } };
    const dt = validateJob(task), phase = new Float32Array(12);
    const kick = kickSampler(task, dt);
    const start = 128*256**2 - 3;
    for (const t of [0, dt]) {
      kick.sample(phase, start, t, !t);
      for (let j = 0; j < phase.length/2; j++) {
        const [x,y,z] = [1,256,65536].map(stride => (Math.floor((start+j)/stride)%256 - 127.5)*task.L/256);
        const phi = -dt*(x + 10*y - 5*z + 37*(t+dt/2))/2;
        expect(phase[2*j]).toBe(Math.fround(Math.cos(phi)));
        expect(phase[2*j+1]).toBe(Math.fround(Math.sin(phi)));
      }
    }
    for (const at of [0, 0.5, 1]) {
      const invalid = { ...task, model:{ id:'custom', source:'1/(t-' + at*dt + ')' } };
      expect(() => kickSampler(invalid, dt).sample(phase, start, 0, true)).toThrow(/outside/);
    }
  });

  it.each([
    { id:'free' }, { id:'barrier', params:{ axis:'y' }, centre:[0,0.4,0] },
    { id:'gaussian' }, { id:'doubleSlit' }, { id:'custom', source:'x*y + z*sin(15*t)' },
  ])('reproduces the simulator in fp64 for $id', model => {
    const task = { ...packet, model };
    const gold = propagateCPU(task, () => {});
    const ref = referenceWave(task);
    expect(comparePrecision(ref, gold)).toBeLessThan(1e-12);
  });

  it('checks a plane-wave pair on independent Fourier shells and preserves high-grid memory limits', () => {
    const task = { ...job, N:128, steps:1, stepGrid:32 };
    const progress = [];
    const ref = referenceWave(task, n => progress.push(n));
    expect(progress).toEqual([1]);
    const elapsed = validateJob(task);
    const collect = collector(task, elapsed, ref);
    const exact = sourceWave(task, elapsed);
    const pair = [0,0];
    for (let i=0; i<ref.real.length; i++) {
      exact(i, pair);
      collect.sample(i, -pair[0], -pair[1]);
    }
    const result = collect.finish(1, elapsed);
    expect(result.real).toBeNull();
    expect(result.imaginary).toBeNull();
    expect(result.cpuError).toBeCloseTo(2, 10);
    expect(result.error).toBeCloseTo(2, 10);
    expect(() => collect.finish(1, elapsed+1)).toThrow(/reference/);
  }, 30000);

  it('weights the reference difference by the full surviving norm', () => {
    const ref = { real:[0.1,0], imaginary:[0,0.2], time:1 };
    const result = collector(job, 1, ref);
    result.sample(0, 0.1, 0);
    result.sample(1, 0, -0.2);
    expect(result.finish(1,1).cpuError).toBeCloseTo(0.4/Math.sqrt(0.05),12);
  });
});
