import { describe, expect, it } from 'vitest';
import { createPacer, createHistory, resumeMetadata } from '../../src/lab/history.js';
import { decodeState, encodeState, setupHash, sharedSetup, units } from '../../src/lab/state.js';
import { initialConditions, modelAtTime } from '../../src/lab/wave.js';
import { projection, landscape, makeComparison } from '../../src/lab/compare/analysis.js';
import { prepare } from '../../src/lab/experiments/prepare.js';
import { defaults } from '../../src/lab/experiments/catalogue.js';
import { measureSlits } from '../../src/physics/slits.js';
import { calculateNorm, createCoordinateArray } from '../../src/physics/quantum.js';
import { positionScreen } from '../../src/lab/detector/model.js';
import { potentialModels } from '../../src/physics/potentials.js';

const N = 32, L = 10, dx = L / N;
function potential(id) {
  const params = Object.fromEntries(potentialModels.find(m => m.id === id).params.map(p => [p.key, p.value]));
  return { id, params, centre: [0, 0, 0] };
}
function snapshot() {
  return {
    N, L, wave: 'trefoil', initialWave: 'trefoil', dtScale: 0.08, dt: dx ** 2 * 0.08,
    mass: 1, absorbing: false, absorbFrac: 0.15, absorbStrength: 3, order: 2, model: potential('free'),
    time: 0.25, stepsPerFrame: 2, rate: 0.1, unitLength: 1, remaining: 0,
    sigma: 0.6, widths: null, phase: 0, k0x: 2, k0y: 0, k0z: 0, x0: -2, y0: 0, z0: 0, amp: 1,
    mode: 'volume', current: true, contours: true, section: 0, axis: 'z', fraction: 0.2, grid: true,
    densityScale: 1.2, showPhase: true, clip: { axis: 'x', offset: -0.2, flip: true },
    camera: [0, 0, 53], target: [0, 0, 0], ...initialConditions({ N, L, wave: 'trefoil' }),
  };
}

describe('notebook', () => {
  it('stops both comparison waves at the last saveable instant', () => {
    const s = snapshot();
    s.time = 1e8 - s.dt;
    const pair = makeComparison(s, potential('harmonic'));
    pair.step(1);
    const before = pair.state(0).real.slice();
    expect(() => pair.step(1)).toThrow(/notebook range/);
    expect(pair.state(0).time).toBe(1e8);
    expect(pair.state(1).time).toBe(1e8);
    expect(pair.state(0).real.every((v,i) => v === before[i])).toBe(true);
  });

  it('round-trips complex samples, view and clock bit for bit', () => {
    const state = snapshot();
    state.imaginary[42] = -0;
    const copy = decodeState(encodeState(state));
    expect(copy).toEqual(state);
    expect(Object.is(copy.imaginary[42], -0)).toBe(true);
    expect(copy.real).not.toBe(state.real);
  });

  it('validates the field at the saved instant and keeps the live time-step arithmetic', () => {
    const s = { ...snapshot(), L:8.5, dtScale:0.081 };
    expect(decodeState(encodeState(s)).dt).toBe(s.dtScale * (s.L/s.N) * (s.L/s.N));
    const model = { ...s.model, id:'custom', source:'1/(t-0.25)' };
    expect(() => encodeState({ ...s, model })).toThrow(/invalid potential/);
    expect(() => encodeState({ ...s, note:'x'.repeat(16384) })).toThrow(/header/);
  });

  it('supports saved 3d experiment preparations and all potential families', () => {
    const state = snapshot();
    for (const id of ['drive', 'tunnel', 'squeezing', 'beating', 'scattering', 'resonance', 'revival', 'wells', 'lattice']) {
      const run = prepare(id, defaults(id));
      const copy = decodeState(encodeState({ ...state, ...run }));
      expect(copy.model.id).toBe(run.model.id);
      expect(copy.real[50346]).toBe(run.real[50346]);
      expect(copy.dt).toBeCloseTo(run.dtScale * (run.L / run.N) ** 2, 14);
    }
    for (const { id } of potentialModels) {
      state.model = potential(id);
      expect(sharedSetup(setupHash(state)).model).toEqual(state.model);
    }
  });
  it('keeps hard boundaries distinct from periodic runs and rejects waves in excluded cells', () => {
    const state = { ...snapshot(), wave:'beam', model:{ ...potential('doubleSlit'),hardWall:true } };
    expect(() => encodeState(state)).toThrow(/wave inside wall/);
    const mask = modelAtTime(state);
    for (let i=0;i<mask.length;i++) if (mask[i]) state.real[i] = state.imaginary[i] = 0;
    const copy = decodeState(encodeState(state));
    expect(copy.model.hardWall).toBe(true);
    expect(setupHash({ ...state,wave:'trefoil' })).toBeNull();
    expect(() => encodeState({ ...state,model:{ ...potential('harmonic'), hardWall:true } })).toThrow(/hard wall/);
  });
  it('keeps the point density scale and beam provenance in files but drops them on a restart', () => {
    const state = { ...snapshot(), initialPeak: 0.825, beamChanged: false };
    expect(sharedSetup(setupHash(state))).not.toHaveProperty('initialPeak');
    expect(() => encodeState({ ...state, initialPeak: -1 })).toThrow(/initial peak/);
    expect(() => encodeState({ ...state, beamChanged: 'no' })).toThrow(/beam history/);
    expect(() => encodeState({ ...state, beamChanged: true })).toThrow(/beam history/);
    const beam = { ...state, wave: 'beam', model: potential('doubleSlit'), beamChanged: true };
    expect(decodeState(encodeState(beam))).toMatchObject({ initialPeak: 0.825, beamChanged: true });
  });
  it('validates version, ranges, custom formulae, finite wave probability and checksums', () => {
    const state = snapshot();
    const data = encodeState(state);
    new Uint8Array(data)[data.byteLength - 1] ^= 1;
    expect(() => decodeState(data)).toThrow(/checksum/);
    expect(() => decodeState(data.slice(0, 10))).toThrow();
    expect(() => encodeState({ ...state, N: 4096 })).toThrow(/invalid N/);
    expect(() => sharedSetup('#setup=' + encodeURIComponent(JSON.stringify({ version: 3 })))).toThrow(/version/);
    const model = { ...state.model, id: 'custom', source: '1/(t-t)' };
    expect(setupHash({ ...state, model })).toBeNull();
    const singularStart = { ...state, model: { ...model, source: '1/t', dynamic: true } };
    expect(modelAtTime(singularStart)[0]).toBe(4);
    expect(setupHash(singularStart)).toBeNull();
    expect(() => sharedSetup('#setup=' + encodeURIComponent(JSON.stringify({
      ...JSON.parse(decodeURIComponent(setupHash(state).slice(7))), model,
    })))).toThrow();
    state.real[123] = NaN;
    expect(() => encodeState(state)).toThrow(/probability/);
  });
  it('rejects a nonfinite sample on load even with a matching checksum', () => {
    const data = encodeState(snapshot());
    const view = new DataView(data);
    view.setFloat64(data.byteLength - 8, NaN, true);
    let hash = 2166136261;
    for (const byte of new Uint8Array(data, 12)) hash = Math.imul(hash ^ byte, 16777619);
    view.setUint32(8, hash, true);
    expect(() => decodeState(data)).toThrow(/probability/);
  });
  it('distinguishes a restart link from a time-resolved file', () => {
    const state = snapshot();
    state.real.fill(0);
    const restored = sharedSetup(setupHash(state));
    expect(restored.time).toBe(0);
    expect(restored.real).toEqual(snapshot().real);
    expect(setupHash({ ...state, wave: 'eigenstate' })).toBeNull();
  });
  it('uses consistent electron units across length scales', () => {
    const u = units(1);
    expect(u.time).toBeCloseTo(8.638, 3);
    expect(u.energy).toBeCloseTo(0.07619964, 7);
    expect(units(2).energy).toBeCloseTo(u.energy / 4);
    expect(units(2).momentum / u.momentum).toBeCloseTo(0.5);
  });
});

describe('playback', () => {
  it('counts lab steps towards the beam stop only for a continuation of the same physical run', () => {
    const state = { ...snapshot(), model: potential('doubleSlit'), wave: 'beam', remaining: 100, initialPeak: 0.05 };
    const patch = { time: state.time + 8 * state.dt, model: structuredClone(state.model) };
    expect(resumeMetadata(state, patch)).toEqual({ initialPeak: 0.05, remaining: 92, beamChanged: false });
    expect(resumeMetadata(state, { time: state.time + 102 * state.dt }).remaining).toBe(0);
    expect(resumeMetadata(state, { ...patch, absorbing: true }).remaining).toBe(0);
    expect(resumeMetadata(state, { time: state.time + 0.5 * state.dt }).remaining).toBe(0);
    patch.model.params.openings = 'closed';
    expect(resumeMetadata(state, patch)).toEqual({ initialPeak: 0.05, remaining: 0, beamChanged: true });
    expect(resumeMetadata({ ...state, beamChanged: true }, { time: state.time })).toMatchObject({ beamChanged: true, remaining: 0 });
    expect(resumeMetadata({ ...state, wave: 'gaussian' }, patch)).toEqual({ initialPeak: 0.05 });
  });
  it('keeps a bounded timeline and branches after rewind', () => {
    const h = createHistory(3 * 16);
    const a = new Float64Array(1), b = new Float64Array(1), owner = {};
    for (let i = 0; i < 5; i++) {
      a[0] = i;
      b[0] = -i;
      h.capture(owner, a, b, i, 10 - i);
    }
    expect(h.restore(0, owner, a, b)).toEqual({ cursor: 0, time: 2, times: [2, 3, 4], remaining: 8 });
    expect([a[0], b[0]]).toEqual([2, -2]);
    expect(h.capture(owner, a, b, 2.5).times).toEqual([2, 2.5]);
    expect(h.restore(1, {}, a, b)).toBeNull();
    expect(h.capture({}, a, b, 17).times).toEqual([17]);
    expect(h.clear().times).toEqual([]);
  });
  it('paces by elapsed time at different rendering frequencies without changing Δt', () => {
    for (const interval of [10, 20, 40]) {
      const pace = createPacer(0.5, 0.01);
      let steps = 0;
      for (let t = 0; t <= 1000; t += interval) steps += pace(t);
      expect(steps).toBe(50);
      expect(pace(100000)).toBeLessThanOrEqual(6);
    }
  });
});

describe('calibrated screen', () => {
  it('matches the slit readout to the detector on the same layer including survival and bin widths', () => {
    const state = snapshot();
    state.imaginary.fill(0);
    const norm = calculateNorm(state.real, state.imaginary, dx ** 3);
    const coord = createCoordinateArray(N, L);
    for (const axis of 'xyz') {
      const model = potential('doubleSlit');
      model.params.axis = axis;
      const screen = measureSlits(state.real, state.imaginary, coord, model);
      const detector = positionScreen(state, { axis, slice: coord.indexOf(screen.screen), resolution: N });
      for (let i = 0; i < N; i++) {
        let weight = 0;
        for (let j = 0; j < N; j++) {
          weight += detector.probabilities[detector.horizontal === screen.transverse ? i + j * N : j + i * N];
        }
        expect(weight * norm).toBeCloseTo(screen.values[i] * dx ** 2, 14);
      }
    }
  });
});

describe('compare', () => {
  it('integrates both representations to the same surviving probability on every plane', () => {
    const state = snapshot();
    state.real.fill(0);
    for (const axis of 'xyz') {
      const a = projection(state, axis, false);
      const b = projection(state, axis, true);
      expect(a.p).toBeLessThan(1);
      expect(a.p).toBeGreaterThan(0);
      for (const chart of [a, b]) {
        expect(chart.p).toBeCloseTo(a.p, 12);
        expect(chart.marginal.reduce((s, v) => s + v, 0) * chart.step).toBeCloseTo(a.p, 12);
      }
    }
  });
  it('centres the Fourier bins and displays the signed potential on the requested cell plane', () => {
    const s = snapshot();
    for (let i = 0; i < N ** 3; i++) {
      const phase = -3 * i % N * (2 * Math.PI / N);
      s.real[i] = Math.cos(phase) / (L ** 1.5);
      s.imaginary[i] = Math.sin(phase) / (L ** 1.5);
    }
    const m = projection(s, 'z', true);
    expect(m.marginal[N / 2 - 3] * m.step).toBeCloseTo(1, 12);
    const V = modelAtTime({ ...s, model: potential('force') });
    const cut = landscape(V, N, 'x', 0);
    expect(cut.low).toBeCloseTo(L / 2 - dx / 2);
    expect(cut.high).toBe(cut.low);
    expect(landscape(V, N, 'z', 4).low).toBeCloseTo(-cut.high);
  });
  it('keeps clocks and initial states synchronised without mutating the paused wave', () => {
    const snapshotA = snapshot();
    const pair = makeComparison(snapshotA, potential('harmonic'));
    pair.step(5);
    const a = pair.state(0), b = pair.state(1);
    expect(a.time).toBe(b.time);
    expect(a.time).toBeCloseTo(snapshotA.time + 5 * snapshotA.dt, 14);
    expect(a.real[13724]).not.toBe(b.real[13724]);
    expect(snapshotA.real[13724]).toBe(snapshot().real[13724]);
    for (const view of ['pair', 'fourier', 'landscape']) {
      const frame = pair.frame({ view, axis: 'z', depth: 15 });
      expect(frame.left.map).toHaveLength(N * N);
      expect(frame.right.map).toHaveLength(N * N);
    }
  });
});
