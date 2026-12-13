import { readFile } from 'node:fs/promises';
import { afterAll, afterEach, beforeAll, beforeEach, expect, it, vi } from 'vitest';
import { defaults } from '../../src/lab/many/chain.js';
import { periodicBackend } from '../../src/engine/periodic.js';
import * as gpu from '../../src/lab/compute/webgpu.js';

const scope = {};
let compute;
beforeAll(async () => {
  vi.stubGlobal('self', scope);
  vi.stubGlobal('fetch', async () => new Response(await readFile('src/engine/qm3d.wasm')));
  await import('../../src/lab/compute/compute.worker.js');
  compute = scope.onmessage;
});
afterAll(() => vi.unstubAllGlobals());
afterEach(() => vi.restoreAllMocks());

const adapter = {
  info: { isFallbackAdapter: false },
  limits: {
    maxStorageBuffersPerShaderStage: 8, maxStorageBufferBindingSize: 2 ** 27, maxBufferSize: 2 ** 28,
    maxComputeWorkgroupSizeX: 256, maxComputeInvocationsPerWorkgroup: 256,
    maxComputeWorkgroupStorageSize: 16384, maxComputeWorkgroupsPerDimension: 65535,
  },
};
beforeEach(() => {
  vi.stubGlobal('navigator', {
    gpu: { requestAdapter: vi.fn(async () => adapter) },
    deviceMemory: 8, hardwareConcurrency: 8,
  });
});

// transfer the buffers so a worker that reuses a detached wave will fail here too
async function send(data, handle = scope.onmessage) {
  const messages = [];
  scope.postMessage = (message, transfer = []) => {
    messages.push({ ...structuredClone(message, { transfer }), transfers: transfer.length });
  };
  await handle({ data: structuredClone(data) });
  return messages;
}

const job = {
  source: 'benchmark', backend: 'auto', N: 32, L: 8, mass: 1, steps: 2,
  dtScale: 0.125, time: 0, model: { id: 'free' },
};

it('reports available grids without starting a calculation, even if the adapter request fails', async () => {
  const probe = () => send({ probe: true }, compute);
  expect((await probe())[0].limits.gpu).toEqual([32, 64, 128, 256]);
  navigator.gpu.requestAdapter.mockImplementation(async () => { throw new Error('unavailable'); });
  expect((await probe())[0].limits).toMatchObject({ gpu: [], cpu: [32, 64, 128] });
  expect((await send({ ...job, backend: 'gpu' }, compute))[0].error).toMatch(/cannot run/);
});

it('avoids software rendering in auto mode and skips adapter discovery on the cpu', async () => {
  navigator.gpu.requestAdapter.mockImplementation(async () => ({ ...adapter, info: { isFallbackAdapter: true } }));
  const dispatch = vi.spyOn(gpu, 'propagateGPU');
  for (const backend of ['auto', 'cpu']) {
    const { result } = (await send({ ...job, backend }, compute)).at(-1);
    expect(result).toMatchObject({ backend: 'cpu', reason: null });
  }
  expect(navigator.gpu.requestAdapter).toHaveBeenCalledTimes(1);
  expect(dispatch).not.toHaveBeenCalled();
});

it('falls back to the original wave on device loss only when the backend is automatic', async () => {
  vi.spyOn(gpu, 'propagateGPU').mockImplementation(async () => { throw new Error('device lost'); });
  const [first, second, last] = await send(job, compute);
  expect([first.step, second.step]).toEqual([1, 2]);
  expect(last.transfers).toBe(3);
  expect(last.result).toMatchObject({ backend: 'cpu', reason: 'device lost', time: 1/64 });
  expect(last.result.error).toBeLessThan(1e-12);
  expect(last.result.real).toHaveLength(32 ** 3);
  expect(periodicBackend(32)).toBe('rust / wasm');
  for (const change of [{ backend: 'gpu' }, { N: 256, allowLarge: true }]) {
    expect(await send({ ...job, ...change }, compute)).toEqual([{ error: 'device lost', transfers: 0 }]);
  }
});

it('rejects a phase error even when the gpu preserves the norm and the density', async () => {
  const live = {
    ...job, source: 'live', verify: true, time: 1,
    real: new Float64Array(32 ** 3).fill(8 ** -1.5), imaginary: new Float64Array(32 ** 3),
  };
  vi.spyOn(gpu, 'propagateGPU').mockImplementation(async () => ({
    time: 1 + 1/64, initial: 1, probability: 1, slice: new Float32Array(32 ** 2),
    real: live.imaginary.slice(), imaginary: live.real.slice(),
  }));
  const checked = await send(live, compute);
  expect(checked[0]).toMatchObject({ checking: true, checked: 0 });
  const { result } = checked.at(-1);
  expect(result.backend).toBe('cpu');
  expect(result.reason).toMatch(/tolerance/);
  expect(result.real[0]).toBeCloseTo(live.real[0], 13);
  const explicit = (await send({ ...live, backend: 'gpu' }, compute)).at(-1).result;
  expect(explicit.backend).toBe('webgpu');
  expect(explicit.cpuError).toBeCloseTo(Math.SQRT2, 12);
});

it('blocks oversized verification and invalid clocks before GPU dispatch', async () => {
  navigator.deviceMemory = 2;
  const dispatch = vi.spyOn(gpu, 'propagateGPU');
  expect((await send({ ...job, N: 128, verify: true }, compute))[0].error).toMatch(/memory/);
  expect((await send({ ...job, time: 1e8 }, compute))[0].error).toMatch(/notebook range/);
  expect(dispatch).not.toHaveBeenCalled();
});

const snapshot = {
  N: 8, L: 8, mass: 1, model: { id: 'free' }, dt: 1/8, time: 2, order: 2,
  real: new Float64Array(8 ** 3).fill(8 ** -1.5), imaginary: new Float64Array(8 ** 3),
};

it('keeps the pair on one clock and transfers the selected branch, including index zero', async () => {
  await import('../../src/lab/compare/pair.worker.js');
  const alternate = { id: 'custom', source: '2' };
  const options = { view: 'pair', axis: 'z' };
  expect(await send({ snapshot, alternate })).toEqual([]);
  const [{ frame }] = await send({ options, steps: 2 });
  expect(frame.time).toBe(2.25);
  for (const take of [0, 1]) {
    const [{ state, transfers }] = await send({ take });
    expect(transfers).toBe(2);
    expect(state.time).toBe(frame.time);
    expect(state.imaginary[0]).toBeCloseTo(-snapshot.real[0] * Math.sin(take / 2), 12);
  }
  await send({ snapshot: { ...snapshot, time: 1e8 }, alternate });
  expect((await send({ options, steps: 1 }))[0].error).toMatch(/notebook range/);
});

it('transfers both spin branches after the last progress message', async () => {
  await import('../../src/lab/spin/pulse.worker.js');
  const run = shift => send({ snapshot, settings: { shift, steps: 1 } });
  expect((await run(3))[0].error).toMatch(/invalid pulse/);
  const [step, last] = await run(1);
  expect(step.step).toBe(1);
  expect(last.transfers).toBe(4);
  expect(last.result.time).toBe(2.125);
  expect(last.result.up.real[0]).toBeCloseTo(last.result.down.real.at(-1), 12);
});

it('returns only an accepted adaptive wave and reports a rejected time range', async () => {
  await import('../../src/lab/numerics/numerics.worker.js');
  const run = time => send({ method: 'adaptive', snapshot: { ...snapshot, time }, settings: { steps: 2 } });
  expect((await run(1e8))[0].error).toMatch(/notebook range/);
  const messages = await run(2);
  expect(messages[0].status).toBeDefined();
  expect(messages.at(-1)).toMatchObject({ transfers: 2, result: { time: 2.25 } });
});

it('returns one amplitude buffer per requested level and rejects invalid grids', async () => {
  await import('../../src/lab/spectrum/solver.worker.js');
  expect((await send({ ...snapshot, N: 128 }))[0].error).toMatch(/grid/);
  const { result, transfers } = (await send({ ...snapshot, count: 2 })).at(-1);
  expect(transfers).toBe(2);
  expect(result.states[1].energy).toBeCloseTo(Math.PI ** 2 / 32, 12);
});

it('reports the whole boson sector or an error without silently truncating', async () => {
  await import('../../src/lab/many/many.worker.js');
  expect((await send({ ...defaults, particles: 8, sites: 8 }))[0].error).toMatch(/particle count/);
  expect((await send(defaults))[0].result.stats.states).toBe(20);
});

it('pairs each verified slit row with its coarse time step and signals completion last', async () => {
  await import('../../src/lab/refine/refine.worker.js');
  const run = openings => send({ openings, max: 64, verify: true });
  expect((await run('invalid')).at(-1).error).toMatch(/slit/);
  const [coarse, fine, { row }, end] = await run('closed');
  expect([coarse.status, fine.status]).toEqual(['64³', '64³ · half step']);
  expect(row.steps).toBe(2 * row.coarse.steps);
  expect(row.beyond).toBe(0);
  expect(end.done).toBe(true);
  const plain = await send({ openings: 'closed', max: 64, verify: false });
  expect(plain[1].row).toEqual(row.coarse);
  expect(plain[2].done).toBe(true);
});
