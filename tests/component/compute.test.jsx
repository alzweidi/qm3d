// @vitest-environment jsdom
import { act, fireEvent, render, screen } from '@testing-library/react';
import { afterEach, expect, it, vi } from 'vitest';
import Compute from '../../src/lab/compute/Compute.jsx';

afterEach(() => {
  vi.restoreAllMocks();
  vi.unstubAllGlobals();
});

const wave = {
  N: 32, L: 8, mass: 1, dtScale: 0.125, time: 1, wave: 'packet', model: { id: 'free' },
  real: new Float64Array(32 ** 3).fill(8 ** -1.5), imaginary: new Float64Array(32 ** 3),
};
const click = name => fireEvent.click(screen.getByText(name));
const choose = (name, value) => fireEvent.change(screen.getByRole('combobox', { name }), { target: { value } });

function open(snapshot = wave) {
  const apply = vi.fn(), workers = [];
  vi.stubGlobal('Worker', class {
    terminate = vi.fn();
    postMessage(job) {
      this.job = job;
      workers.push(this);
    }
    reply(data) { act(() => this.onmessage({ data })); }
  });
  vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockReturnValue(null);
  render(<Compute snapshot={snapshot} apply={apply} />);
  expect(screen.getByText('run in worker')).toBeDisabled();
  workers[0].reply({ limits: { gpu: [32, 64, 128, 256], cpu: [32, 64, 128], software: false } });
  expect(workers[0].terminate).toHaveBeenCalled();
  return { workers, apply };
}

it('keeps a failed precision check out of the simulator and accepts the verified retry', () => {
  const { workers, apply } = open();
  fireEvent.click(screen.getByLabelText(/check every complex cell/));
  click('run in worker');
  expect(workers[1].job).toMatchObject({ verify: true, source: 'live', time: 1 });
  workers[1].reply({ checking: true, checked: 2 });
  expect(screen.getByText(/cpu check · 2/)).toBeVisible();
  const { real, imaginary } = wave;
  const result = {
    real, imaginary, time: 1.0625, initial: 1, probability: 1, mean: 0,
    backend: 'webgpu', slice: new Float32Array(32 ** 2), ms: 5, tolerance: 5e-6,
  };
  workers[1].reply({ result: { ...result, cpuError: 1e-3 } });
  expect(screen.getByRole('alert')).toHaveTextContent('wave error');
  expect(screen.getByText('open result in simulator')).toBeDisabled();
  click('run again');
  workers[2].reply({ result: { ...result, cpuError: 1e-7 } });
  expect(screen.queryByRole('alert')).toBeNull();
  click('open result in simulator');
  expect(apply).toHaveBeenCalledWith({ real, imaginary, time: result.time, continuation: true });
});

it('ignores stale progress and errors after cancellation and allows a retry after a crash', () => {
  const { workers } = open();
  click('run in worker');
  click('stop');
  expect(workers[1].terminate).toHaveBeenCalled();
  click('run in worker');
  workers[2].reply({ step: 3 });
  workers[1].reply({ step: 6 });
  act(() => workers[1].onerror());
  expect(screen.getByRole('progressbar')).toHaveValue(3);
  act(() => workers[2].onerror());
  expect(screen.getByRole('alert')).toHaveTextContent('stopped unexpectedly');
  expect(screen.getByText('run in worker')).toBeEnabled();
});

it('locks hard walls to the live CPU grid and requests permission for a fresh 256³ wave', () => {
  const { workers } = open({ ...wave, model: { id: 'free', hardWall: true } });
  expect(screen.getByRole('combobox', { name: 'processor' })).toBeDisabled();
  expect(screen.getByRole('combobox', { name: 'grid' })).toBeDisabled();
  choose('initial state', 'packet');
  choose('grid', '256');
  fireEvent.click(screen.getByLabelText(/spacing for Δt/));
  expect(screen.getByText('run in worker')).toBeDisabled();
  fireEvent.click(screen.getByLabelText(/allow a 128 mib/));
  click('run in worker');
  expect(workers[1].job).toMatchObject({ N: 256, stepGrid: 32, allowLarge: true, time: 0 });
  expect(workers[1].job.model.hardWall).toBeUndefined();
  choose('initial state', 'live');
  expect(workers[1].terminate).toHaveBeenCalled();
  expect(screen.getByRole('combobox', { name: 'processor' })).toHaveValue('cpu');
});
