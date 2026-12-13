// @vitest-environment jsdom
import { afterEach, it, expect, vi } from 'vitest';
import { act, render, screen, fireEvent } from '@testing-library/react';
import Spin from '../../src/lab/spin/Spin.jsx';

import { pulse } from '../../src/lab/spin/pulse.js';

afterEach(() => vi.unstubAllGlobals());

const click = name => fireEvent.click(screen.getByRole('button', { name }));
const set = (label, value) => fireEvent.change(screen.getByLabelText(label), { target: { value } });

it('scrubs, preserves and resets independent analytical experiments', () => {
  render(<Spin />);
  set('time t', 12);
  expect(screen.getByRole('button', { name: 'replay' })).toBeInTheDocument();
  click('stern–gerlach');
  expect(screen.getByText('free drift')).toBeInTheDocument();
  set('time t', 0);
  expect(screen.getByText('magnet')).toBeInTheDocument();
  click('aharonov–bohm');
  set('flux f in units of h/q', 0.5);
  expect(screen.getByText('100.0%')).toBeInTheDocument();
  click('spin pair');
  set('pure fraction v', 0);
  expect(screen.getByText('0.250', { selector: 'dd' })).toBeInTheDocument();
  expect(screen.getAllByText('25.0%')).toHaveLength(4);
  click('spin ½');
  expect(screen.getByLabelText('time t')).toHaveValue('12');
  click('reset');
  expect(screen.getByLabelText('time t')).toHaveValue('0');
});

it('uses the paused wave, keeps propagated branches and prevents a mixed scalar handoff', () => {
  const tasks = [];
  vi.stubGlobal('Worker', class {
    terminate = vi.fn();
    postMessage(job) { this.job = job; tasks.push(this); }
  });
  const snapshot = {
    N: 16, L: 8, dt: 1/128, time: 1, mass: 1, model: { id: 'free' }, order: 2, wave: 'uniform',
    real: new Float64Array(16**3).fill(8**(-1.5)), imaginary: new Float64Array(16**3),
  };
  const apply = vi.fn();
  render(<Spin snapshot={snapshot} apply={apply} />);
  click('3d pulse');
  set('momentum kick in bins', 1);
  expect(tasks[0].terminate).toHaveBeenCalled();
  expect(screen.getByText('use + wave')).toBeDisabled();
  click('run pulse');
  const worker = tasks.at(-1);
  act(() => worker.onmessage({data:{result:pulse(snapshot,worker.job.settings)}}));
  expect(screen.getByRole('img', { name: /position density/ })).toBeVisible();
  click('spin pair');
  set('pure fraction v', 0);
  click('use with 3d wave');
  expect(tasks).toHaveLength(2);
  expect(screen.getByText(/mixed input/)).toBeVisible();
  expect(screen.getByText('use + wave')).toBeDisabled();
  set('analyser b from z', 0);
  click('use + wave');
  expect(apply).toHaveBeenCalledWith(expect.objectContaining({time:1.125,wave:'spin +'}));
});
