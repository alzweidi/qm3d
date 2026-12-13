// @vitest-environment jsdom
import { act, fireEvent, render, screen } from '@testing-library/react';
import { afterEach, expect, it, vi } from 'vitest';
import Numerics from '../../src/lab/numerics/Numerics.jsx';
import { adaptive } from '../../src/lab/numerics/accuracy.js';
import { benchmark } from '../../src/lab/numerics/absorber.js';

afterEach(() => vi.unstubAllGlobals());

it('cancels stale calculations, applies a tested boundary and hands back the advanced clock', () => {
  const tasks = [];
  vi.stubGlobal('Worker', class {
    terminate = vi.fn();
    postMessage(job) {
      this.job = job;
      tasks.push(this);
    }
  });
  const apply = vi.fn();
  const snapshot = {
    N:32,L:10,time:1,mass:1,dt:0.01,model:{id:'free'},absorbing:false,order:2,
    real:new Float64Array(32**3).fill(1),imaginary:new Float64Array(32**3),
  };
  render(<Numerics snapshot={snapshot} apply={apply} />);
  fireEvent.click(screen.getByText('absorber'));
  expect(tasks[0].terminate).toHaveBeenCalled();
  function run(fn) {
    fireEvent.click(screen.getByText('run check'));
    const worker = tasks.at(-1);
    act(() => worker.onmessage({data:{result:fn(snapshot,worker.job.settings)}}));
  }
  run(benchmark);
  fireEvent.click(screen.getByText(/use .*width/));
  expect(apply).toHaveBeenCalledWith(expect.objectContaining({absorbing:true,time:1,real:snapshot.real}));
  fireEvent.click(screen.getByText('adaptive run'));
  run(adaptive);
  fireEvent.click(screen.getByText('use evolved wave'));
  expect(apply).toHaveBeenCalledWith(expect.objectContaining({time:1.08}));
});

it('suppresses a misleading observed order when the third-step check disagrees', () => {
  let worker;
  vi.stubGlobal('Worker',class {
    terminate = vi.fn();
    postMessage() { worker = this; }
  });
  render(<Numerics snapshot={{N:32,L:10,mass:1,dt:1/128}} apply={vi.fn()} />);
  const result = { first:8e-6, second:2e-6, cross:0.685, suspect:true, initial:0, spatial:1e-14,
    other:64, order:2, observed:null, time:0.0625 };
  act(() => worker.onmessage({data:{result}}));
  expect(worker.terminate).toHaveBeenCalled();
  expect(screen.getByText('unreliable')).toBeVisible();
  expect(screen.getByRole('status')).toHaveTextContent('reduce Δt');
  expect(screen.getByText('Δt/3 ↔ Δt/4')).toBeVisible();
});

it('keeps 128³ opt-in and discards a previous report when accuracy settings change', () => {
  const tasks = [];
  vi.stubGlobal('Worker',class {
    terminate = vi.fn();
    postMessage(job) { this.job=job; tasks.push(this); }
  });
  const snapshot = {N:32,L:10,mass:1,dt:1/128,time:0,model:{id:'free'}};
  render(<Numerics snapshot={snapshot} apply={vi.fn()} />);
  const option = screen.getByLabelText('include 128³ reference');
  expect(option).not.toBeChecked();
  expect(option).toBeDisabled();
  fireEvent.click(screen.getByText('cancel'));
  fireEvent.click(option);
  fireEvent.click(screen.getByText('run check'));
  expect(tasks.at(-1).job.settings.refine).toBe(true);
  const grids = [32,64,128].map(size => ({size,values:{probability:1,energy:1.23,highK:0},timeGap:1e-5}));
  const result = { first:4e-5,second:1e-5,initial:0,spatial:1e-6,other:64,order:2,observed:2,time:0.0625,grids,
    preparation:'transferred',changes:[{pair:'64³ ↔ 128³',probability:0,energy:1e-5,position:2e-5,momentum:0}],
    reference:{size:128,initial:0,spatial:2e-6,shrinking:false,timeSensitive:true} };
  act(() => tasks.at(-1).onmessage({data:{result}}));
  expect(screen.getByText('64³ ↔ 128³ · end')).toBeVisible();
  expect(screen.getByText(/spatial gap is not shrinking/)).toBeVisible();
  expect(screen.getByText(/time step affects the wave/)).toBeVisible();
  expect(screen.getByText('export report · json')).toBeVisible();
  fireEvent.click(option);
  expect(screen.queryByText('export report · json')).toBeNull();
});

it('does not start a periodic grid check for a hard wall', () => {
  const worker = vi.fn();
  vi.stubGlobal('Worker',worker);
  const snapshot = {N:32,L:10,mass:1,dt:1/128,time:0,model:{id:'free',hardWall:true}};
  render(<Numerics snapshot={snapshot} apply={vi.fn()} />);
  expect(worker).not.toHaveBeenCalled();
  expect(screen.getByText('step & grid')).toBeDisabled();
  expect(screen.getByText('absorber')).toBeDisabled();
  expect(screen.getByText('adaptive run')).toHaveAttribute('aria-pressed','true');
});
