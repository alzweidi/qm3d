// @vitest-environment jsdom
import { act, fireEvent, render, screen } from '@testing-library/react';
import { afterEach, expect, it, vi } from 'vitest';
import Spectrum from '../../src/lab/spectrum/Spectrum.jsx';
import { solveSpectrum } from '../../src/lab/spectrum/solver.js';

afterEach(() => {
  vi.restoreAllMocks();
  vi.unstubAllGlobals();
});

it('inspects a level, adjusts the relative phase and prepares a periodic state', () => {
  const workers = [];
  vi.stubGlobal('Worker', class {
    terminate = vi.fn();
    postMessage(config) {
      this.config = config;
      workers.push(this);
    }
  });
  vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockReturnValue(null);
  const apply = vi.fn();
  render(<Spectrum snapshot={{ N:8, L:6, mass:1, model:{id:'free'} }} apply={apply} />);
  fireEvent.click(screen.getByText('cancel'));
  expect(workers[0].terminate).toHaveBeenCalled();
  fireEvent.click(screen.getByText('solve spectrum'));
  act(() => workers[0].onmessage({ data: { error: 'stale calculation' } }));
  expect(screen.queryByText('stale calculation')).toBeNull();
  expect(workers[1].terminate).not.toHaveBeenCalled();
  const { config, onmessage } = workers[1];
  act(() => {
    const result = solveSpectrum(config, progress => onmessage({data:{progress}}));
    onmessage({ data:{result} });
  });
  fireEvent.click(screen.getByLabelText(/inspect state 1/));
  expect(screen.getByLabelText('state 1')).toHaveAttribute('aria-pressed','true');
  fireEvent.click(screen.getByLabelText('superposition'));
  fireEvent.change(screen.getByLabelText('state 1 phase in degrees'), {target:{value:'90'}});
  fireEvent.click(screen.getByText('prepare superposition'));
  const final = apply.mock.calls[0][0];
  expect(final.wave).toBe('eigenstate');
  expect(final.absorbing).toBe(false);
  expect(final.imaginary.some(x => Math.abs(x)>0.001)).toBe(true);
});

it('warns when a converged grid eigenstate is far from its continuum energy', () => {
  let worker;
  vi.stubGlobal('Worker', class {
    terminate = vi.fn();
    postMessage() { worker = this; }
  });
  vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockReturnValue(null);
  const snapshot = {
    N:16, L:8, mass:5,
    model:{id:'harmonic',params:{omegaX:3,omegaY:3,omegaZ:3}},
  };
  render(<Spectrum snapshot={snapshot} apply={vi.fn()} />);
  const result = solveSpectrum({...snapshot,count:1});
  act(() => worker.onmessage({data:{result}}));
  expect(worker.terminate).toHaveBeenCalled();
  expect(screen.getByText('4.5')).toBeVisible();
  expect(screen.getByRole('status')).toHaveTextContent('check spatial accuracy');
  expect(screen.getByRole('status')).toHaveTextContent('try 64³');
  expect(screen.getByRole('status')).toHaveTextContent('unbounded trap');
  fireEvent.change(screen.getByRole('combobox',{name:'residual target'}),{target:{value:'1e-7'}});
  expect(screen.queryByText('prepare state 0')).toBeNull();
  expect(screen.getByText('solve spectrum')).toBeEnabled();
});
