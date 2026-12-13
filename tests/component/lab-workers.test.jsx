// @vitest-environment jsdom
import { act, fireEvent, render, screen } from '@testing-library/react';
import { afterEach, expect, it, vi } from 'vitest';
import Compare from '../../src/lab/compare/Compare.jsx';
import Spectrum from '../../src/lab/spectrum/Spectrum.jsx';
import Refine from '../../src/lab/refine/Refine.jsx';
import { defaultModel } from '../../src/components/controls.jsx';

const models = { free: defaultModel('free'), harmonic: defaultModel('harmonic') };
const snapshot = { N:32, L:10, mass:1, model:models.free, time:0, dt:1/128 };
afterEach(() => vi.unstubAllGlobals());

it.each(['compare','spectrum','slits'])('leaves %s usable if the browser blocks workers', async panel => {
  vi.stubGlobal('Worker', class { constructor() { throw new Error('worker denied'); } });
  if (panel === 'compare') {
    render(<Compare snapshot={snapshot} models={models} />);
    expect(await screen.findByRole('alert')).toHaveTextContent('could not start the comparison worker');
    expect(screen.getByText('reset pair')).toBeEnabled();
    expect(screen.getByText('use this wave')).toBeDisabled();
  } else if (panel === 'spectrum') {
    render(<Spectrum snapshot={snapshot} />);
    expect(await screen.findByText(/could not start the spectrum worker/)).toBeVisible();
    expect(screen.getByText('solve spectrum')).toBeEnabled();
  } else {
    render(<Refine snapshot={snapshot} />);
    fireEvent.click(screen.getByText('run refinement'));
    expect(await screen.findByRole('alert')).toHaveTextContent('could not start');
    expect(screen.getByText('run refinement')).toBeEnabled();
  }
});

it('ignores a calculation that returns after its pair was reset', () => {
  const workers = [];
  vi.stubGlobal('Worker', class {
    constructor() { workers.push(this); }
    postMessage = vi.fn();
    terminate = vi.fn();
  });
  const apply = vi.fn();
  render(<Compare snapshot={snapshot} models={models} apply={apply} />);
  fireEvent.click(screen.getByText('reset pair'));
  expect(workers[0].terminate).toHaveBeenCalled();
  act(() => workers[0].onmessage({data:{state:snapshot}}));
  expect(apply).not.toHaveBeenCalled();
});

it('terminates the slit worker if submission fails and allows a retry', () => {
  const terminate = vi.fn();
  vi.stubGlobal('Worker', class {
    terminate = terminate;
    postMessage() { throw new Error('submission failed'); }
  });
  render(<Refine snapshot={snapshot} />);
  fireEvent.click(screen.getByText('run refinement'));
  expect(terminate).toHaveBeenCalled();
  expect(screen.getByRole('alert')).toHaveTextContent('could not send');
  expect(screen.getByText('run refinement')).toBeEnabled();
});
