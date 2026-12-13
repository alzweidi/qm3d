// @vitest-environment jsdom
import { expect, it, vi } from 'vitest';
import { act, fireEvent, render, screen } from '@testing-library/react';
import Experiments from '../../src/lab/experiments/Experiments.jsx';
import { defaults, recipeHash } from '../../src/lab/experiments/catalogue.js';

const click = name => fireEvent.click(screen.getByRole('button', { name }));

it('switches experiments, remembers adjustments and dispatches the intended actions', () => {
  const apply = vi.fn(), runSlits = vi.fn(), navigate = vi.fn();
  render(<Experiments apply={apply} runSlits={runSlits} navigate={navigate} />);
  click('mark both paths');
  expect(screen.getByText('0%')).toBeInTheDocument();
  fireEvent.change(screen.getByLabelText('slit spacing / width'), { target: { value: '1.1' } });
  fireEvent.change(screen.getByLabelText('relative phase'), { target: { value: '-0.13' } });
  click('open detector');
  expect(navigate).toHaveBeenCalledWith('detector', { separation: 1.1, phase: -0.13 * 180, distinguishability: 1 });
  click('run 3d preset');
  expect(runSlits).toHaveBeenCalledOnce();
  click(/double barrier/);
  click('peak 1');
  expect(screen.getByText('100%')).toBeInTheDocument();
  click('load in 3d');
  expect(apply.mock.calls[0][0].model.id).toBe('doubleBarrier');
  click(/wave revival/);
  click('full revival');
  expect(screen.getByText('100%')).toBeInTheDocument();
  click('open this instant in 3d');
  expect(apply.mock.lastCall[0].model.hardWall).toBe(true);
  expect(screen.queryByText('open spectrum')).toBeNull();
  for (const id of [/double well/, /bloch oscillations/]) {
    click(id);
    expect(screen.queryByText('open spectrum')).toBeNull();
    expect(screen.queryByText('load in 3d')).toBeNull();
    click('release into 3d');
    expect(apply.mock.lastCall[0].model.id).toBe('free');
    expect(apply.mock.lastCall[0].time).toBe(0);
  }
  expect(navigate).toHaveBeenCalledTimes(1);
  click(/double slit/);
  expect(screen.getByLabelText('path distinguishability')).toHaveValue('1');
  click('reset');
  expect(screen.getByLabelText('path distinguishability')).toHaveValue('0');
});

it('opens a recipe without running it or replacing the simulation', () => {
  const apply = vi.fn();
  const hash = location.hash;
  try {
    location.hash = recipeHash('squeezing', { ...defaults('squeezing'), r: -0.5 });
    render(<Experiments apply={apply} />);
    expect(screen.getByLabelText('squeeze r')).toHaveValue('-0.5');
    expect(apply).not.toHaveBeenCalled();
  } finally {
    location.hash = hash;
  }
});


it('pauses a hidden sweep and retains the experiment and slider values', () => {
  let tick;
  const cancel = vi.fn();
  vi.stubGlobal('requestAnimationFrame', callback => { tick = callback; return 42; });
  vi.stubGlobal('cancelAnimationFrame', cancel);
  try {
    const { rerender } = render(<Experiments />);
    click(/sweep relative phase/);
    act(() => tick(0));
    act(() => tick(2500));
    expect(screen.getByLabelText('relative phase')).toHaveValue('-0.5');
    rerender(<Experiments active={false} />);
    expect(cancel).toHaveBeenCalledWith(42);
    rerender(<Experiments active />);
    act(() => tick(60000));
    expect(screen.getByLabelText('relative phase')).toHaveValue('-0.5');
    act(() => tick(62500));
    expect(screen.getByLabelText('relative phase')).toHaveValue('0');
    click('stop sweep');
  } finally {
    vi.unstubAllGlobals();
  }
});

it('distinguishes incident weights from the theoretical curve and flags poorly directed beams', () => {
  render(<Experiments />);
  click(/double barrier/);
  expect(screen.getByText(/forward below barrier/)).toBeVisible();
  expect(screen.queryByText(/starts in positive/)).toBeNull();
  fireEvent.change(screen.getByLabelText('incident energy'), { target: { value: '0.01' } });
  expect(screen.getByText(/starts in positive/)).toBeVisible();
  fireEvent.change(screen.getByLabelText('incident energy'), { target: { value: '8' } });
  expect(screen.getByText(/some forward modes/)).toBeVisible();
});
