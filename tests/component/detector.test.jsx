// @vitest-environment jsdom
import { it, expect, vi } from 'vitest';
import { fireEvent, render, screen, waitFor } from '@testing-library/react';
import Detector from '../../src/lab/detector/Detector.jsx';

it('switches between preview, individual hits, continuous runs and a live layer', async () => {
  const original = HTMLCanvasElement.prototype.getContext;
  const context = {
    clearRect: vi.fn(), fillRect: vi.fn(), beginPath: vi.fn(), arc: vi.fn(), fill: vi.fn(), stroke: vi.fn(),
  };
  HTMLCanvasElement.prototype.getContext = () => context;
  try {
    const snapshot = { N: 4, L: 8, time: 5, real: new Float64Array(64), imaginary: new Float64Array(64) };
    snapshot.real[1] = 1;
    render(<Detector snapshot={snapshot} />);
    const click = name => fireEvent.click(screen.getByRole('button', { name }));
    const change = (name, value) => fireEvent.change(screen.getByLabelText(name), { target: { value } });
    expect(screen.getByRole('img', { name: 'predicted detector pattern' })).toBeInTheDocument();
    expect(context.fillRect).toHaveBeenCalled();
    click('+1,000');
    expect(screen.getByText('1,000')).toBeInTheDocument();
    expect(context.arc).toHaveBeenCalled();
    click('show theory');
    change('which-path information', '1');
    expect(screen.getByRole('button', { name: 'clear' })).toBeDisabled();
    change('source', 'snapshot');
    click('fire one');
    expect(screen.getAllByText('1')).toHaveLength(2);
    change('depth', 'slice');
    expect(screen.getByText(/no signal at this setting/)).toBeInTheDocument();
    change('position along x', '1');
    expect(screen.queryByText(/no signal at this setting/)).toBeNull();
    click('start stream');
    await waitFor(() => expect(screen.getByRole('img', { name: 'accumulated detector hits' })).toBeInTheDocument());
    click('pause stream');
    click('clear');
    expect(screen.getByRole('button', { name: 'clear' })).toBeDisabled();
  } finally {
    HTMLCanvasElement.prototype.getContext = original;
  }
});

it('opens an explicit slit setup ahead of links and live gates and flags only edits to the optical model', () => {
  const context = vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockReturnValue(null);
  const original = location.hash;
  try {
    location.hash = '#detector=1,both,17,-25,0,0,192,100,1947,1000';
    const edit = vi.fn();
    const snapshot = { N: 4, L: 8, time: 5, real: new Float64Array(64), imaginary: new Float64Array(64) };
    const setup = { separation: 3.1, phase: -0.31 * 180, distinguishability: 1 };
    render(<Detector snapshot={snapshot} setup={setup} detectorPlane={{ axis: 'y', cell: 2 }} onSetupChange={edit} />);
    expect(screen.getByLabelText('source')).toHaveValue('far-field');
    expect(screen.getByLabelText('centre spacing')).toHaveValue('3.1');
    expect(screen.getByLabelText('right slit phase')).toHaveValue('-55.8');
    expect(screen.getByLabelText('which-path information')).toHaveValue('1');
    expect(screen.getByRole('button', { name: 'clear' })).toBeDisabled();
    const change = (label, value) => fireEvent.change(screen.getByLabelText(label), { target: { value } });
    change('seed', '73');
    change('efficiency', '0.55');
    change('resolution', '32');
    expect(edit).not.toHaveBeenCalled();
    change('which-path information', '0.25');
    change('right slit phase', '1.8');
    change('centre spacing', '1');
    change('decoherence', '0.4');
    change('open slits', 'left');
    change('source', 'snapshot');
    expect(edit).toHaveBeenCalledTimes(6);
  } finally {
    location.hash = original;
    context.mockRestore();
  }
});

it('stops streaming on tab changes without discarding a live exposure when the length unit changes', async () => {
  const context = vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockReturnValue(null);
  try {
    const snapshot = { N: 4, L: 8, time: 5, real: new Float64Array(64), imaginary: new Float64Array(64) };
    snapshot.real[1] = 1;
    const detectorPlane = { axis: 'x', cell: 1 };
    const panel = (active, unitLength) => <Detector snapshot={snapshot} detectorPlane={detectorPlane}
      active={active} unitLength={unitLength} />;
    const { rerender } = render(panel(true, 1));
    fireEvent.click(screen.getByRole('button', { name: 'start stream' }));
    await waitFor(() => expect(screen.getByRole('img', { name: 'accumulated detector hits' })).toBeInTheDocument());
    rerender(panel(false, 1));
    const total = screen.getByText('trials').textContent;
    expect(total).not.toBe('trials0');
    rerender(panel(true, 2));
    expect(screen.getByText('trials').textContent).toBe(total);
    expect(screen.getByRole('button', { name: 'start stream' })).toBeInTheDocument();
  } finally {
    context.mockRestore();
  }
});
