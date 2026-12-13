// @vitest-environment jsdom
import { describe, it, expect, vi } from 'vitest';
import { render, screen, fireEvent, waitFor, within } from '@testing-library/react';
import Controls, { defaultModel } from '../../src/components/controls.jsx';
import { sampleProfile } from '../../src/components/measurements.jsx';

function renderControls(overrides = {}) {
  const props = {
    // sim params
    N: 32, setN: vi.fn(),
    L: 10, setL: vi.fn(),
    dtScale: 0.08, setDtScale: vi.fn(),
    dt: 0.08 * (10/32) * (10/32),
    kMax: Math.PI / (10/32) * 0.9,
    stepsPerFrame: 1, setStepsPerFrame: vi.fn(),
    mass: 1, setMass: vi.fn(),
    order: 2, setOrder: vi.fn(),
    setInspecting: vi.fn(),
    // absorbing
    absorbing: true, setAbsorbing: vi.fn(),
    absorbFrac: 0.15, setAbsorbFrac: vi.fn(),
    absorbStrength: 3, setAbsorbStrength: vi.fn(),
    // packet
    sigma: 0.6, setSigma: vi.fn(),
    phase: 0, setPhase: vi.fn(),
    widths: null, setWidths: vi.fn(),
    k0x: 8, setK0x: vi.fn(),
    k0y: 0, setK0y: vi.fn(),
    k0z: 0, setK0z: vi.fn(),
    amp: 1, setAmp: vi.fn(),
    x0: -5, setX0: vi.fn(),
    y0: 0, setY0: vi.fn(),
    z0: 0, setZ0: vi.fn(),
    // viz
    densityScale: 1.2, setDensityScale: vi.fn(),
    showPhase: true, setShowPhase: vi.fn(),
    // potentials
    selectModel: vi.fn(), changeModel: vi.fn(), applyFormula: vi.fn(),
    ...overrides,
  };
  render(<Controls {...props} />);
  return props;
}

function change(label, value) {
  fireEvent.change(screen.getByLabelText(label), { target: { value: String(value) } });
}

describe('Controls component', () => {
  it.each([['free', false], ['doubleSlit', true]])('describes reflecting faces for confined %s runs', (id, absorbing) => {
    renderControls({ model: { ...defaultModel(id), hardWall: true }, absorbing });
    expect(screen.getByText(/outer faces reflect/)).toBeInTheDocument();
    expect(screen.queryByText(/waves leaving a face reappear/)).not.toBeInTheDocument();
    expect(!!screen.queryByText(/quartic layer near/)).toBe(absorbing);
  });

  it.each([
    ['free space', 'free'],
    ['plane barrier', 'barrier'],
    ['box well', 'box'],
    ['spherical well', 'sphere'],
    ['harmonic', 'harmonic'],
  ])('selects the %s potential', (name, id) => {
    const { selectModel } = renderControls();
    fireEvent.click(screen.getByRole('button', { name }));
    expect(selectModel).toHaveBeenCalledExactlyOnceWith(id);
  });

  it('keeps quick picks and the full potential selector in sync', () => {
    const { selectModel } = renderControls({ model: defaultModel('sphere') });
    expect(screen.getByRole('button', { name: 'spherical well' })).toHaveAttribute('aria-pressed', 'true');
    expect(screen.getByLabelText('potential model')).toHaveValue('sphere');
    change('potential model', 'doubleSlit');
    expect(selectModel).toHaveBeenCalledWith('doubleSlit');
    change('potential model', 'custom');
    expect(selectModel).toHaveBeenLastCalledWith('custom');
  });

  it('edits a single potential parameter or centre coordinate, and resets the whole model', () => {
    const model = { id: 'barrier', params: { axis: 'y', width: 0.6, height: 7 }, centre: [1, 2, 3] };
    const { changeModel } = renderControls({ model });
    expect(screen.getByText(/a feature is close to the grid spacing/)).toBeInTheDocument();
    change('axis', 'z');
    expect(changeModel).toHaveBeenLastCalledWith({ ...model, params: { ...model.params, axis: 'z' } });
    change('height', 5.25);
    expect(changeModel).toHaveBeenLastCalledWith({ ...model, params: { ...model.params, height: 5.25 } });
    change('potential centre y', -9);
    expect(changeModel).toHaveBeenLastCalledWith({ ...model, centre: [1, -5, 3] });
    fireEvent.click(screen.getByRole('button', { name: 'reset model' }));
    expect(changeModel).toHaveBeenLastCalledWith({
      id: 'barrier', params: { axis: 'x', width: 1, height: 4 }, centre: [0, 0, 0],
    });
  });

  it('applies formulas only on submit and clears an error when the draft changes', () => {
    const { applyFormula } = renderControls({ model: defaultModel('custom') });
    const apply = screen.getByRole('button', { name: 'apply formula' });
    expect(apply).toBeDisabled();
    expect(screen.queryByLabelText('potential centre x')).not.toBeInTheDocument();
    change('potential formula', 'x +');
    expect(applyFormula).not.toHaveBeenCalled();
    applyFormula.mockReturnValueOnce('missing argument');
    fireEvent.click(apply);
    expect(applyFormula).toHaveBeenCalledWith('x +');
    expect(screen.getByRole('alert')).toHaveTextContent('missing argument');
    change('potential formula', 'x + y');
    expect(screen.queryByRole('alert')).not.toBeInTheDocument();
    fireEvent.click(apply);
    expect(applyFormula).toHaveBeenLastCalledWith('x + y');
  });

  it('copies the common width to each axis and flags a poorly resolved wave packet', () => {
    const { setWidths } = renderControls();
    fireEvent.click(screen.getByLabelText('independent widths'));
    expect(setWidths).toHaveBeenCalledWith([0.6, 0.6, 0.6]);
    expect(screen.getByText(/momentum spread reaches the grid limit/)).toBeInTheDocument();
  });

  it('edits one width at a time and keeps the x width when linking axes', () => {
    const { setWidths, setSigma } = renderControls({ widths: [1, 0.75, 0.5] });
    expect(screen.queryByText(/momentum spread reaches the grid limit/)).not.toBeInTheDocument();
    change('width σy', 1.25);
    expect(setWidths).toHaveBeenCalledWith([1, 1.25, 0.5]);
    fireEvent.click(screen.getByLabelText('independent widths'));
    expect(setWidths).toHaveBeenLastCalledWith(null);
    expect(setSigma).toHaveBeenCalledWith(1);
  });

  it('requires second order when absorption is active', () => {
    const { setAbsorbing } = renderControls({ absorbFrac: 0.1 });
    expect(screen.getByLabelText('integrator')).toBeDisabled();
    expect(screen.getByText(/fewer than four cells span the absorber/)).toBeInTheDocument();
    fireEvent.click(screen.getByLabelText('absorb outgoing waves'));
    expect(setAbsorbing).toHaveBeenCalledWith(false);
  });

  it('requires second order for a time-dependent formula even with periodic boundaries', () => {
    renderControls({ absorbing: false, model: defaultModel('custom') });
    expect(screen.getByLabelText('integrator')).toBeDisabled();
    expect(screen.getByText(/fourth order needs periodic boundaries/)).toBeInTheDocument();
    expect(screen.queryByLabelText('cap strength')).not.toBeInTheDocument();
  });

  it.each([
    { absorbing: false, model: { ...defaultModel('custom'), source: 'x^2', dynamic: false } },
    { absorbFrac: 0 },
    { absorbStrength: 0 },
  ])('allows fourth order with no effective absorption (%#)', overrides => {
    const { setOrder } = renderControls(overrides);
    expect(screen.getByLabelText('integrator')).toBeEnabled();
    expect(screen.getByText(/waves leaving a face reappear/)).toBeInTheDocument();
    expect(screen.queryByText(/fewer than four cells span the absorber/)).not.toBeInTheDocument();
    change('integrator', 4);
    expect(setOrder).toHaveBeenCalledWith(4);
  });

  it('enables phase hue', () => {
    const { setShowPhase } = renderControls({ showPhase: false });
    const phase = screen.getByLabelText('phase hue');
    expect(phase).not.toBeChecked();
    fireEvent.click(phase);
    expect(setShowPhase).toHaveBeenCalledWith(true);
  });

  it('snaps direct entry to the slider step and converts percentages', () => {
    const { setSigma, setAbsorbFrac } = renderControls();
    const width = screen.getByLabelText('width σ value');
    fireEvent.change(width, { target: { value: '1.08' } });
    fireEvent.blur(width);
    expect(setSigma).toHaveBeenCalledWith(1.1);
    const cap = screen.getByLabelText('cap width value');
    fireEvent.change(cap, { target: { value: '25' } });
    fireEvent.blur(cap);
    expect(setAbsorbFrac).toHaveBeenCalledWith(0.25);
  });

  it('toggles the profiler', () => {
    renderControls();
    const hud = screen.getByLabelText('profiler hud');
    expect(hud).not.toBeChecked();
    fireEvent.click(hud);
    expect(hud).toBeChecked();
    fireEvent.click(hud);
    expect(hud).not.toBeChecked();
  });

  it.each([
    ['grid n', 'setN', 64],
    ['domain l', 'setL', 12.5],
    ['dt scale', 'setDtScale', 0.042],
    ['steps per frame', 'setStepsPerFrame', 3],
    ['mass m', 'setMass', 1.75],
    ['initial phase', 'setPhase', -90],
    ['width σ', 'setSigma', 0.75],
    ['centre x', 'setX0', -2.5],
    ['centre y', 'setY0', 1.5],
    ['centre z', 'setZ0', -1.2],
    ['amplitude', 'setAmp', 1.3],
    ['cap width', 'setAbsorbFrac', 0.2],
    ['cap strength', 'setAbsorbStrength', 4],
    ['density scale', 'setDensityScale', 1.6],
  ])('passes a numeric value for %s', (name, handler, value) => {
    const props = renderControls();
    change(name, value);
    expect(props[handler]).toHaveBeenCalledWith(value);
  });

  it.each([
    ['k0x', 'setK0x'],
    ['k0y', 'setK0y'],
    ['k0z', 'setK0z'],
  ])('uses dynamic bounds and clamps %s to ±kMax', (name, handler) => {
    const kMax = Math.PI / (10 / 32) * 0.9;
    const props = renderControls({ kMax, k0x: 0 });
    const input = screen.getByLabelText(name);
    expect(Number(input.min)).toBeCloseTo(-kMax, 6);
    expect(Number(input.max)).toBeCloseTo(kMax, 6);

    for (const limit of [kMax, -kMax]) {
      fireEvent.change(input, { target: { value: String(limit * 10) } });
      expect(props[handler].mock.calls.at(-1)[0]).toBeCloseTo(limit, 12);
    }
  });
});

describe('sampled potential profile', () => {
  it.each([
    ['harmonic', {}, 'x', [320, 321, 322, 323]],
    ['barrier', { axis: 'z' }, 'z', [20, 120, 220, 320]],
    ['lattice', { axes: 'yz' }, 'y', [300, 310, 320, 330]],
    ['doubleSlit', { axis: 'x' }, 'y', [300, 310, 320, 330]],
    ['ring', { axis: 'z' }, 'x', [320, 321, 322, 323]],
  ])('samples %s along the correct axis through the nearest available cell', (id, params, axis, values) => {
    // A decimal digit for each index, so swapping axes or offsets changes the samples.
    const V = Float64Array.from({ length: 64 }, (_, i) =>
      100 * Math.floor(i / 16) + 10 * (Math.floor(i / 4) % 4) + i % 4);
    const coord = [-1.5, -0.5, 0.5, 1.5];
    const model = { id, params, centre: [-5, 0.4, 5] };
    expect(sampleProfile(V, coord, model)).toEqual({ axis, values });
  });

  it.each([
    [[0, 0, 0, 0], '0 … 0'],
    [[-3, 0, 1.234567, 2.75], '-3 … 2.75'],
  ])('draws a finite profile for samples %j', (values, range) => {
    renderControls({ model: defaultModel('custom'), profile: { axis: 'y', values } });
    expect(screen.getByText(range)).toBeInTheDocument();
    const plot = screen.getByRole('img', { name: 'sampled potential along y' });
    expect(plot.innerHTML).not.toMatch(/NaN|Infinity/);
  });
});

describe('observables panel', () => {
  it('requests measurements only while the panel is open and handles an empty state', async () => {
    const { setInspecting } = renderControls();
    const summary = screen.getByText('observables');
    fireEvent.click(summary);
    await waitFor(() => expect(setInspecting).toHaveBeenLastCalledWith(true));
    expect(screen.getByText(/a nonzero wave is needed/)).toBeVisible();
    fireEvent.click(summary);
    await waitFor(() => expect(setInspecting).toHaveBeenLastCalledWith(false));
  });

  it('shows measured energies, axis-specific uncertainties and spectral weight near Nyquist', () => {
    const measurements = {
      position: [-0.00001, 0, 1.25], momentum: [0.5, -1.5, 2],
      sigmaX: [0.5, 1.5, 2], sigmaP: [1, 2, 0.75],
      kinetic: 5, potential: -1.25, energy: 3.75, highK: 0.0125, time: 1.5,
    };
    renderControls({ measurements });
    fireEvent.click(screen.getByText('observables'));
    for (const [label, value] of [['kinetic', '5'], ['potential', '-1.25'], ['total energy', '3.75']]) {
      const name = screen.getByText(label, { selector: 'span' });
      expect(within(name.parentElement).getByText(value)).toBeVisible();
    }
    const cells = title => within(screen.getByTitle(title).closest('tr')).getAllByRole('cell').map(c => c.textContent);
    expect(cells('mean position')).toEqual(['0.000', '0.000', '1.250']);
    expect(cells('mean momentum')).toEqual(['0.500', '-1.500', '2.000']);
    expect(cells('uncertainty product')).toEqual(['0.500', '3.000', '1.500']);
    expect(screen.getByText('1.250%')).toBeVisible();
    expect(screen.getByText(/appreciable weight near the grid limit/)).toBeVisible();
    expect(screen.getByText(/at t = 1.5000/)).toBeVisible();
  });
});
