// @vitest-environment jsdom
import { afterEach, beforeAll, describe, it, expect, vi } from 'vitest';
import { render, screen, fireEvent, waitFor } from '@testing-library/react';

// Keep the volume mesh and its field texture real, without a WebGL context.
vi.mock('../../src/rendering/visualisation.js', () => {
  const updatePointCloud = vi.fn();
  let lastPointCloud = null;
  let volume;
  function initialiseThreeJS() {
    // minimal stubs
    const renderer = {
      setPixelRatio: vi.fn(),
      setSize: vi.fn(),
      getPixelRatio: () => 1,
      getContext: () => ({ getParameter: () => [1, 64], ALIASED_POINT_SIZE_RANGE: 'ALIASED_POINT_SIZE_RANGE' }),
      render: vi.fn(),
      dispose: vi.fn(),
      domElement: (typeof document === 'undefined') ? null : document.createElement('canvas'),
    };
    const camera = { fov: 45, updateProjectionMatrix: vi.fn(), aspect: 1 };
    const scene = { add(object) { if (object.isMesh) volume = object; } };
    const controls = { update: vi.fn(), addEventListener: vi.fn(), removeEventListener: vi.fn(), dispose: vi.fn() };
    return { scene, camera, renderer, controls, maxPointSize: 64 };
  }

  function createQuantumPointCloud(_coord, N, maxPointSize, showPhase) {
    const size = N * N * N;
    const ampAttr = { array: new Float32Array(size), needsUpdate: false };
    const phaseAttr = { array: new Float32Array(size), needsUpdate: false };
    const material = { uniforms: { uShowPhase: { value: showPhase ? 1 : 0 }, uSizeScale: { value: 120 }, uMaxPointSize: { value: maxPointSize } } };
    const geometry = { attributes: { aAmp: ampAttr, aPhase: phaseAttr }, dispose: vi.fn() };
    const points = { material, frustumCulled: false };
    lastPointCloud = { points, geometry, material, ampAttr, phaseAttr };
    return { points, geometry, material, ampAttr, phaseAttr };
  }

  function createBoundingBox() { return { geometry: { dispose: vi.fn() }, material: { dispose: vi.fn() } }; }
  const handleResize = vi.fn();
  const renderScene = vi.fn();
  const disposeThreeJS = vi.fn();

  return {
    initialiseThreeJS,
    resizeDomain: (view) => view,
    createQuantumPointCloud,
    createBoundingBox,
    updatePointCloud,
    handleResize,
    renderScene,
    disposeThreeJS,
    __getLastPointCloud: () => lastPointCloud,
    __getVolume: () => volume,
  };
});

// Ensure RAF exists in JSDOM
beforeAll(() => {
  if (globalThis.requestAnimationFrame == null) {
    globalThis.requestAnimationFrame = (cb) => setTimeout(cb, 0);
  }
  if (globalThis.cancelAnimationFrame == null) {
    globalThis.cancelAnimationFrame = (id) => clearTimeout(id);
  }
  Object.defineProperty(document, 'hidden', { value: false, configurable: true });
});

import QuantumWaveEngine from '../../src/components/engine.jsx';
import * as Vis from '../../src/rendering/visualisation.js';
import * as Quantum from '../../src/physics/quantum.js';

afterEach(() => {
  vi.restoreAllMocks();
  Vis.updatePointCloud.mockClear();
  Object.defineProperty(document, 'hidden', { value: false, configurable: true });
});

function clickButton(name) {
  fireEvent.click(screen.getByRole('button', { name }));
}

function setParameter(name, value) {
  const input = screen.getByLabelText(name);
  fireEvent.change(input, { target: { value: String(value) } });
  fireEvent.blur(input);
}

function setTabHidden(hidden) {
  Object.defineProperty(document, 'hidden', { value: hidden, configurable: true });
  fireEvent(document, new Event('visibilitychange'));
}

// Start observing after initialisation so the seeded packet cannot satisfy the assertion.
function addPacket() {
  const spy = vi.spyOn(Quantum, 'addPacket3D');
  clickButton('add packet');
  expect(spy).toHaveBeenCalledTimes(1);
  return spy.mock.calls[0];
}

describe('QuantumWaveEngine (mocked visualisation)', () => {
  it('opens on a normalised, paused volume and preserves the field across views', () => {
    render(<QuantumWaveEngine />);
    expect(screen.getByText('paused')).toBeVisible();
    expect(screen.getByRole('button', { name: 'run' })).toBeEnabled();
    expect(screen.getByText('1.0000')).toBeVisible();
    expect(screen.getByLabelText('rendering mode').value).toBe('volume');
    const mesh = Vis.__getVolume();
    const { field, surface } = mesh.material.uniforms;
    const initial = field.value.image.data.slice();
    const version = field.value.version;
    expect(initial.some(Boolean)).toBe(true);
    expect(mesh.visible).toBe(true);
    expect(Vis.__getLastPointCloud().points.visible).toBe(false);

    setParameter('rendering mode', 'surface');
    expect(surface.value).toBe(true);
    setParameter('rendering mode', 'points');
    expect(mesh.visible).toBe(false);
    expect(Vis.__getLastPointCloud().points.visible).toBe(true);
    const [real, imaginary] = Vis.updatePointCloud.mock.calls.at(-1);
    expect(real.some(Boolean) || imaginary.some(Boolean)).toBe(true);
    setParameter('rendering mode', 'volume');
    expect(mesh.visible).toBe(true);
    expect(surface.value).toBe(false);
    fireEvent.click(screen.getByLabelText('density contours'));
    expect(mesh.material.uniforms.contours.value).toBe(false);
    expect(field.value.version).toBe(version);
    expect(field.value.image.data.every((v, i) => v === initial[i])).toBe(true);
  });

  it('loads a different starting wave and can restart it at time zero', () => {
    render(<QuantumWaveEngine />);
    const field = Vis.__getVolume().material.uniforms.field.value.image.data;
    const initial = field.slice();
    setParameter('load starting wave', 'collision');
    const collision = field.slice();
    expect(collision.some((v, i) => v !== initial[i])).toBe(true);
    clickButton('step forward');
    expect(field.some((v, i) => v !== collision[i])).toBe(true);
    setParameter('load starting wave', 'collision');
    expect(field.every((v, i) => v === collision[i])).toBe(true);
    expect(screen.getByText('0.000')).toBeVisible();
    clickButton('reset ψ');
    expect(screen.getByText('0.0000')).toBeVisible();
    setParameter('load starting wave', 'gaussian');
    expect(screen.getByText('1.0000')).toBeVisible();
  });

  it('preserves the remaining probability after disabling absorption', () => {
    render(<QuantumWaveEngine />);
    const step = screen.getByRole('button', { name: 'step forward' });
    const evolve = vi.spyOn(Quantum, 'timeStep').mockImplementation((real, imaginary) => {
      for (let i = 0; i < real.length; i++) {
        real[i] *= 0.5;
        imaginary[i] *= 0.5;
      }
    });
    fireEvent.click(step);
    expect(screen.getByText('0.2500')).toBeVisible();
    setParameter('cap strength', 0);
    setParameter('rendering mode', 'points');
    evolve.mockImplementation(() => {});
    // Cross the old 60-frame auto-normalisation interval.
    for (let i = 0; i < 60; i++) fireEvent.click(step);
    setParameter('rendering mode', 'volume');
    expect(screen.getByText('0.2500')).toBeVisible();
  });

  it('retains the phase hue choice when the grid is rebuilt', () => {
    render(<QuantumWaveEngine />);
    const cloud = Vis.__getLastPointCloud();
    expect(cloud.material.uniforms.uShowPhase.value).toBe(1);

    fireEvent.click(screen.getByLabelText('phase hue'));
    expect(cloud.material.uniforms.uShowPhase.value).toBe(0);
    expect(Vis.__getVolume().material.uniforms.phaseEnabled.value).toBe(false);

    setParameter('domain l', 12);
    const rebuilt = Vis.__getLastPointCloud();
    expect(rebuilt).not.toBe(cloud);
    expect(rebuilt.material.uniforms.uShowPhase.value).toBe(0);
    expect(Vis.__getVolume().material.uniforms.phaseEnabled.value).toBe(false);
  });

  it('rebuilds the selected potential in world coordinates on a resized lattice', () => {
    const build = vi.spyOn(Quantum, 'buildPotentialExponentials');
    render(<QuantumWaveEngine />);
    clickButton('harmonic');
    setParameter('domain l', 12);
    setParameter('grid n', 64);
    const [, potential] = build.mock.calls.at(-1);
    const halfCell = 12 / 128;
    expect(potential).toHaveLength(64 ** 3);
    expect(potential[0]).toBeCloseTo(1.5 * (6 - halfCell) ** 2, 5);
    expect(potential[32 * (64*64 + 64 + 1)]).toBeCloseTo(1.5 * halfCell ** 2, 6);
    expect(screen.getByRole('button', { name: 'harmonic' })).toHaveAttribute('aria-pressed', 'true');
  });

  it('shows frame rate when running, paused when stopped and idle when hidden', async () => {
    render(<QuantumWaveEngine />);
    clickButton('run');
    await waitFor(() => expect(screen.getByText(/\b\d+(?:\.\d+)?\s+fps\b/)).toBeVisible());

    clickButton('pause');
    expect(screen.getByText('paused')).toBeVisible();
    setTabHidden(true);
    expect(screen.getByText('idle')).toBeVisible();
    setTabHidden(false);
    expect(screen.getByText('paused')).toBeVisible();

    clickButton('run');
    await waitFor(() => expect(screen.getByText(/\b\d+(?:\.\d+)?\s+fps\b/)).toBeVisible());
  });

  it('refreshes the point cloud after adding a packet and after clearing ψ', () => {
    render(<QuantumWaveEngine />);
    setParameter('rendering mode', 'points');
    Vis.updatePointCloud.mockClear();
    addPacket();
    expect(Vis.updatePointCloud).toHaveBeenCalled();
    const [real, imaginary] = Vis.updatePointCloud.mock.calls.at(-1);
    expect(real.some(Boolean)).toBe(true);
    expect(imaginary.some(Boolean)).toBe(true);

    Vis.updatePointCloud.mockClear();
    clickButton('reset ψ');
    expect(Vis.updatePointCloud).toHaveBeenCalled();
    const [clearedReal, clearedImaginary] = Vis.updatePointCloud.mock.calls.at(-1);
    expect(clearedReal.every(value => value === 0)).toBe(true);
    expect(clearedImaginary.every(value => value === 0)).toBe(true);
  });

  it('resolves at least eight points per wavelength at the default k0x', () => {
    render(<QuantumWaveEngine />);
    const kx = addPacket()[10];
    const dx = 10 / 32;
    expect((2 * Math.PI / Math.abs(kx)) / dx).toBeGreaterThanOrEqual(7.9);
  });

  it('clamps k0x before adding a packet', () => {
    render(<QuantumWaveEngine />);
    setParameter('k0x', 9999);
    const kx = addPacket()[10];
    const kMax = Math.PI / (10 / 32) * 0.9;
    expect(kx).toBeCloseTo(kMax, 12);
  });

  it('preserves incident momentum and clamps the centre on a smaller domain', () => {
    render(<QuantumWaveEngine />);
    setParameter('centre x', 4);
    setParameter('domain l', 6);
    expect(Number(screen.getByLabelText('centre x').value)).toBe(3);
    const kDefault = 2 * Math.PI / (8 * (10 / 32));
    expect(addPacket()[10]).toBeCloseTo(kDefault, 12);
  });

  it('re-clamps a custom wave number when grid spacing increases', () => {
    render(<QuantumWaveEngine />);
    setParameter('k0x', 8);
    setParameter('domain l', 16);
    const kMax = Math.PI / (16 / 32) * 0.9;
    expect(addPacket()[10]).toBeCloseTo(kMax, 12);
  });
});
