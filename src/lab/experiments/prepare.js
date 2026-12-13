import { createCoordinateArray, renormalize } from '../../physics/quantum.js';
import { injectGaussian } from '../../physics/evolution.js';
import { fft1d } from '../../physics/fft.js';
import { beat, revival } from './theory.js';
import { catalogue } from './catalogue.js';
import { release } from './release.js';

const N = 64, L = 16;

function barrierBeam({ width, gap, energy }) {
  const edge = gap === undefined ? width / 2 : gap / 2 + width;
  // Keep the centre at least 3.75σ from both the barrier and the grid
  // boundary. Round down to the simulator's 0.05 width increment.
  const sigma = Math.floor(20 * (L / 2 - edge) / 7.5) / 20;
  return { x0: -(L / 2 + edge) / 2, sigma, k0x: Math.sqrt(2 * energy) };
}

// The launched Gaussian is separable. Its discrete x spectrum gives the
// full 3d marginal exactly, including truncation and the periodic seam.
export function beamSpectrum(p) {
  const { x0, sigma, k0x } = barrierBeam(p);
  const coord = createCoordinateArray(N, L);
  const line = coord.map(x => Math.exp(-0.25 * ((x - x0) / sigma) ** 2));
  const real = line.map((a, i) => a * Math.cos(k0x * (coord[i] - x0)));
  const imag = line.map((a, i) => a * Math.sin(k0x * (coord[i] - x0)));
  fft1d(real, imag);
  let total = 0, below = 0, above = 0;
  for (let i = 0; i < N; i++) {
    const weight = real[i] ** 2 + imag[i] ** 2;
    total += weight;
    if (!i || i >= N / 2) continue; // no direction assigned to zero or Nyquist
    const k = 2 * Math.PI * i / L;
    if (k * k / 2 < p.height) below += weight;
    else above += weight;
  }
  return { sigma, forward: (below + above) / total, below: below / total, above: above / total };
}

function revive(p) {
  const length = p.length;
  const coord = createCoordinateArray(N, length);
  const state = revival(p);
  const real = new Float64Array(N ** 3), imaginary = real.slice();
  // The chart omits the y,z ground-state phase. Both contribute E₁.
  const phase = -4 * Math.PI * p.fraction;
  const c = Math.cos(phase), s = Math.sin(phase);
  const line = Array.from(coord, x => state.wave(x + length/2));
  const ground = coord.map(x => Math.sqrt(2/length) * Math.cos(Math.PI*x/length));
  let i = 0;
  for (const z of ground) for (const y of ground) for (const [a,b] of line) {
    real[i] = (a*c - b*s) * y*z;
    imaginary[i++] = (a*s + b*c) * y*z;
  }
  return {
    N, L: length, mass: 1, dtScale: 0.125, order: 2, stepsPerFrame: 1, rate: 0,
    absorbing: false, time: state.period * p.fraction,
    model: { id: 'free', centre: [0,0,0], params: {}, hardWall: true },
    wave: 'wave revival', real, imaginary, mode: 'slice', axis: 'z', section: 0, face: true,
    clip: { axis: 'off', offset: 0, flip: false }, densityScale: 1.2, showPhase: true,
  };
}

// All preparations use fresh field buffers. The box has an exact map
// between the analytical clock and the three-dimensional state.
export function prepare(id, p) {
  if (id === 'wells' || id === 'lattice') return release(id, p);
  if (id === 'revival') return revive(p);
  const coord = createCoordinateArray(N, L);
  const real = new Float64Array(N ** 3), imaginary = new Float64Array(N ** 3);
  const centre = [0, 0, 0];
  const ground = Math.SQRT1_2;
  const barrier = id === 'tunnel' || id === 'resonance';
  const incoming = barrier || id === 'scattering';
  let model;
  switch (id) {
    case 'tunnel':
      model = { id: 'barrier', centre, params: { axis: 'x', height: p.height, width: p.width } };
      break;
    case 'resonance':
      model = { id: 'doubleBarrier', centre, params: { axis: 'x', height: p.height, width: p.width, gap: p.gap } };
      break;
    case 'scattering':
      model = { id: 'gaussian', centre, params: { amplitude: 0.04, sigma: p.width } };
      break;
    case 'drive':
      model = { id: 'custom', centre, params: {}, source: `0.5*r^2-${p.force}*x*cos(${p.frequency}*t)`, dynamic: true };
      break;
    case 'squeezing':
    case 'beating':
      model = { id: 'harmonic', centre, params: { omegaX: p.omega ?? 1, omegaY: 1, omegaZ: 1 } };
      break;
    default:
      throw new RangeError('no direct 3d preparation');
  }
  const { x0, k0x, sigma } = barrier ? barrierBeam(p) : {
    x0: incoming ? -5 : 0, k0x: p.k ?? 0, sigma: incoming ? 0.8 : ground * Math.exp(-(p.r ?? 0)),
  };
  const widths = incoming ? [sigma, 1.8, 1.8] : [sigma, ground, ground];
  if (id === 'beating') {
    const { wave } = beat({ ...p, time: 0 });
    const samples = Array.from(coord, wave);
    let i = 0;
    for (const z of coord) for (const y of coord) {
      const transverse = Math.exp(-0.5 * (z * z + y * y));
      for (const [a, b] of samples) {
        real[i] = a * transverse;
        imaginary[i++] = b * transverse;
      }
    }
    renormalize(real, imaginary, (L / N) ** 3);
  } else {
    injectGaussian(real, imaginary, coord, L, {
      centre: [x0, 0, 0], widths, k: [k0x, 0, 0], phase: 0, amplitude: 1,
    });
  }
  return {
    N, L, mass: 1, dtScale: 0.1, order: 2, stepsPerFrame: 2, rate: 0,
    absorbing: incoming, absorbFrac: 0.1, absorbStrength: 6, time: 0,
    model, wave: catalogue[id].name, real, imaginary, x0, y0: 0, z0: 0, k0x, k0y: 0, k0z: 0,
    widths, sigma, phase: 0, amp: 1, mode: 'slice', axis: 'z', section: 0, face: true,
    clip: { axis: 'off', offset: 0, flip: false }, densityScale: 1.2, showPhase: true,
  };
}
