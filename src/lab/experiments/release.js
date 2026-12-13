import { fft1d } from '../../physics/fft.js';
import { createCoordinateArray } from '../../physics/quantum.js';
import { bloch, wells } from './theory.js';

const N = 64, L = 16, dx = L/N;
const x = createCoordinateArray(N, L);
const modes = 256;
const siteWidth = 1.25;

function normalise(v) {
  const norm = Math.sqrt(v.reduce((sum, a) => sum + a*a, 0));
  return v.map(a => a / norm);
}

// H = ε σz/2 − J σx, |ψ(0)⟩ = |left⟩. Retain the complex phase
// between wells, which becomes measurable after the orbitals overlap.
function doublet(p) {
  const { splitting, right } = wells(p);
  const angle = splitting * p.time / 2;
  const leftRe = Math.cos(angle), leftIm = -p.bias * Math.sin(angle) / splitting;
  const rightIm = 2*p.coupling * Math.sin(angle) / splitting;
  return {
    states: [
      { x: -2, re: leftRe, im: leftIm },
      { x: 2, re: 0, im: rightIm },
    ],
    expected: right(p.time), actual: rightIm**2, offset: 0, lost: 0, sigma: 0.5,
  };
}

// Infinite-chain solution of i ċₙ = −J(cₙ₋₁ + cₙ₊₁) − Fdn cₙ.
// Remove the tilt with cₙ = exp(i nωt) aₙ, ω=Fd. Each Fourier amplitude
// a(k) gains exp[i (4J/ω) sin(ωt/2) cos(k+ωt/2)]. The largest phase
// amplitude on the sliders is 16. Bessel orders near ±128 are negligible.
// The physical 3d observation window is a separate, measured truncation.
export function latticeAmplitudes({ force, hopping, period, time }) {
  const omega = force * period, turn = time * omega;
  const scale = omega === 0 ? 2*hopping*time : 4*hopping*Math.sin(turn/2)/omega;
  if (![turn,scale].every(Number.isFinite) || Math.abs(scale) > 16 + 1e-10)
    throw new RangeError('the packet exceeds the supported lattice evolution range');
  const re = normalise(Float64Array.from({ length: modes }, (_,i) =>
    Math.exp(-0.25 * ((i-modes/2)/siteWidth)**2)));
  const im = new Float64Array(modes);
  fft1d(re,im);
  function rotate(i, phase) {
    const c = Math.cos(phase), s = Math.sin(phase), a = re[i], b = im[i];
    re[i] = c*a - s*b;
    im[i] = c*b + s*a;
  }
  for (let i = 0; i < modes; i++) rotate(i, scale * Math.cos(2*Math.PI*i/modes + turn/2));
  fft1d(re,im,true);
  for (let i = 0; i < modes; i++) rotate(i, (i - modes/2)*turn);
  return { re, im };
}

function lattice(p) {
  const { re, im } = latticeAmplitudes(p);
  const d = p.period;
  if (!(d >= 1 && d <= 3)) throw new RangeError('choose a lattice spacing from 1 to 3');
  let actual = 0;
  for (let i = 0; i < modes; i++) actual += d * (i - modes/2) * (re[i]**2 + im[i]**2);
  // Fit the largest contiguous block with three standard deviations
  // between the outermost centres and either edge, then slide the window
  // to maximise retained probability. Even blocks centre between sites.
  const count = 1 + Math.floor((L - 6*Math.min(0.32*d, 0.4) + 1e-12)/d);
  const sigma = Math.min(0.32*d, 0.5, (L - (count - 1)*d)/6);
  let start = 0, best = -1, offset = 0;
  for (let i = 0; i <= modes - count; i++) {
    let weight = 0;
    for (let j = i; j < i+count; j++) weight += re[j]**2 + im[j]**2;
    const centre = (i - modes/2 + (count - 1)/2)*d;
    if (weight > best + 1e-14 ||
      (Math.abs(weight-best) <= 1e-14 && Math.abs(centre-actual) < Math.abs(offset-actual))) {
      best = weight;
      start = i;
      offset = centre;
    }
  }
  const states = [];
  let lost = 0;
  for (let i = 0; i < modes; i++) {
    if (i < start || i >= start + count) lost += re[i]**2 + im[i]**2;
    else states.push({ x: (i-start-(count-1)/2)*d, re: re[i], im: im[i] });
  }
  return { states, sigma, expected: bloch(p).displacement(p.time), actual, offset, lost };
}

function gaussian(centre, sigma) {
  return normalise(x.map(u => Math.exp(-0.25*((u-centre)/sigma)**2)));
}

// Symmetric Löwdin orthogonalisation by polar iteration on actual samples.
// With σ ≤ 0.32d the row sums of |G−I| are below 0.62. The iteration
// converges quadratically, preserving left/right symmetry and all site phases.
function orbitals(states, sigma) {
  let basis = states.map(s => gaussian(s.x, sigma));
  for (let step = 0; step < 10; step++) {
    let residual = 0;
    const correction = basis.map((a,i) => basis.map((b,j) => {
      let v = 0;
      for (let k = 0; k < N; k++) v += a[k]*b[k];
      const diff = (i === j ? 1 : 0) - v;
      residual = Math.max(residual, Math.abs(diff));
      return 0.5 * diff;
    }));
    if (residual < 1e-14) return basis;
    basis = basis.map((a,i) => a.map((value,k) => {
      for (let j = 0; j < basis.length; j++) value += correction[i][j] * basis[j][k];
      return value;
    }));
  }
  throw new Error('site orbitals did not reach orthogonality');
}

function prepareLine(id, p) {
  if (id !== 'wells' && id !== 'lattice') throw new RangeError('choose the wells or the lattice');
  const { states, sigma, expected, actual, offset, lost } = id === 'wells' ? doublet(p) : lattice(p);
  const basis = orbitals(states, sigma);
  const re = new Float64Array(N), im = new Float64Array(N);
  for (let j = 0; j < states.length; j++) for (let k = 0; k < N; k++) {
    re[k] += basis[j][k]*states[j].re;
    im[k] += basis[j][k]*states[j].im;
  }
  const retained = re.reduce((sum,a,i) => sum+a*a+im[i]**2, 0);
  if (!(retained > 1e-12) || Math.abs(retained + lost - 1) > 1e-11)
    throw new Error('the release window cannot represent this state');
  let represented = 0;
  for (let k = 0; k < N; k++) {
    re[k] /= Math.sqrt(retained);
    im[k] /= Math.sqrt(retained);
    const observable = id === 'wells' ? Number(x[k] > 0) : x[k] + offset;
    represented += observable * (re[k]**2 + im[k]**2);
  }
  return { re, im, sigma, info: { expected, actual, represented, lost, offset, sites: states.length } };
}

export function releaseInfo(id, p) {
  const { re, im, sigma, info } = prepareLine(id, p);
  const warnings = [];
  fft1d(re,im);
  let highK = 0;
  for (let k = 0; k < N; k++) if (Math.min(k, N-k) >= 0.4*N) highK += (re[k]**2+im[k]**2)/N;
  if (info.lost > 0.01) warnings.push('over 1% lies outside the retained sites. the release conditions on the part inside the window.');
  if (sigma < 2*dx) warnings.push('the site width spans fewer than two cells. the release is sensitive to the sampled shape.');
  if (highK > 1e-4) warnings.push('the released packet reaches the momentum limit along x. inspect the spectrum before interpreting fine fringes.');
  return { ...info, highK, warnings };
}

// Instantaneous release into a free periodic cube. Site orbitals and
// transverse profiles are orthonormal in discrete sample units, hence
// the factor Δx^(−3/2) in the continuum-normalised wave.
export function release(id, p) {
  const { re, im, sigma } = prepareLine(id,p);
  const real = new Float64Array(N**3), imaginary = new Float64Array(N**3);
  const transverse = gaussian(0,1);
  let i = 0;
  for (const z of transverse) for (const y of transverse) {
    const scale = y*z / (dx**1.5);
    for (let k = 0; k < N; k++, i++) {
      real[i] = re[k] * scale;
      imaginary[i] = im[k] * scale;
    }
  }
  return {
    N, L, mass: 1, dtScale: 0.1, order: 2, stepsPerFrame: 2, rate: 0,
    absorbing: false, absorbFrac: 0.1, absorbStrength: 6, time: 0,
    model: { id: 'free', centre: [0,0,0], params: {} },
    wave: id === 'wells' ? 'well release' : 'lattice release', real, imaginary,
    x0: 0, y0: 0, z0: 0, k0x: 0, k0y: 0, k0z: 0,
    widths: [sigma,1,1], sigma, phase: 0, amp: 1, mode: 'slice', axis: 'z', section: 0, face: true,
    clip: { axis: 'off', offset: 0, flip: false }, densityScale: 1.2, showPhase: true,
  };
}
