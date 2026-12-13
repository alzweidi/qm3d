import { absorberTrial } from '../../engine/absorber.js';
import { fft1d_p, makeFFTPlan } from '../../physics/fft.js';
import { createAbsorbingBoundary, createCoordinateArray, createKSpaceArrays, renormalize } from '../../physics/quantum.js';

function referenceTrial({ N, L, mass, dt }, k, steps) {
  const dx = L/N;
  const plan = makeFFTPlan(N);
  const coord = createCoordinateArray(N,L);
  const { kx2 } = createKSpaceArrays(N,L);
  const c = kx2.map(k2 => Math.cos(-dt*k2/(2*mass)));
  const s = kx2.map(k2 => Math.sin(-dt*k2/(2*mass)));
  const envelope = coord.map(x => Math.exp(-0.25*(x/(0.07*L))**2));
  const real = coord.map((x,i) => envelope[i]*Math.cos(k*x));
  const imaginary = coord.map((x,i) => envelope[i]*Math.sin(k*x));
  // remove negative momentum so a returning wave can only come from reflection
  fft1d_p(real, imaginary, false, plan);
  real[0] = imaginary[0] = 0;
  real.fill(0, N/2);
  imaginary.fill(0, N/2);
  fft1d_p(real, imaginary, true, plan);
  renormalize(real,imaginary,dx);
  return (width, strength) => {
    // the centre line has no y or z damping
    const start = (N*N + N)*N/2;
    const ramp = createAbsorbingBoundary(N,width).slice(start,start+N);
    const mask = ramp.map(value => Math.exp(-dt*strength*value/2));
    const a = real.slice(), b = imaginary.slice();
    for (let t = 0; t < steps; t++) {
      for (let i = 0; i < N; i++) {
        a[i] *= mask[i];
        b[i] *= mask[i];
      }
      fft1d_p(a,b,false,plan);
      for (let i = 0; i < N; i++) {
        const x = a[i], y = b[i];
        a[i] = c[i]*x - s[i]*y;
        b[i] = s[i]*x + c[i]*y;
      }
      fft1d_p(a,b,true,plan);
      for (let i = 0; i < N; i++) {
        a[i] *= mask[i];
        b[i] *= mask[i];
      }
    }
    fft1d_p(a,b,false,plan);
    let backward = 0, forward = 0, ambiguous = 0;
    for (let i = 0; i < N; i++) {
      const amount = (a[i]**2+b[i]**2)*dx/N;
      if (i === 0 || i === N/2) ambiguous += amount;
      else if (i < N/2) forward += amount;
      else backward += amount;
    }
    return { backward, forward, ambiguous };
  };
}

// the free wave separates along the three ramps. test normal incidence on
// one axis so loss at the sides can't hide reflection at the end.
export function benchmark(snapshot, { mode = Math.round(snapshot.N*0.2), maxWidth = 0.3 } = {}, report = () => {}) {
  const { N, L, dt, mass, absorbFrac, absorbStrength, absorbing } = snapshot;
  if (!Number.isInteger(mode) || mode <= 0 || mode >= N/2) throw new RangeError('choose a resolved positive carrier mode');
  if (!(maxWidth >= 0.1 && maxWidth <= 0.3)) throw new RangeError('choose a layer from 10% to 30%');
  const k = 2*Math.PI*mode/L;
  const steps = Math.ceil(L*mass/(k*dt));
  if (!Number.isSafeInteger(steps) || steps < 1) throw new RangeError('check the propagation time step');
  const run = absorberTrial(snapshot, mode) ?? referenceTrial(snapshot, k, steps);
  const rows = [];
  const tested = new Map();
  function trial(width, strength) {
    const id = width + '/' + strength;
    if (tested.has(id)) return tested.get(id);
    const { backward, forward, ambiguous } = run(width, strength);
    const surviving = backward + forward + ambiguous;
    const row = { id, width, strength, backward, forward, ambiguous, surviving, absorbed: Math.max(0,1-surviving) };
    rows.push(row);
    tested.set(id,row);
    return row;
  }
  const current = absorbing && absorbFrac*N > 0.5 && absorbStrength > 0 ? trial(absorbFrac,absorbStrength) : trial(0,0);
  const widths = [...new Set([0.1,0.15,0.2,0.25,maxWidth])].filter(w => w <= maxWidth);
  const strengths = [2,4,6,8];
  let i = 0;
  for (const width of widths) for (const strength of strengths) {
    trial(width, strength);
    report({ progress: ++i/(strengths.length*widths.length), stage: 'testing boundary layers' });
  }
  rows.sort((a,b) => a.surviving - b.surviving);
  const best = rows.find(row => row.width > 0 && row.width <= maxWidth);
  return { rows, current, best, k, time: steps*dt, mode, maxWidth };
}
