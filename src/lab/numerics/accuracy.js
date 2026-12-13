import { prepareOscillator } from '../../physics/oscillator.js';
import { createObservables } from '../../physics/observables.js';
import { measureSlits, slitExperiment } from '../../physics/slits.js';
import { initialConditions } from '../wave.js';
import { checkedTime } from '../clock.js';
import { examples } from '../state.js';
import { probePotential } from './probe.js';
import { createEvolution, injectGaussian } from '../../physics/evolution.js';
import { compilePotential } from '../../physics/expression.js';
import { fft3d } from '../../physics/fft.js';
import { calculateNorm, createCoordinateArray } from '../../physics/quantum.js';

export function copyWave({ real, imaginary }) {
  return { real: real.slice(), imaginary: imaginary.slice() };
}

function transform({ real, imaginary }, N, inverse) {
  fft3d(real, imaginary, N, inverse, new Float64Array(N), new Float64Array(N));
}

// Isometric prolongation and its adjoint restriction. FFT indices refer to
// the first *sample*, not the lower face. Correct the half-cell phase for
// every mode. Split each ambiguous coarse Nyquist bin into a normalised
// sine pair so real waves stay real and integrated probability is preserved.
export function resizeWave(input, from, to) {
  const n = Math.min(from,to), m = Math.max(from,to);
  if (m !== n*2 || n < 4 || m > 128 || (n & (n-1))) throw new RangeError('choose adjacent grids up to 128³');
  const source = copyWave(input);
  transform(source, from, false);
  const real = new Float64Array(to**3), imaginary = new Float64Array(to**3);
  const up = to > from, scale = (to/from)**3;
  const modes = [];
  for (let k = -n/2; k <= n/2; k++) {
    const coarse = (k+n)%n, fine = (k+m)%m;
    modes.push({
      from: up ? coarse : fine, to: up ? fine : coarse,
      weight: Math.abs(k) === n/2 ? Math.SQRT1_2 : 1,
      phase: Math.PI*k*(1/to - 1/from),
    });
  }
  for (const z of modes) for (const y of modes) for (const x of modes) {
    const src = x.from + from*(y.from + from*z.from);
    const dst = x.to + to*(y.to + to*z.to);
    const phase = x.phase + y.phase + z.phase;
    const w = scale * x.weight * y.weight * z.weight;
    const c = w*Math.cos(phase), s = w*Math.sin(phase);
    real[dst] += c*source.real[src] - s*source.imaginary[src];
    imaginary[dst] += s*source.real[src] + c*source.imaginary[src];
  }
  const out = { real, imaginary };
  transform(out, to, true);
  return out;
}

export function difference(a, b) {
  let sum = 0;
  for (let i = 0; i < a.real.length; i++) {
    sum += (a.real[i]-b.real[i])**2 + (a.imaginary[i]-b.imaginary[i])**2;
  }
  return Math.sqrt(sum);
}

export function options(snapshot, size = snapshot.N) {
  const { model, mass, absorbing, absorbStrength, absorbFrac } = snapshot;
  const dynamic = model.id === 'custom' && compilePotential(model.source).timeDependent;
  const width = absorbing && absorbStrength > 0 && absorbFrac*size > 0.5 ? absorbFrac : 0;
  return { mass, model, dynamic, width, strength: absorbStrength, order: width || dynamic || model.hardWall ? 2 : snapshot.order ?? 2 };
}

// The midpoint samples of steps h, h/2 and h/4 can all see the same
// phase of an oscillating drive. A third subdivision gives an independent
// estimate. Fourfold disagreement is a warning threshold, not an error bound.
const inconsistent = (check, expected) => check > Math.max(1e-11, 4*expected);

export function validate(snapshot, steps) {
  const { real, imaginary, N, dt, time } = snapshot;
  checkedTime(time);
  checkedTime(time+steps*dt);
  if (real.length !== N**3 || imaginary.length !== N**3 || !Number.isInteger(steps) || steps < 1
    || !(dt > 0) || time + dt/10 === time) {
    throw new RangeError('check the grid, duration and time step');
  }
  const norm = Math.sqrt(calculateNorm(real, imaginary, 1));
  if (!(norm > 0 && Number.isFinite(norm))) throw new RangeError('prepare a non-zero wave before running this check');
  return norm;
}

// Let h = Δt. For a midpoint split, a local step of length h has
// leading error C h³. Splitting at this irrational fraction gives
// a³ + (1−a)³ = 1/2, versus 1/4 for two equal steps. This path samples
// a different phase even if a drive aliases on all four regular meshes.
const split = (1 - 1/Math.sqrt(3))/2;

export function unevenSteps(coord,L,config,h) {
  const first = createEvolution(coord,L,{ ...config, dt:split*h });
  const last = createEvolution(coord,L,{ ...config, dt:(1-split)*h });
  return (wave,t) => {
    first.step(wave.real,wave.imaginary,t);
    last.step(wave.real,wave.imaginary,t+split*h);
  };
}

// An evolved field has no independent higher-resolution copy. Even at
// t = 0, verify a named recipe against the actual samples before using it.
export function preparation(snapshot,norm) {
  const { N, L, time, wave, model, mass } = snapshot;
  if (time !== 0) return null;
  if (examples.includes(wave)) {
    const make = size => initialConditions({ N:size, L, wave });
    if (difference(snapshot,make(N))/norm < 1e-13) return { make };
  }
  const state = model.id === 'harmonic' && /^\|([0-6]), ([0-6]), ([0-6])⟩$/.exec(wave);
  const packet = wave === 'beam' ? slitExperiment.packet : {
    centre:[snapshot.x0,snapshot.y0,snapshot.z0],
    k:[snapshot.k0x,snapshot.k0y,snapshot.k0z],
    widths:snapshot.widths ?? Array(3).fill(snapshot.sigma),
    phase:snapshot.phase*Math.PI/180, amplitude:snapshot.amp,
  };
  if (!state && ![...packet.centre,...packet.k,...packet.widths,packet.phase,packet.amplitude].every(Number.isFinite)) return null;
  function make(size) {
    const coord = createCoordinateArray(size,L);
    const real = new Float64Array(size**3), imaginary = new Float64Array(size**3);
    if (state) {
      const { energy } = prepareOscillator(real,imaginary,coord,mass,model,state.slice(1).map(Number));
      return { real, imaginary, energy };
    }
    injectGaussian(real,imaginary,coord,L,packet);
    return { real, imaginary };
  }
  // The user may have edited the trap or packet since launch. If even
  // the recipe is no longer valid, fall back to the measured field.
  try {
    const source = make(N);
    return difference(snapshot,source)/norm < 1e-13 ? { make, energy:source.energy } : null;
  } catch {
    return null;
  }
}

export function phaseResidual(start,end,angle) {
  const c = Math.cos(angle), s = Math.sin(angle);
  let sum = 0;
  for (let i=0; i<start.real.length; i++) {
    const real = start.real[i], imag = start.imaginary[i];
    sum += (end.real[i]-real*c-imag*s)**2 + (end.imaginary[i]-imag*c+real*s)**2;
  }
  return Math.sqrt(sum);
}

// Align b by the argument of <a|b>. Sum the rotated residual directly
// to avoid cancelling two nearly equal squared norms when the gap is tiny.
export function alignedDifference(a,b) {
  let real = 0, imag = 0;
  for (let i=0; i<a.real.length; i++) {
    real += a.real[i]*b.real[i]+a.imaginary[i]*b.imaginary[i];
    imag += a.real[i]*b.imaginary[i]-a.imaginary[i]*b.real[i];
  }
  return phaseResidual(b,a,Math.atan2(imag,real));
}

function measureEndpoint(wave,coord,L,config,V,initialProbability) {
  const data = createObservables(coord.length,L)(wave.real,wave.imaginary,V,config.mass);
  if (!data || data.probability < 1e-18*initialProbability) return { probability:data?.probability ?? 0 };
  if (config.model.id === 'doubleSlit') {
    data.beyond = measureSlits(wave.real,wave.imaginary,coord,config.model).beyond;
  }
  return data;
}

function endpointDifference(a,b) {
  const changes = { probability:Math.abs(a.probability-b.probability) };
  if (a.energy == null || b.energy == null) return changes;
  changes.energy = Math.abs(a.energy-b.energy);
  for (const k of ['position','momentum','sigmaX','sigmaP']) {
    changes[k] = Math.hypot(...a[k].map((x,i) => x-b[k][i]));
  }
  if (a.beyond != null) changes.beyond = Math.abs(a.beyond-b.beyond);
  return changes;
}

export function convergence(snapshot, { steps = 8, refine = false } = {}, report = () => {}) {
  const { N, L, dt, time } = snapshot;
  if (snapshot.model.hardWall) throw new RangeError('grid transfer would cross the hard wall. use adaptive run on the original grid.');
  const norm = validate(snapshot,steps);
  const config = options(snapshot);
  const other = N === 64 ? 32 : N*2;
  const middle = Math.max(N,other);
  const fine = middle*2;
  if (middle > 64) throw new RangeError('start on a 32³ or 64³ grid');
  const end = time + steps*dt;
  const startingProbability = norm**2*(L/N)**3;
  const recipe = preparation(snapshot,norm);
  const make = recipe?.make;
  // A narrow absorber can miss every cell on the starting grid yet
  // become active under refinement. Use the actual samples on each grid.
  const configs = new Map([[N,config],[other,options(snapshot,other)]]);
  if (refine) configs.set(fine,options(snapshot,fine));
  const continuumEnergy = !configs.get(refine ? fine : middle).width && recipe?.energy ? recipe.energy : null;
  const scale = size => norm*(size/N)**1.5;
  const cost = size => (size/N)**3;
  // Approximate work by voxel count × steps. An optional refinement
  // measures a second time step on *each* additional spatial grid.
  const total = steps*((config.dynamic ? 12 : 7) + cost(other)*(refine ? 6 : 4) + (refine ? cost(fine)*6 : 0));
  let done = 0;

  function run(source,size,division,measure = false) {
    const h = dt/division;
    const coord = createCoordinateArray(size,L);
    const solver = createEvolution(coord,L,{ ...configs.get(size), dt:h });
    const wave = copyWave(source);
    for (let i = 0; i < steps*division; i++) {
      solver.step(wave.real,wave.imaginary,time+i*h);
      done += cost(size);
      report({ progress:done/total, stage:`${size}³ · Δt / ${division}` });
    }
    if (measure) {
      wave.values = measureEndpoint(wave,coord,L,config,solver.sample(end),startingProbability);
      if (continuumEnergy) {
        wave.values.stationaryGap = phaseResidual(source,wave,continuumEnergy*steps*dt)/scale(size);
      }
    }
    return wave;
  }

  const coarseTime = run(snapshot,N,1);
  const halfTime = run(snapshot,N,2,true);
  const quarterTime = run(snapshot,N,4,true);
  const first = difference(coarseTime,halfTime)/norm;
  const second = difference(halfTime,quarterTime)/norm;
  // Relative to the h/2 ↔ h/4 gap, the leading h/3 ↔ h/4 gap is
  // (1/9−1/16)/(1/4−1/16) = 7/27. The uneven ↔ h/4 ratio is 7/3.
  let cross = null, uneven = null;
  if (config.dynamic) {
    cross = difference(run(snapshot,N,3),quarterTime)/norm;
    const advance = unevenSteps(createCoordinateArray(N,L),L,config,dt);
    const wave = copyWave(snapshot);
    for (let i = 0; i < steps; i++) {
      advance(wave,time+i*dt);
      done += 2;
      report({ progress:done/total, stage:`${N}³ · unequal steps` });
    }
    uneven = difference(wave,quarterTime)/norm;
  }
  const suspect = config.dynamic && (inconsistent(cross,7/27*second) || inconsistent(uneven,7/3*second));
  const observed = suspect || Math.min(first,second) < 1e-12 ? null : Math.log2(first/second);
  const splitEstimate = observed != null && Math.abs(observed-config.order) <= 0.5
    ? second/(2**config.order-1) : null;

  function adjacent(low,high,size) {
    const mapped = resizeWave(low,size/2,size);
    return {
      distance:difference(mapped,high)/scale(size),
      aligned:alignedDifference(mapped,high)/scale(size),
    };
  }
  const mapped = make ? make(other) : resizeWave(snapshot,N,other);
  const lowStart = N < other ? snapshot : mapped, midStart = N < other ? mapped : snapshot;
  const initial = make || N > other ? adjacent(lowStart,midStart,middle).distance : 0;
  const otherHalf = refine ? run(mapped,other,2) : null;
  const otherGrid = run(mapped,other,4,true);
  const lowEnd = N < other ? quarterTime : otherGrid, midEnd = N < other ? otherGrid : quarterTime;
  const { distance:spatial, aligned } = adjacent(lowEnd,midEnd,middle);
  const grids = [
    { size:N, values:quarterTime.values, timeGap:second },
    { size:other, values:otherGrid.values, timeGap:refine ? difference(otherHalf,otherGrid)/scale(other) : null },
  ].sort((a,b) => a.size-b.size);
  const changes = [
    { pair:'Δt/2 ↔ Δt/4', aligned:alignedDifference(halfTime,quarterTime)/norm, ...endpointDifference(halfTime.values,quarterTime.values) },
    { pair:`${middle/2}³ ↔ ${middle}³`, aligned, ...endpointDifference(lowEnd.values,midEnd.values) },
  ];

  let reference = null;
  if (refine) {
    const fineStart = make ? make(fine) : resizeWave(midStart,middle,fine);
    const startGap = make ? adjacent(midStart,fineStart,fine).distance : 0;
    const fineHalf = run(fineStart,fine,2);
    const fineEnd = run(fineStart,fine,4,true);
    const { distance:endGap, aligned:fineAligned } = adjacent(midEnd,fineEnd,fine);
    const timeGap = difference(fineHalf,fineEnd)/scale(fine);
    grids.push({ size:fine, values:fineEnd.values, timeGap });
    changes.push({ pair:`${middle}³ ↔ ${fine}³`, aligned:fineAligned, ...endpointDifference(midEnd.values,fineEnd.values) });
    reference = {
      size:fine, initial:startGap, spatial:endGap,
      shrinking:Math.max(spatial,endGap) < 1e-12 ? null : endGap < spatial,
      timeSensitive:Math.max(grids[1].timeGap,timeGap) > Math.max(endGap,1e-12),
    };
  }
  const gaps = [first,second,spatial,initial,cross,uneven,reference?.initial,reference?.spatial,...grids.map(g => g.timeGap)];
  if (!gaps.every(x => x == null || Number.isFinite(x))) throw new RangeError('non-finite propagation error');
  for (const grid of grids) {
    const {width,order} = configs.get(grid.size);
    grid.absorbing = !!width;
    grid.order = order;
  }
  return {
    first, second, cross, uneven, suspect, initial, spatial, other, order:config.order, observed, splitEstimate, time:end,
    preparation:make ? 'independent' : 'transferred', startingProbability, grids, changes, reference, continuumEnergy,
    probe:probePotential(snapshot),
  };
}

// Estimate local error of the two-half-step solution. Reject before
// committing either trial. The reference norm stays fixed under absorption.
export function adaptive(snapshot, { steps = 8, tolerance = 1e-6, maxAttempts = 512 } = {}, report = () => {}) {
  const norm = validate(snapshot,steps);
  if (!(tolerance > 0 && Number.isFinite(tolerance))) throw new RangeError('choose a positive local tolerance');
  const { N, L, dt, time } = snapshot;
  const config = options(snapshot);
  const coord = createCoordinateArray(N,L);
  const duration = steps*dt;
  const trials = [];
  let wave = copyWave(snapshot), h = dt, elapsed = 0, rejected = 0;
  let peak = 0, minStep = Infinity, maxStep = 0, full, half, third, unevenStep, previous;
  let suspect = false;
  while (elapsed < duration) {
    if (trials.length >= maxAttempts) throw new RangeError(suspect
      ? 'step budget reached. the drive may be under-resolved. reduce Δt and rerun a shorter interval.'
      : 'step budget reached. reduce the duration or loosen the tolerance.');
    const remaining = duration-elapsed;
    if (remaining-h <= 8*Number.EPSILON*duration) h = remaining;
    const t = time + elapsed;
    if (t+h/(config.dynamic ? 10 : 2) === t || elapsed+h === elapsed) throw new RangeError('time step below numerical precision');
    if (previous !== h) {
      full = createEvolution(coord,L,{ ...config, dt: h });
      half = createEvolution(coord,L,{ ...config, dt: h/2 });
      if (config.dynamic) {
        third = createEvolution(coord,L,{ ...config, dt: h/3 });
        unevenStep = unevenSteps(coord,L,config,h);
      }
      previous = h;
    }
    const a = copyWave(wave), b = copyWave(wave);
    full.step(a.real,a.imaginary,t);
    half.step(b.real,b.imaginary,t);
    half.step(b.real,b.imaginary,t+h/2);
    const doubled = difference(a,b)/(norm*(2**config.order-1));
    let checked = 0, uneven = 0;
    if (third) {
      const c = copyWave(wave);
      for (let j = 0; j < 3; j++) third.step(c.real,c.imaginary,t+j*h/3);
      // Local error of n equal substeps scales as h^(p+1)/n^p.
      // Estimate the error of the two-half-step wave that we actually keep.
      checked = difference(b,c)/(norm*(1-(2/3)**config.order));
      // The uneven path has twice the leading local error of two
      // equal half steps. Their difference estimates the retained error.
      c.real.set(wave.real);
      c.imaginary.set(wave.imaginary);
      unevenStep(c,t);
      uneven = difference(b,c)/norm;
      if (inconsistent(Math.max(checked,uneven),doubled)) suspect = true;
    }
    const error = Math.max(doubled,checked,uneven);
    if (!Number.isFinite(error)) throw new RangeError('non-finite local error estimate');
    const accepted = error <= tolerance;
    trials.push({ h, error, accepted, doubled, checked, uneven });
    if (accepted) {
      elapsed = h === remaining ? duration : elapsed+h;
      wave = b;
      peak = Math.max(peak,error);
      minStep = Math.min(minStep,h);
      maxStep = Math.max(maxStep,h);
    } else {
      rejected++;
    }
    report({ progress: elapsed/duration, stage: `${trials.length-rejected} accepted · ${rejected} rejected` });
    const factor = 0.9*(tolerance/error)**(1/(config.order+1));
    // Keep nearly unchanged steps to reuse both sets of propagators.
    if (!accepted || factor > 1.25) h = Math.min(dt*4, h*Math.max(0.2,Math.min(2,factor)));
  }
  return {
    ...wave, time: time+duration, order: config.order, minStep, maxStep, peak, tolerance, trials, rejected, suspect,
    probe:probePotential(snapshot),
    probability: calculateNorm(wave.real,wave.imaginary,(L/N)**3),
  };
}
