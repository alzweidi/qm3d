import { createEvolution } from '../../physics/evolution.js';
import { periodicBackend } from '../../engine/periodic.js';
import { createObservables } from '../../physics/observables.js';
import { createCoordinateArray } from '../../physics/quantum.js';
import { measureSlits } from '../../physics/slits.js';
import { alignedDifference, copyWave, difference, options, phaseResidual, preparation, unevenSteps, validate } from './accuracy.js';
import { chebyshev } from './chebyshev.js';
import { probePotential } from './probe.js';

const checkpoints = 16;
const max = (rows,fn) => Math.max(...rows.map(fn));

// store only scalar measurements at checkpoints so longer runs need no extra wave buffers
export function longRun(snapshot,{runSteps=128, unsplit=true}={},report=()=>{}) {
  const {N,L,mass,time,dt,model} = snapshot;
  if (!Number.isInteger(N) || N<4 || N>64 || (N&(N-1)) || !Number.isInteger(runSteps)
      || runSteps%checkpoints || runSteps<checkpoints || runSteps>8192) {
    throw new RangeError('choose a grid up to 64³ and 16–8192 steps in multiples of 16');
  }
  const norm = validate(snapshot,runSteps);
  const end = time+dt*runSteps;
  if (end+dt/10 === end) throw new RangeError('time step below numerical precision');
  const coord = createCoordinateArray(N,L);
  const config = options(snapshot);
  const closed = !config.width && !config.dynamic;
  const stride = runSteps/checkpoints, interval = dt*stride;
  const full = createEvolution(coord,L,{...config,dt});
  const half = createEvolution(coord,L,{...config,dt:dt/2});
  const unequal = config.dynamic ? unevenSteps(coord,L,config,dt) : null;
  const split = copyWave(snapshot), fine = copyWave(snapshot);
  const staggered = unequal ? copyWave(snapshot) : null;
  const uniform = model.id === 'free' || model.id === 'constant';
  const useReference = closed && (uniform || unsplit);
  const polynomial = useReference && !uniform ? chebyshev(snapshot,full,interval,checkpoints) : null;
  const reference = useReference ? copyWave(snapshot) : null;
  const output = reference ?? fine;
  const continuumEnergy = closed && model.id === 'harmonic' ? preparation(snapshot,norm)?.energy ?? null : null;
  const measure = createObservables(N,L);
  const records = [];
  const reverse = !config.width;
  const work = runSteps*(3 + (unequal ? 2 : 0) + Number(reverse)) + (polynomial?.info.actions ?? 0);
  let done = 0, next = 0;
  function progress(count,stage) {
    done += count;
    if (done>=next || done===work) {
      report({progress:done/work,stage});
      next = done + work/200;
    }
  }
  function inspect(wave,t) {
    const values = measure(wave.real,wave.imaginary,model.hardWall ? null : full.sample(t),mass);
    const probability = values?.probability ?? 0;
    if (!Number.isFinite(probability)) throw new RangeError('non-finite probability in long run');
    if (probability < 1e-18*norm**2*(L/N)**3) return {probability,energy:null};
    const energy = model.hardWall ? full.kinetic(wave.real,wave.imaginary) : values.energy;
    const result = {probability,energy,position:values.position};
    if (!model.hardWall) result.highK = values.highK;
    if (model.id === 'doubleSlit') result.beyond = measureSlits(wave.real,wave.imaginary,coord,model).beyond;
    if (!Number.isFinite(energy)) throw new RangeError('non-finite energy in long run');
    return result;
  }

  const initial = inspect(snapshot,time);
  let probe = null;
  for (let i=0; i<runSteps; i++) {
    const t = time+i*dt;
    if (model.id === 'custom' && i%stride===0) {
      const sample = probePotential({...snapshot,...fine,time:t});
      if (!probe || (sample.invalid && !probe.invalid) || (!probe.invalid && sample.rms>probe.rms)) probe = sample;
    }
    // retain the original evaluation times for driven fields.
    const count = unequal ? 1 : Math.min(16, stride - i%stride);
    full.advance(split.real,split.imaginary,t,count);
    half.advance(fine.real,fine.imaginary,t,2*count);
    if (unequal) unequal(staggered,t);
    i += count-1;
    progress(unequal ? 5 : 3*count,`step ${i+1} of ${runSteps}`);
    const step = i+1;
    if (step%stride) continue;
    const elapsed = dt*step, at = time+elapsed;
    if (polynomial) {
      for (let j=0;j<polynomial.info.pieces;j++) {
        polynomial.advance(reference);
        progress(polynomial.info.degree,`unsplit reference · step ${step}`);
      }
    } else if (reference) {
      // uniform V commutes with T. one phase per Fourier or sine mode avoids
      // accumulating rounding errors across steps.
      reference.real.set(snapshot.real);
      reference.imaginary.set(snapshot.imaginary);
      createEvolution(coord,L,{...config,order:2,dt:elapsed}).step(reference.real,reference.imaginary,time);
    }
    const row = {
      step,time:at,split:inspect(split,at),fine:inspect(fine,at),
      gap:difference(split,fine)/norm,
      aligned:alignedDifference(split,fine)/norm,
    };
    if (reference) {
      row.reference = inspect(reference,at);
      row.splitError = difference(split,reference)/norm;
      row.fineError = difference(fine,reference)/norm;
      row.alignedError = alignedDifference(fine,reference)/norm;
    }
    if (continuumEnergy != null) {
      row.continuumGap = phaseResidual(snapshot,output,continuumEnergy*elapsed)/norm;
    }
    if (unequal) {
      row.uneven = difference(fine,staggered)/norm;
      // the full, half and uneven paths have second-order coefficients
      // 1, 1/4 and 1/2, giving uneven ≈ gap/3
      row.suspect = row.uneven > Math.max(1e-11,4*row.gap/3);
    }
    if (![row.gap,row.aligned,row.splitError,row.fineError,row.alignedError,row.continuumGap,row.uneven]
      .every(x => x == null || Number.isFinite(x))) throw new RangeError('non-finite wave difference in long run');
    records.push(row);
  }
  // reverse just the full steps to check reversibility. absorption has no stable inverse.
  let recovery = null;
  if (reverse) {
    const backward = createEvolution(coord,L,{...config,dt:-dt});
    for (let i=runSteps;i>0;) {
      const count = config.dynamic ? 1 : Math.min(i, 16);
      backward.advance(split.real,split.imaginary,time+i*dt,count);
      i -= count;
      progress(count,`reverse · ${i} remaining`);
    }
    recovery = difference(split,snapshot)/norm;
    if (!Number.isFinite(recovery)) throw new RangeError('non-finite reverse recovery');
  }

  const names = reference ? ['split','fine','reference'] : ['split','fine'];
  const diagnostics = {};
  for (const name of names) {
    const values = records.map(r => r[name]);
    // with absorption, probability may fall but can't grow between checks
    diagnostics[name] = {
      probabilityDrift:reverse ? max(values,v => Math.abs(v.probability-initial.probability)/initial.probability) : null,
      probabilityGain:Math.max(0,...values.map((v,i) =>
        (v.probability-(i===0 ? initial : values[i-1]).probability)/initial.probability)),
      energyDrift:closed ? max(values,v => Math.abs(v.energy-initial.energy)) : null,
      last:values.at(-1),
    };
  }
  const unstable = names.some(name => {
    const d = diagnostics[name];
    return (d.probabilityDrift ?? d.probabilityGain)>1e-8;
  }) || recovery>1e-8;
  const selected = reference ? 'reference' : 'fine';
  const depleted = diagnostics[selected].last.energy == null;
  return {
    ...output,time:end,order:config.order,absorbing:!!config.width,dynamic:config.dynamic,
    splitBackend:periodicBackend(N),
    initial,records,diagnostics,recovery,probe,continuumEnergy,selected,unstable,depleted,
    suspect:records.some(r => r.suspect),
    reference:polynomial ? 'chebyshev' : reference ? model.hardWall ? 'sine' : 'fourier' : null,
    polynomial:polynomial?.info,
  };
}
