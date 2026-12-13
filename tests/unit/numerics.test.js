import { describe, expect, it } from 'vitest';
import { initialConditions } from '../../src/lab/wave.js';
import { prepareOscillator } from '../../src/physics/oscillator.js';
import { accuracyReport } from '../../src/lab/numerics/report.js';
import { MAX_TIME } from '../../src/lab/clock.js';
import { createEvolution, injectGaussian } from '../../src/physics/evolution.js';
import { fft1d } from '../../src/physics/fft.js';
import { calculateNorm, createCoordinateArray, renormalize } from '../../src/physics/quantum.js';
import { adaptive, convergence, resizeWave } from '../../src/lab/numerics/accuracy.js';
import { benchmark } from '../../src/lab/numerics/absorber.js';

function wave(N = 8, modes = [0,0,0]) {
  const L = 10, mass = 1, dt = 0.08*(L/N)**2, time = 3;
  const real = new Float64Array(N**3), imaginary = new Float64Array(N**3);
  for (let i = 0; i < N**3; i++) {
    const phase = modes.reduce((sum,k,d) => sum + 2*Math.PI*k*((Math.floor(i/N**d)%N+0.5)/N-0.5),0);
    real[i] = Math.cos(phase)/L**1.5;
    imaginary[i] = Math.sin(phase)/L**1.5;
  }
  return { N,L,mass,dt,time,real,imaginary,order:2,absorbing:false,model:{id:'free'} };
}

describe('grid transfer', () => {
  it('accounts for half-cell offsets independently along all axes', () => {
    const modes = [1,-2,3];
    const fine = resizeWave(wave(8,modes),8,16);
    const target = wave(16,modes);
    expect(fine.real).toEqualCloseTo(target.real,13);
    expect(fine.imaginary).toEqualCloseTo(target.imaginary,13);
    const projected = resizeWave(wave(16,[5,0,0]),16,8);
    expect(calculateNorm(projected.real,projected.imaginary,1)).toBeLessThan(1e-25);
  });

  it('keeps real Nyquist combinations real and returns them with their physical norm intact', () => {
    const source = wave();
    for (let i = 0; i < 8**3; i++) source.real[i] = (-1)**(i+Math.floor(i/8)+Math.floor(i/64));
    const fine = resizeWave(source,8,16);
    expect(calculateNorm(fine.real,fine.imaginary,(10/16)**3)).toBeCloseTo(1000,10);
    expect(fine.imaginary.every(x => Math.abs(x)<1e-12)).toBe(true);
    expect(resizeWave(fine,16,8).real).toEqualCloseTo(source.real,12);
  });
});

describe('propagation accuracy', () => {
  it.each([adaptive, convergence])('stops %s at the notebook time limit', run => {
    const s = { ...wave(), time:MAX_TIME-0.125, dt:0.125 };
    expect(run(s,{steps:1}).time).toBe(MAX_TIME);
    expect(()=>run(s,{steps:2})).toThrow(/notebook range/);
    expect(()=>run({...s,time:-0.01},{steps:1})).toThrow(/notebook range/);
  });

  it.each([2,4])('detects splitting order %i in a harmonic potential', order => {
    const s = { ...wave(), order, model:{ id:'harmonic' } };
    const result = convergence(s);
    expect(result.order).toBe(order);
    expect(Math.abs(result.observed-order)).toBeLessThan(0.02);
    expect(result.second).toBeLessThan(result.first);
    expect(result.time).toBe(4);
  });

  it('finds no measurable error for free propagation, including a negative Fourier mode', () => {
    const result = convergence(wave(8,[1,-2,1]));
    expect(result.observed).toBeNull();
    expect(result.first+result.second+result.spatial).toBeLessThan(1e-12);
  });

  it('rejects coarse attempts and matches a much finer evolution without changing its input', () => {
    const s = { ...wave(),model:{ id:'harmonic' } };
    const result = adaptive(s,{steps:2, tolerance:1e-6});
    expect(result.rejected).toBeGreaterThan(0);
    expect(result.peak).toBeLessThanOrEqual(1e-6);
    expect(result.probability).toBeCloseTo(1,11);
    expect(result.time).toBe(3.25);
    expect(s.real).toEqual(wave().real);
    const fine = createEvolution(createCoordinateArray(8,10),10,{model:s.model,dt:s.dt/128});
    for (let i = 0; i < 256; i++) fine.step(s.real,s.imaginary,3+i*s.dt/128);
    expect(result.real).toEqualCloseTo(s.real,5);
    expect(result.imaginary).toEqualCloseTo(s.imaginary,5);
    expect(() => adaptive(s,{maxAttempts:1,tolerance:1e-10})).toThrow(/budget/);
  });

  it('uses absolute simulation time for a dynamic potential, and switches to second order for a CAP', () => {
    const s = { ...wave(),model:{id:'custom',source:'t'},order:4 };
    const result = adaptive(s);
    expect(result.order).toBe(2);
    const integrated = (4**2-3**2)/2;
    expect(result.real[0]).toBeCloseTo(Math.cos(integrated)*s.real[0],12);
    expect(result.imaginary[0]).toBeCloseTo(-Math.sin(integrated)*s.real[0],12);
    const cap = adaptive({ ...wave(), order:4, absorbing:true,absorbFrac:0.25,absorbStrength:4 });
    expect(cap.order).toBe(2);
    expect(cap.probability).toBeLessThan(1);
  });

  it('catches an aliased drive even when repeated halving reports order two', () => {
    const s = { ...wave(), time:0, dt:1/128,
      model:{ id:'custom',source:'16*cos(2*pi*x/10)*cos(2048*pi*t)' } };
    const progress = [];
    const result = convergence(s,{},p => progress.push(p.progress));
    expect(progress.at(-1)).toBe(1);
    expect(Math.log2(result.first/result.second)).toBeCloseTo(2,3);
    expect(result.cross).toBeGreaterThan(0.6);
    expect(result.observed).toBeNull();
    expect(result.suspect).toBe(true);

    const evolved = adaptive(s,{steps:1,tolerance:1e-6});
    const first = evolved.trials[0];
    expect(first.doubled).toBeLessThan(1e-6);
    expect(first.checked).toBeGreaterThan(0.1);
    expect(first.accepted).toBe(false);
    expect(evolved.suspect).toBe(true);
    expect(evolved.peak).toBeLessThanOrEqual(1e-6);
    expect(evolved.time).toBe(s.dt);
    expect(() => adaptive(s,{maxAttempts:1})).toThrow(/under-resolved/);
    // The fine reference resolves all eight periods within one interval.
    const h = s.dt/256;
    const fine = createEvolution(createCoordinateArray(s.N,s.L),s.L,{model:s.model,dt:h});
    for (let i = 0; i < 256; i++) fine.step(s.real,s.imaginary,i*h);
    expect(evolved.real).toEqualCloseTo(s.real,6);
    expect(evolved.imaginary).toEqualCloseTo(s.imaginary,6);
  });

  it('recovers the expected third-step ratio for a smooth drive without a false warning', () => {
    const s = { ...wave(),time:0,dt:1/128,model:{id:'custom',source:'16*cos(2*pi*x/10)*cos(4*t)'} };
    const result = convergence(s);
    expect(result.observed).toBeCloseTo(2,3);
    expect(result.cross/result.second).toBeCloseTo(7/27,4);
    expect(result.suspect).toBe(false);
    const run = adaptive(s,{steps:1});
    expect(run.suspect).toBe(false);
    expect(run.trials[0].checked/run.trials[0].doubled).toBeCloseTo(1,3);
  });

  it('refuses to divide by zero for an empty wave', () => {
    const empty = wave();
    empty.real.fill(0);
    expect(() => convergence(empty)).toThrow(/non-zero/);
  });
});

describe('normal-incidence benchmark', () => {
  it('separates directional populations and respects the maximum width', () => {
    const { rows,current,best } = benchmark(wave(32),{maxWidth:0.2});
    expect(current.forward).toBeCloseTo(1,12);
    expect(current.backward).toBeLessThan(1e-23);
    expect(best.absorbed).toBeGreaterThan(0.8);
    expect(best.width).toBeLessThanOrEqual(0.2);
    for (const r of rows) expect(r.forward+r.backward+r.ambiguous+r.absorbed).toBeCloseTo(1,11);
  });

  it('agrees with the 3d production propagator for a separable product of three identical pulses', () => {
    const s = wave(), { N,L,dt } = s;
    const { best, k, time } = benchmark(s,{mode:2});
    const coord = createCoordinateArray(N,L);
    const re = coord.map(x=>Math.exp(-((x/(0.14*L))**2))*Math.cos(k*x));
    const im = coord.map(x=>Math.exp(-((x/(0.14*L))**2))*Math.sin(k*x));
    fft1d(re,im);
    re[0] = im[0] = 0;
    re.fill(0,N/2);
    im.fill(0,N/2);
    fft1d(re,im,true);
    let j = 0;
    for (let z = 0; z < N; z++) for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) {
      const a = re[x]*re[y]-im[x]*im[y], b = re[x]*im[y]+im[x]*re[y];
      s.real[j] = a*re[z]-b*im[z];
      s.imaginary[j++] = a*im[z]+b*re[z];
    }
    renormalize(s.real,s.imaginary,(L/N)**3);
    const solver = createEvolution(coord,L,{dt,width:best.width,strength:best.strength});
    for (let i = 0; i < Math.round(time/dt); i++) solver.step(s.real,s.imaginary,i*dt);
    expect(calculateNorm(s.real,s.imaginary,(L/N)**3)).toBeCloseTo(best.surviving**3,12);
  });
});

describe('reference grids and observables', () => {
  it('detects an absorber missed on 32³ but sampled on 64³', () => {
    const s = { ...wave(32), order:4, absorbing:true, absorbFrac:0.01, absorbStrength:8 };
    const r = convergence(s,{steps:1});
    expect(r.grids.map(g=>[g.size,g.absorbing,g.order])).toEqual([[32,false,4],[64,true,2]]);
    expect(r.grids[0].values.probability).toBeCloseTo(1,11);
    expect(r.grids[1].values.probability).toBeLessThan(0.99999);
    const direct=wave(64);
    const solver = createEvolution(createCoordinateArray(64,s.L),s.L,
      {dt:s.dt/4,width:s.absorbFrac,strength:s.absorbStrength,order:2});
    for (let i=0;i<4;i++) solver.step(direct.real,direct.imaginary,s.time+i*s.dt/4);
    expect(r.grids[1].values.probability).toBeCloseTo(calculateNorm(direct.real,direct.imaginary,(s.L/64)**3),11);
  });

  it('propagates a mode on three grids against its exact energy, momentum and conserved norm', () => {
    const s = wave(8,[1,-2,1]);
    const progress = [];
    const result = convergence(s,{steps:1,refine:true},p => progress.push(p.progress));
    expect(result.preparation).toBe('transferred');
    expect(result.grids.map(g => g.size)).toEqual([8,16,32]);
    expect(result.reference.shrinking).toBeNull();
    expect(result.reference.timeSensitive).toBe(false);
    expect(result.initial).toBe(0);
    expect(result.reference.spatial).toBeLessThan(1e-12);
    for (const {values,timeGap} of result.grids) {
      expect(values.energy).toBeCloseTo(3*(2*Math.PI/s.L)**2,12);
      expect(values.momentum[1]).toBeCloseTo(-4*Math.PI/s.L,12);
      expect(values.probability).toBeCloseTo(1,12);
      expect(timeGap).toBeLessThan(1e-12);
    }
    for (const gap of result.changes) {
      expect(gap.probability).toBeLessThan(1e-12);
      expect(gap.energy).toBeLessThan(1e-12);
      expect(gap.momentum).toBeLessThan(1e-12);
    }
    expect(progress.at(-1)).toBe(1);
    expect(progress.every((x,i) => !i || x > progress[i-1])).toBe(true);
  });

  it('separates a genuine restriction loss from time-integration error when the coarse grid loses every mode', () => {
    const s = wave(64,[18,0,0]);
    const r = convergence(s,{steps:1});
    expect(r.initial**2).toBeCloseTo(1,10);
    expect(r.spatial).toBeCloseTo(1,10);
    expect(r.grids[0].values.probability).toBeLessThan(1e-20);
    expect(r.grids[0].values.energy).toBeUndefined();
    expect(r.changes[1].probability).toBeCloseTo(1,10);
    expect(r.changes[1].energy).toBeUndefined();
    expect(r.second).toBeLessThan(1e-12);
    expect(r.reference).toBeNull();
  });

  it('re-samples verified starting waves and falls back to grid transfer for evolved or modified fields', () => {
    const s = { ...wave(), time:0, wave:'gaussian' };
    Object.assign(s,initialConditions(s));
    const result = convergence(s,{steps:1, refine:true});
    expect(result.preparation).toBe('independent');
    expect(result.initial).toBeGreaterThan(1e-4);
    expect(result.reference.initial).toBeLessThan(result.initial);
    expect(convergence({...s,time:0.001},{steps:1}).preparation).toBe('transferred');
    s.real[9] += 0.01;
    expect(convergence(s,{steps:1}).preparation).toBe('transferred');
  });

  it('checks a sampled oscillator against its continuum energy and phase at the final time', () => {
    const s = { ...wave(16), dt:1/128, time:0, wave:'|0, 0, 0⟩', model:{id:'harmonic'} };
    prepareOscillator(s.real,s.imaginary,createCoordinateArray(s.N,s.L),1,s.model,[0,0,0]);
    const r = convergence(s,{steps:1});
    expect(r.continuumEnergy).toBe(1.5);
    for (const { values } of r.grids) {
      expect(values.energy).toBeCloseTo(1.5,8);
      expect(values.stationaryGap).toBeLessThan(1e-6);
    }
    expect(convergence({...s,mass:3},{steps:1}).preparation).toBe('transferred');
    expect(convergence({...s,absorbing:true,absorbStrength:4,absorbFrac:0.15},{steps:1}).continuumEnergy).toBeNull();
    // A fine-grid absorber invalidates the closed-trap reference too.
    expect(convergence({...s,absorbing:true,absorbStrength:4,absorbFrac:0.02},{steps:1}).continuumEnergy).toBeNull();
  });

  it('reconstructs a verified packet and measures downstream slit probability on each physical grid', () => {
    const s = { ...wave(8),wave:'packet',time:0,model:{id:'doubleSlit'},x0:-2,y0:0,z0:0,
      k0x:2,k0y:0,k0z:0,widths:[0.8,1.5,1.5],amp:1,phase:60 };
    s.real.fill(0);
    injectGaussian(s.real,s.imaginary,createCoordinateArray(s.N,s.L),s.L,
      {centre:[-2,0,0],k:[2,0,0],widths:s.widths,amplitude:1,phase:Math.PI/3});
    const r = convergence(s,{steps:1});
    expect(r.preparation).toBe('independent');
    expect(r.changes[1].beyond).toBeCloseTo(Math.abs(r.grids[0].values.beyond-r.grids[1].values.beyond),12);
    expect(convergence({...s,phase:0},{steps:1}).preparation).toBe('transferred');
  });

  it('keeps a hard box on its own spatial mesh and permits adaptive propagation only', () => {
    const s = { ...wave(),model:{id:'free',hardWall:true},order:4 };
    expect(() => convergence(s)).toThrow(/hard wall/);
    const result = adaptive(s,{steps:1});
    expect(result.order).toBe(2);
    expect(result.probability).toBeCloseTo(1,12);
  });

  it('catches a drive synchronised with all four equal step meshes and converges to its exact phase', () => {
    const s = { ...wave(), time:0, dt:1/128, model:{ id:'custom',source:'16*cos(6144*pi*t)' } };
    const result = convergence(s,{steps:1});
    expect(Math.max(result.first,result.second,result.cross)).toBeLessThan(1e-12);
    expect(result.uneven).toBeGreaterThan(0.24);
    expect(result.suspect).toBe(true);
    expect(result.splitEstimate).toBeNull();
    const run = adaptive(s,{steps:1});
    expect(run.trials[0].accepted).toBe(false);
    expect(run.trials[0].uneven).toBeGreaterThan(0.24);
    expect(run.suspect).toBe(true);
    // A uniform potential commutes with the Laplacian. The mode is
    // stationary and the drive integrates to zero over exactly 24 cycles.
    expect(run.real).toEqualCloseTo(s.real,8);
    expect(run.imaginary).toEqualCloseTo(s.imaginary,8);
  });

  it('isolates a uniform phase error without treating it as a change of orbital shape', () => {
    const s = { ...wave(),time:0,model:{id:'custom',source:'t^2'} };
    const r = convergence(s,{steps:1});
    expect(r.second).toBeGreaterThan(1e-5);
    expect(r.changes[0].aligned).toBeLessThan(1e-12);
    expect(r.changes[0].energy).toBeLessThan(1e-12);
    expect(r.splitEstimate).toBeCloseTo(s.dt**3/(12*16),12);
  });

  it('exports the solver configuration, wave fingerprints and scalar results without duplicating field buffers', () => {
    const s = wave(8,[1,-2,1]), settings = {steps:1,tolerance:1e-6};
    const data = JSON.parse(JSON.stringify(accuracyReport(s,'adaptive',settings,adaptive(s,settings))));
    expect(data).toMatchObject({method:'adaptive',settings,version:1,input:{N:8,L:10,mass:1,model:{id:'free'}}});
    expect(data.input.waveFnv1a).toMatch(/^[0-9a-f]{8}$/);
    expect(data.result.waveFnv1a).not.toBe(data.input.waveFnv1a);
    expect(data.result.time).toBe(s.time+s.dt);
    expect(data.result.real).toBeUndefined();
    expect(data.input.imaginary).toBeUndefined();
  });
});

describe('custom field probes between grid samples', () => {
  it('flags spatial aliasing even when the potential vanishes on all three grids', () => {
    const s = { ...wave(), model: {id:'custom',source:'sin(64*pi*x/10)'} };
    const result = convergence(s,{ steps:1, refine:true });
    expect(result.reference.spatial).toBeLessThan(1e-12);
    expect(result.probe.suspect).toBe(true);
    expect(result.probe.rms).toBeGreaterThan(0.06);
    expect(adaptive(s,{ steps:1 }).probe).toEqual(result.probe);
  });
  it('reproduces trilinear potentials exactly and detects invalid values hidden between nodes', () => {
    const s={ ...wave(),model:{id:'custom',source:'2*x*y+z-t'} };
    const clean=convergence(s,{steps:1}).probe;
    expect(clean.rms).toBeLessThan(1e-14);
    expect(clean.suspect).toBe(false);
    s.model.source='sqrt(x^2-0.1)';
    const bad=adaptive(s,{steps:1,tolerance:1e-3}).probe;
    expect(bad.invalid).toBeGreaterThan(0);
    expect(bad.suspect).toBe(true);
  });
});
