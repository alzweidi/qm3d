import { readFileSync } from 'node:fs';
import { afterEach, describe, expect, it } from 'vitest';
import { instantiateEngine } from '../../src/engine/wasm.js';
import { installEngine } from '../../src/engine/periodic.js';
import { rustAction } from '../../src/engine/methods.js';
import { adaptive, copyWave, difference, resizeWave } from '../../src/lab/numerics/accuracy.js';
import { chebyshev } from '../../src/lab/numerics/chebyshev.js';
import { solveSpectrum } from '../../src/lab/spectrum/solver.js';
import { createEvolution } from '../../src/physics/evolution.js';
import { createCoordinateArray, renormalize, calculateNorm } from '../../src/physics/quantum.js';

const wasm = await instantiateEngine(readFileSync('src/engine/qm3d.wasm'));
afterEach(()=>installEngine(null));
const harmonic = { id:'harmonic' };
const box = { id:'free', hardWall:true };
const slit = { id:'doubleSlit', hardWall:true, params:{ axis:'z', width:2, openings:'both' } };
const drive = { id:'custom', source:'(x*y+z)*cos(7*t)' };
const solver = s => createEvolution(createCoordinateArray(s.N,s.L),s.L,s);
const dot = (a,b) => a.reduce((v,x,i)=>v+x*b[i],0);

function state(model) {
  const N=8, L=6, mass=1.25;
  const s = { N,L,mass,model,time:0.25,dt:0.03,order:2 };
  const mask = model.hardWall && solver(s).sample(0);
  const real = Float64Array.from({length:N**3},(_,j)=>mask?.[j] ? 0 : Math.sin(j*0.31));
  const imaginary = Float64Array.from(real,(_,j)=>mask?.[j] ? 0 : Math.cos(j*0.11));
  renormalize(real,imaginary,(L/N)**3);
  return { ...s, real, imaginary };
}

// require a successful wasm call. silently running the reference twice would give exact agreement.
function both(entry,run) {
  installEngine(null);
  const expected = run();
  let calls=0;
  installEngine({ ...wasm, [entry]:(...args)=>{
    const status=wasm[entry](...args);
    if (!status) calls++;
    return status;
  }});
  const actual = run();
  expect(calls).toBeGreaterThan(0);
  return { actual, expected };
}

describe('rust / wasm scientific methods',()=>{
  it.each([harmonic,{id:'custom',source:'x-3'},box,slit])('matches the unsplit complex wave in $id',model=>{
    const s=state(model);
    const {actual,expected}=both('chebyshev',()=>{
      const wave=copyWave(s);
      const reference=chebyshev(s,solver(s),0.87,1);
      expect(reference.info.pieces).toBeGreaterThan(1);
      for(let i=0;i<reference.info.pieces;i++) reference.advance(wave);
      return wave;
    });
    expect(difference(actual,expected)).toBeLessThan(1e-12);
    expect(calculateNorm(actual.real,actual.imaginary,(s.L/s.N)**3)).toBeCloseTo(1,12);
  });

  it.each([box,slit])('matches both components of the confined hamiltonian in $id',model=>{
    const s=state(model);
    const {actual,expected}=both('apply_hamiltonian',()=>{
      const wave=copyWave(s);
      solver(s).complexAction(s.real,s.imaginary,wave.real,wave.imaginary);
      return wave;
    });
    expect(difference(actual,expected)).toBeLessThan(1e-12);
  });

  it.each([box,slit])('measures confined kinetic energy per particle in $id',model=>{
    const s=state(model);
    const {actual,expected}=both('hamiltonian_energy',()=>solver(s).kinetic(s.real,s.imaginary));
    expect(actual).toBeCloseTo(expected,11);
  });

  it('applies the periodic hamiltonian to a plane wave with a varying potential',()=>{
    const s=state(harmonic), { N,L,mass }=s;
    const field=solver(s).sample(0);
    const x=s.real.map((_,i)=>Math.cos(2*Math.PI*i/N));
    const y=s.real.map((_,i)=>Math.sin(2*Math.PI*i/N));
    installEngine(wasm);
    expect(rustAction(s,field,x,y,s.real,s.imaginary)).toBe(true);
    const kinetic=(2*Math.PI/L)**2/(2*mass);
    expect(s.real).toEqualCloseTo(x.map((v,i)=>(field[i]+kinetic)*v),11);
    expect(s.imaginary).toEqualCloseTo(y.map((v,i)=>(field[i]+kinetic)*v),11);
  });

  it.each([[harmonic,2,false],[harmonic,4,false],[harmonic,4,true],[drive,4,false],[slit,2,true],[box,2,false]])('retains trial decisions for %o, order %i, absorber %s',(model,order,absorbing)=>{
    const s={...state(model),order,absorbing,absorbFrac:0.25,absorbStrength:6};
    const saved=copyWave(s);
    const {actual,expected}=both('adaptive_begin',()=>adaptive(s,{steps:3,tolerance:1e-6}));
    expect(actual.trials.map(t=>t.accepted)).toEqual(expected.trials.map(t=>t.accepted));
    expect(actual.rejected).toBe(expected.rejected);
    expect(actual.time).toBe(expected.time);
    expect(actual.order).toBe(expected.order);
    expect(actual.suspect).toBe(expected.suspect);
    expect(actual.peak).toBeLessThanOrEqual(1e-6);
    expect(difference(actual,expected)).toBeLessThan(5e-12);
    expect(difference(s,saved)).toBe(0);
  });

  it('keeps the rejected drive warning, drops failed sessions and survives memory growth',()=>{
    const s={...state({id:'custom',source:'cos(384*pi*t)'}),time:0,dt:0.125};
    installEngine(wasm);
    expect(()=>adaptive(s,{steps:1,maxAttempts:1})).toThrow(/under-resolved/);
    expect(()=>adaptive(s,{steps:1},()=>{throw new Error('cancel');})).toThrow(/cancel/);
    let first=true;
    const result=adaptive(s,{steps:1,tolerance:1e-4},()=>{
      if (first) wasm.memory.grow(1);
      first=false;
    });
    expect(result.suspect).toBe(true);
    expect(result.trials[0].uneven).toBeGreaterThan(1e-3);
    expect(result.probability).toBeCloseTo(1,11);
  });

  it.each([2.5,2**32+4])('rejects a splitting order of %s before integer coercion',order=>{
    const snapshot={...state(harmonic),order};
    for (const engine of [null,wasm]) {
      installEngine(engine);
      expect(()=>adaptive(snapshot,{steps:1})).toThrow(/splitting order/);
    }
  });

  it.each([harmonic,{id:'custom',source:'x-3'},box,slit])('checks energies, residuals and orthogonality in $id',model=>{
    const s=state(model);
    const dv=(s.L/s.N)**3;
    const options={...s,count: model===slit ? 2 : 4,tolerance:1e-7,maxIterations:180};
    const {actual,expected}=both('spectrum_begin',()=>solveSpectrum(options));
    expect(actual.converged).toBe(true);
    expect(actual.states.map(x=>x.energy)).toEqualCloseTo(expected.states.map(x=>x.energy),9);
    installEngine(null);
    for(const a of actual.states) {
      expect(a.residual).toBeLessThan(1e-7);
      for(const b of actual.states) expect(dot(a.values,b.values)*dv).toBeCloseTo(Number(a===b),11);
      if (model.hardWall) {
        const residual=solver(s).action(a.values).map((v,i)=>v-a.energy*a.values[i]);
        expect(Math.sqrt(dot(residual,residual)*dv)).toBeCloseTo(a.residual,11);
      }
    }
  });

  it('reports unconverged Ritz states and keeps sessions isolated on errors',()=>{
    const s={...state(harmonic),maxIterations:1};
    installEngine(wasm);
    expect(()=>solveSpectrum(s,()=>{throw new Error('cancel');})).toThrow(/cancel/);
    const steps=[];
    const result=solveSpectrum(s,p=>{ wasm.memory.grow(1); steps.push(p); });
    expect(result.converged).toBe(false);
    expect(steps.map(p=>p.iteration)).toEqual([0,1]);
    expect(steps[1].worst).toBe(Math.max(...result.states.map(s=>s.residual)));
    expect(()=>solveSpectrum({...s,model:drive})).toThrow(/static/);
  });

  it('scales the Ritz tolerance when the entire Hamiltonian changes units',()=>{
    const solve = scale => solveSpectrum({
      N:4,L:4,mass:1/scale,model:{id:'custom',source:scale+'*x'},
      count:2,tolerance:scale*1e-7,maxIterations:60,
    });
    const expected=solve(1).states.map(s=>s.energy);
    const results=both('spectrum_begin',()=>solve(1e-18));
    for (const result of [results.expected,results.actual]) {
      expect(result.converged).toBe(true);
      expect(result.states.map(s=>s.energy/1e-18)).toEqualCloseTo(expected,11);
    }
  });

  it('transfers the full Fourier cube, including the eight Nyquist corners, in both directions',()=>{
    const s=state(harmonic);
    const {actual,expected}=both('resample',()=>resizeWave(s,8,16));
    expect(difference(actual,expected)).toBeLessThan(1e-13);
    expect(difference(resizeWave(actual,16,8),s)).toBeLessThan(1e-13);
    expect(wasm.resample(8,32,0,0)).toBeLessThan(0);
  });
});
