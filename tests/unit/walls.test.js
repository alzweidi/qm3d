import { describe, expect, it } from 'vitest';
import { createEvolution, injectGaussian } from '../../src/physics/evolution.js';
import { confineIncident, wallMask } from '../../src/physics/walls.js';
import { calculateNorm, createCoordinateArray, renormalize } from '../../src/physics/quantum.js';
import { measureSlits, slitExperiment } from '../../src/physics/slits.js';
import { solveSpectrum } from '../../src/lab/spectrum/solver.js';
import { prepare } from '../../src/lab/experiments/prepare.js';
import { defaults } from '../../src/lab/experiments/catalogue.js';
import { modelAtTime, propagator } from '../../src/lab/wave.js';

const box = { id: 'free', centre: [0,0,0], hardWall:true, params: {} };
const wall = (openings = 'both', axis = 'x') => ({
  ...box, id:'doubleSlit', params:{ axis, width:1, height:30, gap:2, slitWidth:1, openings },
});
const diff = (a,b,dv) => Math.sqrt(a.reduce((s,v,i) => s + (b[i]-v)**2,0)*dv);
const dot = (a,b) => a.reduce((s,v,i) => s+v*b[i],0);
const { packet } = slitExperiment;

describe('Dirichlet cube', () => {
  it('advances a single standing mode by its exact phase, including Nyquist, at non-unit mass', () => {
    const n=8, L=4, dt=0.123, mass=1.75, grid = createCoordinateArray(n,L);
    const psi = Float64Array.from({length:n**3}, (_,i) => [1,3,n].reduce((v,k,d) =>
      v*Math.sin(Math.PI*k*((Math.floor(i/n**d)%n)+0.5)/n),1));
    const a=psi.slice(), b=new Float64Array(psi.length);
    const e = (1 + 9 + n*n)*Math.PI**2 / (2*mass*L**2);
    const solver=createEvolution(grid,L,{model:box,mass,dt});
    expect(solver.kinetic(a,b)).toBeCloseTo(e,11);
    expect(diff(solver.action(psi),psi.map(v=>v*e),1)).toBeLessThan(1e-12);
    solver.step(a,b,0);
    expect(diff(a,psi.map(v=>v*Math.cos(e*dt)),1)).toBeLessThan(1e-12);
    expect(diff(b,psi.map(v=>-v*Math.sin(e*dt)),1)).toBeLessThan(1e-12);
  });
  it('has the exact lowest seven box levels and preserves degeneracies', () => {
    const result = solveSpectrum({N:8,L:6,mass:1,model:box,count:7,tolerance:1e-10});
    expect(result.converged).toBe(true);
    expect(result.iteration).toBe(0);
    result.states.forEach((s,i) => expect(s.energy).toBeCloseTo([3,6,6,6,9,9,9][i]*Math.PI**2/72,12));
  });
  it('matches all complex samples of the 40-mode revival including the transverse phase', () => {
    const p = {...defaults('revival'),length:4,modes:18,fraction:0.047};
    const state = prepare('revival',p);
    const expected = prepare('revival',{...p,fraction:0.547});
    const dt = expected.time-state.time;
    const dv = (state.L/state.N)**3;
    expect(calculateNorm(state.real,state.imaginary,dv)).toBeCloseTo(1,11);
    const solver = propagator({...state,dt});
    const a=state.real.slice(), b=state.imaginary.slice();
    solver.step(a,b,state.time);
    expect(diff(a,expected.real,dv)).toBeLessThan(1e-11);
    expect(diff(b,expected.imaginary,dv)).toBeLessThan(1e-11);
    solver.step(a,b,expected.time);
    expect(diff(a,state.real,dv)).toBeLessThan(1e-11);
    expect(diff(b,state.imaginary,dv)).toBeLessThan(1e-11);
  });
});

describe('disconnected slit domains', () => {
  const L = 8, n = 16, dv = (L/n)**3, dt=0.01, coord = createCoordinateArray(n,L);
  it.each([0,1,2])('has zero wraparound and transmission normal to axis %i', q => {
    const model = wall('closed','xyz'[q]);
    const a = Float64Array.from({ length:n**3 }, (_,i) => Math.cos(i));
    const b = a.map((_,i) => Math.sin(i));
    confineIncident(a,b,coord,L,model);
    const solver = createEvolution(coord,L,{dt,model});
    expect(modelAtTime({N:n,L,model})).toEqual(solver.sample(0));
    const e = solver.kinetic(a,b);
    const ea = dot(a,solver.action(a)) + dot(b,solver.action(b));
    expect(e).toBeCloseTo(ea*dv,11);
    for(let i=0;i<45;i++) solver.step(a,b,i*dt);
    expect(calculateNorm(a,b,dv)).toBeCloseTo(1,12);
    expect(solver.kinetic(a,b)).toBeCloseTo(e,11);
    expect(measureSlits(a,b,coord,model)).toMatchObject({inside:0,beyond:0});
  });
  it('is self-adjoint, reversible and second order in time through open slits', () => {
    const model=wall(), a=new Float64Array(n**3), b=a.slice();
    injectGaussian(a,b,coord,L,packet);
    confineIncident(a,b,coord,L,model);
    const forward=createEvolution(coord,L,{dt,model});
    expect(dot(a,forward.action(b))).toBeCloseTo(dot(b,forward.action(a)),12);
    const initial = [a.slice(),b.slice()];
    for(let i=0;i<100;i++) forward.step(a,b,i*dt);
    expect(calculateNorm(a,b,dv)).toBeCloseTo(1,11);
    const s=measureSlits(a,b,coord,model);
    expect(s.inside).toBe(0);
    expect(s.beyond).toBeGreaterThan(0.01);
    const finer = k => {
      const solver=createEvolution(coord,L,{dt:dt/k,model});
      const x=initial[0].slice(), y=initial[1].slice();
      for (let i=0;i<100*k;i++) solver.step(x,y,i*dt/k);
      return [x,y];
    };
    const [c,d]=finer(2),[e,f]=finer(4);
    const ratio=Math.hypot(diff(a,c,dv),diff(b,d,dv))/Math.hypot(diff(c,e,dv),diff(d,f,dv));
    expect(ratio).toBeGreaterThan(3.9);
    expect(ratio).toBeLessThan(4.1);
    const reverse=createEvolution(coord,L,{dt:-dt,model});
    for(let i=0;i<100;i++) reverse.step(a,b,1-i*dt);
    expect(diff(a,initial[0],dv)+diff(b,initial[1],dv)).toBeLessThan(1e-12);
  });
  it('checks the compact kinetic energy against an independent sine eigenvalue on one half box', () => {
    const model=wall('closed');
    const m=7;
    const a=Float64Array.from({length:n**3}, (_,i) => i%n >= m ? 0 :
      [m,n,n].reduce((v,len,d)=>v*Math.sin(Math.PI*((Math.floor(i/n**d)%n)+0.5)/len),1));
    const b = new Float64Array(n**3);
    const energy = [m,n,n].reduce((sum,len)=>{
      const lambda=4*Math.sin(Math.PI/(2*len))**2;
      return sum + lambda/(1-lambda/12)/(2*(L/n)**2);
    },0);
    const solver = createEvolution(coord,L,{dt,model});
    expect(solver.kinetic(a,b)).toBeCloseTo(energy,12);
    expect(diff(solver.action(a),a.map(x=>energy*x),dv)).toBeLessThan(1e-12);
    const {states}=solveSpectrum({N:n,L,mass:1,model,count:2,tolerance:1e-7,maxIterations:150});
    for(const state of states) {
      expect(state.energy).toBeCloseTo(energy,7);
      expect(state.residual).toBeLessThan(1e-7);
    }
  });
  it('damps only with an absorber and refuses incompatible inputs before advancing', () => {
    const model=wall('closed');
    const solver=createEvolution(coord,L,{model,dt,width:0.25,strength:6});
    const mask=solver.sample(0);
    const a=new Float64Array(n**3),b=a.slice();
    a[mask.indexOf(1)]=1;
    expect(()=>solver.step(a,b,0)).toThrow(/overlaps/);
    expect(dot(a,a)).toBe(1);
    a.fill(0);
    expect(injectGaussian(a,b,coord,L,packet,mask)).toBe(true);
    expect(mask.some((v,i)=>v && (a[i] || b[i]))).toBe(false);
    expect(injectGaussian(a,b,coord,L,packet,mask.map(()=>1))).toBe(false);
    solver.step(a,b,0);
    expect(calculateNorm(a,b,dv)).toBeLessThan(1);
    expect(()=>wallMask(coord,{id:'box'})).toThrow(/hard boundaries/);
    expect(()=>wallMask(coord,{...model,centre:[9,0,0]})).toThrow(/no wall/);
    expect(()=>createEvolution(coord,L,{model,dt,order:4})).toThrow(/fourth/);
  });
  it('resolves single-cell line segments without modifying blocked samples', () => {
    const model={...wall(),centre:[0,0,0]};
    model.params.slitWidth=0.6;
    const solver=createEvolution(coord,L,{dt,model});
    const mask=solver.sample(0),a=mask.map(x=>1-x),b=new Float64Array(n**3);
    renormalize(a,b,dv);
    solver.step(a,b,0);
    expect(calculateNorm(a,b,dv)).toBeCloseTo(1,12);
    expect(mask.some((v,i)=>v && (a[i] || b[i]))).toBe(false);
  });
});

describe('confined probability current', () => {
  it.each([box,wall('closed','y'),wall('both','z')])('obeys continuity without flux across walls in $id', model => {
    const n=8,L=4,dx=L/n,coord=createCoordinateArray(n,L);
    const solver=createEvolution(coord,L,{model,dt:0.02,mass:1.4});
    const mask=solver.sample(0);
    const a=mask.map((v,i)=>v?0:Math.sin(1.2*i)), b=mask.map((v,i)=>v?0:Math.cos(0.15*i));
    const fields=[a.slice(),a.slice(),a.slice()];
    solver.current(a,b,...fields);
    const ha=solver.action(a), hb=solver.action(b);
    const derivative=a.map((v,i)=>2*(v*hb[i]-b[i]*ha[i]));
    let biggest=0;
    for(let axis=0;axis<3;axis++){
      const stride=n**axis, j=fields[axis];
      for(let line=0;line<n*n;line++){
        let left=0;
        const start=line%stride+Math.floor(line/stride)*n*stride;
        for(let k=0,i=start;k<n;k++,i+=stride){
          const right=2*j[i]-left;
          if (k===n-1 || mask[i] || mask[i+stride]) biggest=Math.max(biggest,Math.abs(right));
          derivative[i]+=(right-left)/dx;
          left=right;
        }
      }
    }
    expect(biggest).toBeLessThan(5e-13);
    expect(Math.max(...derivative.map(Math.abs))).toBeLessThan(5e-12);
    solver.current(a,new Float64Array(n**3),...fields);
    expect(Math.max(...fields.map(j=>Math.max(...j.map(Math.abs))))).toBeLessThan(1e-12);
  });
});
