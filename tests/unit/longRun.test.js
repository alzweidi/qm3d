import { describe, expect, it } from 'vitest';
import { longRun } from '../../src/lab/numerics/longRun.js';
import { chebyshev } from '../../src/lab/numerics/chebyshev.js';
import { accuracyReport } from '../../src/lab/numerics/report.js';
import { MAX_TIME } from '../../src/lab/clock.js';
import { createCoordinateArray,renormalize } from '../../src/physics/quantum.js';
import { prepareOscillator } from '../../src/physics/oscillator.js';

function state(N=4) {
  const L = 4, dt = 1/64, mass = 1.25;
  const real = Float64Array.from({length:N**3},(_,i) => Math.cos(0.71*i));
  const imaginary = real.map((_,i)=>Math.sin(0.63*i));
  renormalize(real,imaginary,(L/N)**3);
  return {N,L,dt,mass,real,imaginary,time:0,absorbing:false,order:2,model:{id:'free'}};
}

const distance = (a,b) => Math.sqrt(a.real.reduce((s,x,i) =>
  s + (x-b.real[i])**2 + (a.imaginary[i]-b.imaginary[i])**2,0));

// Small, dense, independent Hamiltonian. Build the periodic kinetic
// matrix by cosine sums, then directly sum the exponential's Taylor
// series over short intervals. No FFT, splitting or Chebyshev recurrence.
function denseReference({N,L,mass,real,imaginary},time) {
  const grid = Array.from({length:N**3},(_,i)=>[i%N,Math.floor(i/N)%N,Math.floor(i/N**2)]);
  const H = grid.map((a,i)=>grid.map((b,j)=>{
    const [x,y,z]=a.map(q=>(q+0.5-N/2)*L/N);
    let v=i===j ? x*y/7 - z/3 + 0.25 : 0;
    for (let axis=0;axis<3;axis++) {
      if (a.some((u,d)=>axis!==d && u!==b[d])) continue;
      for (let k=-N/2;k<N/2;k++) {
        const phase = (a[axis]-b[axis])*2*Math.PI*k/N;
        v+=(2*Math.PI*k/L)**2*Math.cos(phase)/(2*mass*N);
      }
    }
    return v;
  }));
  const apply = (vector,factor) => Float64Array.from(H, row=>
    factor*row.reduce((sum,value,j)=>sum+value*vector[j],0));
  real=real.slice();
  imaginary=imaginary.slice();
  for (let i=0;i<16;i++) {
    let re=real.slice(), im=imaginary.slice();
    for (let k=1;k<=20;k++) {
      [re,im]=[apply(im,time/(16*k)),apply(re,-time/(16*k))];
      for (let j=0;j<real.length;j++) {
        real[j]+=re[j];
        imaginary[j]+=im[j];
      }
    }
  }
  return {real,imaginary};
}

describe('full Hamiltonian propagation over long intervals',()=>{
  it.each([2,4])('checks order %i against all complex cells of the dense exponential',order=>{
    const s={...state(),order,model:{id:'custom',source:'x*y/7 - z/3 + 0.25'}};
    const before=s.real.slice(), progress=[];
    const result=longRun(s,{runSteps:32},p=>progress.push(p.progress));
    const last=result.records.at(-1);
    expect(result.reference).toBe('chebyshev');
    expect(result.polynomial.degree).toBe(26);
    expect(result.records).toHaveLength(16);
    expect(result.records[0].time).toBe(1/32);
    expect(last.time).toBe(0.5);
    expect(progress.at(-1)).toBe(1);
    expect(progress.every((p,i)=>i===0||p>=progress[i-1])).toBe(true);
    expect(distance(result,denseReference(s,result.time))).toBeLessThan(2e-13);
    expect(result.diagnostics.reference.energyDrift).toBeLessThan(1e-12);
    expect(result.recovery).toBeLessThan(1e-12);
    expect(last.splitError/last.fineError).toBeCloseTo(2**order,1);
    expect(s.real).toEqual(before);
    const report=accuracyReport(s,'longRun',{runSteps:32},result);
    expect(report.result.waveFnv1a).toBeTruthy();
    expect(report.result.records).toEqual(result.records);
    expect(report.result.real).toBeUndefined();
  });

  it('retains the highest wave number and a non-zero offset after 8192 steps',()=>{
    const s={...state(),time:7,model:{id:'constant',params:{offset:-9}}};
    s.real.forEach((_,i)=>{ s.real[i]=(-1)**i/8; s.imaginary[i]=0; });
    const result=longRun(s,{runSteps:8192});
    const E=-9+Math.PI**2/(2*s.mass), phase=E*128;
    expect(result.reference).toBe('fourier');
    expect(result.time).toBe(135);
    expect(result.real[0]).toBeCloseTo(Math.cos(phase)/8,12);
    expect(result.imaginary[0]).toBeCloseTo(-Math.sin(phase)/8,12);
    expect(result.records.at(-1).fineError).toBeLessThan(1e-10);
    expect(result.initial.highK).toBeCloseTo(1,12);
    expect(result.unstable).toBe(false);
  });

  it('distinguishes oscillator phase error from discretisation and round-trip errors',()=>{
    const s={...state(8),wave:'|0, 0, 0⟩',dt:0.08,model:{id:'harmonic'}};
    prepareOscillator(s.real,s.imaginary,createCoordinateArray(s.N,s.L),s.mass,s.model,[0,0,0]);
    const result=longRun(s,{runSteps:128});
    const last=result.records.at(-1);
    expect(result.continuumEnergy).toBe(1.5);
    expect(result.polynomial.pieces).toBeGreaterThan(1);
    expect(result.recovery).toBeLessThan(1e-11);
    expect(result.diagnostics.reference.probabilityDrift).toBeLessThan(1e-12);
    expect(last.splitError).toBeGreaterThan(0.001);
    expect(last.continuumGap).toBeGreaterThan(0.01);
    expect(last.alignedError).toBeLessThan(last.fineError);
    const halves=longRun(s,{runSteps:128,unsplit:false});
    expect(halves.selected).toBe('fine');
    expect(distance(result,halves)*(s.L/s.N)**1.5).toBeCloseTo(last.fineError,12);
    s.real[0]+=0.01;
    expect(longRun(s,{runSteps:16}).continuumEnergy).toBeNull();
  });

  it('uses the discrete compact energy rather than a periodic release for hard apertures',()=>{
    const s={...state(8),model:{id:'doubleSlit',hardWall:true,centre:[0,0,0],
      params:{axis:'x',width:1,height:30,gap:1,slitWidth:1,openings:'closed'}}};
    for(let i=0;i<s.real.length;i++){
      s.real[i]=i%8<3 ? [3,8,8].reduce((v,m,d)=>
        v*Math.sin(Math.PI*(Math.floor(i/(8**d))%8+0.5)/m),1) : 0;
      s.imaginary[i]=0;
    }
    const E=[3,8,8].reduce((sum,m)=>{
      const d=4*Math.sin(Math.PI/(2*m))**2;
      return sum+d/(1-d/12)/(2*s.mass*0.5**2);
    },0);
    const r=longRun(s,{runSteps:32});
    expect(r.reference).toBe('chebyshev');
    expect(r.initial.energy).toBeCloseTo(E,12);
    expect(r.diagnostics.reference.last.beyond).toBe(0);
    expect(r.real[0]).toBeCloseTo(s.real[0]*Math.cos(E*r.time),12);
    expect(r.imaginary[0]).toBeCloseTo(-s.real[0]*Math.sin(E*r.time),12);
    s.model.params.openings='both';
    const open=longRun(s,{runSteps:32});
    expect(open.diagnostics.reference.last.beyond).toBeGreaterThan(0);
    expect(open.diagnostics.reference.energyDrift).toBeLessThan(1e-11);
    expect(open.records.at(-1).fineError).toBeLessThan(open.records.at(-1).splitError);
  });

  it('recovers an arbitrary Dirichlet wave at a full cubic revival',()=>{
    const s={...state(),model:{id:'free',hardWall:true}};
    s.dt=4*s.mass*s.L**2/Math.PI/128;
    const r=longRun(s,{runSteps:128});
    expect(r.reference).toBe('sine');
    expect(distance(r,s)).toBeLessThan(1e-12);
    expect(r.records.at(-1).fineError).toBeLessThan(1e-12);
    expect(r.recovery).toBeLessThan(1e-12);
  });

  it('detects a drive hidden from equal steps, with no static claims for a driven field',()=>{
    const s={...state(),time:1,model:{id:'custom',source:'cos(512*pi*t)'}};
    const result=longRun(s,{runSteps:32});
    expect(result.dynamic).toBe(true);
    expect(result.suspect).toBe(true);
    expect(result.records.at(-1).gap).toBeLessThan(1e-12);
    expect(result.records.at(-1).uneven).toBeGreaterThan(0.1);
    expect(result.diagnostics.fine.energyDrift).toBeNull();
    expect(result.reference).toBeNull();
    expect(result.recovery).toBeLessThan(1e-12);
    expect(result.probe.invalid).toBe(0);
  });

  it('validates decay rather than reversibility with an absorbing layer',()=>{
    const s={...state(),absorbing:true,absorbFrac:0.3,absorbStrength:12,order:4};
    const result=longRun(s,{runSteps:128});
    expect(result.order).toBe(2);
    expect(result.recovery).toBeNull();
    expect(result.reference).toBeNull();
    expect(result.diagnostics.fine.last.probability).toBeLessThan(0.5);
    expect(result.diagnostics.fine.probabilityDrift).toBeNull();
    expect(result.diagnostics.fine.probabilityGain).toBe(0);
    expect(result.diagnostics.fine.energyDrift).toBeNull();
    expect(result.unstable).toBe(false);
  });

  it('rejects unbounded work and invalid starting conditions',()=>{
    expect(()=>longRun(state(),{runSteps:16384})).toThrow(/8192/);
    expect(()=>longRun({...state(),time:1e20})).toThrow(/time/);
    expect(longRun({...state(),time:MAX_TIME-0.25},{runSteps:16}).time).toBe(MAX_TIME);
    expect(()=>longRun({...state(),time:MAX_TIME-0.25},{runSteps:32})).toThrow(/notebook range/);
    expect(()=>longRun({...state(),dt:1e5,model:{id:'harmonic'}})).toThrow(/too many/);
    expect(()=>chebyshev(state(),{dynamic:true},1,16)).toThrow(/static/);
    const s=state();
    s.real.fill(0);
    s.imaginary.fill(0);
    expect(()=>longRun(s)).toThrow(/non-zero/);
  });
});
