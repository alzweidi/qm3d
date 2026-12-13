import { readFileSync } from 'node:fs';
import { afterEach, describe, expect, it } from 'vitest';
import { instantiateEngine } from '../../src/engine/wasm.js';
import { installEngine } from '../../src/engine/periodic.js';
import { current, fireBatch, slitMeasure, measure, spinLayers } from '../../src/engine/diagnostics.js';
import { measureSlits, slitScreen } from '../../src/physics/slits.js';
import { createObservables } from '../../src/physics/observables.js';
import { createCoordinateArray } from '../../src/physics/quantum.js';
import { hardEvolution } from '../../src/physics/walls.js';
import { createSpectralCurrent } from '../../src/rendering/spectralCurrent.js';
import { diffraction, emptyRun, fire, positionScreen } from '../../src/lab/detector/model.js';
import { spinPair } from '../../src/lab/spin/models.js';
import { analyse, project, pulse } from '../../src/lab/spin/pulse.js';

const wasm = await instantiateEngine(readFileSync('src/engine/qm3d.wasm'));
afterEach(()=>installEngine(null));

function wave(N) {
  const real = Float64Array.from({ length:N**3 }, (_,i)=>Math.sin(i*0.321)/32);
  const imaginary = real.map((_,i)=>Math.cos(i*0.751)/32);
  return { N, L:12, real, imaginary, time:0, dt:0.005, mass:1.2, order:2, model:{ id:'free' } };
}

function both(run) {
  return [null,wasm].map(engine=>{
    installEngine(engine);
    return run();
  });
}

function close(actual, expected, tolerance = 2e-13) {
  expect(actual.length).toBe(expected.length);
  let max = 0;
  for (let i=0;i<expected.length;i++) {
    max = Math.max(max, Math.abs(actual[i]-expected[i])/Math.max(1, Math.abs(expected[i])));
  }
  expect(max).toBeLessThan(tolerance);
}

describe('rust measurements',()=>{
  it('contains all the kernels used for parity checks',()=>{
    for (const name of ['observables','probability_current','screen_position','screen_diffraction',
      'screen_fire','spin_pulse','spin_project','spin_layers','slit_measure']) expect(wasm[name]).toBeTypeOf('function');
  });

  it.each([4,8,16,32,64])('preserves both wave planes and matches all moments on %i³',n=>{
    const { L, real, imaginary } = wave(n);
    const before = [real.slice(),imaginary.slice()];
    const measure = createObservables(n,L);
    for (const v of [undefined,real.map((_,i)=>Math.sin(i*0.143))]) {
      const [js, rust] = both(()=>measure(real,imaginary,v,1.7));
      for (const key in js) close([js[key]].flat(), [rust[key]].flat());
    }
    expect(real.every((x,i)=>x===before[0][i])).toBe(true);
    expect(imaginary.every((x,i)=>x===before[1][i])).toBe(true);
    expect(measure(real.fill(0),imaginary.fill(0))).toBeNull();
  });

  it.each([4,8,16,32,64])('matches the independent fused spectral derivative at every cell on %i³',n=>{
    const { L, real, imaginary } = wave(n);
    const js = createSpectralCurrent(n,L);
    const fields = () => Array.from({length:3},()=>new Float64Array(n**3));
    const expected = fields(), rust = fields();
    for (let a=0;a<n;a++) {
      for (let b=0;b<n;b++) {
        js(real,imaginary,a*n*n+b*n,1,expected[0]);
        js(real,imaginary,a*n*n+b,n,expected[1]);
        js(real,imaginary,a*n+b,n*n,expected[2]);
      }
    }
    installEngine(wasm);
    expect(current(n,L,real,imaginary,...rust)).toBe(true);
    for (let i=0;i<3;i++) close(rust[i],expected[i],1e-15);
  });

  it('rejects short inputs before they can reuse stale measurement buffers',()=>{
    const {N,L,mass,real,imaginary}=wave(8);
    installEngine(wasm);
    measure(N,L,mass,real,imaginary,real);
    expect(()=>measure(N,L,mass,real,imaginary,real.subarray(1))).toThrow(/potential grid/);
    const branch={real:real.subarray(1),imaginary:imaginary.subarray(1)};
    expect(()=>spinLayers(N,L/N,branch,branch)).toThrow(/spin grid/);
  });

  it.each(['free','doubleSlit'])('keeps %s confined for callers using hardEvolution directly',id=>{
    const {N,L,mass,real,imaginary}=wave(8);
    const solver=hardEvolution(createCoordinateArray(N,L),L,{ id,params:{width:2} },mass,0.01,0,0);
    const mask=solver.sample();
    for (let i=0;i<real.length;i++) if (mask[i]) real[i]=imaginary[i]=0;
    const [js,rust]=both(()=>{
      const x=real.slice(),y=imaginary.slice();
      solver.complexAction(real,imaginary,x,y);
      return {x,y,energy:solver.kinetic(real,imaginary)};
    });
    close(rust.x,js.x);
    close(rust.y,js.y);
    expect(rust.energy).toBeCloseTo(js.energy,12);
    expect(mask.every((v,i)=>!v || (rust.x[i]===0 && rust.y[i]===0))).toBe(true);
  });

  it.each(['free','doubleSlit'])('matches confined face flux for %s',id=>{
    const { N,L,real,imaginary } = wave(16);
    const model = {id,centre:[0,0,0],params:{axis:'y',width:1,slitWidth:1,separation:3}};
    const solver = hardEvolution(createCoordinateArray(N,L),L,model,1.2,0.01,0,0);
    const mask = solver.sample();
    for (let i=0;i<real.length;i++) if (mask[i]) real[i] = imaginary[i] = 0;
    const [js, rust] = both(()=>{
      const out = Array.from({length:3},()=>new Float64Array(N**3));
      expect(solver.current(real,imaginary,...out)).toBe(mask);
      return out;
    });
    for (let i=0;i<3;i++) close(rust[i],js[i],1e-15);
  });
});

describe('rust detector',()=>{
  it.each(['x','y','z'])('bins both slit and Cartesian projections facing %s exactly',axis=>{
    const snapshot=wave(16);
    for (const id of ['free','doubleSlit']) {
      snapshot.model = { id,params:{axis} };
      for (const slice of [null,0,9,15]) {
        const [js,rust]=both(()=>positionScreen(snapshot,{axis,slice,resolution:8}));
        expect(rust).toEqual(js);
      }
    }
  });

  it.each([32,64,128,192,256])('matches finite pixel integrals and seeded hits for %i columns',resolution=>{
    const [js,rust]=both(()=>diffraction({
      paths:'both', resolution, separation:8.5, phase:1.37, distinguishability:0.2, decoherence:0.1,
    }));
    close(rust.probabilities,js.probabilities,1e-16);
    close(rust.cumulative,js.cumulative,2e-15);
    for (const efficiency of [0,0.73,1]) {
      installEngine(null);
      const reference=fire(js,emptyRun(js,41234),efficiency,15000);
      installEngine(wasm);
      const first=fire(rust,emptyRun(rust,41234),efficiency,3000);
      const second=fireBatch(rust,first,efficiency,12000);
      expect(second).toEqual(reference);
      expect(first.trials).toBe(3000);
    }
  });
});

describe('rust spin pulse',()=>{
  it('measures concurrence independently of the sign of a Bell state amplitude',()=>{
    const settings={phi:0,t:0,rate:0,visibility:1,alpha:0,beta:0};
    const state=spinPair({...settings,theta:-Math.PI/4});
    expect(state.concurrence).toBeCloseTo(1,14);
    expect(state.matrix[0][3][0]).toBeCloseTo(-0.5,14);
  });

  it.each([[false,0],[false,3],[true,0],[true,2]])('matches a negative kick, hard walls %s with %i steps',(hardWall,steps)=>{
    const snapshot=wave(16);
    snapshot.model.hardWall=hardWall;
    const spin = { up:0.5,down:0.5,re:0,im:0.5,pure:true };
    const [js,rust]=both(()=>{
      const result=pulse(snapshot,{shift:-2,steps});
      return { ...result, projection:project(result,spin,1,1), analysis:analyse(result,spin,1) };
    });
    for (const branch of ['up','down','projection']) {
      close(rust[branch].real,js[branch].real);
      close(rust[branch].imaginary,js[branch].imaginary);
    }
    for (const key of ['up','down','re','im']) {
      close(rust.cells.map(a=>a[key]),js.cells.map(a=>a[key]));
    }
    close(Object.values(rust.limit), Object.values(js.limit));
    close(rust.analysis.profile.flat(), js.analysis.profile.flat());
    expect(rust.time).toBe(js.time);
    expect(rust.initial).toBeCloseTo(js.initial,13);
  });
});

describe('double slit probe',()=>{
  it('chooses the first cell when the downstream plane lies on the left face',()=>{
    const coord=createCoordinateArray(8,8);
    const model={id:'doubleSlit',centre:[-5.76,0,0],params:{axis:'x'}};
    const {real,imaginary}=wave(8);
    const [js,rust]=both(()=>measureSlits(real,imaginary,coord,model));
    expect(slitScreen(coord,model)).toBe(coord[0]);
    expect(rust.screen).toBe(coord[0]);
    expect(rust).toEqual(js);
  });

  it.each(['x','y','z'])('counts the same wall, downstream volume and profile along %s',axis=>{
    const {N,L,real,imaginary} = wave(32);
    const coord = createCoordinateArray(N,L);
    for (const openings of ['both','positive','negative','closed']) {
      for (const centre of [[0,0,0],[0.5,-0.3,1],[4,4,4]]) {
        const model = {id:'doubleSlit',params:{axis,openings},centre};
        const [reference,rust]=both(()=>measureSlits(real,imaginary,coord,model));
        expect(rust).toEqual(reference);
        const direct = slitMeasure(real,imaginary,coord,model);
        expect(reference).toMatchObject(direct);
      }
    }
  });
});
