import { readFileSync } from 'node:fs';
import { afterEach, describe, expect, it } from 'vitest';
import { instantiateEngine } from '../../src/engine/wasm.js';
import { installEngine, periodicBackend, periodicStep } from '../../src/engine/periodic.js';
import { comparison, report, runGrid } from '../../src/lab/refine/model.js';
import { createEvolution } from '../../src/physics/evolution.js';
import { createCoordinateArray } from '../../src/physics/quantum.js';

const wasm = await instantiateEngine(readFileSync('src/engine/qm3d.wasm'));
afterEach(()=>installEngine(null));

describe('rust / wasm periodic engine',()=>{
  it.each([
    [8, {id:'free'}, 2, 0],
    [16, {id:'custom',source:'(x*y + z^2)*cos(135*t)'}, 2, 0.18],
    [32, {id:'harmonic'}, 4, 0],
    [64, {id:'barrier'}, 2, 0.2],
  ])('agrees on every complex cell with the independent transform on %i³', (n,model,order,width)=>{
    const coord = createCoordinateArray(n,12);
    function run(engine) {
      installEngine(engine);
      const solver = createEvolution(coord,12,{model,mass:1.3,order,width,strength:8,dt:0.003});
      const a=Float64Array.from({length:n**3},(_,i)=>Math.sin(i*0.92));
      const b=Float64Array.from(a,(_,i)=>Math.cos(i*0.31));
      let t=0.125;
      for(let j=0;j<6;j++) t=solver.step(a,b,t);
      return {a,b,t};
    }
    const ref=run(null), actual=run(wasm);
    expect(periodicBackend(n)).toBe('rust / wasm');
    expect(periodicBackend(128)).toBe('rust / wasm');
    expect(periodicBackend(256)).toBe('javascript');
    let diff=0, max=0;
    for(let j=0;j<n**3;j++) {
      const error=Math.hypot(actual.a[j]-ref.a[j],actual.b[j]-ref.b[j]);
      diff+=error**2;
      max=Math.max(max,error);
    }
    expect(Math.sqrt(diff/n**3)).toBeLessThan(1e-13);
    expect(max).toBeLessThan(5e-13);
    expect(actual.t).toBe(ref.t);
  });

  it('rejects invalid dimensions, foreign handles and nonfinite updates without changing the input',()=>{
    installEngine(wasm);
    const a = new Float64Array(8).fill(0.5), b = a.slice(), v = new Float64Array(16).fill(1);
    expect(wasm.periodic(3,0,162)).toBe(-2);
    expect(wasm.periodic(2,0,48)).toBe(-1);
    expect(()=>periodicStep(a,b,v,a,2)).toThrow(/wrong length/);
    v[2]=NaN;
    expect(()=>periodicStep(a,b,v,v,2)).toThrow(/invalid/);
    expect(a.every(x=>x===0.5) && b.every(x=>x===0.5)).toBe(true);
  });

  it('refreshes operators between solvers, across memory growth and after in-place changes',()=>{
    installEngine(wasm);
    for (const n of [4,8,4]) {
      const a=new Float64Array(n**3).fill(1), b=new Float64Array(n**3);
      const v=Float64Array.from({length:2*n**3},(_,i)=>1-i%2);
      const k=v.slice();
      periodicStep(a,b,v,k,n);
      const extra=wasm.alloc(100000);
      v.fill(0);
      for(let i=1;i<v.length;i+=2) v[i]=1;
      periodicStep(a,b,v,k,n);
      wasm.release(extra,100000);
      expect(a.every(x=>x===-1) && b.every(x=>x===0)).toBe(true);
    }
  });
});

describe('hard-slit reference',()=>{
  it('recovers both 64³ and 128³ benchmark probabilities and exports sensitivity',()=>{
    const settings={openings:'both',max:128,verify:true};
    const rows=[64,128].map(n=>({
      ...runGrid(wasm,{openings:'both',n,half:true}),coarse:runGrid(wasm,{openings:'both',n}),
    }));
    expect(rows[0].coarse.beyond).toBeCloseTo(0.2956827917548,12);
    expect(rows[1].coarse.beyond).toBeCloseTo(0.2856709086355,12);
    expect(rows[0].beyond).toBeCloseTo(0.2956998231779,12);
    expect(rows[1].beyond).toBeCloseTo(0.2856757245829,12);
    const json=report(settings,rows);
    expect(json.sensitivity.timeSensitive).toBe(false);
    expect(json.rows[1].dt*json.rows[1].steps).toBe(json.time);
    expect(json.rows[1].screen).toHaveLength(128);
    expect(comparison([])).toBeNull();
    expect(comparison(rows.map(r=>r.coarse)).time).toBeNull();
    expect(comparison([{beyond:.3,coarse:{beyond:.4}},{beyond:.31,coarse:{beyond:.31}}]).timeSensitive).toBe(true);
  },30000);
  it('preserves parity and distinguishes coherent diffraction from a mixture',()=>{
    const run=openings=>runGrid(wasm,{openings,n:64});
    const a=run('positive'), b=run('negative'), both=run('both'), closed=run('closed');
    expect(closed.screen.every(x=>x===0)).toBe(true);
    expect(closed.beyond).toBe(0);
    expect(a.beyond).toBeCloseTo(b.beyond,12);
    expect(a.screen.every((v,i)=>Math.abs(v-b.screen[63-i])<2e-14)).toBe(true);
    expect(both.screen[32]).toBeGreaterThan(1.5*(a.screen[32]+b.screen[32]));
    expect(()=>run('neither')).toThrow(/invalid/);
    expect(()=>runGrid(wasm,{openings:'both',n:100})).toThrow(/invalid/);
  });
});

describe('full 3D dirichlet kernels',()=>{
  it.each([
    [8,'box',0],[16,'x',0],[32,'y',0.2],[16,'z',0],[64,'box',0.15],
  ])('matches the JS reference for a nonseparable %i³ wave with %s boundaries', (n,axis,width)=>{
    const coord=createCoordinateArray(n,16);
    const model= axis==='box' ? {id:'free',hardWall:true} : {
      id:'doubleSlit',hardWall:true,centre:[0,0,0],
      params:{axis,gap:2,slitWidth:2,width:2,height:30,openings:'positive'},
    };
    const solver=createEvolution(coord,16,{model,mass:1.2,width,strength:3,dt:0.05});
    const mask=solver.sample();
    const a=Float64Array.from(mask,(blocked,i)=>blocked ? 0 : Math.sin(2.71*i));
    const b=Float64Array.from(mask,(blocked,i)=>blocked ? 0 : Math.cos(0.35*i));
    const re=a.slice(), im=b.slice();
    for(let i=0;i<3;i++) solver.step(a,b,i*.05);
    installEngine(wasm);
    for(let i=0;i<3;i++) solver.step(re,im,i*.05);
    let max=0, solid=0;
    for (let i=0;i<a.length;i++) {
      max=Math.max(max,Math.hypot(a[i]-re[i],b[i]-im[i]));
      if(mask[i]) solid+=re[i]**2+im[i]**2;
    }
    expect(max).toBeLessThan(1e-12);
    expect(solid).toBe(0);
  },15000);
});
