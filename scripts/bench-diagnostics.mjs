// compare the independent implementations directly, including transfers.
// the browser keeps short runs and y/z slit probes in JS when copies dominate.
import { execFileSync } from 'node:child_process';
import { cargo } from './cargo.mjs';
import { readFileSync } from 'node:fs';
import { instantiateEngine } from '../src/engine/wasm.js';
import { installEngine } from '../src/engine/periodic.js';
import { current, fireBatch, slitMeasure } from '../src/engine/diagnostics.js';
import { createObservables } from '../src/physics/observables.js';
import { measureSlits } from '../src/physics/slits.js';
import { createSpectralCurrent } from '../src/rendering/spectralCurrent.js';
import { diffraction, positionScreen, emptyRun, fire } from '../src/lab/detector/model.js';
import { hardEvolution } from '../src/physics/walls.js';
import { createCoordinateArray } from '../src/physics/quantum.js';
import { pulse, project } from '../src/lab/spin/pulse.js';
import { precess, splitBeam, fluxLoop, spinPair } from '../src/lab/spin/models.js';

const wasm = await instantiateEngine(readFileSync('src/engine/qm3d.wasm'));

const rows = [];
const error = (a,b) => Math.abs(a-b)/Math.max(1,Math.abs(a));
function difference(a,b) {
  if (typeof a === 'number') return error(a,b);
  if (ArrayBuffer.isView(a)) {
    if (a.length !== b.length) return Infinity;
    let max = 0;
    for (let i=0;i<a.length;i++) max = Math.max(max,error(a[i],b[i]));
    return max;
  }
  if (a && typeof a === 'object') {
    return Math.max(0,...Object.keys(a).map(key=>difference(a[key],b[key])));
  }
  return a === b ? 0 : Infinity;
}

function compare(task, grid, kernels, run, repetitions = 1) {
  const timings = [[], []];
  const entries = Object.entries(typeof kernels === 'string' ? { [kernels]:1 } : kernels);
  const counts = new Array(entries.length);
  const checked = { ...wasm };
  let verifying = false;
  entries.forEach(([key],index)=>{
    if (typeof wasm[key] !== 'function') throw new Error('missing wasm export '+key);
    checked[key] = (...args)=>{
      if (verifying && key === 'probability_current') {
        // an unwritten component must fail even when the last call used the same input
        const size = grid**3;
        new Float64Array(wasm.memory.buffer,args[3]+16*size,3*size).fill(NaN);
      }
      const status = wasm[key](...args);
      if (status !== 0) throw new Error(`${key} failed in ${task} (${status})`);
      counts[index]++;
      return status;
    };
  });
  function sample(engine, runs) {
    installEngine(engine);
    counts.fill(0);
    let value;
    const start = performance.now();
    for (let i = 0; i < runs; i++) value = run(engine,verifying);
    const ms = (performance.now()-start)/runs;
    if (engine) entries.forEach(([key,expected],i)=>{
      if (counts[i] !== expected*runs) throw new Error(`unexpected ${key} call count in ${task}: ${counts[i]}`);
    });
    return { ms,value };
  }
  for (let round = -4; round < 11; round++) {
    for (const index of round % 2 ? [1,0] : [0,1]) {
      const { ms } = sample(index ? checked : null,repetitions);
      if (round >= 0) timings[index].push(ms);
    }
  }
  const [js, rust] = timings.map(list => list.sort((a,b)=>a-b)[5]);
  verifying = true;
  const expected = structuredClone(sample(null,1).value);
  const actual = sample(checked,1).value;
  installEngine(null);
  const max = difference(expected,actual);
  if (!(max <= 5e-12)) throw new Error(task+' parity failed, max scaled error '+max);
  rows.push({
    task, grid, 'js ms':js.toFixed(4), 'wasm ms':rust.toFixed(4),
    'js / wasm':(js/rust).toFixed(2), 'max scaled error':max.toExponential(2),
  });
}

for (const n of [32,64]) {
  const size = n**3, L = 12;
  const real = Float64Array.from({ length:size }, (_,i) => Math.sin(i*0.345));
  const imaginary = real.map((_,i)=>Math.cos(i*0.712));
  const potential = real.map((_,i)=>Math.sin(i*0.413));
  const snapshot = {N:n,L,real,imaginary,time:0,model:{id:'free'},mass:1.2,dt:0.003,order:2};
  const spin = { up:0.5, down:0.5, re:0, im:0.5, pure:true };
  const prepare = steps => pulse(snapshot,{shift:2,steps});
  compare('spin kick',n,'spin_pulse',()=>prepare(0));
  compare('spin kick and drift',n,{spin_pulse:1,evolve:2,spin_layers:1},()=>prepare(1));
  const kicked = prepare(0);
  compare('spin projection',n,'spin_project',()=>project(kicked,spin,1,1));
  const measure = createObservables(n,L);
  compare('observables',n,'observables',()=>measure(real, imaginary, potential, 1.7));
  const js = createSpectralCurrent(n,L);
  const buffers = Array.from({ length:2 },()=>Array.from({ length:3 },()=>new Float32Array(size)));
  function outputs(engine, verify) {
    const result = buffers[engine ? 1 : 0];
    if (verify) for (const field of result) field.fill(NaN);
    return result;
  }
  compare('current',n,'probability_current',(engine,verify)=>{
    const components = outputs(engine,verify);
    const [jx,jy,jz] = components;
    if (engine) {
      if (!current(n,L,real,imaginary,jx,jy,jz)) throw new Error('missing rust current');
      return components;
    }
    for (let a=0;a<n;a++) {
      for (let b=0;b<n;b++) {
        js(real,imaginary,a*n*n + b*n,1,jx);
        js(real,imaginary,a*n*n + b,n,jy);
        js(real,imaginary,a*n + b,n*n,jz);
      }
    }
    return components;
  });
  const coord = createCoordinateArray(n,L);
  const slits = { id:'doubleSlit', centre:[0,0,0], params:{axis:'x',width:1,height:1,slitWidth:1,gap:2} };
  for (const model of [{ id:'free' },slits]) {
    const solver = hardEvolution(coord,L,model,1.2,0.01,0,0);
    const mask = solver.sample();
    const a = real.map((x,i)=>mask[i]?0:x), b = imaginary.map((x,i)=>mask[i]?0:x);
    compare(model.id+' current',n,'probability_current',(engine,verify)=>{
      const components = outputs(engine,verify);
      solver.current(a,b,...components);
      return components;
    });
  }
  for (const axis of 'xyz') {
    const model = { id:'doubleSlit', params:{axis} };
    compare('slit probe '+axis,n,'slit_measure',engine=>{
      const {beyond,inside,screen,values} = (engine?slitMeasure:measureSlits)(real,imaginary,coord,model);
      return {beyond,inside,screen,values};
    },10);
    compare('position '+axis,n,'screen_position',()=>positionScreen({N:n,L,real,imaginary},{resolution:n,axis,slice:null}),10);
  }
}
for (const resolution of [32,128,256]) {
  const inputs = {resolution, separation:4, phase:0.3, paths:'both', distinguishability:0.3, decoherence:0.1};
  compare('diffraction',resolution,'screen_diffraction',()=>diffraction(inputs),10);
  const detector = diffraction(inputs), run = emptyRun(detector,1452);
  for (const shots of [100,10000,100000]) {
    compare('hits '+shots,resolution,'screen_fire',engine=>(engine?fireBatch:fire)(detector,run,0.81,shots));
  }
}
console.table(rows);

if (process.argv.includes('--native')) {
  const output = execFileSync(cargo,[
    'run','--quiet','--release','--locked','--manifest-path','engine/Cargo.toml','--example','bench_diagnostics',
  ],{encoding:'utf8'});
  const models = {
    precession(t) {
      const s = precess({theta:1.2,phi:-0.42,tilt:0.7,omega:4.2,t});
      return s.vector[0]+s.vector[1]+s.vector[2]+s.up[0]+s.down[1];
    },
    beam(t) {
      const b = splitBeam({theta:1.3,force:3,duration:0.7,mass:1.1,sigma:0.75,t});
      const [x,y] = b.density(0.32);
      return x+y+b.centre+b.width;
    },
    loop(t) {
      const r = fluxLoop({flux:t,radius:1.4,mode:2,offset:0.45});
      return r.bright+r.energy+r.momentum+r.phase+r.potential;
    },
    pair(t) {
      const p = spinPair({theta:0.73,phi:0.15,visibility:0.9,rate:0.7,t,alpha:0.36,beta:0.52});
      return p.correlation+p.purity+p.concurrence+p.outcomes[0]+p.matrix[0][3][1];
    },
  };
  console.table(output.trim().split('\n').map(line=>{
    const [name,nativeMs,nativeSum] = line.split(',');
    const run = models[name], timings = [];
    let sum;
    for (let round=-4;round<11;round++) {
      sum=0;
      const start=performance.now();
      for (let i=0;i<16384;i++) sum+=run(i/16384);
      if (round>=0) timings.push(performance.now()-start);
    }
    const ms=timings.sort((a,b)=>a-b)[5];
    const delta=error(sum,Number(nativeSum));
    if (!(delta<1e-12)) throw new Error(name+' scalar checksum mismatch');
    return {
      name, samples:16384, 'js ms':ms.toFixed(3), 'native ms':Number(nativeMs).toFixed(3),
      'js / native':(ms/nativeMs).toFixed(2), 'scaled checksum error':delta.toExponential(2),
    };
  }));
}
