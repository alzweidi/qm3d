// run after npm run engine:build. --native also checks the release binary.
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { instantiateEngine } from '../src/engine/wasm.js';
import { installEngine } from '../src/engine/periodic.js';
import { samplePotential, injectPacket, oscillatorInitial, seedInitial } from '../src/engine/fields.js';
import { buildPotential, potentialModels } from '../src/physics/potentials.js';
import { createCoordinateArray } from '../src/physics/quantum.js';
import { createEvolution, injectGaussian } from '../src/physics/evolution.js';
import { compilePotential } from '../src/physics/expression.js';
import { prepareOscillator } from '../src/physics/oscillator.js';
import { seedWave } from '../src/initialStates.js';

const wasm = await instantiateEngine(readFileSync('src/engine/qm3d.wasm'));
const centre = [0.1, -0.35, 0.5], mass = 1.25, length = 12;
const rows = [];
function median(values) {
  return values.sort((a,b) => a-b)[Math.floor(values.length/2)];
}
function error(a, b) {
  let max = 0;
  for (let i=0; i<a.length; i++) max = Math.max(max, Math.abs(a[i]-b[i]));
  if (!(max <= 1e-10)) throw new Error('parity failed, maximum absolute difference ' + max);
  return max;
}
function benchmark(task, n, run) {
  const times = [[], []], buffers = [0,1].map(() => [new Float64Array(n**3), new Float64Array(n**3)]);
  for (let round=-4; round<11; round++) {
    for (const index of round % 2 ? [1,0] : [0,1]) {
      installEngine(index ? wasm : null);
      const begin = performance.now();
      const result = run(index, ...buffers[index]);
      const elapsed = performance.now()-begin;
      if (index && !result) throw new Error(task + ' did not run in rust');
      if (round>=0) times[index].push(elapsed);
    }
  }
  const [js, rust] = times.map(median);
  const max = Math.max(error(buffers[0][0],buffers[1][0]),error(buffers[0][1],buffers[1][1]));
  rows.push({ task, n, 'js ms':js.toFixed(4), 'wasm ms':rust.toFixed(4), 'js / wasm':(js/rust).toFixed(2), 'max error':max.toExponential(2) });
}

const source = '0.5*(x^2 + y^2 + z^2) + sin(10*t)*x';
for (const n of [32,64]) {
  const coord = createCoordinateArray(n,length);
  for (const { id } of potentialModels) {
    const model = { id, centre };
    benchmark(id,n,(rust,out) => rust ? samplePotential(out,coord,model,mass) : buildPotential(out,coord,id,{},mass,centre));
  }
  const f = compilePotential(source);
  benchmark('custom',n,(rust,out)=>{
    if (rust) return samplePotential(out,coord,{ id:'custom',source },mass,0.27);
    let i = 0;
    for (const z of coord) for (const y of coord) for (const x of coord) {
      const v = f(x,y,z,0.27);
      if (!Number.isFinite(v) || Math.abs(v) > 1e6) throw new Error('invalid potential');
      out[i++] = v;
    }
  });
  for (const kind of ['trefoil','linked','vortex','orbital','collision','gaussian']) {
    benchmark('seed ' + kind,n,(rust,a,b) => (rust ? seedInitial : seedWave)(kind,a,b,coord,length));
  }
  benchmark('oscillator',n,(rust,a,b) => (rust ? oscillatorInitial : prepareOscillator)(a,b,coord,mass,{id:'harmonic',centre},[2,4,1]));
  const packet = { centre, widths:[0.7,1,1.2], k:[2,3,1], amplitude:1, phase:0.5 };
  benchmark('packet',n,(rust,a,b) => (rust ? injectPacket : injectGaussian)(a,b,coord,length,packet));
}
console.table(rows);

if (process.argv.includes('--native')) {
  const exe = process.platform==='win32' ? 'qm3d-cli.exe' : 'qm3d-cli';
  const binary = join(process.env.CARGO_TARGET_DIR || 'engine/target','release',exe);
  const n = 16, steps = 10, dt = 0.003;
  const coord = createCoordinateArray(n,length);
  const jobs = [...potentialModels.map(({id}) => ({id,centre})),{id:'custom',source},{id:'free',hardWall:true},
    {id:'doubleSlit',hardWall:true,params:{axis:'x',width:1}}].map(model => ({
    n, length, steps, mass, dt, model, timing:true,
    ...(model.hardWall && model.id==='doubleSlit' ? {incident:true} : {}),
  }));
  const cases = Array.from({ length:8 },(_,i)=>jobs.map(j=>({...j,includeWave:i===7}))).flat();
  const results = JSON.parse(execFileSync(binary,{input:JSON.stringify(cases),encoding:'utf8',maxBuffer:64*1024**2}));
  const { confineIncident } = await import('../src/physics/walls.js');
  installEngine(null);
  console.table(jobs.map((job,i)=>{
    const { model } = job;
    const times=[], a=new Float64Array(n**3), b=new Float64Array(n**3);
    for (let k=0; k<8; k++) {
      seedWave('gaussian',a,b,coord,length);
      if (job.incident) confineIncident(a,b,coord,length,{...model,centre:[0,0,0]});
      const solver = createEvolution(coord,length,job);
      // trigger lazy setup on scratch arrays outside the measured interval
      solver.step(a.slice(),b.slice(),0);
      const begin = performance.now();
      let t=0;
      for (let s=0; s<steps; s++) t=solver.step(a,b,t);
      if (k>=2) times.push(performance.now()-begin);
    }
    const runs=results.filter((_,j)=>j%jobs.length===i).slice(2);
    const wave=runs.at(-1).wave;
    const max=Math.max(error(a,wave.real),error(b,wave.imaginary));
    const js=median(times), native=median(runs.map(r=>r.timing.advanceMs));
    return {task:model.id+(model.hardWall?' hard':''), n, steps, 'js ms':js.toFixed(4),
      'native ms':native.toFixed(4),'js / native':(js/native).toFixed(2),'max error':max.toExponential(2)};
  }));
}
