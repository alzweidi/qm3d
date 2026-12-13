// node scripts/bench-methods.mjs [--native] [--json] [16 32 64]
// time the solver calls, including preparation, wasm copies and returned diagnostics.
// native reports setup + solve time inside the cli, excluding json and post-run measurements.
import { execFileSync } from 'node:child_process';
import { cpus } from 'node:os';
import { join } from 'node:path';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { performance } from 'node:perf_hooks';
import { instantiateEngine } from '../src/engine/wasm.js';
import { installEngine } from '../src/engine/periodic.js';
import { solveSpectrum } from '../src/lab/spectrum/solver.js';
import { benchmark as absorber } from '../src/lab/numerics/absorber.js';
import { probePotential } from '../src/lab/numerics/probe.js';
import { chebyshev } from '../src/lab/numerics/chebyshev.js';
import { adaptive, copyWave, difference, resizeWave } from '../src/lab/numerics/accuracy.js';
import { rustAction } from '../src/engine/methods.js';
import { fft3d } from '../src/physics/fft.js';
import { createEvolution } from '../src/physics/evolution.js';
import { createCoordinateArray, createKSpaceArrays, renormalize } from '../src/physics/quantum.js';

const file = process.env.QM3D_WASM || 'src/engine/qm3d.wasm';
const wasm = await instantiateEngine(readFileSync(file));
const native = process.argv.includes('--native');
const json = process.argv.includes('--json');
const grids = process.argv.slice(2).filter(arg=>arg!=='--native' && arg!=='--json').map(Number);
const measurements = [];
const repeats = Number(process.env.QM3D_REPEATS || 5);
assert.ok(Number.isInteger(repeats) && repeats>0);
const cases = [
  ['harmonic',{ id:'harmonic' }],
  ['slits',{ id:'doubleSlit', hardWall:true, params:{ axis:'x', openings:'both', width:2 } }],
  ['box',{ id:'free',hardWall:true }],
  ['drive',{ id:'custom',source:'(x+y)*cos(7*t)' }],
];

function fixture(N,model) {
  const L = 8, mass = 1.25, dt = 0.08/N;
  const coord = createCoordinateArray(N,L);
  const setup = { N,L,mass,dt,model,time:0.25 };
  const mask = model.hardWall && createEvolution(coord,L,setup).sample(0);
  const real = Float64Array.from({length:N**3},(_,j)=>mask?.[j] ? 0 : Math.sin(j*0.7));
  const imaginary = Float64Array.from(real,(_,j)=>mask?.[j] ? 0 : Math.cos(j*0.172));
  renormalize(real,imaginary,(L/N)**3);
  return { ...setup, real, imaginary };
}

function polynomial(snapshot) {
  const solver = createEvolution(createCoordinateArray(snapshot.N,snapshot.L),snapshot.L,snapshot);
  const ref = chebyshev(snapshot,solver,0.02,1);
  const wave = copyWave(snapshot);
  for (let i=0; i<ref.info.pieces; i++) ref.advance(wave);
  return wave;
}

function action(snapshot) {
  const {N,L,mass,model}=snapshot;
  const {real,imaginary}=copyWave(snapshot), output={real,imaginary};
  const solver=createEvolution(createCoordinateArray(N,L),L,snapshot);
  if (model.hardWall) {
    solver.complexAction(snapshot.real,snapshot.imaginary,real,imaginary);
    return output;
  }
  const field=solver.sample(0);
  if (rustAction(snapshot,field,snapshot.real,snapshot.imaginary,real,imaginary)) return output;
  const {kx2}=createKSpaceArrays(N,L);
  const a=new Float64Array(N),b=a.slice();
  fft3d(real,imaginary,N,false,a,b);
  let j=0;
  for (const x of kx2) for (const y of kx2) for (const z of kx2) {
    const k=(x+y+z)/(2*mass);
    real[j]*=k;
    imaginary[j++]*=k;
  }
  fft3d(real,imaginary,N,true,a,b);
  for (j=0;j<field.length;j++) {
    real[j]+=snapshot.real[j]*field[j];
    imaginary[j]+=snapshot.imaginary[j]*field[j];
  }
  return output;
}

function spectrumOptions(name) {
  return { count:name==='slits' ? 2 : 4, tolerance:1e-5, maxIterations:240 };
}

function checkSpectrum(name,{states,converged}) {
  const { count,tolerance } = spectrumOptions(name);
  assert.equal(states.length,count,`wrong number of modes in ${name}`);
  assert.equal(converged,true,`unconverged modes in ${name}`);
  for (const {energy,residual} of states) {
    assert.ok(Number.isFinite(energy),`non-finite energy in ${name}`);
    assert.ok(Number.isFinite(residual) && residual>=0 && residual<=tolerance,
      `invalid residual ${residual} in ${name}`);
  }
}

function compare(a,b,dv) {
  if (a.rows) {
    assert.equal(a.rows.length,b.rows.length);
    assert.equal(a.best.id,b.best.id);
    assert.equal(a.time,b.time);
    const metrics=['backward','forward','ambiguous','surviving','absorbed'];
    const delta=Math.max(...a.rows.map(row=>{
      const other=b.rows.find(candidate=>candidate.id===row.id);
      assert.ok(other);
      return Math.max(...metrics.map(key=>Math.abs(row[key]-other[key])));
    }));
    assert.ok(delta<1e-10,`absorber probability mismatch ${delta}`);
    return delta;
  }
  if (a.sampleTime != null) {
    const { sampleTime, count, invalid, suspect } = a;
    assert.deepEqual({sampleTime,count,invalid,suspect},
      {sampleTime:b.sampleTime,count:b.count,invalid:b.invalid,suspect:b.suspect});
    assert.equal(a.rms===null,b.rms===null);
    const delta=Math.max(Math.abs(a.rms-b.rms),Math.abs(a.peak-b.peak));
    assert.ok(delta<1e-12,`probe phase mismatch ${delta}`);
    return delta;
  }
  if (typeof a==='number') {
    const delta=Math.abs(a-b);
    assert.ok(delta<1e-10,`energy mismatch ${delta}`);
    return delta;
  }
  if (a.states) {
    const delta = Math.max(...a.states.map(({energy},j)=>Math.abs(energy-b.states[j].energy)));
    assert.ok(delta<1e-9,`invalid eigenpairs, ΔE = ${delta}`);
    return delta;
  }
  assert.equal(a.real.length,b.real.length);
  assert.equal(a.imaginary.length,b.imaginary.length);
  const delta = difference(a,b)*Math.sqrt(dv);
  assert.ok(delta<1e-10,`complex wave mismatch ${delta}`);
  return delta;
}

function standalone(snapshot,name,method,reference,js) {
  if (!native || !['adaptive','spectrum','chebyshev'].includes(method)) return;
  const {N:n,L:length,mass,dt,time,model,real,imaginary}=snapshot;
  const job={n,length,mass,time,dt,model,method,timing:true};
  if (method==='spectrum') {
    Object.assign(job,spectrumOptions(name));
  } else {
    job.wave={real:Array.from(real),imaginary:Array.from(imaginary)};
    if (method==='adaptive') Object.assign(job,{steps:4,tolerance:1e-5});
    else job.dt=0.02;
  }
  const cli=join(process.env.CARGO_TARGET_DIR || 'engine/target','release',
    process.platform==='win32' ? 'qm3d-cli.exe' : 'qm3d-cli');
  const batch=Array.from({length:repeats+1},(_,i)=>({...job,includeWave:i===repeats && method!=='spectrum'}));
  const rows=JSON.parse(execFileSync(cli,{input:JSON.stringify(batch),encoding:'utf8',maxBuffer:64*1024**2}));
  assert.equal(rows.length,batch.length);
  if (method==='spectrum') {
    for (const {spectrum:states} of rows) {
      checkSpectrum(name,{states,converged:states.every(mode=>mode.converged===true)});
    }
  }
  const elapsed=rows.slice(1).map(({timing:t})=>t.setupMs+t.advanceMs).sort((a,b)=>a-b)[Math.floor(repeats/2)];
  const {wave,spectrum}=rows.at(-1);
  const result=wave ?? {states:spectrum};
  const delta=compare(reference,result,(length/n)**3);
  return { native_ms:elapsed, native_speedup:js/elapsed, native_delta:delta };
}

function measure(snapshot,name,method,entry,run) {
  const samples = [[],[]], results = [];
  let calls = 0;
  const instrumented = { ...wasm, [entry]:(...args)=>{
    const status = wasm[entry](...args);
    if (status!==0) throw new Error(`${entry} failed in ${name} (${status})`);
    calls++;
    return status;
  }};
  for (let i=-2;i<repeats;i++) {
    for (const backend of i%2 ? [1,0] : [0,1]) {
      installEngine(backend ? instrumented : null);
      calls = 0;
      const start = performance.now();
      results[backend] = run(snapshot);
      const elapsed = performance.now()-start;
      if (backend) assert.ok(calls>0,`${entry} fallback in ${name}, round ${i}`);
      if (method==='spectrum') checkSpectrum(name,results[backend]);
      if (i>=0) samples[backend].push(elapsed);
    }
  }
  installEngine(null);
  const delta = compare(...results,(snapshot.L/(method==='resize' ? 2*snapshot.N : snapshot.N))**3);
  const [js,rust] = samples.map(values=>values.sort((a,b)=>a-b)[Math.floor(repeats/2)]);
  const metric = {probe:'max_phase_delta',absorber:'max_probability_delta',kinetic:'max_dE',spectrum:'max_dE'}[method] ?? 'L2';
  return { grid:snapshot.N, method, name, js_ms:js, wasm_ms:rust,
    speedup:js/rust, [metric]:delta,
    ...standalone(snapshot,name,method,results[0],js) };
}

for (const N of grids.length ? grids : [16,32]) {
  assert.ok(Number.isInteger(N) && N>=8 && N<=64 && !(N&(N-1)));
  const rows=[measure(fixture(N,{id:'free'}),'free','absorber','absorber_trial',absorber)];
  for (const [name,model] of cases) {
    const s=fixture(N,model);
    if (name==='harmonic') rows.push(measure(s,name,'resize','resample',x=>resizeWave(x,N,2*N)));
    if (name!=='drive') rows.push(measure(s,name,'Hψ','apply_hamiltonian',action));
    if (model.hardWall) rows.push(measure(s,name,'kinetic','hamiltonian_energy',x=>{
      const solver=createEvolution(createCoordinateArray(N,x.L),x.L,x);
      return solver.kinetic(x.real,x.imaginary);
    }));
    rows.push(measure(s,name,'adaptive','adaptive_begin',snapshot=>adaptive(snapshot,{steps:4,tolerance:1e-5})));
    if (name==='drive') {
      rows.push(measure(s,name,'probe','probe_field',probePotential));
      continue;
    }
    rows.push(measure(s,name,'chebyshev','chebyshev',polynomial));
    rows.push(measure(s,name,'spectrum','spectrum_begin',snapshot=>solveSpectrum({
      ...snapshot, ...spectrumOptions(name),
    })));
  }
  if (json) measurements.push(...rows);
  else console.table(rows.map(row=>Object.fromEntries(Object.entries(row).map(([key,value])=>[
    key, typeof value==='number' ? Number(value.toPrecision(4)) : value,
  ]))));
}
if (json) {
  const meta = { cpu:cpus()[0].model, runtime:process.version, repeats, native };
  console.log(JSON.stringify({meta,rows:measurements},null,2));
}
