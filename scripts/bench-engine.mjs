// node scripts/bench-engine.mjs [--ci | --large] [--browser] [--strict] [--json]
// compare the complex wave directly. don't fit a phase or renormalise after propagation.
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { cpus } from 'node:os';
import { join } from 'node:path';
import { instantiateEngine } from '../src/engine/wasm.js';

const flags = new Set(process.argv.slice(2));
const ci = flags.has('--ci');
const large = flags.has('--large');
if (large && (ci || flags.has('--browser'))) throw new Error('use --large alone for the 128³ Node checks');
const grids = ci ? [16,32] : large ? [128] : [32,64];
const repeats = ci ? 3 : large ? 5 : 9;
const fixtures = [
  ['free', { id:'free' }],
  ['harmonic', { id:'harmonic' }],
  ['fourth order', { id:'harmonic' }, { order:4 }],
  ['driven', { id:'custom', source:'0.5*r^2+0.4*x*cos(2*t)' }],
  ['absorber', { id:'barrier' }, { width:0.2, strength:3 }],
  ['hard box', { id:'free', hardWall:true }],
  ['hard slit', { id:'doubleSlit', hardWall:true, centre:[0,0,0],
    params:{ axis:'x', width:1.5, gap:2, slitWidth:1.5, height:30, openings:'both' } }, { incident:true }],
];
const jobs = grids.flatMap(n => fixtures.map(([name, model, extra]) => ({
  name, model, n, length:12, mass:1.2, dt:0.08*(12/n)**2, steps:ci ? 3 : large ? 2 : n === 64 ? 4 : 12,
  time:0.125, order:2, ...extra,
})));

function median(times) {
  return times.toSorted((a,b) => a-b)[Math.floor(times.length/2)];
}

function compare(a, b) {
  if (a.time !== b.time || a.real.length !== b.real.length || a.imaginary.length !== b.imaginary.length) {
    throw new Error('mismatched time or grid');
  }
  let d = 0, norm = 0, other = 0;
  for (let i=0; i<a.real.length; i++) {
    d += (a.real[i]-b.real[i])**2 + (a.imaginary[i]-b.imaginary[i])**2;
    norm += a.real[i]**2 + a.imaginary[i]**2;
    other += b.real[i]**2 + b.imaginary[i]**2;
  }
  const relative = Math.sqrt(d/norm), probability = Math.abs(other/norm - 1);
  if (!(relative < 1e-12 && probability < 1e-12)) throw new Error(`wave error ${relative}, probability error ${probability}`);
  return { relative, probability };
}

// also run this exact workload in Chromium. the timed region includes both wasm transfers.
async function measure({ base, job, repeats, wasm }) {
  const {createCoordinateArray} = await import(base+'physics/quantum.js');
  const {seedWave} = await import(base+'initialStates.js');
  const {confineIncident} = await import(base+'physics/walls.js');
  const {createEvolution} = await import(base+'physics/evolution.js');
  const {installEngine} = await import(base+'engine/periodic.js');
  const {loadEngine} = await import(base+'engine/wasm.js');
  const engine = wasm ?? await loadEngine();
  const { n, length, steps, incident, model } = job;
  const coord = createCoordinateArray(n, length);
  const a = new Float64Array(n**3), b = a.slice();
  installEngine(null);
  seedWave('gaussian', a, b, coord, length);
  if (incident) confineIncident(a, b, coord, length, model);
  let calls = 0;
  const checked = { ...engine, evolve(...args) {
    const status = engine.evolve(...args);
    if (status !== 0) throw new Error(`wasm batch failed (${status})`);
    calls++;
    return status;
  } };
  const results = [null, checked].map(backend => {
    installEngine(backend);
    const solver = createEvolution(coord, length, job);
    const real = a.slice(), imaginary = b.slice(), samples = [];
    return { real, imaginary, samples, run(timed) {
      installEngine(backend);
      real.set(a);
      imaginary.set(b);
      const start = performance.now();
      this.time = solver.advance(real, imaginary, job.time, steps);
      const ms = (performance.now() - start)/steps;
      if (timed) samples.push(ms);
    } };
  });
  for (let round=-2; round<repeats; round++) {
    for (const k of round%2 ? [1,0] : [0,1]) results[k].run(round >= 0);
  }
  installEngine(null);
  if (calls !== repeats+2) throw new Error('unexpected JavaScript fallback');
  return results.map(({ samples, time, real, imaginary }) => ({
    samples, time, real:wasm ? real : Array.from(real), imaginary:wasm ? imaginary : Array.from(imaginary),
  }));
}

function native(job) {
  const cli = join(process.env.CARGO_TARGET_DIR || 'engine/target', 'release',
    process.platform === 'win32' ? 'qm3d-cli.exe' : 'qm3d-cli');
  const batch = Array.from({length:repeats+1}, (_,i) => ({...job, timing:true, includeWave:i===repeats}));
  const reports = JSON.parse(execFileSync(cli, {
    input:JSON.stringify(batch), encoding:'utf8', maxBuffer:160*1024**2,
  }));
  const { time, wave } = reports.at(-1);
  return { ...wave, time, samples:reports.slice(1).map(r => r.timing.advanceMs/job.steps) };
}

const rows = [];
let server, browser, page;
try {
  let wasm, base = new URL('../src/',import.meta.url).href;
  if (flags.has('--browser')) {
    const { createServer } = await import('vite');
    const { chromium } = await import('@playwright/test');
    server = await createServer({configFile:false, server:{host:'127.0.0.1',port:0},logLevel:'error'});
    await server.listen();
    browser = await chromium.launch({ channel:'chromium' });
    page = await browser.newPage();
    await page.goto(server.resolvedUrls.local[0]+'qm3d.svg');
    base = '/src/';
  } else {
    wasm = await instantiateEngine(readFileSync('src/engine/qm3d.wasm'));
  }
  for (const { name, ...job } of jobs) {
    const [js, rust] = page ? await page.evaluate(measure, {base,job,repeats})
      : await measure({base,job,repeats,wasm});
    const standalone = native(job);
    const a = compare(js,rust), b = compare(js,standalone);
    const [jsMs,wasmMs,nativeMs] = [js,rust,standalone].map(r=>median(r.samples));
    const row = { name, n:job.n, steps:job.steps, jsMs, wasmMs, nativeMs,
      wasmSpeedup:jsMs/wasmMs, nativeSpeedup:jsMs/nativeMs,
      wasmL2:a.relative, nativeL2:b.relative, probability:Math.max(a.probability,b.probability) };
    rows.push(row);
    if (flags.has('--strict') && Math.min(row.wasmSpeedup,row.nativeSpeedup) < 1) process.exitCode=1;
  }
  const meta = { cpu:cpus()[0].model, runtime:browser?.version() ?? process.version, repeats };
  if (flags.has('--json')) console.log(JSON.stringify({ ...meta, rows }, null, 2));
  else {
    console.log(meta);
    console.table(rows.map(row=>Object.fromEntries(Object.entries(row).map(([key,value])=>
      [key, typeof value === 'number' ? Number(value.toPrecision(4)) : value]))));
  }
} finally {
  await browser?.close();
  await server?.close();
}
