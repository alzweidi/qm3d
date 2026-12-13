// node scripts/check-long-run.mjs [--quick] [--wasm]
// Both backends compare against the same independent JS polynomial path.
import { readFileSync } from 'node:fs';
import { instantiateEngine } from '../src/engine/wasm.js';
import { installEngine,periodicBackend } from '../src/engine/periodic.js';
import { prepareOscillator } from '../src/physics/oscillator.js';
import { createCoordinateArray } from '../src/physics/quantum.js';
import { longRun } from '../src/lab/numerics/longRun.js';
import { accuracyReport } from '../src/lab/numerics/report.js';

const flags = process.argv.slice(2);
if (flags.some(arg => !['--quick','--wasm'].includes(arg))) throw new Error('use --quick or --wasm');
if (flags.includes('--wasm')) {
  const path = new URL('../src/engine/qm3d.wasm',import.meta.url);
  installEngine(await instantiateEngine(readFileSync(path)));
}
const quick = flags.includes('--quick');
const settings = { runSteps:quick ? 2048 : 8192, unsplit:true };
const N=32, L=quick ? 12 : 14, mass=1, dt=0.08*(L/N)**2, model={id:'harmonic'};
const real = new Float64Array(N**3), imaginary = real.slice();
prepareOscillator(real,imaginary,createCoordinateArray(N,L),mass,model,[0,0,0]);

const reports = [];
for (const order of [2,4]) {
  const snapshot = {N,L,mass,dt,model,time:0,absorbing:false,order,real,imaginary,wave:'|0, 0, 0⟩'};
  const result = longRun(snapshot,settings);
  const check = result.diagnostics.reference;
  const last = result.records.at(-1);
  console.error(periodicBackend(N),{ order, time:last.time, splitError:last.splitError, fineError:last.fineError,
    continuumGap:last.continuumGap, recovery:result.recovery,
    probabilityDrift:check.probabilityDrift, energyDrift:check.energyDrift });
  // Regression gates for these two preparations, including an independent
  // forward phase check. Neither reversibility nor norm alone suffices.
  if (result.unstable || result.depleted || !(result.recovery < 1e-9 &&
      check.probabilityDrift < 1e-9 && check.energyDrift < 1e-9 &&
      last.continuumGap < 1e-6 && Math.abs(last.splitError/last.fineError/2**order-1) < 0.05)) {
    throw new Error('long-run regression outside tolerance');
  }
  reports.push(accuracyReport(snapshot,'longRun',settings,result));
}
console.log(JSON.stringify({backend:periodicBackend(N),reports},null,2));
