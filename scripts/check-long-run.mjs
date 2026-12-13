// node scripts/check-long-run.mjs [--ci | --quick] [--wasm]
// both solvers use the same unsplit Chebyshev reference
import { readFileSync } from 'node:fs';
import { instantiateEngine } from '../src/engine/wasm.js';
import { installEngine,periodicBackend } from '../src/engine/periodic.js';
import { prepareOscillator } from '../src/physics/oscillator.js';
import { createCoordinateArray } from '../src/physics/quantum.js';
import { longRun } from '../src/lab/numerics/longRun.js';
import { accuracyReport } from '../src/lab/numerics/report.js';

const flags = process.argv.slice(2);
if (flags.some(arg => !['--ci','--quick','--wasm'].includes(arg)) ||
    (flags.includes('--ci') && flags.includes('--quick'))) {
  throw new Error('usage: node scripts/check-long-run.mjs [--ci | --quick] [--wasm]');
}
if (flags.includes('--wasm')) {
  const path = new URL('../src/engine/qm3d.wasm',import.meta.url);
  installEngine(await instantiateEngine(readFileSync(path)));
}
const ci = flags.includes('--ci');
const settings = { runSteps:ci ? 256 : flags.includes('--quick') ? 2048 : 8192, unsplit:true };
const N=32, L=settings.runSteps === 8192 ? 14 : 12, mass=1, dt=0.08*(L/N)**2, model={id:'harmonic'};
const real = new Float64Array(N**3), imaginary = real.slice();
prepareOscillator(real,imaginary,createCoordinateArray(N,L),mass,model,[0,0,0]);

const reports = [];
for (const order of [2,4]) {
  const snapshot = {N,L,mass,dt,model,time:0,absorbing:false,order,real,imaginary,wave:'|0, 0, 0⟩'};
  let next = 0;
  const result = longRun(snapshot,settings,({progress,stage}) => {
    if (progress >= next) {
      console.error(`order ${order} · ${Math.round(progress*100)}% · ${stage}`);
      next += 0.125;
    }
  });
  const check = result.diagnostics.reference;
  const last = result.records.at(-1);
  console.error(periodicBackend(N),{ order, time:last.time, splitError:last.splitError, fineError:last.fineError,
    continuumGap:last.continuumGap, recovery:result.recovery,
    probabilityDrift:check.probabilityDrift, energyDrift:check.energyDrift });
  // a wrong phase can survive both the norm and round-trip checks
  const converged = result.records.every(row =>
    Number.isFinite(row.continuumGap) && row.continuumGap < 1e-6 &&
    Math.abs(row.splitError/row.fineError/2**order - 1) < 0.05);
  const conserved = [result.recovery, check.probabilityDrift, check.energyDrift]
    .every(error => Number.isFinite(error) && error < 1e-9);
  if (!converged || !conserved || result.unstable || result.depleted ||
      result.order !== order || result.splitBackend !== (flags.includes('--wasm') ? 'rust / wasm' : 'javascript') ||
      last.step !== settings.runSteps || last.time !== settings.runSteps*dt) {
    throw new Error('long-run regression outside tolerance');
  }
  reports.push(accuracyReport(snapshot,'longRun',settings,result));
}
console.log(JSON.stringify({backend:periodicBackend(N),reports},null,2));
