// npm run engine:build && node scripts/check-chain.mjs
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { instantiateEngine } from '../src/engine/wasm.js';
import { defaults, limit, solveChain } from '../src/lab/many/chain.js';

const wasm = await instantiateEngine(readFileSync(new URL('../src/engine/qm3d.wasm', import.meta.url)));
const cases = [
  { sites: 3, particles: 3, initial: 4, adjacent: 0.75, tilt: 0.45, interaction: -1.2 },
  // a narrow gap exposes even a small admixture of the odd state
  { sites: 2, particles: 8, initial: limit, hopping: 1.1, initialU: -4 },
  { sites: 5, particles: 6, initial: limit, interaction: 2.3, tilt: 1.25, duration: 24 },
];

for (const settings of cases) {
  const record = solveChain(wasm, { ...defaults, ...settings });
  console.log('checking chain', record.settings);
  execFileSync('python3', ['src/lab/many/check.py', '-'], {
    input: JSON.stringify(record),
    stdio: ['pipe', 'inherit', 'inherit'],
  });
}
