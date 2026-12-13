// npm run engine:build && node scripts/check-slit-transfer.mjs
// the full and separated grids share a line solver. check-walls.py uses sine modes.
import { readFileSync } from 'node:fs';
import { instantiateEngine } from '../src/engine/wasm.js';
import { installEngine } from '../src/engine/periodic.js';
import { runGrid, apertures } from '../src/lab/refine/model.js';
import { measureSlits, slitExperiment } from '../src/physics/slits.js';
import { confineIncident } from '../src/physics/walls.js';
import { createEvolution, injectGaussian } from '../src/physics/evolution.js';
import { calculateNorm, createCoordinateArray } from '../src/physics/quantum.js';

const wasm = await instantiateEngine(readFileSync(new URL('../src/engine/qm3d.wasm',import.meta.url)));
installEngine(wasm);
const { N,L,mass,dtScale,packet,steps,absorbFrac,absorbStrength } = slitExperiment;
const coord = createCoordinateArray(N,L);
const dt = dtScale*(L/N)**2;
for (const openings of apertures) {
  const model = { id:'doubleSlit', hardWall:true, centre:[0,0,0],
    params:{ axis:'x', width:1, gap:2, slitWidth:1, height:30, openings } };
  const field = createEvolution(coord,L,{dt,mass,model,width:absorbFrac,strength:absorbStrength});
  const real = new Float64Array(N**3), imag = real.slice();
  injectGaussian(real,imag,coord,L,packet);
  confineIncident(real,imag,coord,L,model);
  let t = 0;
  for(let i=0;i<steps;i++) t=field.step(real,imag,t);
  const {beyond,inside,screen,values} = measureSlits(real,imag,coord,model);
  const probability = calculateNorm(real,imag,(L/N)**3);
  const ref = runGrid(wasm,{n:N,openings});
  const errors = {
    probability:Math.abs(ref.probability-probability),
    beyond:Math.abs(ref.beyond-beyond),
    profile:Math.max(...ref.screen.map((p,j)=>Math.abs(p-values[j]))),
  };
  console.log({openings,t,beyond,probability,errors});
  if (t !== 1.75 || screen !== 3.625 || inside !== 0 || (openings === 'closed' && beyond !== 0) ||
      !Object.values(errors).every(x=>x<1e-12)) throw new Error('slit transfer outside tolerance');
}

// check-walls.py reproduces these probabilities by diagonalising each segment
const cases = JSON.parse(readFileSync(new URL('./slit-reference.json', import.meta.url), 'utf8'));
for (const { n, steps, half, compact } of cases) {
  const result = runGrid(wasm, { n, half, openings:'both' });
  console.log({ n, steps, beyond:result.beyond, expected:compact });
  const tolerance = n === 256 ? 1e-10 : 1e-11;
  if (result.steps !== steps || result.solid !== 0 || !(Math.abs(result.beyond - compact) < tolerance)) {
    throw new Error('slit refinement disagrees with independent sine diagonalisation');
  }
}
