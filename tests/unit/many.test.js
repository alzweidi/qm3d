import { readFile } from 'node:fs/promises';
import { beforeAll, expect, it } from 'vitest';
import { instantiateEngine } from '../../src/engine/wasm.js';
import { basisLabels, defaults, dimension, limit, solveChain } from '../../src/lab/many/chain.js';

let wasm;
beforeAll(async () => {
  wasm = await instantiateEngine(await readFile('src/engine/qm3d.wasm'));
});

it('retains all allowed configurations and rejects malformed settings before the ABI can coerce them', () => {
  for (let n=1; n<=8; n++) for (let m=2; m<=8; m++) {
    const size = dimension(m,n);
    expect(Boolean(wasm.many_count(m,n))).toBe(Boolean(size));
    expect(basisLabels(m,n)).toHaveLength(size);
  }
  for (const change of [{sites:0},{particles:2.75},{sites:8,particles:8},{initial:0.2},{initial:2**32},
    {initial:20},{tilt:Infinity},{interaction:9},{duration:-1},{initial:limit,hopping:0}]) {
    expect(() => solveChain(wasm,{...defaults,...change})).toThrow();
  }
  const result = solveChain(wasm,defaults);
  expect(result.basis).toEqual(basisLabels(defaults.sites, defaults.particles));
  expect(result.stats.states).toBe(20);
});

it('resolves every amplitude of three interacting particles against a labelled-particle calculation', () => {
  // Independent 27-state tensor product. Move one labelled particle at a
  // time, count equal pairs directly and use the exponential power series.
  const settings = {...defaults,sites:3,particles:3,tilt:0.45,hopping:0.6,interaction:-1.2,adjacent:0.75,duration:0.5};
  const { frames,basis } = solveChain(wasm,settings);
  const labels = Array.from({length:27}, (_,k) => [Math.floor(k/9),Math.floor(k/3)%3,k%3]);
  const diagonal = labels.map(([a,b,c]) => settings.interaction*((a===b)+(b===c)+(a===c))
    +settings.adjacent*((Math.abs(a-b)===1)+(Math.abs(b-c)===1)+(Math.abs(a-c)===1))
    +settings.tilt*(a+b+c-3));
  const neighbours = labels.map((r,i) => labels.map((s,j) =>
    Math.abs(r[0]-s[0])+Math.abs(r[1]-s[1])+Math.abs(r[2]-s[2]) === 1 ? j : i).filter(j => j!==i));
  const apply = x => x.map((v,k) => v*diagonal[k]-settings.hopping*neighbours[k].reduce((a,j) => a+x[j],0));
  let re = labels.map((_,k) => Number(k===0)), im = labels.map(() => 0);
  const r = re.slice(), i = im.slice();
  for (let order=1; order<=45; order++) {
    const d = settings.duration/order;
    [re,im] = [apply(im).map(z => d*z), apply(re).map(z => -d*z)];
    for (let k=0; k<27; k++) { r[k]+=re[k]; i[k]+=im[k]; }
  }
  const end = frames.at(-1);
  for (const [k,state] of basis.entries()) {
    const indices = labels.flatMap((positions,j) =>
      state.every((n,site) => positions.filter(x => x===site).length===n) ? [j] : []);
    const project = x => indices.reduce((sum,j) => sum+x[j],0)/Math.sqrt(indices.length);
    expect(end.real[k]).toBeCloseTo(project(r),12);
    expect(end.imaginary[k]).toBeCloseTo(project(i),12);
  }
});

it('reports a bounded, complete record of a 210-state quench in the production wasm engine', () => {
  const settings = {...defaults,sites:5,particles:6,interaction:2.3,tilt:1.25,duration:24,initial:limit};
  const { stats, energies, frames, basis, preparation } = solveChain(wasm,settings);
  expect(basis).toEqual(basisLabels(5,6));
  expect(preparation.kind).toBe('ground');
  expect(preparation.gap).toBeGreaterThan(1e-5);
  expect(stats.states).toBe(210);
  expect(energies).toEqual(energies.slice().sort((a,b) => a-b));
  expect(frames).toHaveLength(513);
  expect(frames[0].fidelity).toBeCloseTo(1,12);
  expect(frames.at(-1).time).toBe(24);
  expect(stats.phasePerSample).toBeGreaterThan(Math.PI/2);
  for (const key of ['orthogonality','maxResidual','normDrift','energyDrift','numberDrift','stateErrorEstimate']) {
    expect(stats[key]).toBeLessThan(1e-10);
  }
  for (const row of frames.at(-1).covariance) {
    expect(row.reduce((sum,x) => sum+x,0)).toBeCloseTo(0,11);
  }
},20000);

it('keeps an untilted ground state reflection-even across a small-gap quench', () => {
  const settings = {...defaults, sites:2, particles:8, initial:limit, hopping:1.1, initialU:-4};
  const {frames,preparation} = solveChain(wasm,settings);
  expect(preparation.gap).toBeGreaterThan(0);
  expect(preparation.gap).toBeLessThan(1e-6);
  for (const frame of frames) {
    expect(frame.mean[0]).toBeCloseTo(4,10);
    for (const part of [frame.real,frame.imaginary]) {
      for (let i=0;i<4;i++) expect(part[i]).toBeCloseTo(part[8-i],10);
    }
  }
  const biased = solveChain(wasm,{...settings,tilt:0.1});
  expect(biased.frames[0].mean[0]).toBeGreaterThan(7.9);
  // A labelled initial occupation must remain asymmetric even at zero tilt.
  const fock = solveChain(wasm,{...settings,initial:0});
  expect(fock.frames[0].mean[0]).toBeCloseTo(8,12);
});
