import { readFileSync } from 'node:fs';
import { afterEach, expect, it, vi } from 'vitest';
import { instantiateEngine } from '../../src/engine/wasm.js';
import { installEngine } from '../../src/engine/periodic.js';
import { createEvolution, injectGaussian } from '../../src/physics/evolution.js';
import { createCoordinateArray } from '../../src/physics/quantum.js';
import { makeComparison } from '../../src/lab/compare/analysis.js';

const wasm = await instantiateEngine(readFileSync('src/engine/qm3d.wasm'));
const coord = createCoordinateArray(8,8);
const wave = () => Float64Array.from({length:512},(_,i) => Math.sin(1.2*i));
afterEach(()=>installEngine(null));

it.each([
  { model:{id:'harmonic'}, order:4 },
  { model:{id:'free',hardWall:true} },
  { model:{id:'custom',source:'sin(x*t)+z*y'}, width:0.2, strength:2 },
  { model:{id:'custom',source:'r^2'} },
])('keeps all substeps inside a single wasm call for $model.id', options => {
  const evolve = vi.fn(wasm.evolve);
  installEngine({ ...wasm, evolve });
  const create = () => createEvolution(coord,8,{ dt:0.01, ...options });
  const solver = create(), a = wave(), b = wave();
  const values = solver.sample(0);
  const time = solver.advance(a,b,0,7);
  expect(evolve).toHaveBeenCalledTimes(1);
  expect(evolve.mock.results[0].value).toBe(0);
  expect(solver.sample(time)).toBe(values);
  installEngine(null);
  const ref = create(), c = wave(), d = wave();
  let end = 0;
  for (let i=0; i<7; i++) end = ref.step(c,d,end);
  expect(time).toBe(end);
  expect(values).toEqualCloseTo(ref.sample(end),12);
  expect(a).toEqualCloseTo(c,12);
  expect(b).toEqualCloseTo(d,12);
});

it('reloads an edited wave even when the arrays and time are unchanged', () => {
  installEngine(wasm);
  const solver = createEvolution(coord,8,{dt:0.02});
  const a = wave(), b = wave();
  const t = solver.advance(a,b,0,2);
  const extra = wasm.alloc(4*64**3);
  a.fill(1);
  b.fill(0);
  solver.step(a,b,t);
  expect(a.every(x=>x===1)).toBe(true);
  expect(b.every(x=>x===0)).toBe(true);
  wasm.release(extra,4*64**3);
  expect(()=>solver.advance(a,b,t,-1)).toThrow(/count/);
  expect(solver.advance(a,b,t,0)).toBe(t);
});

const backends = [{ name:'javascript', engine:null }, { name:'wasm', engine:wasm }];
it.each(backends)('leaves the input and displayed field intact when a $name batch reaches a pole', ({engine}) => {
  installEngine(engine);
  const solver = createEvolution(coord,8,{dt:0.125,model:{id:'custom',source:'1/(0.25-t)'}});
  const a = wave(), b = wave();
  const field = solver.sample(0);
  expect(()=>solver.advance(a,b,0,2)).toThrow(/invalid/);
  expect(a).toEqual(wave());
  expect(b).toEqual(wave());
  expect(field[0]).toBe(4);
  const t = solver.step(a,b,0);
  expect(field[0]).toBe(8);
  const before = a.slice();
  expect(()=>solver.step(a,b,t)).toThrow(/invalid V/);
  expect(a).toEqual(before);
  expect(field[0]).toBe(8);
});

it.each(backends)('keeps both $name comparison waves at the same instant after a rejected step', ({engine}) => {
  installEngine(engine);
  const state = {N:8, L:8, real:wave(), imaginary:wave(), model:{id:'free'}, time:0, dt:0.125};
  const pair = makeComparison(state,{id:'custom',source:'1/(0.25-t)'});
  expect(()=>pair.step(Infinity)).toThrow(/count/);
  expect(()=>pair.step(2)).toThrow(/invalid V/);
  for (const i of [0,1]) {
    expect(pair.state(i).time).toBe(0);
    expect(pair.state(i).real).toEqual(state.real);
    expect(pair.state(i).imaginary).toEqual(state.imaginary);
  }
  pair.step(1);
  expect(pair.state(0).time).toBe(0.125);
  expect(pair.state(1).time).toBe(0.125);
  expect(pair.frame({view:'landscape',axis:'y',depth:0}).right.low).toBe(8);
});

it.each(backends)('rejects an unrepresentable midpoint or later clock increment in $name', ({engine}) => {
  installEngine(engine);
  const a = wave(), b = wave();
  const driven = createEvolution(coord,8,{dt:1,model:{id:'custom',source:'sin(t)'}});
  expect(()=>driven.step(a,b,2**52)).toThrow(/representable/);
  const free = createEvolution(coord,8,{dt:1});
  expect(()=>free.advance(a,b,2**53-1,2)).toThrow(/representable/);
  expect(a).toEqual(wave());
  expect(b).toEqual(wave());
});

it.each(backends)('checks $name wave planes before publishing either result', ({engine}) => {
  installEngine(engine);
  const solver = createEvolution(coord,8,{dt:0.01});
  const planes = new Float64Array(1024), a = planes.subarray(0,512), b = planes.subarray(512);
  a.set(wave());
  expect(()=>solver.step(a,b.subarray(1),0)).toThrow(/planes/);
  expect(()=>solver.step(a,planes.subarray(256,768),0)).toThrow(/planes/);
  b[1] = NaN;
  expect(()=>solver.step(a,b,0)).toThrow(/non-finite/);
  b[1] = Number.MAX_VALUE;
  expect(()=>solver.step(a,b,0)).toThrow(/non-finite/);
  expect(a).toEqual(wave());
  b.fill(0);
  expect(solver.step(a,b,0)).toBe(0.01);
});

it('rejects unresolved wall grids and overflowing factors at construction', () => {
  const box = {id:'free',hardWall:true};
  const slit = {id:'doubleSlit',params:{width:2},hardWall:true};
  expect(()=>createEvolution(coord,8,{model:box,dt:1e308})).toThrow(/time step/);
  expect(()=>createEvolution(coord,8,{model:slit,dt:1e200})).toThrow(/time step/);
  expect(()=>createEvolution(coord,0,{model:box,dt:1})).toThrow(/positive/);
  expect(()=>createEvolution(coord.slice(1),8,{model:box,dt:1})).toThrow(/power of two/);
  for (const invalid of [{width:NaN},{width:-1},{strength:Infinity},{strength:-1}]) {
    expect(()=>createEvolution(coord,8,{dt:1,...invalid})).toThrow(/absorber/);
  }
});

it('keeps the caller’s coordinates and rejects bad mass or wall overlap', () => {
  installEngine(wasm);
  const custom = coord.map(x=>x+1);
  const solver = createEvolution(custom,8,{model:{id:'custom',source:'x'},dt:0.01});
  const a = wave(), b = wave();
  expect(solver.sample(0)[0]).toBe(-2.5);
  expect(solver.step(a,b,0)).toBe(0.01);
  expect(()=>createEvolution(coord,8,{dt:0.02,mass:0})).toThrow(/mass/);
  const wall = createEvolution(coord,8,{dt:0.02,model:{id:'doubleSlit',params:{axis:'x',width:2},hardWall:true}});
  expect(()=>wall.step(a,b,0)).toThrow(/overlaps/);
});

it('keeps a packet unchanged on destructive interference in wasm', () => {
  installEngine(wasm);
  const a = new Float64Array(512), b = a.slice();
  const packet = {centre:[0,0,0],widths:[1,1,1],k:[0,0,0],amplitude:1,phase:0};
  expect(injectGaussian(a,b,coord,8,packet)).toBe(true);
  const before = a.slice();
  expect(injectGaussian(a,b,coord,8,{...packet,phase:Math.PI})).toBe(false);
  expect(a).toEqual(before);
});

it('keeps the low-level wall propagator usable with precomputed JS operators', async () => {
  const { hardEvolution } = await import('../../src/physics/walls.js');
  installEngine(wasm);
  const solver = hardEvolution(coord,8,{ id:'free', hardWall:true },1,0.125,0,0);
  const a = wave(), b = wave();
  expect(solver.step(a,b,0)).toBe(0.125);
  installEngine(null);
  const c = wave(), d = wave();
  solver.step(c,d,0);
  expect(a).toEqualCloseTo(c,12);
  expect(b).toEqualCloseTo(d,12);
});

it('rejects a time step that cannot advance the clock on either backend', () => {
  for (const engine of [null, wasm]) {
    installEngine(engine);
    const solver = createEvolution(coord,8,{dt:0.125});
    const a = wave(), b = wave();
    expect(()=>solver.step(a,b,1e20)).toThrow(/representable range/);
    expect(a).toEqual(wave());
    expect(b).toEqual(wave());
  }
});

it('uses the same default slit normal and launch taper on both backends', async () => {
  const { confineIncident } = await import('../../src/physics/walls.js');
  const coordinates = createCoordinateArray(16,8);
  const run = engine => {
    installEngine(engine);
    const model = {id:'doubleSlit',hardWall:true};
    const solver = createEvolution(coordinates,8,{dt:0.01,model});
    const a = new Float64Array(16**3).fill(1), b = new Float64Array(a.length);
    confineIncident(a,b,coordinates,8,model);
    solver.step(a,b,0);
    expect(a.every(Number.isFinite) && b.every(Number.isFinite)).toBe(true);
    return [a,b];
  };
  const [a,b] = run(null), [c,d] = run(wasm);
  expect(a).toEqualCloseTo(c,12);
  expect(b).toEqualCloseTo(d,12);
});
