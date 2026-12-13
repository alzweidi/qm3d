import { readFileSync } from 'node:fs';
import { afterEach, expect, it, vi } from 'vitest';
import { instantiateEngine } from '../../src/engine/wasm.js';
import { installEngine } from '../../src/engine/periodic.js';
import { probePotential } from '../../src/lab/numerics/probe.js';

const wasm = await instantiateEngine(readFileSync('src/engine/qm3d.wasm'));
afterEach(()=>installEngine(null));

function state(source) {
  const N=16;
  const real=Float64Array.from({length:N**3},(_,i)=>Math.sin(i*0.32));
  const imaginary=real.map((_,i)=>Math.cos(i*0.13));
  return { N,L:10,time:0.13,dt:0.125,real,imaginary,model:{id:'custom',source} };
}

it.each(['2*x*y+z-t','r+cos(2*t)*x*y*z','sin(64*pi*x/10)','sqrt(x^2-0.01)',
  'sqrt(x^2-1)','1/0','1e7','y*t*z','min(x,y)+max(z,t)'])('replays the same off-grid samples for %s',source=>{
  const s=state(source);
  const expected=probePotential(s);
  const probe=vi.fn(wasm.probe_field);
  installEngine({...wasm,probe_field:probe});
  const actual=probePotential(s);
  expect(probe.mock.results[0].value).toBe(0);
  expect(actual).toMatchObject({sampleTime:expected.sampleTime,count:expected.count,
    invalid:expected.invalid,suspect:expected.suspect});
  expect(actual.peak).toBeCloseTo(expected.peak,12);
  if (expected.rms==null) expect(actual.rms).toBeNull();
  else expect(actual.rms).toBeCloseTo(expected.rms,12);
  expect(probePotential(s)).toEqual(actual);
});

it('keeps zero-density and invalid samples distinct and falls back on unsupported expressions',()=>{
  installEngine(wasm);
  const s=state('x');
  s.real.fill(0);
  s.imaginary.fill(0);
  expect(probePotential(s)).toMatchObject({invalid:0,rms:null,suspect:false});
  expect(probePotential(state('1/0'))).toMatchObject({invalid:15**3,rms:null,suspect:true});
  expect(()=>probePotential(state('x+'))).toThrow();
  expect(wasm.probe_field(4,4,1,0,0,0)).toBeLessThan(0);
});

it('checks the physical samples at the limit before trilinear interpolation',()=>{
  for (const engine of [null,wasm]) {
    installEngine(engine);
    const sample = source => probePotential({
      ...state(source), N:4, L:4,
      real:new Float64Array(64).fill(1), imaginary:new Float64Array(64),
    });
    expect(sample('1e6')).toMatchObject({invalid:0,suspect:false});
    expect(sample('-1e6')).toMatchObject({invalid:0,suspect:false});
    // the outer x planes at ±1.5 exceed the bound by 0.5. all interior probes are valid.
    expect(sample('666667*x')).toMatchObject({count:27,invalid:18,suspect:true});
  }
});
