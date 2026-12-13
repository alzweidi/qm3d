import { describe, expect, it } from 'vitest';
import { nodalMesh } from '../../src/lab/spectrum/nodes.js';
import { calculateNorm } from '../../src/physics/quantum.js';
import { createObservables } from '../../src/physics/observables.js';
import { solveSpectrum, superpose } from '../../src/lab/spectrum/solver.js';
import { drawSlice } from '../../src/lab/spectrum/slice.js';

const base = { N: 8, L: 6, mass: 2, model: { id: 'free' } };
const dv = (base.L/base.N)**3;
const overlap = (a,b,cell) => a.reduce((s,x,i) => s+x*b[i],0)*cell;

describe('periodic energy spectrum', () => {
  it('recovers all six first excited modes including their kinetic energy and degeneracy', () => {
    const { states, converged } = solveSpectrum({ ...base, count: 7 });
    expect(converged).toBe(true);
    expect(states[0].energy).toBeCloseTo(0,12);
    for (const state of states.slice(1)) {
      expect(state.energy).toBeCloseTo((2*Math.PI/base.L)**2/(2*base.mass),12);
    }
    for (const a of states) for (const b of states) expect(overlap(a.values,b.values,dv)).toBeCloseTo(Number(a === b),12);
  });

  it('resolves the harmonic ground state and repeated p levels', () => {
    const result = solveSpectrum({ ...base, N: 16, L: 10, mass: 1, model: { id: 'harmonic' }, tolerance: 1e-6 });
    expect(result.converged).toBe(true);
    expect(result.states.map(s => s.energy)).toEqualCloseTo([1.5,2.5,2.5,2.5],6);
    expect(result.states.map(s => s.reference)).toEqual([1.5,2.5,2.5,2.5]);
    expect(result.states.every(s => Math.abs(s.deviation) < 1e-6 && s.highK < 0.01)).toBe(true);
    for (const state of result.states) expect(state.residual).toBeLessThan(1e-6);
  });

  it('exposes a poorly resolved tight trap despite satisfying the algebraic tolerance', () => {
    const model = {id:'harmonic',params:{omegaX:3,omegaY:3,omegaZ:3}};
    const result = solveSpectrum({ ...base,N:16,L:8,mass:5,count:1,model });
    const [state] = result.states;
    expect(result.converged).toBe(true);
    expect(state.residual).toBeLessThan(1e-5);
    expect(state.reference).toBe(4.5);
    expect(state.deviation).toBeGreaterThan(0.25);
    expect(state.highK).toBeGreaterThan(0.01);
  });

  it('orders unequal trap frequencies with multiplicity and omits a reference for free axes', () => {
    const model = {id:'harmonic',params:{omegaX:1,omegaY:0.25,omegaZ:0.5}};
    const settings = { ...base,count:4,model,maxIterations:1 };
    expect(solveSpectrum(settings).states.map(s => s.reference)).toEqual([0.875,1.125,1.375,1.375]);
    model.params.omegaY = 0;
    expect(solveSpectrum(settings).states.every(s => s.reference == null)).toBe(true);
  });

  it('evaluates an asymmetric custom field and the true residual independently of the Ritz matrix', () => {
    const { states, converged } = solveSpectrum({ ...base, model: { id: 'custom', source: 'x-3' }, count: 1 });
    const { N, L, mass } = base;
    const V = states[0].values.map((_,i) => ((i%N)+0.5)*L/N - L/2 - 3);
    const measure = createObservables(N, L);
    const { values, energy, residual } = states[0];
    expect(converged).toBe(true);
    expect(measure(values, new Float64Array(N**3), V, mass).energy).toBeCloseTo(energy,10);
    // Direct real cosine sum for the spectral kinetic matrix in one dimension.
    const T = Array.from({ length: N }, (_,j) => {
      let t = 0;
      for (let k = -N/2; k < N/2; k++) t += Math.cos(2*Math.PI*k*j/N)*(2*Math.PI*k/L)**2/(2*mass*N);
      return t;
    });
    const r = values.map((x,i) => {
      let value = x*(V[i]-energy);
      for (const stride of [1,N,N*N]) {
        const a = Math.floor(i/stride)%N;
        for (let j = 0; j < N; j++) value += T[j]*values[i+((a+j)%N-a)*stride];
      }
      return value;
    });
    expect(Math.sqrt(overlap(r,r,dv))).toBeCloseTo(residual,11);
  });

  it('returns unconverged approximations and reports the stopping residual', () => {
    const log = [];
    const r = solveSpectrum({ ...base, model: { id:'box' }, maxIterations: 1 }, p => log.push(p));
    expect(r.converged).toBe(false);
    expect(log).toHaveLength(2);
    expect(log[1].worst).toBe(Math.max(...r.states.map(s=>s.residual)));
  });

  it('combines complex coefficients with physical cell volume and preserves source states', () => {
    const { states } = solveSpectrum({ ...base, count: 2 });
    const { real, imaginary } = superpose(states, [{ amplitude:3, phase:0 }, { amplitude:4, phase:Math.PI/2 }], dv);
    expect(calculateNorm(real, imaginary, dv)).toBeCloseTo(1,12);
    expect(overlap(real, states[0].values, dv)).toBeCloseTo(0.6,12);
    expect(overlap(imaginary, states[1].values, dv)).toBeCloseTo(0.8,12);
    expect(() => superpose(states, states.map(()=>({amplitude:0,phase:0})),dv)).toThrow(/select/);
  });

  it('rejects dynamic and singular fields', () => {
    for (const source of ['sin(t)', '1/0']) {
      expect(() => solveSpectrum({ ...base, model:{ id:'custom', source } })).toThrow(/static potential|invalid V/);
    }
  });

  it('renders signed lobes and the zero crossing at their boundary', () => {
    const rgba = new Uint8ClampedArray(4*8*8);
    const values = new Float64Array(8**3).map((_,i)=>i%8<4 ? -1 : 1);
    drawSlice(rgba, 8, 8, values, 'z', 2);
    expect(rgba[2]).toBeGreaterThan(rgba[0]);
    expect([...rgba.slice(16,19)]).toEqual([245,245,245]);
    expect(rgba[24]).toBeGreaterThan(rgba[26]);
  });
});

describe('nodal geometry', () => {
  it('places the two zero planes of a real periodic cosine at the correct positions and orients them towards positive ψ', () => {
    const N = 8;
    const values = new Float64Array(N**3).map((_,i) => Math.cos(2*Math.PI*((i%N+0.5)/N-0.5)));
    const {positions,indices} = nodalMesh(values,N);
    let area = 0;
    for (let i = 0; i < indices.length; i += 3) {
      const a = indices[i]*3, b = indices[i+1]*3, c = indices[i+2]*3;
      const dy1 = positions[b+1]-positions[a+1], dz1 = positions[b+2]-positions[a+2];
      const dy2 = positions[c+1]-positions[a+1], dz2 = positions[c+2]-positions[a+2];
      const normal = dy1*dz2-dy2*dz1;
      expect(Math.abs(positions[a])).toBeCloseTo(0.25,7);
      expect(Math.sign(normal)).toBe(-Math.sign(positions[a]));
      area += Math.abs(normal)/2;
    }
    expect(area).toBeCloseTo(2,7);
  });
  it('does not invent nodal surfaces for a constant ground state', () => {
    expect(nodalMesh(new Float64Array(8**3).fill(1),8).indices).toHaveLength(0);
  });
});
