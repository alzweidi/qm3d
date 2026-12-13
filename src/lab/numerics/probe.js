import { rustProbe } from '../../engine/probe.js';
import { compilePotential } from '../../physics/expression.js';
import { createCoordinateArray } from '../../physics/quantum.js';

// grids related by powers of two can share an alias. probe inside each cube
// to measure variation missed by linear interpolation. this gives no bound
// on propagation error.
export function probePotential(snapshot) {
  const { N, L, model, dt, time, real, imaginary } = snapshot;
  if (model.id !== 'custom') return null;
  const probe = rustProbe(snapshot);
  if (probe) return probe;
  const field = compilePotential(model.source);
  const sampleTime = time + (Math.SQRT2 - 1)*dt;
  const dx = L/N, coord = createCoordinateArray(N,L);
  const v = new Float64Array(N**3);
  let index = 0;
  for (const z of coord) for (const y of coord) for (const x of coord) {
    const sample = field(x,y,z,sampleTime);
    // a corner outside the allowed range invalidates every cube sharing it
    v[index++] = Math.abs(sample) > 1e6 ? NaN : sample;
  }
  let seed = 1947, sum = 0, weight = 0, invalid = 0, peak = 0;
  function fraction() {
    seed = (Math.imul(1664525,seed) + 1013904223) >>> 0;
    return (seed + 0.5) / 2**32;
  }
  for (let k=0; k<N-1; k++) for (let j=0; j<N-1; j++) for (let i=0; i<N-1; i++) {
    const a=fraction(), b=fraction(), c=fraction();
    const exact = field(coord[i]+dx*a, coord[j]+dx*b, coord[k]+dx*c, sampleTime);
    let interpolated = 0, density = 0;
    for (let mask=0; mask<8; mask++) {
      const x = mask&1, y = (mask>>1)&1, z = mask>>2;
      const w = (x?a:1-a)*(y?b:1-b)*(z?c:1-c);
      const m = i+x + N*(j+y + N*(k+z));
      interpolated += w*v[m];
      density += w*(real[m]**2 + imaginary[m]**2);
    }
    const phase = Math.abs(exact-interpolated)*dt;
    if (!Number.isFinite(phase) || Math.abs(exact) > 1e6 || !Number.isFinite(density)) {
      invalid++;
      continue;
    }
    sum += density*phase*phase;
    weight += density;
    peak = Math.max(peak, phase);
  }
  const rms = weight ? Math.sqrt(sum/weight) : null;
  return { sampleTime, count:(N-1)**3, invalid, peak, rms, suspect: invalid > 0 || rms >= 0.01 };
}
