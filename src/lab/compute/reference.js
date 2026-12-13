import { fft3d } from '../../physics/fft.js';
import { createCoordinateArray } from '../../physics/quantum.js';
import { potentialField, sourceWave, validateJob } from './propagation.js';

// Independent implementation of the periodic second-order split for the
// optional high-resolution check. At 256³ the two FP64 arrays cost 256 MiB.
// Avoid full-volume kinetic and potential tables. Re-evaluate V on demand
// and index the kinetic phase by the integer shell kx² + ky² + kz².
export function referenceWave(job, progress = () => {}) {
  const dt = validateJob({ ...job, backend: 'gpu' });
  if (job.source === 'live') throw new Error('use the simulator reference for a live wave');
  const { N, L, mass, steps } = job;
  const real = new Float64Array(N ** 3), imaginary = new Float64Array(N ** 3);
  const coord = createCoordinateArray(N, L), field = potentialField(job);
  const make = sourceWave(job), pair = [0, 0];
  for (let i = 0; i < real.length; i++) {
    make(i, pair);
    real[i] = pair[0];
    imaginary[i] = pair[1];
  }
  const squares = Uint32Array.from({ length:N }, (_, i) => Math.min(i, N-i) ** 2);
  const angle = -dt * (2 * Math.PI / L) ** 2 / (2 * mass);
  const count = 3 * (N/2) ** 2 + 1;
  const cos = Float64Array.from({ length:count }, (_, i) => Math.cos(angle * i));
  const sin = Float64Array.from({ length:count }, (_, i) => Math.sin(angle * i));
  const a = new Float64Array(N), b = new Float64Array(N);
  function rotate(i, c, s) {
    const re = real[i], im = imaginary[i];
    real[i] = re*c - im*s;
    imaginary[i] = re*s + im*c;
  }
  function kick(t) {
    if (!field) return;
    let i = 0;
    for (let z = 0; z < N; z++) for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) {
      const phi = -0.5 * dt * field(coord[x], coord[y], coord[z], t);
      rotate(i++, Math.cos(phi), Math.sin(phi));
    }
  }
  let time = job.time;
  for (let step = 0; step < steps; step++) {
    const midpoint = time + dt/2;
    kick(midpoint);
    fft3d(real, imaginary, N, false, a, b);
    let i = 0;
    for (let z = 0; z < N; z++) for (let y = 0; y < N; y++) {
      const yz = squares[y] + squares[z];
      for (let x = 0; x < N; x++) {
        const shell = yz + squares[x];
        rotate(i++, cos[shell], sin[shell]);
      }
    }
    fft3d(real, imaginary, N, true, a, b);
    kick(midpoint);
    time += dt;
    progress(step+1);
  }
  return { real, imaginary, time };
}
