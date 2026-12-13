import { checkedTime } from '../clock.js';
import { fft3d } from '../../physics/fft.js';
import { propagator } from '../wave.js';

export function orientation(axis) {
  // Match the front-facing view in the simulator. Horizontal increases
  // right, vertical increases up. All axes use the same cell spacing.
  const normal = 'xyz'.indexOf(axis);
  return [normal === 0 ? 1 : 0, normal === 2 ? 1 : 2, normal];
}

export function projection({ N, L, real, imaginary }, axis, spectral) {
  const [u, v] = orientation(axis);
  const strides = [1, N, N * N];
  const step = spectral ? 2 * Math.PI / L : L / N;
  const scale = (L / N) ** 3 / (spectral ? N ** 3 : 1);
  const a = spectral ? real.slice() : real, b = spectral ? imaginary.slice() : imaginary;
  if (spectral) fft3d(a, b, N, false, new Float64Array(N), new Float64Array(N));
  const map = new Float64Array(N * N);
  const offset = spectral ? N / 2 : 0;
  let p = 0;
  for (let i = 0; i < a.length; i++) {
    const x = (Math.floor(i / strides[u]) + offset) % N;
    const y = (Math.floor(i / strides[v]) + offset) % N;
    const weight = (a[i] ** 2 + b[i] ** 2) * scale;
    p += weight;
    map[x + N * y] += weight / (step * step);
  }
  const marginal = new Float64Array(N);
  for (let i = 0; i < map.length; i++) marginal[i % N] += map[i] * step;
  return { map, marginal, p, step, start: (spectral ? -N / 2 : (1 - N) / 2) * step, peak: Math.max(...map) };
}

export function landscape(V, N, axis, depth) {
  const strides = [1, N, N * N];
  const [a, b, c] = orientation(axis).map(i => strides[i]);
  const map = new Float64Array(N * N);
  for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) {
    map[x + N * y] = V[a * x + b * y + c * depth];
  }
  return { map, low: Math.min(...map), high: Math.max(...map) };
}

export function makeComparison(snapshot, alternate) {
  let time = snapshot.time;
  const systems = [snapshot.model, alternate].map(model => {
    const wave = { ...snapshot, model, real: snapshot.real.slice(), imaginary: snapshot.imaginary.slice() };
    return { wave, evolution: propagator(wave) };
  });
  return {
    step(n) {
      for (let i = 0; i < n; i++) {
        // If either field is invalid at the next midpoint the worker
        // aborts and discards the pair. Never present unequal times.
        const next = checkedTime(time + snapshot.dt);
        for (const { wave, evolution } of systems) evolution.step(wave.real, wave.imaginary, time);
        time = next;
      }
    },
    state(i) {
      const { real, imaginary, model } = systems[i].wave;
      return { real, imaginary, time, model };
    },
    frame({ view, axis, depth }) {
      const [a, b] = systems;
      const surfaces = view === 'landscape';
      const left = surfaces ? landscape(a.evolution.sample(time), snapshot.N, axis, depth) : projection(a.wave, axis, false);
      const right = surfaces ? landscape(b.evolution.sample(time), snapshot.N, axis, depth)
        : view === 'fourier' ? projection(a.wave, axis, true) : projection(b.wave, axis, false);
      return { time, view, axis, depth, left, right };
    },
  };
}
