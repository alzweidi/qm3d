import { diffractionScreen, positionPixels, fireBatch } from '../../engine/diagnostics.js';

// screen coordinates in mm, increasing right and up.
// each pixel stores a probability per trial. a trial can miss the screen.
function screen(probabilities, columns, rows, width, height, horizontal, vertical) {
  const cumulative = new Float64Array(probabilities.length);
  const marginal = new Float64Array(columns);
  let acceptance = 0;
  for (let i = 0; i < probabilities.length; i++) {
    const p = probabilities[i];
    marginal[i % columns] += p;
    acceptance += p;
    cumulative[i] = acceptance;
  }
  return {
    probabilities, cumulative, marginal, columns, rows, width, height,
    horizontal, vertical, acceptance: Math.min(1, acceptance),
  };
}

// eight-point Gauss–Legendre per pixel. even the shortest fringe period
// spans more than one pixel on the coarsest grid.
const nodes = [0.1834346424956498, 0.525532409916329, 0.7966664774136267, 0.9602898564975363];
const weights = [0.362683783378362, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763];
function integrate(count, span, density) {
  const half = span / (2 * count);
  return Float64Array.from({ length: count }, (_, i) => {
    const middle = (2 * i + 1 - count) * half;
    let sum = 0;
    for (let k = 0; k < nodes.length; k++) {
      const offset = half * nodes[k];
      sum += weights[k] * (density(middle + offset) + density(middle - offset));
    }
    return sum * half;
  });
}

function envelope(u) {
  const t = Math.PI * u;
  return t === 0 ? 1 : (Math.sin(t) / t) ** 2;
}

export function visibility({ paths, distinguishability, decoherence }) {
  return paths === 'both' ? Math.sqrt(1 - distinguishability ** 2) * (1 - decoherence) : 0;
}

// equal 40 × 60 nm apertures, λ = 0.05 nm, z = 0.50 m.
// u = aX/(λz), v = bY/(λz). each envelope integrates to one over the plane.
// the cross term integrates to zero because the slits are disjoint.
export function diffraction({ resolution, separation, phase, ...tags }) {
  const contrast = visibility(tags);
  const columns = resolution, rows = resolution / 2;
  const pixels = diffractionScreen(columns, separation, phase, contrast);
  if (pixels) return screen(pixels, columns, rows, 1.5, 0.75, 'x', 'y');
  const px = integrate(columns, 2.4, u =>
    envelope(u) * (1 + contrast * Math.cos(2 * Math.PI * separation * u - phase)));
  const py = integrate(rows, 1.8, envelope);
  const probabilities = new Float64Array(columns * rows);
  for (let y = 0; y < rows; y++) {
    for (let x = 0; x < columns; x++) probabilities[x + columns * y] = px[x] * py[y];
  }
  return screen(probabilities, columns, rows, 1.5, 0.75, 'x', 'y');
}

// condition on survival at time t. bin whole cells and count misses outside the slab.
export function positionScreen({ N, L, real, imaginary, model }, { axis, slice, resolution }) {
  const n = resolution;
  if (!['x', 'y', 'z'].includes(axis)) throw new RangeError('choose a detector axis');
  if (!Number.isInteger(n) || n < 1 || N % n !== 0) throw new RangeError('detector resolution must divide N');
  if (slice !== null && (!Number.isInteger(slice) || slice < 0 || slice >= N)) {
    throw new RangeError('slice outside grid');
  }
  // as in measureSlits, u crosses the openings and v runs along them.
  // for a wall facing y, summing over z would erase the fringes.
  const q = 'xyz'.indexOf(axis);
  const [horizontal, vertical] = model?.id === 'doubleSlit' && model.params?.axis === axis
    ? ['xyz'[(q + 1) % 3], 'xyz'[(q + 2) % 3]]
    : [...'xyz'].filter(key => key !== axis);
  const pixels = positionPixels(N, real, imaginary, horizontal, vertical, axis, slice, resolution);
  if (pixels) return screen(pixels, n, n, L, L, horizontal, vertical);
  const stride = { x: 1, y: N, z: N * N };
  const probabilities = new Float64Array(n * n);
  let total = 0;
  for (let w = 0; w < N; w++) {
    const inside = slice === null || slice === w;
    for (let v = 0; v < N; v++) {
      const row = n * Math.floor(v * n / N);
      let i = w * stride[axis] + v * stride[vertical];
      for (let u = 0; u < N; u++, i += stride[horizontal]) {
        const density = real[i] ** 2 + imaginary[i] ** 2;
        total += density;
        if (inside) probabilities[row + Math.floor(u * n / N)] += density;
      }
    }
  }
  if (!Number.isFinite(total)) throw new RangeError('invalid wave');
  if (total) {
    for (let i = 0; i < probabilities.length; i++) probabilities[i] /= total;
  }
  return screen(probabilities, n, n, L, L, horizontal, vertical);
}

export function emptyRun(detector, seed) {
  return {
    seed, state: seed >>> 0, trials: 0, hits: 0, latest: -1,
    counts: new Float64Array(detector.probabilities.length),
    marginal: new Float64Array(detector.columns),
  };
}

// keep the full Mulberry32 state so batches and single steps give the same sequence
export function fire(detector, run, efficiency, shots) {
  // copying the whole screen costs more than a few hundred draws.
  const batch = shots >= Math.max(512, detector.cumulative.length/8) &&
    fireBatch(detector, run, efficiency, shots);
  if (batch) return batch;
  const { cumulative, columns, acceptance } = detector;
  let { hits, state } = run;
  let latest = -1;
  const counts = run.counts.slice(), marginal = run.marginal.slice();
  for (let j = 0; j < shots; j++) {
    state = (state + 0x6d2b79f5) >>> 0;
    let t = Math.imul(state ^ (state >>> 15), 1 | state);
    t ^= t + Math.imul(t ^ (t >>> 7), 61 | t);
    const u = (((t ^ (t >>> 14)) >>> 0) + 0.5) / 4294967296;
    if (u >= efficiency * acceptance) continue;
    const target = u / efficiency;
    let lo = 0, hi = cumulative.length - 1;
    while (lo < hi) {
      const mid = (lo + hi) >>> 1;
      if (cumulative[mid] <= target) lo = mid + 1;
      else hi = mid;
    }
    counts[lo]++;
    marginal[lo % columns]++;
    latest = lo;
    hits++;
  }
  return { ...run, state, hits, latest, trials: run.trials + shots, counts, marginal };
}

export function detectorCSV(detector, run, efficiency, settings) {
  const { columns, rows, horizontal, vertical, width, height, probabilities } = detector;
  const metadata = [run.seed, run.trials, efficiency, ...Object.values(settings)].join(',');
  const lines = [
    [horizontal, vertical, 'hits', 'probability_per_trial', 'expected_hits',
      'seed', 'trials', 'efficiency', ...Object.keys(settings)].join(','),
  ];
  for (let row = 0; row < rows; row++) {
    const v = ((row + 0.5) / rows - 0.5) * height;
    for (let column = 0; column < columns; column++) {
      const u = ((column + 0.5) / columns - 0.5) * width;
      const i = row * columns + column;
      const p = probabilities[i] * efficiency;
      lines.push([u, v, run.counts[i], p, run.trials * p, metadata].join(','));
    }
  }
  return lines.join('\r\n');
}

// bound the integer fields to limit replay costs. the version fixes the
// geometry, units, pixel integration and random sequence.
export const replayLimit = 1000000;

export function detectorHash(settings, seed, efficiency, trials) {
  // units of 1/20 slit width and 0.2° fit both the old 0.25 / 5° grid
  // and the current 0.1 / 1.8° grid exactly
  return '#detector=' + [2, settings.paths, Math.round(settings.separation * 20), Math.round(settings.phase_deg * 5),
    Math.round(settings.distinguishability * 100), Math.round(settings.decoherence * 100),
    settings.resolution, Math.round(efficiency * 100), seed, trials > replayLimit ? 0 : trials].join(',');
}

export function readDetectorHash(hash) {
  if (!hash.startsWith('#detector=')) return null;
  if (hash.length > 96) return { invalid: true };
  const [version, paths, ...fields] = hash.slice(10).split(',');
  if (!['1', '2'].includes(version) || !['left', 'right', 'both'].includes(paths) || fields.length !== 8 ||
      fields.some(n => !/^-?\d{1,9}$/.test(n))) return { invalid: true };
  const [space, angle, d, f, resolution, efficiency, seed, trials] = fields.map(Number);
  const legacy = version === '1';
  const separation = space / (legacy ? 4 : 20);
  const phase = angle / (legacy ? 1 : 5);
  if (separation < (legacy ? 1.25 : 1) || separation > 10 || Math.abs(phase) > 180 || (legacy && phase % 5) ||
      ![32, 64, 128, 192, 256].includes(resolution) || seed < 0 || trials < 0 || trials > replayLimit ||
      [d, f, efficiency].some(n => n < 0 || n > 100)) return { invalid: true };
  return {
    paths, separation, phase, distinguishability: d / 100, decoherence: f / 100,
    resolution, efficiency: efficiency / 100, seed, trials,
  };
}

export function waveChecksum({ real, imaginary }) {
  let value = 2166136261;
  for (const plane of [real, imaginary]) {
    const bytes = new Uint8Array(plane.buffer, plane.byteOffset, plane.byteLength);
    for (const byte of bytes) value = Math.imul(value ^ byte, 16777619);
  }
  return (value >>> 0).toString(16).padStart(8, '0');
}
