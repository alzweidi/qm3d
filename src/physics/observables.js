import { fft3d } from './fft.js';

// Centre before squaring. Subtracting <p>² from <p²> loses precision for
// narrow spectra such as a nearly pure plane wave.
function moments(marginals, coordinates, total, nyquist = 0) {
  const mean = [], sigma = [];
  for (const weights of marginals) {
    let sum = 0;
    for (let i = 0; i < weights.length; i++) sum += weights[i] * coordinates[i];
    const centre = sum / total;
    // Split the ambiguous Nyquist bin equally between the two signs.
    // Its signed mean vanishes but its full k² still contributes to energy.
    let variance = weights[weights.length / 2] * nyquist ** 2;
    for (let i = 0; i < weights.length; i++) variance += weights[i] * (coordinates[i] - centre) ** 2;
    mean.push(centre);
    sigma.push(Math.sqrt(variance / total));
  }
  return { mean, sigma };
}

/**
 * Measure a cell-centred wave in units with ħ = 1. Only the integrated
 * probability is unconditional. Expectations refer to the surviving wave,
 * with position measured in the fixed box and V the real scalar potential.
 * The FFT workspace is private so a measurement never modifies the state.
 */
export function createObservables(N, L) {
  if (!Number.isInteger(N) || N < 2 || (N & (N - 1))) throw new RangeError('N must be a power of two >= 2');
  if (!Number.isFinite(L) || L <= 0) throw new RangeError('L must be finite and positive');

  const size = N ** 3, dx = L / N;
  const coord = new Float64Array(N), k = new Float64Array(N);
  const nearLimit = new Uint8Array(N);
  for (let i = 0; i < N; i++) {
    coord[i] = (i + 0.5 - N / 2) * dx;
    const mode = i < N / 2 ? i : i - N;
    k[i] = i === N / 2 ? 0 : mode * (2 * Math.PI / L);
    nearLimit[i] = Math.abs(mode) >= 0.8 * (N / 2);
  }

  const re = new Float64Array(size), im = new Float64Array(size);
  const lineRe = new Float64Array(N), lineIm = new Float64Array(N);
  const marginals = [new Float64Array(N), new Float64Array(N), new Float64Array(N)];

  // Each representation has its own total weight, so the overall scaling of
  // the unnormalised forward FFT cancels from all momentum-space averages.
  function project(a, b, V, spectral) {
    const [mx, my, mz] = marginals;
    mx.fill(0);
    my.fill(0);
    let i = 0, total = 0, weightedV = 0, edge = 0;
    for (let z = 0; z < N; z++) {
      let plane = 0;
      for (let y = 0; y < N; y++) {
        let row = 0;
        const edgeRow = nearLimit[z] || nearLimit[y];
        for (let x = 0; x < N; x++, i++) {
          const weight = a[i] * a[i] + b[i] * b[i];
          mx[x] += weight;
          row += weight;
          if (V) weightedV += weight * V[i];
          // Count a mode near two or three Nyquist faces exactly once.
          if (spectral && (edgeRow || nearLimit[x])) edge += weight;
        }
        my[y] += row;
        plane += row;
      }
      mz[z] = plane;
      total += plane;
    }
    return { total, weightedV, edge };
  }

  return function measure(real, imaginary, V, mass = 1) {
    if (!Number.isFinite(mass) || mass <= 0) throw new RangeError('mass must be finite and positive');
    if (real.length !== size || imaginary.length !== size || (V != null && V.length !== size)) {
      throw new RangeError('wave and potential arrays must each have length N³');
    }
    const space = project(real, imaginary, V, false);
    if (space.total === 0) return null;
    const probability = space.total * dx ** 3;
    const potential = space.weightedV / space.total;
    const { mean: position, sigma: sigmaX } = moments(marginals, coord, space.total);

    re.set(real);
    im.set(imaginary);
    fft3d(re, im, N, false, lineRe, lineIm);
    const spectrum = project(re, im, null, true);
    const { mean: momentum, sigma: sigmaP } = moments(marginals, k, spectrum.total, Math.PI / dx);
    let pSquared = 0;
    for (let d = 0; d < 3; d++) pSquared += momentum[d] ** 2 + sigmaP[d] ** 2;
    const kinetic = pSquared / (2 * mass);
    const highK = Math.min(1, spectrum.edge / spectrum.total);
    return { probability, kinetic, potential, energy: kinetic + potential, position, momentum, sigmaX, sigmaP, highK };
  };
}
