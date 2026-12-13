import { oscillatorInitial } from '../engine/fields.js';

// apply the Hermite recurrence directly to normalised ψ (ħ = 1)
// to avoid large polynomials and factorials
function mode(coord, centre, mw, order) {
  const scale = Math.sqrt(mw), amplitude = (mw / Math.PI)**0.25;
  return Float64Array.from(coord, x => {
    const u = (x - centre) * scale;
    let previous = 0, current = amplitude * Math.exp(-0.5 * u*u);
    for (let j = 1; j <= order; j++) {
      const next = Math.sqrt(2/j) * u * current - Math.sqrt((j-1)/j) * previous;
      previous = current;
      current = next;
    }
    return current;
  });
}

// coarse midpoint sampling can put the retained probability above one
export function prepareOscillator(real, imaginary, coord, mass, model, numbers) {
  if (model?.id !== 'harmonic') throw new RangeError('choose the harmonic potential first');
  if (!(mass > 0 && Number.isFinite(mass))) throw new RangeError('choose a positive finite mass');
  const { centre = [0, 0, 0], params = {} } = model;
  const { omegaX = 1, omegaY = 1, omegaZ = 1 } = params;
  const frequencies = [omegaX, omegaY, omegaZ];
  if (!frequencies.every(w => Number.isFinite(w) && w > 0)) {
    throw new RangeError('set all three trap frequencies above zero to bind the wave');
  }
  if (centre?.length !== 3 || !Array.from(centre).every(Number.isFinite)) {
    throw new RangeError('choose three finite trap coordinates');
  }
  if (numbers?.length !== 3 || !Array.from(numbers).every(k => Number.isInteger(k) && k >= 0 && k <= 6)) {
    throw new RangeError('choose three integer quantum numbers from 0 to 6');
  }

  const n = coord.length, dx = (coord[n - 1] - coord[0]) / (n - 1);
  if (!(dx > 0) || !coord.every((x, i) => Math.abs(x - coord[0] - i*dx) <= 1e-6*n*dx)) {
    throw new RangeError('use a uniformly spaced coordinate grid');
  }
  const overlaps = real.buffer && real.buffer === imaginary.buffer &&
    real.byteOffset < imaginary.byteOffset + imaginary.byteLength &&
    imaginary.byteOffset < real.byteOffset + real.byteLength;
  if (real.length !== n**3 || imaginary.length !== n**3 || real === imaginary || overlaps) {
    throw new RangeError('the grid needs separate real and imaginary wave arrays');
  }

  const state = oscillatorInitial(real, imaginary, coord, mass, model, numbers);
  if (state) return state;

  let energy = 0, retained = 1;
  const [a, b, c] = frequencies.map((w, axis) => {
    const order = numbers[axis];
    const values = mode(coord, centre[axis], mass*w, order);
    energy += (order + 0.5) * w;
    retained *= dx * values.reduce((sum, v) => sum + v*v, 0);
    return values;
  });
  if (!Number.isFinite(retained)) throw new RangeError('reduce the trap frequency or mass to avoid numerical overflow');
  if (retained < 1e-12) {
    throw new RangeError('too little of this state lies on the grid. move the trap inward or refine the grid');
  }

  // wait for all three axes to pass. separability gives the discrete
  // normalisation without another pass through the cube.
  const scale = 1 / Math.sqrt(retained);
  let i = 0;
  for (const z of c) for (const y of b) for (const x of a) real[i++] = scale * z * y * x;
  imaginary.fill(0);
  return { energy, retained };
}
