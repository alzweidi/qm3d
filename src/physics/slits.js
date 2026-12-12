import { createPotentialFunction, potentialModels } from './potentials.js';

// The incident packet starts on the negative x side. At t = 1.75 the two
// diffracted waves overlap well before the box edges dominate the pattern.
export const slitExperiment = {
  N: 64, L: 16, mass: 1, dtScale: 0.125, absorbFrac: 0.24, absorbStrength: 8, steps: 224,
  packet: { centre: [-3.5, 0, 0], widths: [0.85, 2, 1.2], k: [4, 0, 0], phase: 0, amplitude: 1 },
};

const slits = potentialModels.find(model => model.id === 'doubleSlit');
const defaults = Object.fromEntries(slits.params.map(p => [p.key, p.value]));

// Use a native cell for the reference plane. Do not silently wrap the
// screen to the incident side or place it inside an unusually thick wall.
function geometry(coord, { centre = [0, 0, 0], params = {} }) {
  const n = coord.length, dx = coord[1] - coord[0];
  if (n < 2 || !(dx > 0)) throw new RangeError('expected an increasing coordinate grid');
  const axis = params.axis ?? defaults.axis;
  const halfWidth = (params.width ?? defaults.width) / 2;
  const q = 'xyz'.indexOf(axis), u = (q + 1) % 3, v = (q + 2) % 3;
  const target = centre[q] + 0.22 * n * dx;
  const plane = Math.round((target - coord[0]) / dx);
  const screen = plane < n && coord[plane] - centre[q] >= halfWidth ? coord[plane] : null;
  return { n, dx, centre, params, axis, halfWidth, q, u, v, plane, screen };
}

export function slitScreen(coord, model) {
  return model.id === slits.id ? geometry(coord, model).screen : null;
}

// The normal q points downstream, u crosses the two openings and v runs
// along each slit. The screen is an instantaneous ∫|ψ|² dv on one native
// q plane. It neither absorbs the wave nor counts cumulative crossings.
export function measureSlits(real, imaginary, coord, model) {
  if (model.id !== slits.id) throw new RangeError('choose the double slit potential');
  const { n, dx, centre, params, axis, halfWidth, q, u, v, plane, screen } = geometry(coord, model);
  if (real.length !== n**3 || imaginary.length !== n**3) {
    throw new RangeError('expected one complex value per grid cell');
  }
  const potential = createPotentialFunction(slits.id, params, 1, centre);
  const stride = [1, n, n*n];
  const values = screen == null ? null : Array(n).fill(0);
  const point = [0, 0, 0];
  let inside = 0, beyond = 0;
  for (let i = 0; i < n; i++) {
    point[q] = coord[i];
    const distance = coord[i] - centre[q];
    if (distance <= -halfWidth) continue;
    const downstream = distance >= halfWidth;
    for (let j = 0; j < n; j++) {
      point[u] = coord[j];
      // V is constant along v. Use exactly the same wall and openings as
      // the stepper, including slits cut off by the edge of the domain.
      if (!downstream && potential(point[0], point[1], point[2]) === 0) continue;
      let line = 0, index = i*stride[q] + j*stride[u];
      for (let k = 0; k < n; k++, index += stride[v]) {
        line += real[index]**2 + imaginary[index]**2;
      }
      if (downstream) beyond += line;
      else inside += line;
      if (values && i === plane) values[j] = line * dx;
    }
  }
  return { beyond: beyond * dx**3, inside: inside * dx**3, screen, values, axis, transverse: 'xyz'[u] };
}
