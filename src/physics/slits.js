import { slitMeasure } from '../engine/diagnostics.js';
import { createPotentialFunction, potentialModels } from './potentials.js';

// launch from negative x. at t = 1.75 the waves overlap before the box edges dominate.
export const slitExperiment = {
  N: 64, L: 16, mass: 1, dtScale: 0.125, absorbFrac: 0.24, absorbStrength: 8, steps: 224,
  packet: { centre: [-3.5, 0, 0], widths: [0.85, 2, 1.2], k: [4, 0, 0], phase: 0, amplitude: 1 },
};

const slits = potentialModels.find(model => model.id === 'doubleSlit');
const defaults = Object.fromEntries(slits.params.map(p => [p.key, p.value]));

// pick a downstream cell. a thick wall can leave no room for a screen.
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

// q points downstream, u across the openings and v along them. the screen
// samples ∫|ψ|² dv on one q plane at the current time. it absorbs nothing
// and keeps no count of earlier crossings.
export function measureSlits(real, imaginary, coord, model) {
  if (model.id !== slits.id) throw new RangeError('choose the double slit potential');
  const { n, dx, centre, params, axis, halfWidth, q, u, v, plane, screen } = geometry(coord, model);
  if (real.length !== n**3 || imaginary.length !== n**3) {
    throw new RangeError('expected one complex value per grid cell');
  }
  // only the x-facing probe benefits from copying the wave to wasm.
  const reading = q === 0 && slitMeasure(real, imaginary, coord, model);
  if (reading) return { ...reading, axis, transverse: 'xyz'[u] };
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
      // V is constant along v. use the solver's mask even for slits clipped by the box.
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
