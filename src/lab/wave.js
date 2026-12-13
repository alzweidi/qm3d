import { seedWave } from '../initialStates.js';
import { createEvolution } from '../physics/evolution.js';
import { createCoordinateArray } from '../physics/quantum.js';
import { compilePotential } from '../physics/expression.js';
import { buildPotential } from '../physics/potentials.js';
import { wallMask } from '../physics/walls.js';

export function initialConditions({ N, L, wave }) {
  const real = new Float64Array(N ** 3), imaginary = new Float64Array(real.length);
  seedWave(wave, real, imaginary, createCoordinateArray(N, L), L);
  return { real, imaginary };
}

export function propagator({ N, L, model, absorbing, absorbFrac, absorbStrength, dt, mass, order }) {
  const width = absorbing && absorbFrac * N > 0.5 && absorbStrength > 0 ? absorbFrac : 0;
  return createEvolution(createCoordinateArray(N, L), L, {
    dt, model, mass, strength: absorbStrength, width, order: model.dynamic || model.hardWall || width ? 2 : order,
  });
}

export function modelAtTime(snapshot) {
  const { N, L, model, mass, time } = snapshot;
  const coord = createCoordinateArray(N, L);
  if (model.hardWall) return wallMask(coord, model);
  const V = new Float64Array(N ** 3);
  if (model.id === 'custom') {
    const field = compilePotential(model.source);
    let i = 0;
    for (const z of coord) for (const y of coord) for (const x of coord) {
      const v = field(x, y, z, time);
      if (!Number.isFinite(v) || Math.abs(v) > 1e6) throw new Error('invalid potential on this grid at the current time');
      V[i++] = v;
    }
  } else buildPotential(V, coord, model.id, model.params, mass, model.centre);
  return V;
}
