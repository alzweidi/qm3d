// Real, static scalar potentials in the solver's units. Distances use world
// coordinates, so refining the lattice does not change the specified shape.
// Local (q, u, v) is a cyclic permutation of centred (x, y, z) for axial models.
const slider = (key, label, min, max, step, value) => ({ key, label, min, max, step, value });
const axis = (value = 'x') => ({ key: 'axis', label: 'axis', options: ['x', 'y', 'z'], value });
const frequency = (key, label) => slider(key, label, 0, 3, 0.05, 1);
const height = value => slider('height', 'height', 0, 30, 0.25, value);
const depth = value => slider('depth', 'depth', 0, 20, 0.25, value);
const thickness = value => slider('width', 'thickness', 0.6, 4, 0.05, value);
const coupling = slider('coupling', 'coupling g', -10, 10, 0.1, 2);
const softening = slider('softening', 'core radius a', 0.1, 2, 0.05, 0.5);

const step = ({ height }) => q => q > 0 ? height : 0;
const box = ({ depth, widthX, widthY, widthZ }) => (x, y, z) =>
  Math.abs(x) < widthX / 2 && Math.abs(y) < widthY / 2 && Math.abs(z) < widthZ / 2 ? -depth : 0;
const sphere = ({ depth, radius }) => (x, y, z) => x*x + y*y + z*z < radius*radius ? -depth : 0;
const harmonic = ({ omegaX, omegaY, omegaZ }, mass) => (x, y, z) =>
  0.5 * mass * ((omegaX*x)**2 + (omegaY*y)**2 + (omegaZ*z)**2);

export const potentialModels = [
  {
    id: 'free', name: 'free space', formula: 'V = 0',
    description: 'there is no applied force anywhere in the box.',
    params: [],
    create: () => () => 0,
  },
  {
    id: 'step', name: 'potential step', formula: 'V = h for q > 0, else 0',
    description: 'the entire positive side of the selected axis shifts in energy.',
    params: [axis(), slider('height', 'height', -20, 20, 0.25, 4)],
    create: step,
  },
  {
    id: 'barrier', name: 'plane barrier', formula: 'V = h for |q| < w/2, else 0',
    description: 'a slab of finite thickness allows reflection and tunnelling.',
    params: [axis(), height(4), thickness(1)],
    create: ({ height, width }) => q => Math.abs(q) < width / 2 ? height : 0,
  },
  {
    id: 'box', name: 'box well', formula: 'V = −D inside, 0 outside',
    description: 'a finite rectangular well with independent side lengths.',
    params: [depth(6), ...['X', 'Y', 'Z'].map(a => slider('width' + a, 'side ' + a.toLowerCase(), 0.6, 10, 0.1, 4))],
    create: box,
  },
  {
    id: 'sphere', name: 'spherical well', formula: 'V = −D for r < R, else 0',
    description: 'a finite well with a sharp spherical boundary.',
    params: [depth(8), slider('radius', 'radius', 0.5, 6, 0.1, 2.5)],
    create: sphere,
  },
  {
    id: 'harmonic', name: 'harmonic', formula: 'V = ½m Σᵢ ωᵢ² xᵢ²',
    description: 'set equal frequencies for a spherical trap. zero releases an axis.',
    params: [frequency('omegaX', 'frequency ωx'), frequency('omegaY', 'frequency ωy'), frequency('omegaZ', 'frequency ωz')],
    create: harmonic,
  },
  {
    id: 'doubleWell', name: 'double well', formula: 'V = h(4q²/d² − 1)² + ½mω²ρ²',
    description: 'two minima a distance d apart along the axis, with harmonic confinement across it.',
    params: [axis(), slider('height', 'barrier height', 0, 5, 0.05, 1),
      slider('separation', 'separation d', 2, 7, 0.1, 4), frequency('omega', 'transverse ω')],
    create: ({ height, separation, omega }, mass) => (q, u, v) =>
      height * (4*q*q / (separation*separation) - 1)**2 + 0.5 * mass * omega*omega * (u*u + v*v),
  },
  {
    id: 'gaussian', name: 'gaussian', formula: 'V = A exp(−r² / (2σ²))',
    description: 'positive amplitude creates a smooth hill. negative amplitude creates a well.',
    params: [slider('amplitude', 'peak energy', -20, 20, 0.25, 5), slider('sigma', 'spread σ', 0.25, 4, 0.05, 1)],
    create: ({ amplitude, sigma }) => (x, y, z) => amplitude * Math.exp(-(x*x + y*y + z*z) / (2*sigma*sigma)),
  },
  {
    id: 'coulomb', name: 'soft coulomb', formula: 'V = −g / √(r² + a²)',
    description: 'the core radius removes the singularity. positive coupling attracts.',
    params: [coupling, softening],
    create: ({ coupling, softening }) => (x, y, z) => -coupling / Math.sqrt(x*x + y*y + z*z + softening**2),
  },
  {
    id: 'lattice', name: 'optical lattice', formula: 'V = D Σᵢ sin²(πxᵢ / d)',
    description: 'a standing wave along each selected axis. use a whole number of periods across the box for periodic edges.',
    params: [{ key: 'axes', label: 'axes', options: ['x', 'y', 'z', 'xy', 'xz', 'yz', 'xyz'], value: 'xyz' },
      depth(3), slider('period', 'period d', 1, 6, 0.1, 2)],
    create({ depth, period, axes }) {
      const [kx, ky, kz] = ['x', 'y', 'z'].map(a => axes.includes(a) ? Math.PI / period : 0);
      return (x, y, z) => depth * (Math.sin(kx*x)**2 + Math.sin(ky*y)**2 + Math.sin(kz*z)**2);
    },
  },
  {
    id: 'force', name: 'uniform force', formula: 'V = −Fq',
    description: 'a positive force accelerates the wave towards positive q. the ramp jumps at the periodic edge.',
    params: [axis(), slider('force', 'force', -5, 5, 0.05, 1)],
    create: ({ force }) => q => -force*q,
  },
  {
    id: 'doubleSlit', name: 'double slit', formula: 'V = h in wall, 0 in openings and outside',
    description: 'a finite wall perpendicular to the selected axis. open either slit, both or neither to compare diffraction patterns.',
    params: [axis(), { key: 'openings', label: 'openings', options: ['both', 'negative', 'positive', 'closed'], value: 'both' },
      height(30), thickness(1), slider('slitWidth', 'slit width', 0.6, 2.5, 0.05, 1),
      slider('gap', 'middle strip', 0.6, 4, 0.05, 2)],
    create: ({ height, width, slitWidth, gap, openings }) => (q, u) => {
      const fromStrip = Math.abs(u) - gap / 2;
      const enabled = openings === 'both' || openings === (u < 0 ? 'negative' : 'positive');
      const opening = enabled && fromStrip >= 0 && fromStrip < slitWidth;
      return Math.abs(q) < width / 2 && !opening ? height : 0;
    },
  },
  {
    id: 'morse', name: 'morse', formula: 'V = D(1 − exp(−α(r − R)))² − D',
    description: 'a radial bond model with minimum energy −D at radius R and zero energy at infinite separation.',
    params: [slider('depth', 'depth', 0, 10, 0.1, 4), slider('radius', 'bond length', 0.5, 2, 0.05, 1.5),
      slider('alpha', 'inverse range α', 0.2, 1.2, 0.05, 0.8)],
    create: ({ depth, radius, alpha }) => (x, y, z) => {
      const t = Math.exp(-alpha * (Math.sqrt(x*x + y*y + z*z) - radius));
      return depth * t * (t - 2);
    },
  },
  {
    id: 'ring', name: 'ring trap', formula: 'V = ½m[ωᵣ²(ρ − R)² + ω²q²]',
    description: 'a circular minimum at transverse radius R in the plane perpendicular to the selected axis.',
    params: [axis('z'), slider('radius', 'radius', 0.5, 5, 0.1, 2),
      frequency('omegaR', 'radial ωᵣ'), frequency('omegaZ', 'axial ω')],
    create: ({ radius, omegaR, omegaZ }, mass) => (q, u, v) =>
      0.5 * mass * ((omegaR * (Math.sqrt(u*u + v*v) - radius))**2 + (omegaZ*q)**2),
  },
  {
    id: 'yukawa', name: 'soft yukawa', formula: 'V = −g exp(−κs) / s, s = √(r² + a²)',
    description: 'screening suppresses the long tail. zero screening gives the soft coulomb potential.',
    params: [coupling, softening, slider('kappa', 'screening κ', 0, 4, 0.05, 1)],
    create: ({ coupling, softening, kappa }) => (x, y, z) => {
      const s = Math.sqrt(x*x + y*y + z*z + softening**2);
      return -coupling * Math.exp(-kappa*s) / s;
    },
  },
  {
    id: 'doubleBarrier', name: 'double barrier', formula: 'V = h for g/2 ≤ |q| < g/2 + w, else 0',
    description: 'two identical slabs separated by a free gap g for resonant tunnelling.',
    params: [axis(), height(5), thickness(0.8), slider('gap', 'inner gap g', 0.6, 5, 0.05, 2)],
    create: ({ height, width, gap }) => q => {
      const distance = Math.abs(q) - gap / 2;
      return distance >= 0 && distance < width ? height : 0;
    },
  },
  {
    id: 'constant', name: 'constant', formula: 'V = V₀',
    description: 'a uniform energy shift changes the global phase and leaves probability density unchanged.',
    params: [slider('offset', 'energy offset', -20, 20, 0.25, 2)],
    create: ({ offset }) => () => offset,
  },
];

// Use the same function to draw the profile and sample the Hamiltonian.
export function createPotentialFunction(id, params = {}, mass = 1, centre = [0, 0, 0]) {
  const model = potentialModels.find(candidate => candidate.id === id);
  if (!model) throw new RangeError('Unknown potential ' + id);
  if (!Number.isFinite(mass) || mass <= 0) throw new RangeError('Mass must be finite and positive');
  const [cx, cy, cz] = centre;
  if (![cx, cy, cz].every(Number.isFinite)) throw new RangeError('Expected a finite centre in x, y and z');
  const p = {};
  for (const param of model.params) {
    const value = params[param.key] ?? param.value;
    const valid = param.options ? param.options.includes(value)
      : Number.isFinite(value) && value >= param.min && value <= param.max;
    if (!valid) throw new RangeError('Invalid ' + param.key + ' for ' + id);
    p[param.key] = value;
  }
  const local = model.create(p, mass);
  if (p.axis === 'y') return (x, y, z) => local(y-cy, z-cz, x-cx);
  if (p.axis === 'z') return (x, y, z) => local(z-cz, x-cx, y-cy);
  return (x, y, z) => local(x-cx, y-cy, z-cz);
}

function fillGrid(V, coord, n, evaluate) {
  let i = 0;
  for (let z = 0; z < n; z++) {
    for (let y = 0; y < n; y++) {
      for (let x = 0; x < n; x++) {
        V[i++] = evaluate(coord[x], coord[y], coord[z]);
      }
    }
  }
}

export function buildPotential(V, coord, id, params = {}, mass = 1, centre = [0, 0, 0]) {
  if (V.length !== coord.length ** 3) throw new RangeError('Expected one potential value per grid cell');
  if (!coord.length || !coord.every(Number.isFinite)) throw new RangeError('Expected finite grid coordinates');
  fillGrid(V, coord, coord.length, createPotentialFunction(id, params, mass, centre));
}

// Original preset API. The historical "plane barrier" changes the entire
// positive half-space. The named barrier model above has finite thickness.
export function presetFree(V) {
  V.fill(0);
}

export function presetPlaneBarrier(V, coord, N, V0 = 4) {
  fillGrid(V, coord, N, step({ height: V0 }));
}

export function presetBoxWell(V, coord, N, L, V0 = -6) {
  const w = 0.4 * L;
  fillGrid(V, coord, N, box({ depth: -V0, widthX: w, widthY: w, widthZ: w }));
}

export function presetSphere(V, coord, N, L, V0 = -8) {
  fillGrid(V, coord, N, sphere({ depth: -V0, radius: 0.25 * L }));
}

export function presetHarmonic(V, coord, N, omega = 1) {
  fillGrid(V, coord, N, harmonic({ omegaX: omega, omegaY: omega, omegaZ: omega }, 1));
}

export const POTENTIAL_PRESETS = {
  free: presetFree,
  planeBarrier: presetPlaneBarrier,
  boxWell: presetBoxWell,
  sphere: presetSphere,
  harmonic: presetHarmonic,
};
