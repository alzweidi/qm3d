import { slitExperiment } from '../../physics/slits.js';

export const apertures = ['closed','negative','positive','both'];
export const grids = [64,128,256,384,512];

// Compare a fixed physical preparation on aligned meshes. No interpolation
// or Fourier projection of the paused wave crosses a solid face.
export function runGrid(engine, { openings, n, half = false }) {
  const mask = apertures.indexOf(openings);
  if (mask < 0 || !grids.includes(n) || typeof half !== 'boolean') throw new RangeError('invalid slit comparison');
  const count = 3+n;
  const ptr = engine.alloc(count);
  if (!ptr) throw new Error('unable to allocate the reference grid');
  try {
    const status = engine.aperture(n,16,mask,Number(half),8,ptr,count);
    if (status !== 0) throw new Error('the hard-wall calculation failed its probability check');
    const [probability,beyond,solid,...screen] = new Float64Array(engine.memory.buffer,ptr,count);
    const dx = 16/n, dt = dx*dx/(half ? 16 : 8);
    if (!screen.every(x => x >= 0 && Number.isFinite(x))) throw new Error('invalid screen density');
    return { n, dx, dt, steps:1.75/dt, probability, beyond, solid, screen };
  } finally {
    engine.release(ptr,count);
  }
}

export function comparison(rows) {
  if (rows.length < 2) return null;
  const newest = rows.at(-1), previous = rows.at(-2);
  const change = Math.abs(newest.beyond-previous.beyond);
  const time = newest.coarse ? Math.max(...[newest,previous].map(r => Math.abs(r.coarse.beyond-r.beyond))) : null;
  return { change, time, timeSensitive: time !== null && time > Math.max(change,1e-12) };
}

export function report(settings, rows) {
  return {
    format: 'qm3d-hard-slit', version: 1, engine: 'rust / wasm · float64',
    units: 'hbar=1', method: 'compact cayley, symmetric directional splitting, exact xy-z separation',
    settings, initial: { packet: slitExperiment.packet, taper: 'sin²(π clamp(−0.5−x, 0, 0.5))', normalised: true },
    box: { length:16, mass:1, boundary:'dirichlet', absorber:{ fraction:0.24, strength:8, power:4 } },
    wall: { normal:'x', centre:0, thickness:1, slitAxis:'z', slitCentres:[-1.5,1.5], slitWidth:1 },
    time:1.75, beyond:'P(x ≥ 0.5) relative to the initial norm',
    screen: { x:3.625, y:'−8 + (j+0.5) dx', density:'integrated along z, linear interpolation in x' },
    sensitivity: comparison(rows), rows,
  };
}
