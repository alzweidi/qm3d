import { transmission, resonances, slitPattern, squeeze, revival, beat, wells, bloch, driven, scattering } from './theory.js';

const field = (label, value, min, max, step, unit = '') => ({ label, value, min, max, step, unit });
const phase = field('relative phase', 0, -1, 1, 0.01, 'π');
const height = field('slab height', 5, 1, 5, 0.25);
const time = field('time', 2, 0, 20, 0.01);
const degrees = radians => radians * 180 / Math.PI;
export const number = x => Math.abs(x) < 1e-12 ? '0' : Number(x.toPrecision(4)).toString();
const pct = x => number(x * 100) + '%';
const transmissionStats = t => ({ transmitted: pct(t), reflected: pct(1 - t) });

export const catalogue = {
  slits: {
    name: 'double slit', title: 'which path?',
    fields: { spacing: field('slit spacing / width', 4, 1, 9, 0.1), marker: field('path distinguishability', 0, 0, 1, 0.01), phase },
    animate: 'phase', action: 'run 3d preset',
    theory: 'far field · p(u) = sinc²(πu) [1 + V cos(2πdu − φ)]',
    text: 'two equal rectangular slits carry pure path markers. raise distinguishability to one and the fringes vanish. the single-slit envelope remains. u is screen position in units of the first diffraction zero.',
    transfer: 'open detector to sample these fringes with the selected spacing, phase and path information. the 3d runs use fixed slits and a coherent beam without path markers. the preset uses a finite barrier. the hard wall excludes solid cells.',
    evaluate(p) {
      const s = slitPattern(p);
      return {
        axis: 'screen position u', domain: [-1.5, 1.5], yMax: 2,
        curves: { 'probability density': s.density, 'no coherence': s.envelope },
        stats: { visibility: pct(s.visibility), 'fringe period': number(1 / p.spacing), 'density at centre': number(s.density(0)) },
        marker: 0, stripe: true,
      };
    },
  },
  tunnel: {
    name: 'tunnelling', title: 'through a single barrier',
    fields: { width: field('thickness', 1, 1, 4, 0.5), energy: field('incident energy', 1.5, 0.5, 6, 0.05), height },
    animate: 'width', action: 'load in 3d',
    theory: 'one slab · κ = √(2(V − E)) for E < V',
    text: 'at energies below the barrier top, transmission falls roughly as exp(−2κw) for thick slabs. raise the energy above the top to find transmission resonances. the curve matches the wave and its derivative at both faces.',
    transfer: 'the graph predicts plane-wave transmission. the 3d packet has a spread of energies, so probability beyond the wall can include particles that went over the barrier.',
    evaluate(p) {
      const evaluate = w => transmission(p.energy, p.height, w);
      return {
        axis: 'slab thickness w', domain: [0, 4], yMax: 1, marker: p.width,
        curves: { transmission: evaluate, reflection: w => 1 - evaluate(w) },
        stats: { ...transmissionStats(evaluate(p.width)), 'incident k': number(Math.sqrt(2 * p.energy)) },
      };
    },
  },
  resonance: {
    name: 'double barrier', title: 'resonant transmission',
    fields: {
      energy: field('incident energy', 1.5, 0.01, 8, 0.00000001), height,
      width: field('slab thickness', 0.75, 0.75, 1.5, 0.25), gap: field('inner gap', 2, 1, 4, 0.5),
    },
    animate: 'energy', action: 'load in 3d',
    theory: 'identical slabs · M = Mₛ Mgap Mₛ',
    text: 'waves reflected inside the gap can reinforce the outgoing wave. tune to a resonance for near-unit plane-wave transmission even when each barrier alone is nearly opaque.',
    transfer: 'a plane wave can transmit completely at a peak. only part of the 3d packet overlaps a narrow resonance. the graph gives no measurement of 3d transmission.',
    evaluate(p) {
      const evaluate = e => transmission(e, p.height, p.width, p.gap);
      const peaks = resonances(p);
      return {
        axis: 'incident energy E', domain: [0.01, 8], yMax: 1, marker: p.energy, peaks,
        curves: { 'two slabs': evaluate, 'one slab': e => transmission(e, p.height, p.width) },
        stats: { ...transmissionStats(evaluate(p.energy)), 'first peak E': number(peaks[0]) },
      };
    },
  },
  squeezing: {
    name: 'squeezing', title: 'trade position for momentum',
    fields: { r: field('squeeze r', 0.75, -0.9, 0.9, 0.01), time: field('time', 0, 0, 6.28, 0.01) },
    animate: 'time', action: 'load in 3d',
    theory: 'unit oscillator · Δx² Δp² − cov(x,p)² = ¼',
    text: 'the squeezed vacuum rotates in phase space. after a quarter cycle the two widths swap. between these instants x and p are correlated, so their uncertainty product can exceed ½ even for a pure Gaussian.',
    transfer: '3d starts at t = 0 with the selected squeeze along x. the other axes remain in the ground state.',
    evaluate(p) {
      const s = squeeze(p.r, p.time);
      return {
        axis: 'x or p', domain: [-5, 5], marker: 0,
        curves: { 'position density': s.position, 'momentum density': s.momentum },
        stats: { 'Δx': number(s.dx), 'Δp': number(s.dp), 'Δx Δp': number(s.dx * s.dp), 'cov(x,p)': number(s.covariance) },
      };
    },
  },
  revival: {
    name: 'wave revival', title: 'a packet reassembles',
    fields: {
      fraction: field('time / revival time', 0.25, 0, 1, 0.0001),
      length: field('box length', 8, 4, 14, 0.5), origin: field('launch x / length', 0.27, 0.15, 0.85, 0.01),
      modes: field('central mode', 10, 5, 18, 1),
    },
    animate: 'fraction', action: 'open this instant in 3d',
    theory: 'infinite well · Eₙ = π²n² / (2L²) · T = 4L² / π',
    text: 'forty standing waves make this packet. at half the revival time the density is mirrored. at one full revival every phase returns. fidelity measures the squared overlap with the initial wave.',
    transfer: '3d keeps this time and all forty complex amplitudes. x is shifted by −L/2 to centre the cube. y and z start in their ground modes. the box walls reflect the wave.',
    evaluate(p) {
      const s = revival(p);
      return {
        axis: 'position x', domain: [0, p.length], marker: p.origin * p.length,
        curves: { density: x => s.density(x), 'initial density': x => s.density(x, true) },
        stats: { fidelity: pct(s.fidelity), time: number(s.period * p.fraction), 'revival time': number(s.period) },
      };
    },
  },
  beating: {
    name: 'quantum beating', title: 'two states, one rhythm',
    fields: { time, excited: field('excited fraction', 0.5, 0, 1, 0.01), phase, omega: field('trap frequency', 1, 0.5, 2, 0.05) },
    animate: 'time', action: 'load in 3d',
    theory: 'harmonic superposition · |ψ⟩ = √(1−v) |0⟩ + √v exp(i(φ−ωt)) |1⟩',
    text: 'the energy populations stay fixed. their interference shifts the position density from side to side once per beat period. choose a single eigenstate to stop the motion.',
    transfer: '3d prepares the chosen initial superposition at t = 0, with the transverse oscillators in their ground states.',
    evaluate(p) {
      const s = beat(p);
      const mixed = beat({ ...p, time: 0, phase: 0.5 });
      return {
        axis: 'position x', domain: [-5, 5], marker: s.mean, curves: { density: s.density, 'incoherent mixture': mixed.density },
        stats: { 'mean x': number(s.mean), 'beat period': number(s.period), 'energy gap': number(p.omega) },
      };
    },
  },
  wells: {
    name: 'double well', title: 'tunnelling between wells',
    fields: { time, coupling: field('coupling J', 0.4, 0.1, 1, 0.01), bias: field('energy bias ε', 0, -2, 2, 0.01) },
    animate: 'time', action: 'release into 3d',
    theory: 'two sites · H = ε σᶻ / 2 − J σˣ',
    text: 'a particle starts in the left well. at zero bias it transfers fully to the right. increase the energy difference to suppress transfer and shorten the oscillation period.',
    transfer: 'release maps the two complex amplitudes onto orthogonal packets at x = ±2. at release the wells switch off and the 3d free-flight clock starts at zero. watch the relative phase affect the overlap.',
    evaluate(p) {
      const s = wells(p);
      return {
        axis: 'time t', domain: [0, 20], yMax: 1, marker: p.time,
        curves: { 'right well': s.right, 'left well': t => 1 - s.right(t) },
        stats: { 'right well': pct(s.right(p.time)), 'max transfer': pct(s.limit), 'energy gap': number(s.splitting), period: number(s.period) },
      };
    },
  },
  lattice: {
    name: 'bloch oscillations', title: 'motion in an optical lattice',
    fields: {
      time, hopping: field('hopping J', 0.4, 0.1, 1, 0.01), force: field('force F', 0.5, 0.25, 1, 0.01),
      period: field('lattice spacing d', 2, 1, 3, 0.05),
    },
    animate: 'time', action: 'release into 3d',
    theory: 'single band · E(k) = −2J cos(kd) · k(t) = Ft',
    text: 'a narrow distribution in quasimomentum starts at k = 0. its velocity reverses at the band edge despite a constant force. this tight-binding estimate neglects interband transitions.',
    transfer: 'the curve follows a single quasimomentum. release evolves a gaussian packet of width 1.25 sites in the same tilted band. it then switches off the lattice and force. free flight starts at t = 0 on the retained sites.',
    evaluate(p) {
      const s = bloch(p);
      return {
        axis: 'time t', domain: [0, 20], marker: p.time, curves: { displacement: s.displacement },
        stats: { displacement: number(s.displacement(p.time)), velocity: number(s.velocity(p.time)), 'bloch period': number(s.period) },
      };
    },
  },
  drive: {
    name: 'driven oscillator', title: 'driving a trap at resonance',
    fields: { frequency: field('drive frequency ν', 1, 0, 2, 0.01), force: field('drive amplitude', 0.3, 0.05, 0.5, 0.01), time: { ...time, value: 15 } },
    animate: 'frequency', action: 'load in 3d',
    theory: 'unit oscillator · H = (p² + x²)/2 − Fx cos(νt)',
    text: 'start in the ground state and drive for the chosen time. the curve gives energy gained in the undriven trap, measured in quanta. longer drives narrow the response around the natural frequency of one.',
    transfer: '3d starts at t = 0. the graph excludes the drive potential and both transverse axes. before the wave reaches the edges, the expected 3d total energy is the plotted trap energy + 1 − F⟨x⟩ cos(νt).',
    evaluate(p) {
      const s = driven(p.frequency, p.force, p.time);
      return {
        axis: 'drive frequency ν', domain: [0, 2], marker: p.frequency,
        curves: { 'mean quanta': nu => driven(nu, p.force, p.time).quanta },
        stats: { 'mean quanta': number(s.quanta), 'mean x': number(s.x), 'mean p': number(s.p), 'x trap energy': number(s.quanta + 0.5) },
      };
    },
  },
  scattering: {
    name: 'scattering', title: 'where does the wave scatter?',
    fields: {
      width: field('gaussian width a', 0.75, 0.5, 1.5, 0.05), k: field('incident k', 2, 1.5, 4, 0.05),
      angle: field('cone half-angle', 30, 0, 180, 1, '°'),
    },
    animate: 'angle', action: 'load in 3d',
    theory: 'first born approximation · p(θ) ∝ sin θ exp(−4k²a² sin²(θ/2))',
    text: 'the curve predicts the angle distribution among scattered particles from a plane wave hitting a weak gaussian hill. each angular ring includes its solid angle. higher momenta favour smaller angles.',
    transfer: '3d launches a finite beam at a hill of height 0.04. the unscattered beam dominates the total density. the cone control only reads the analytical curve.',
    evaluate(p) {
      const s = scattering(p);
      return {
        axis: 'polar angle θ (degrees)', domain: [0, 180], marker: p.angle,
        curves: { 'probability per radian': angle => s.density(angle * Math.PI / 180) },
        stats: { 'inside cone': pct(s.cone(p.angle * Math.PI / 180)), 'peak angle': number(degrees(s.peak)) + '°', 'incident energy': number(p.k ** 2 / 2) },
      };
    },
  },
};

export function defaults(id) {
  return Object.fromEntries(Object.entries(catalogue[id].fields).map(([k, f]) => [k, f.value]));
}

export function recipeHash(id, values) {
  return '#experiment=' + encodeURIComponent(JSON.stringify({ id, values }));
}

export function readRecipe(hash) {
  const fallback = { id: 'slits', values: defaults('slits') };
  if (!hash?.startsWith('#experiment=')) return fallback;
  if (hash.length < 2048) {
    try {
      const { id, values } = JSON.parse(decodeURIComponent(hash.slice(12)));
      if (Object.hasOwn(catalogue, id) && typeof id === 'string') {
        const safe = defaults(id);
        for (const [key, { min, max, step }] of Object.entries(catalogue[id].fields)) {
          const value = values[key];
          const steps = (value - min) / step;
          if (!Number.isFinite(value) || value < min || value > max || Math.abs(steps - Math.round(steps)) > 1e-6) {
            throw new RangeError();
          }
          safe[key] = value;
        }
        return { id, values: safe };
      }
    } catch {
      // A malformed URL must never inject data into a model or 3d state.
    }
  }
  return { ...fallback, error: 'this experiment link is invalid. showing the default double slit.' };
}
