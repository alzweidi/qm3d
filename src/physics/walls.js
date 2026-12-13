// hard faces fall between cell centres. blocked cells have no degrees of freedom.
import { rustAction, rustEnergy } from '../engine/methods.js';
import { confinedStep } from '../engine/periodic.js';
import { current as rustCurrent } from '../engine/diagnostics.js';
import { fft1d } from './fft.js';
import { buildPotential } from './potentials.js';
import { calculateNorm, createAbsorbingBoundary, renormalize, validateDomainSize, validateGridSize } from './quantum.js';

export function wallMask(coord, model) {
  const mask = new Float64Array(coord.length ** 3);
  if (model.id === 'free') return mask;
  if (model.id !== 'doubleSlit') throw new RangeError('hard boundaries need an empty box or a slit wall');
  buildPotential(mask, coord, model.id, { ...model.params, height: 1 }, 1, model.centre);
  if (!mask.includes(1)) throw new RangeError('no wall cells on this grid');
  return mask;
}

// apply the same half-cosine taper once at launch for every opening.
// keep its physical width fixed under refinement.
export function confineIncident(real, imaginary, coord, L, model) {
  const n = coord.length, q = 'xyz'.indexOf(model.params?.axis ?? 'x');
  const edge = (model.centre?.[q] ?? 0) - (model.params?.width ?? 1) / 2;
  const window = coord.map(x => Math.sin(Math.PI * Math.min(0.5, Math.max(0, edge - x))) ** 2);
  const stride = n ** q;
  for (let i = 0; i < real.length; i++) {
    const w = window[Math.floor(i / stride) % n];
    real[i] *= w;
    imaginary[i] *= w;
  }
  renormalize(real, imaginary, (L / n) ** 3);
}

// odd reflection at both Dirichlet faces diagonalises each axis on a doubled
// periodic line. the alternating sine mode lands at Nyquist.
function boxAxis(n, L, mass, dt, axis) {
  const size = 2*n, stride = n ** axis;
  const x = new Float64Array(size), y = new Float64Array(size);
  const energies = x.map((_, i) => (Math.PI * Math.min(i, size-i) / L) ** 2 / (2*mass));
  const c = energies.map(e => Math.cos(dt*e)), s = energies.map(e => -Math.sin(dt*e));
  return (real, imag, measure, image) => {
    let energy = 0;
    for (let line = 0; line < n*n; line++) {
      const start = line % stride + Math.floor(line / stride) * n * stride;
      for (let j = 0, i = start; j < n; j++, i += stride) {
        x[j] = real[i];
        y[j] = imag[i];
        x[size-1-j] = -real[i];
        y[size-1-j] = -imag[i];
      }
      fft1d(x, y);
      if (measure) {
        for (let j = 0; j < size; j++) energy += energies[j] * (x[j] ** 2 + y[j] ** 2);
        if (image) {
          for (let j = 0; j < size; j++) { x[j] *= energies[j]; y[j] *= energies[j]; }
          fft1d(x, y, true);
          for (let j = 0, i = start; j < n; j++, i += stride) {
            image.re[i] += x[j];
            image.im[i] += y[j];
          }
        }
        continue;
      }
      for (let j = 0; j < size; j++) {
        const a = x[j], b = y[j];
        x[j] = c[j]*a - s[j]*b;
        y[j] = s[j]*a + c[j]*b;
      }
      fft1d(x, y, true);
      for (let j = 0, i = start; j < n; j++, i += stride) {
        real[i] = x[j];
        imag[i] = y[j];
      }
    }
    return energy / (2*size);
  };
}

// use D = tridiag(−1, 2, −1) with odd ghost values at both faces.
// each segment has T = (I − D/12)⁻¹ D / (2 m dx²).
// factor I + (−1/12 + i h/(4 m dx²)) D once per segment length.
// h = 0 gives the Hamiltonian action for energy measurements.
function factors(length, a) {
  const r = new Float64Array(length), t = new Float64Array(length);
  const u = new Float64Array(length), v = new Float64Array(length);
  const b = -1/12;
  let p = 0, q = 0;
  for (let j = 0; j < length; j++) {
    const d = 2 + (j === 0) + (j === length-1);
    const x = 1 + b*(d-p) + a*q, y = a*(d-p) - b*q;
    const den = x*x + y*y;
    r[j] = x / den;
    t[j] = -y / den;
    p = u[j] = b*r[j] - a*t[j];
    q = v[j] = a*r[j] + b*t[j];
  }
  return { r, t, u, v };
}

function slitAxis(n, dx, mass, h, axis, mask) {
  const stride = n ** axis, scale = 1/(2*mass*dx*dx), a = h*scale/2;
  const segments = new Map();
  for (let line = 0; line < n*n; line++) {
    let i = line % stride + Math.floor(line / stride) * n * stride;
    let length = 0;
    for (let j = 0; j <= n; j++, i += stride) {
      if (j < n && !mask[i]) { length++; continue; }
      if (!length) continue;
      if (!segments.has(length)) segments.set(length, {
        starts: [], evolve: factors(length, a), measure: factors(length, 0),
      });
      segments.get(length).starts.push(i - length*stride);
      length = 0;
    }
  }
  const x = new Float64Array(n), y = new Float64Array(n);
  return (real, imag, measure, image) => {
    let energy = 0;
    for (const [length, group] of segments) {
      const { r, t, u, v } = measure ? group.measure : group.evolve;
      for (const start of group.starts) {
        let pr = 0, pi = 0;
        for (let j = 0, i = start; j < length; j++, i += stride) {
          const d = 2 + (j === 0) + (j === length-1);
          const re = d*real[i] - (j ? real[i-stride] : 0) - (j+1 < length ? real[i+stride] : 0);
          const im = d*imag[i] - (j ? imag[i-stride] : 0) - (j+1 < length ? imag[i+stride] : 0);
          x[j] = r[j]*re - t[j]*im + u[j]*pr - v[j]*pi;
          y[j] = t[j]*re + r[j]*im + v[j]*pr + u[j]*pi;
          pr = x[j];
          pi = y[j];
        }
        pr = pi = 0;
        for (let j = length-1, i = start+j*stride; j >= 0; j--, i -= stride) {
          const re = x[j] + u[j]*pr - v[j]*pi;
          const im = y[j] + v[j]*pr + u[j]*pi;
          pr = re;
          pi = im;
          if (measure) {
            energy += real[i]*re + imag[i]*im;
            if (image) {
              image.re[i] += scale * re;
              image.im[i] += scale * im;
            }
          } else {
            real[i] += 2*a*im;
            imag[i] -= 2*a*re;
          }
        }
      }
    }
    return energy * scale;
  };
}

export function hardEvolution(coord, L, model, mass, dt, width, strength) {
  validateDomainSize(L, 'hardEvolution');
  validateGridSize(coord.length);
  const n = coord.length, dx = L/n, mask = wallMask(coord, model);
  const cap = width > 0 && strength > 0 ? createAbsorbingBoundary(n, width).map(w => Math.exp(-dt*strength*w/2)) : null;
  // callers can construct a confined solver without setting the UI's hardWall flag.
  const hamiltonian = { N:n, L, mass, model:{ id:model.id, hardWall:true } };
  const box = model.id === 'free';
  const lambda = dt/(4*mass*dx*dx);
  if (!Number.isFinite(box ? 2*lambda*Math.PI*Math.PI : 16*lambda*lambda)) {
    throw new RangeError('invalid grid spacing or time step');
  }
  const q = box ? 0 : 'xyz'.indexOf(model.params?.axis ?? 'x');
  const axes = [0, 1, 2].map(i => box ? boxAxis(n, L, mass, dt, i)
    : slitAxis(n, dx, mass, i === 0 ? dt/2 : dt, (q+i)%3, mask));
  // the kinetic term along the slit commutes with the other two
  const stages = box ? axes : [axes[0], axes[1], axes[0], axes[2]];
  function damp(real, imag) {
    for (let i = 0; i < cap.length; i++) {
      real[i] *= cap[i];
      imag[i] *= cap[i];
    }
  }
  function step(real, imag, time) {
    for (let i = 0; i < mask.length; i++) {
      if (mask[i] && (real[i] !== 0 || imag[i] !== 0)) throw new RangeError('the new hard wall overlaps the wave. launch a fresh beam');
    }
    if (confinedStep(real, imag, n, box ? 3 : q, lambda, mask, cap)) return time + dt;
    if (cap) damp(real, imag);
    for (const stage of stages) stage(real, imag, false);
    if (cap) damp(real, imag);
    return time + dt;
  }
  function kinetic(real, imag) {
    const energy = rustEnergy(hamiltonian,mask,real,imag);
    if (energy != null) return energy;
    const norm = calculateNorm(real, imag, 1);
    return axes.reduce((sum, apply) => sum + apply(real, imag, true), 0) / norm;
  }
  // the Chebyshev recurrence reuses both output buffers. keep them separate from the inputs.
  function complexAction(real, imaginary, re, im) {
    if (rustAction(hamiltonian,mask,real,imaginary,re,im)) return;
    re.fill(0);
    im.fill(0);
    const image = { re, im };
    for (const apply of axes) apply(real, imaginary, true, image);
  }
  function action(real) {
    const re = new Float64Array(real.length);
    complexAction(real, new Float64Array(real.length), re, new Float64Array(real.length));
    return re;
  }
  // recover flux per segment from j_right − j_left = −2 dx Im(ψ* T_axis ψ).
  // hard faces have zero flux. average adjacent faces for display.
  let scratch;
  function current(real, imag, jx, jy, jz) {
    if (rustCurrent(n, L, real, imag, jx, jy, jz, mass, mask, box)) return mask;
    scratch ??= { re: new Float64Array(real.length), im: new Float64Array(real.length) };
    const { re, im } = scratch;
    for (let axis = 0; axis < 3; axis++) {
      re.fill(0);
      im.fill(0);
      axes[(axis + 3 - q) % 3](real, imag, true, scratch);
      const out = [jx, jy, jz][axis], stride = n ** axis;
      for (let line = 0; line < n*n; line++) {
        const start = line % stride + Math.floor(line / stride)*n*stride;
        let left = 0;
        for (let j = 0, i = start; j < n; j++, i += stride) {
          const end = j === n-1 || mask[i] || mask[i+stride];
          const right = end ? 0 : left - 2*dx*(real[i]*im[i] - imag[i]*re[i]);
          out[i] = (left + right)/2;
          left = right;
        }
      }
    }
    return mask;
  }
  return { sample: () => mask, step, kinetic, action, complexAction, current, dynamic: false };
}
