// Reduced experiments in ℏ = m = 1. No stochastic sampling.
const { PI, sin, cos, exp, sqrt, hypot, abs } = Math;
const tau = 2 * PI;
const sinc = x => x === 0 ? 1 : sin(x) / x;

// Transfer (ψ, ψ') across a constant segment. Using the real basis permits
// propagating, evanescent and zero-wave-number segments in the same product.
function segment(energy, height, width) {
  const q2 = 2 * (energy - height);
  const q = sqrt(abs(q2));
  const a = q2 < 0 ? Math.cosh(q * width) : cos(q * width);
  const b = q === 0 ? width : (q2 < 0 ? Math.sinh(q * width) : sin(q * width)) / q;
  return [a, b, -q2 * b, a];
}

function multiply([a, b, c, d], [e, f, g, h]) {
  return [a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h];
}

// Mirror symmetry makes M₁₁ = M₂₂. The remaining real mismatch is zero at
// perfect transmission. This form avoids subtraction between large intensities.
function mismatch(energy, height, width, gap) {
  const slab = segment(energy, height, width);
  const matrix = gap === undefined ? slab : multiply(multiply(slab, segment(energy, 0, gap)), slab);
  const k = sqrt(2 * energy);
  return (matrix[1] * k + matrix[2] / k) / 2;
}

export function transmission(energy, height, width, gap) {
  return 1 / (1 + mismatch(energy, height, width, gap) ** 2);
}

// Explicitly sample narrow resonances instead of relying on plot resolution.
export function resonances({ height, width, gap }) {
  const f = energy => mismatch(energy, height, width, gap);
  const peaks = [];
  for (let i = 1; i < 800; i++) {
    let a = i / 100, b = (i + 1) / 100;
    if (f(a) === 0) peaks.push(a);
    if (f(a) * f(b) >= 0) continue;
    for (let n = 0; n < 44; n++) {
      const mid = (a + b) / 2;
      if (f(a) * f(mid) <= 0) b = mid;
      else a = mid;
    }
    peaks.push((a + b) / 2);
  }
  return peaks;
}

// Rectangular apertures, equal probability, pure path marker states.
// u = aX/(λz), separation in slit widths. The integral over u is one.
export function slitPattern({ spacing, marker, phase }) {
  const visibility = sqrt(1 - marker ** 2);
  const envelope = u => sinc(PI * u) ** 2;
  return {
    visibility, envelope,
    density: u => envelope(u) * (1 + visibility * cos(tau * spacing * u - phase * PI)),
  };
}

export function squeeze(r, t) {
  const narrow = exp(-2 * r) / 2, broad = exp(2 * r) / 2;
  const dx = sqrt(narrow * cos(t) ** 2 + broad * sin(t) ** 2);
  const dp = sqrt(broad * cos(t) ** 2 + narrow * sin(t) ** 2);
  const covariance = (broad - narrow) * sin(t) * cos(t);
  const gaussian = sigma => x => exp(-0.5 * (x / sigma) ** 2) / (sqrt(tau) * sigma);
  return { dx, dp, covariance, position: gaussian(dx), momentum: gaussian(dp) };
}

// Finite, exactly normalised superposition of standing waves on (0, L).
// A sine factor in the coefficients localises the initial packet near x₀.
export function revival({ length, origin, modes, fraction }) {
  const weights = Array.from({ length: 40 }, (_, i) => {
    const n = i + 1;
    return sin(PI * n * origin) * exp(-0.25 * ((n - modes) / 2.8) ** 2);
  });
  const norm = hypot(...weights);
  let overlapRe = 0, overlapIm = 0;
  const terms = weights.map((weight, i) => {
    const n = i + 1;
    const angle = tau * n ** 2 * fraction;
    const c = weight / norm;
    const re = c * cos(angle), im = -c * sin(angle);
    overlapRe += c * re;
    overlapIm += c * im;
    return { k: PI * n / length, re, im, c };
  });
  function wave(x, initial = false) {
    let a = 0, b = 0;
    for (const { k, re, im, c } of terms) {
      const basis = sin(k * x);
      a += (initial ? c : re) * basis;
      b += initial ? 0 : im * basis;
    }
    return [a * sqrt(2 / length), b * sqrt(2 / length)];
  }
  const density = (x, initial) => hypot(...wave(x, initial)) ** 2;
  return { wave, density, fidelity: overlapRe ** 2 + overlapIm ** 2, period: 4 * length ** 2 / PI };
}

// Harmonic 1d ground + first excited state. The y and z oscillators remain in |0⟩.
export function beat({ excited, phase, time, omega }) {
  const c0 = sqrt(1 - excited), c1 = sqrt(excited);
  const angle = PI * phase - omega * time;
  function wave(x) {
    const envelope = (omega / PI) ** 0.25 * exp(-omega * x * x / 2);
    const first = c1 * sqrt(2 * omega) * x;
    return [envelope * (c0 + first * cos(angle)), envelope * first * sin(angle)];
  }
  return {
    wave, density: x => hypot(...wave(x)) ** 2,
    mean: sqrt(2 / omega) * c0 * c1 * cos(angle), period: tau / omega,
  };
}

export function wells({ coupling, bias }) {
  const splitting = hypot(2 * coupling, bias);
  const limit = (2 * coupling / splitting) ** 2;
  return { splitting, limit, right: t => limit * sin(splitting * t / 2) ** 2, period: tau / splitting };
}

export function bloch({ hopping, force, period }) {
  const frequency = abs(force * period);
  return {
    frequency,
    period: tau / frequency,
    displacement: t => 2 * hopping / force * (1 - cos(frequency * t)),
    velocity: t => 2 * hopping * period * sin(force * period * t),
  };
}

// Unit natural frequency, ground state at t=0. Integrate F cos(νt) exp(it)
// exactly using midpoint-phase sinc factors, including the ν = 1 limit.
export function driven(frequency, force, t) {
  let re = 0, im = 0;
  for (const w of [1 + frequency, 1 - frequency]) {
    const angle = w * t / 2;
    const amplitude = force * t / 2 * sinc(angle);
    re += amplitude * cos(angle);
    im += amplitude * sin(angle);
  }
  return { quanta: (re ** 2 + im ** 2) / 2, x: sin(t) * re - cos(t) * im, p: cos(t) * re + sin(t) * im };
}

// Conditional polar angle density in first Born approximation for
// V = V₀ exp(−r²/(2a²)). Integrating over azimuth supplies the sin θ factor.
export function scattering({ width, k }) {
  const b = 2 * (width * k) ** 2;
  const norm = -Math.expm1(-2 * b);
  const density = theta => b * sin(theta) * exp(-b * (1 - cos(theta))) / norm;
  const cone = theta => -Math.expm1(-b * (1 - cos(theta))) / norm;
  const peak = Math.acos(2 * b / (1 + hypot(1, 2 * b)));
  return { density, cone, peak };
}
