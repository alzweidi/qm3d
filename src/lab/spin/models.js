// Analytical models. ℏ = 1 throughout. Angles in radians, complex numbers [re, im].
const { sin, cos, exp, hypot, PI } = Math;
const probability = p => Math.min(1, Math.max(0, p));
const polar = (r, phi) => [r * cos(phi), r * sin(phi)];

// exp(-i ωt n·σ / 2) acting on a pure spinor. The field axis lies in xz.
export function precess({ theta, phi, tilt, omega, t }) {
  const a = cos(theta / 2);
  const [b, c] = polar(sin(theta / 2), phi);
  const half = omega * t / 2;
  const u = cos(half), x = sin(half) * sin(tilt), z = sin(half) * cos(tilt);
  const up = [u * a + x * c, -z * a - x * b];
  const down = [u * b - z * c, u * c + z * b - x * a];
  const [ar, ai] = up, [br, bi] = down;
  const vector = [
    2 * (ar * br + ai * bi),
    2 * (ar * bi - ai * br),
    ar * ar + ai * ai - br * br - bi * bi,
  ];
  return { up, down, vector, positive: vector.map(v => probability((1 + v) / 2)) };
}

// Ideal neutral beam, impulsive linear potentials ∓Fz for the first τ time units.
// A linear potential translates a minimum-uncertainty packet without changing
// its free spreading. Orthogonal spin labels remove interference in position.
export function splitBeam({ theta, force, duration, mass, sigma, t }) {
  const elapsed = Math.min(t, duration);
  const centre = force * elapsed * (t - elapsed / 2) / mass;
  const width = hypot(sigma, t / (2 * mass * sigma));
  const up = cos(theta / 2) ** 2;
  const scale = 1 / (Math.sqrt(2 * PI) * width);
  const gaussian = z => scale * exp(-0.5 * (z / width) ** 2);
  return {
    centre, width, up,
    density: z => [up * gaussian(z - centre), (1 - up) * gaussian(z + centre)],
  };
}

// Static flux through the inaccessible interior. f = qΦ/h, q = +1.
// The equal-arm interferometer and closed ring are distinct experiments.
export function fluxLoop({ flux, radius, mode, offset }) {
  const phase = 2 * PI * flux;
  const momentum = (mode - flux) / radius;
  return {
    phase,
    potential: flux / radius,
    momentum,
    energy: momentum ** 2 / 2, // mass = 1
    bright: cos((phase + offset) / 2) ** 2,
  };
}

// ρ(0) = v |ψ⟩⟨ψ| + (1 − v) I/4. Independent phase damping of the
// two spins at rate γ each preserves populations and damps ρ₀₃ by exp(−2γt).
export function spinPair({ theta, phi, visibility, rate, t, alpha, beta }) {
  const noise = (1 - visibility) / 4;
  const first = noise + visibility * cos(theta) ** 2;
  const last = noise + visibility * sin(theta) ** 2;
  const magnitude = visibility * cos(theta) * sin(theta) * exp(-2 * rate * t);
  const [re, im] = polar(magnitude, -phi);
  const zero = [0, 0];
  const matrix = [
    [[first, 0], zero, zero, [re, im]],
    [zero, [noise, 0], zero, zero],
    [zero, zero, [noise, 0], zero],
    [[re, -im], zero, zero, [last, 0]],
  ];
  // Project onto signs of (sin α, 0, cos α)·σ and (sin β, 0, cos β)·σ.
  const a = (first - last) * cos(alpha), b = (first - last) * cos(beta);
  const correlation = visibility * cos(alpha) * cos(beta) + 2 * re * sin(alpha) * sin(beta);
  const joint = (s, r) => probability((1 + s * a + r * b + s * r * correlation) / 4);
  return {
    matrix, correlation,
    outcomes: [joint(1, 1), joint(1, -1), joint(-1, 1), joint(-1, -1)],
    purity: first ** 2 + last ** 2 + 2 * (noise ** 2 + magnitude ** 2),
    concurrence: probability(2 * (magnitude - noise)),
  };
}
