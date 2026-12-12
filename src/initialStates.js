import { renormalize } from './physics/quantum.js';

// Packets and the knot scale with the box. The oscillator has a fixed
// length scale of one simulation unit at ħ = m = ω = 1.
export function seedWave(kind, real, imaginary, coord, L) {
  const n = coord.length;
  const positions = kind === 'orbital' ? coord : Array.from(coord, x => x / L);
  let i = 0;
  for (const z of positions) {
    for (const y of positions) {
      for (const x of positions) {
        if (kind === 'vortex') {
          // The two modes have opposite winding numbers ±2 around z.
          // (x ± iy)² exp(ikz) gives four helical fringes when superposed.
          const u = x*x - y*y;
          const v = 2*x*y;
          const envelope = Math.exp(-0.5 * ((x*x + y*y) / 0.16**2 + (z / 0.25)**2));
          const a = 12.5*z + 1.45;
          const b = -12.5*z + 1.45;
          const ratio = 0.73;
          real[i] = envelope * (u*Math.cos(a) - v*Math.sin(a) + ratio*(u*Math.cos(b) + v*Math.sin(b)));
          imaginary[i] = envelope * (u*Math.sin(a) + v*Math.cos(a) + ratio*(u*Math.sin(b) - v*Math.cos(b)));
        } else if (kind === 'linked') {
          // Two perpendicular circles. Each passes once through the other's
          // disk. The positive envelope preserves the zeros of both factors.
          const radius = 0.234, centre = radius / 2;
          // Round the radial coordinate at the axes without shifting either zero.
          const smooth = 0.05, radial = Math.hypot(radius, smooth);
          const a = Math.hypot(x + centre, y, smooth) - radial;
          const b = Math.hypot(x - centre, z, smooth) - radial;
          const d1 = a*a + z*z, d2 = b*b + y*y;
          const width2 = 0.041 ** 2;
          const envelope = Math.exp(-0.5 * d1 / width2) / Math.sqrt(d2 + width2)
            + Math.exp(-0.5 * d2 / width2) / Math.sqrt(d1 + width2);
          real[i] = envelope * (a*b - z*y);
          imaginary[i] = envelope * (a*y + z*b);
        } else if (kind === 'trefoil') {
          // Inverse stereographic projection onto |u|² + |v|² = 1.
          // u³ / (√3/2)³ = v² / (1/2)² gives a single (2,3) torus knot.
          const a = 0.235;
          const radius2 = x*x + y*y + z*z;
          const d = radius2 + a*a;
          const ur = 2*a*x / d, ui = 2*a*y / d;
          const vr = (radius2 - a*a) / d, vi = 2*a*z / d;
          const c = 2 / (3 * Math.sqrt(3));
          const re = c*ur*(ur*ur - 3*ui*ui) - (vr*vr - vi*vi);
          const im = c*ui*(3*ur*ur - ui*ui) - 2*vr*vi;
          // A positive envelope concentrates probability near |u|² = 3/4
          // and sharpens the bright braid without changing zeros or winding.
          const offset = d * (1 - (4 / 3) * (ur*ur + ui*ui));
          const envelope = Math.exp(-0.5 * (offset / 0.0235)**2) * (0.125 + re*re + im*im);
          real[i] = envelope * re;
          imaginary[i] = envelope * im;
        } else if (kind === 'orbital') {
          // The ℓ = 4 harmonics with m = ±2 about y, mixed 3:1.
          // Their shared quadratic factor puts nodes on a double cone.
          const transverse = x*x + z*z;
          const envelope = (transverse - 6*y*y) * Math.exp(-0.5 * (transverse + y*y));
          real[i] = envelope * (z*z - x*x);
          imaginary[i] = envelope * z*x;
        } else if (kind === 'collision') {
          const transverse = Math.exp(-0.5 * (y*y + z*z) / 0.16**2);
          const left = Math.exp(-0.5 * ((x + 0.2) / 0.12)**2);
          const right = Math.exp(-0.5 * ((x - 0.2) / 0.12)**2);
          real[i] = transverse * (left + right) * Math.cos(24*x);
          imaginary[i] = transverse * (left - right) * Math.sin(24*x);
        } else {
          const envelope = Math.exp(-0.5 * ((x*x + z*z) / 0.205**2 + (y / 0.13)**2));
          const phase = 3.2*x - 3.5*y - 1.25*z;
          real[i] = envelope * Math.cos(phase);
          imaginary[i] = envelope * Math.sin(phase);
        }
        i++;
      }
    }
  }
  renormalize(real, imaginary, (L / n)**3);
}
