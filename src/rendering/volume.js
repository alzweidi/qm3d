import * as THREE from 'three';
import { calculateNorm } from '../physics/quantum.js';
import { createReconstruction } from './reconstruct.js';
import { createSectionSampler, createWallSection } from './section.js';
import { createVortices } from './vortices.js';
import { createFlow } from './flow.js';
import { phaseRamp } from './shaders.js';

const vertexShader = `
  varying vec3 worldPosition;
  void main() {
    worldPosition = (modelMatrix * vec4(position, 1.0)).xyz;
    gl_Position = projectionMatrix * viewMatrix * vec4(worldPosition, 1.0);
  }
`;

const fragmentShader = `
  uniform highp sampler3D field;
  uniform float lengthScale;
  uniform float cell;
  uniform float offset;
  uniform float exposure;
  uniform bool phaseEnabled;
  uniform bool contours;
  uniform bool vortices;
  uniform bool surface;
  uniform bool slice;
  uniform highp sampler2D plane;
  uniform int axis;
  uniform float planePeak;
  uniform float section;
  uniform int clipAxis;
  uniform float cutOffset;
  uniform bool cutFlip;
  uniform int screenNormal;
  uniform float screenPosition;
  uniform bool hardWall;
  uniform int barCount;
  uniform vec3 barLo[3];
  uniform vec3 barHi[3];
  uniform float fraction;
  uniform float peak;
  varying vec3 worldPosition;

  ${phaseRamp}

  // Dirichlet samples live at the native cell centres. The filtered
  // fraction of a rectangular obstacle is separable along its three axes.
  // Remove this weight before tapering ψ to zero at the actual cell face.
  // This matches createWallSection, including at the aperture corners.
  vec4 waveAt(vec3 uv) {
    vec4 value = texture(field, uv);
    if (!hardWall) return value;
    float n = lengthScale / cell;
    vec3 p = n * uv;
    vec3 edge = clamp(2.0 * min(p, n-p), 0.0, 1.0);
    float gain = edge.x * edge.y * edge.z;
    vec3 c = clamp(p, 0.5, n - 0.5);
    float weight = 1.0;
    for (int i = 0; i < 3; i++) {
      if (i >= barCount) break;
      vec3 distanceToBar = max(barLo[i] - p, p - barHi[i]);
      float d = max(max(distanceToBar.x, distanceToBar.y), distanceToBar.z);
      gain *= clamp(2.0 * d, 0.0, 1.0);
      vec3 coverage = clamp(0.5 - max(barLo[i] - c, c - barHi[i]), 0.0, 1.0);
      weight -= coverage.x * coverage.y * coverage.z;
    }
    if (gain <= 0.0 || weight <= 0.0) return vec4(0.0);
    // Interpolate density independently. Squaring the interpolated
    // complex amplitude produces false bands on a travelling plane wave.
    return vec4(value.r * gain * gain / weight, value.yz * (gain / weight), value.a);
  }

  vec3 tint(vec3 sampleValue) {
    vec2 psi = sampleValue.yz;
    if (!phaseEnabled) return vec3(0.28, 0.75, 1.0);
    if (dot(psi, psi) < 1e-12) return vec3(0.8);
    vec3 colour = phaseColour(atan(psi.y, psi.x) / 6.2831853 + 0.5);
    return sRGBTransferEOTF(vec4(colour, 1.0)).rgb;
  }

  // Central differences of the sampled density, pointing out of each lobe.
  vec3 normalAt(vec3 uv) {
    vec3 d = vec3(cell / lengthScale, 0.0, 0.0);
    vec3 gradient = vec3(
      waveAt(uv - d.xyz).r - waveAt(uv + d.xyz).r,
      waveAt(uv - d.yxz).r - waveAt(uv + d.yxz).r,
      waveAt(uv - d.yzx).r - waveAt(uv + d.yzx).r
    );
    return gradient / max(length(gradient), 1e-10);
  }

  // Restrict the Fourier interpolant to a plane, then shade it at the
  // ray hit. Contours are at 5, 25, 50 and 75% of this section's maximum.
  vec4 crossSection(vec3 ray) {
    if (abs(ray[axis]) < 1e-7) discard;
    float t = (section * lengthScale - cameraPosition[axis]) / ray[axis];
    vec3 point = (cameraPosition + ray * t) / lengthScale + 0.5;
    vec2 uv = axis == 0 ? point.yz : axis == 1 ? point.xz : point.xy;
    vec2 border = min(uv, 1.0 - uv);
    if (hardWall) point[axis] = section + 0.5;
    vec3 value = hardWall ? waveAt(point).rgb : texture(plane, uv).rgb;
    float ratio = value.r / max(planePeak, 1e-8);
    float width = max(1e-6, length(vec2(dFdx(ratio), dFdy(ratio))));
    vec2 pixel = max(fwidth(uv), vec2(1e-6));
    // Draw only the intersection with the downstream measurement plane.
    // Keep the dashes anchored in world coordinates when orbiting.
    float guide = 0.0;
    if (screenNormal >= 0 && axis != screenNormal) {
      float across = point[screenNormal] - screenPosition;
      float along = point[3 - axis - screenNormal] * 30.0;
      float line = 1.0 - smoothstep(0.25, 1.25, abs(across) / max(fwidth(across), 1e-6));
      float blur = min(0.2, max(fwidth(along), 1e-6) * 0.5);
      guide = line * (1.0 - smoothstep(0.26 - blur, 0.26 + blur, abs(fract(along + 0.5) - 0.5)));
    }
    if (t < 0.0 || min(border.x, border.y) < 0.0) discard;
    if (hardWall) {
      // Leave excluded cells to the neutral wall overlay. Neither the
      // plane's background alpha nor an adjacent contour belongs there.
      vec3 p = point * (lengthScale / cell);
      for (int i = 0; i < 3; i++) {
        if (i >= barCount) break;
        if (all(greaterThanEqual(p, barLo[i])) && all(lessThanEqual(p, barHi[i]))) discard;
      }
    }
    vec3 hue = tint(value);
    vec3 colour = mix(vec3(0.003, 0.004, 0.006), hue, 1.0 - exp(-150.0 * exposure * value.r));
    if (contours && planePeak > 1e-8 && (!hardWall || value.r > 0.0)) {
      vec4 d = abs(vec4(0.05, 0.25, 0.5, 0.75) - ratio);
      float dist = min(min(d.x, d.y), min(d.z, d.w)) / width;
      float line = (1.0 - smoothstep(0.0, 1.1, dist)) * smoothstep(1e-6, 1e-4, planePeak);
      colour = mix(colour, mix(hue, vec3(1.0), 0.58), 0.55 * line);
    }
    colour = mix(colour, vec3(0.708, 0.973, 0.162), 0.85 * guide);
    float edge = 1.0 - smoothstep(0.0, 1.4, min(border.x / pixel.x, border.y / pixel.y));
    return vec4(colour + 0.18 * edge, 0.88 + 0.12 * edge);
  }

  // Density, phase and illumination all come from the same sample volume.
  const vec3 key = vec3(-0.408248, 0.816497, -0.408248);

  vec2 bounds(vec3 ray) {
    vec3 inv = mix(vec3(-1.0), vec3(1.0), step(vec3(0.0), ray)) / max(abs(ray), vec3(1e-7));
    vec3 lo = (-0.5 * lengthScale - cameraPosition) * inv;
    vec3 hi = ( 0.5 * lengthScale - cameraPosition) * inv;
    if (clipAxis >= 0) {
      float planeT = (lengthScale * cutOffset - cameraPosition[clipAxis]) * inv[clipAxis];
      if (cutFlip) lo[clipAxis] = planeT;
      else hi[clipAxis] = planeT;
    }
    vec3 near = min(lo, hi);
    vec3 far = max(lo, hi);
    return vec2(max(max(near.x, near.y), max(near.z, 0.0)), min(min(far.x, far.y), far.z));
  }

  // Keep the level bracketed during two secant refinements. A single
  // linear hit can drift when the ray crosses a texel boundary.
  vec3 refine(vec3 uv, vec3 delta, float a, float b, float level) {
    vec3 start = uv - delta;
    for (int j = 0; j < 2; j++) {
      vec3 hit = mix(start, uv, (level - a) / (b - a));
      float sampleRho = waveAt(hit).r;
      if ((sampleRho >= level) == (b >= level)) { uv = hit; b = sampleRho; }
      else { start = hit; a = sampleRho; }
    }
    return mix(start, uv, (level - a) / (b - a));
  }

  vec3 shadeSurface(vec3 hit, vec3 ray, float level) {
    vec4 spot = waveAt(hit);
    vec3 n = normalAt(hit);
    if (dot(n, ray) > 0.0) n = -n;
    // Sample neighbouring lobes along the outward normal for soft contact
    // shadows. The key light uses the same optical depth as the volume.
    vec3 check = hit + n * (cell / lengthScale) * 3.0;
    float occlusion = waveAt(check).r / level;
    float ambient = 1.0 / (1.0 + 0.65 * occlusion);
    float shadow = exp(-55.0 * spot.a);
    float rim = pow(1.0 - clamp(dot(n, -ray), 0.0, 1.0), 3.0);
    float diffuse = max(0.0, (dot(n, key) + 0.18) / 1.18);
    float gloss = max(0.0, dot(n, normalize(key - ray)));
    float bounce = max(dot(n, vec3(0.8, -0.48, 0.36)), 0.0);
    vec3 base = tint(spot.rgb);
    vec3 light = base * ((0.1 + 0.23 * bounce + 0.6 * rim) * ambient
      + diffuse * (0.25 + 0.94 * shadow));
    light += (0.11 * pow(gloss, 14.0) + 0.66 * pow(gloss, 95.0)) * shadow;
    return light + ambient * rim * (0.09 + 0.24 * diffuse);
  }

  vec4 surfaceRay(vec3 ray) {
    vec2 limits = bounds(ray);
    float span = limits.y - limits.x;
    if (span <= 0.0) return vec4(0.0);
    int count = int(ceil(span * 2.0 / cell));
    vec3 delta = ray * span / (float(count) * lengthScale);
    vec3 uv = (cameraPosition + ray * limits.x) / lengthScale + 0.5 - offset;
    float level = max(peak * fraction, 1e-7);
    float previous = waveAt(uv).r;
    for (int i = 0; i < count; i++) {
      uv += delta;
      float rho = waveAt(uv).r;
      if ((rho >= level) != (previous >= level)) {
        vec3 hit = refine(uv, delta, previous, rho, level);
        return vec4(shadeSurface(hit, ray, level), 1.0);
      }
      previous = rho;
    }
    return vec4(0.0);
  }

  // Hardware multisampling sees only the outer cube. Resolve the actual
  // isosurface silhouette with a rotated four-sample pattern in ray space.
  vec4 isosurface(vec3 ray) {
    vec3 dx = dFdx(ray) * 0.125, dy = dFdy(ray) * 0.125;
    vec3 a = 3.0 * dx + dy, b = dx - 3.0 * dy;
    return 0.25 * (surfaceRay(normalize(ray+a)) + surfaceRay(normalize(ray-a))
      + surfaceRay(normalize(ray+b)) + surfaceRay(normalize(ray-b)));
  }

  vec4 integrate(vec3 ray) {
    vec2 limits = bounds(ray);
    float entry = limits.x;
    float distanceInBox = limits.y - entry;
    if (distanceInBox <= 0.0) discard;
    int count = int(ceil(distanceInBox * 2.0 / cell));
    float ds = distanceInBox / float(count);
    vec3 delta = ray * ds / lengthScale;
    vec3 uv = (cameraPosition + ray * entry) / lengthScale + 0.5 + 0.5 * delta - offset;
    vec3 light = vec3(0.0);
    float transmission = 1.0;
    float previous = 0.0;

    for (int i = 0; i < count; i++, uv += delta) {
      vec4 value = waveAt(uv);
      float density = exposure * value.r;
      if (density < 1e-7) { previous = density; continue; }
      vec3 colour = tint(value.rgb);
      float alpha = 1.0 - exp(-28.0 * density * ds);
      if (contours) {
        float scatter = exp(-90.0 * value.a);
        float core = smoothstep(0.001, 0.023, density);
        float brightness = 0.004 + scatter * 0.21 + core * (0.18 + scatter * 0.7);
        colour *= brightness;
        alpha = 1.0 - exp(-105.0 * density * ds);
        if (i > 0 && previous < 0.0025 && density >= 0.0025) {
          vec3 hit = refine(uv, delta, previous / exposure, value.r, 0.0025 / exposure);
          vec3 n = normalAt(hit);
          float rim = pow(1.0 - clamp(dot(n, -ray), 0.0, 1.0), 2.5);
          float specular = pow(max(0.0, dot(n, normalize(key-ray))), 35.0);
          float fill = max(dot(n, key), 0.0) * scatter;
          vec3 highlightColour = tint(waveAt(hit).rgb);
          vec3 shine = highlightColour * (0.17 * fill + rim * 0.55) + 0.22 * rim * rim * rim + specular * 0.46 * mix(highlightColour, vec3(1.0), 0.4);
          light += transmission * shine;
          transmission *= 0.86;
        }
      }
      previous = density;
      light += transmission * alpha * colour;
      transmission *= 1.0 - alpha;
      if (transmission < 0.002) break;
    }
    if (transmission > 0.99999) discard;
    return vec4(light, 1.0 - transmission);
  }

  void main() {
    vec3 ray = normalize(worldPosition - cameraPosition);
    gl_FragColor = slice ? crossSection(ray) : surface ? isosurface(ray) : integrate(ray);
    if (vortices) gl_FragColor *= vec4(0.06, 0.06, 0.06, 0.45);
    #include <colorspace_fragment>
  }
`;

// Double-slit V is constant along the long dimension of the slits. Extract
// the occupied runs from the native q,u lattice. Each run is a rectangular
// bar extending through the whole box, including for one or no openings.
// Cell faces, rather than the ideal parameter values, determine its edges.
function sampledBars(V, grid, normal) {
  const q = 'xyz'.indexOf(normal), u = (q + 1) % 3;
  const dq = grid ** q, du = grid ** u;
  const bars = [];
  for (let j = 0; j < grid; j++) {
    let a = 0;
    while (a < grid && V[a*dq + j*du] === 0) a++;
    if (a === grid) continue;
    let b = a + 1;
    while (b < grid && V[b*dq + j*du] !== 0) b++;
    const start = j;
    while (j + 1 < grid && V[a*dq + (j+1)*du] !== 0) j++;
    const lo = [0, 0, 0], hi = [grid, grid, grid];
    lo[q] = a;
    hi[q] = b;
    lo[u] = start;
    hi[u] = j + 1;
    bars.push({ lo, hi });
  }
  return bars;
}

// A transparent overlay leaves the computed density visible, including
// evanescent tails inside the wall. Reuse the volume's cube geometry. In
// slice mode the two opposite faces project to the same rectangle, with
// backface culling selecting just the one facing the camera.
function wallMaterial({ slice, axis, section, lengthScale, hardWall }) {
  return new THREE.ShaderMaterial({
    uniforms: { slice, axis, section, lengthScale, hardWall },
    transparent: true, depthWrite: false, depthTest: false,
    vertexShader: `
      uniform bool slice;
      uniform int axis;
      uniform float section;
      uniform float lengthScale;
      varying vec2 face;
      varying float light;
      void main() {
        vec4 world = modelMatrix * vec4(position, 1.0);
        if (slice) world[axis] = section * lengthScale;
        face = uv;
        light = slice ? 1.0 : 0.72 + 0.28 * dot(normal, vec3(-0.4, 0.8, -0.4));
        gl_Position = projectionMatrix * viewMatrix * world;
      }
    `,
    fragmentShader: `
      uniform bool hardWall;
      varying vec2 face;
      varying float light;
      void main() {
        vec2 d = min(face, 1.0 - face) / max(fwidth(face), vec2(1e-6));
        float edge = 1.0 - smoothstep(0.3, 1.6, min(d.x, d.y));
        vec3 silver = mix(vec3(0.38, 0.42, 0.47) * light, vec3(0.78, 0.84, 0.92), edge);
        gl_FragColor = vec4(silver, mix((hardWall ? 0.34 : 0.18) * light, 0.65, edge));
        #include <colorspace_fragment>
      }
    `,
  });
}

// Density is a separate channel. Interpolating the complex samples first
// and then squaring them would produce false minima in a plane wave.
// Half floats are linearly filterable in WebGL 2 without optional extensions.
export function writeField(data, real, imaginary, dx, mask = null) {
  let sum = 0, peak = 0;
  for (let i = 0; i < real.length; i++) {
    const re = mask?.[i] ? 0 : real[i], im = mask?.[i] ? 0 : imaginary[i];
    const rho = re * re + im * im;
    sum += rho;
    peak = Math.max(peak, rho);
    data[4*i] = THREE.DataUtils.toHalfFloat(rho);
    data[4*i+1] = THREE.DataUtils.toHalfFloat(re);
    data[4*i+2] = THREE.DataUtils.toHalfFloat(im);
  }
  return { probability: sum * dx ** 3, peak };
}

// Midpoint quadrature on the displayed lattice. Volume elements cancel
// in the ratio, and the threshold follows the displayed peak during decay.
export function probabilityAbove(real, imaginary, level) {
  let total = 0, inside = 0;
  for (let i = 0; i < real.length; i++) {
    const density = real[i] ** 2 + imaginary[i] ** 2;
    total += density;
    if (density >= level) inside += density;
  }
  return total ? inside / total : null;
}

// Sweep the box from the top along (1/2, -1, 1/2). At every cell the
// fourth channel holds the integrated density between the key and the cell.
// Unlike the wave, illumination starts at the boundary and does not wrap.
function lightDepth(data, n, dx, previous) {
  previous.fill(0);
  const step = Math.sqrt(1.5) * dx;
  for (let y = n - 1; y >= 0; y--) {
    // Descending traversal leaves the upstream values intact until consumed.
    for (let z = n - 1; z >= 0; z--) {
      for (let x = n - 1; x >= 0; x--) {
        const i = z * n + x;
        const cell = 4 * ((z * n + y) * n + x);
        const upstream = (previous[i] + (x ? previous[i-1] : 0)
          + (z ? previous[i-n] : 0) + (x && z ? previous[i-n-1] : 0)) * 0.25;
        const depth = THREE.DataUtils.fromHalfFloat(data[cell]) * step;
        previous[i] = upstream + depth;
        data[cell + 3] = THREE.DataUtils.toHalfFloat(upstream + 0.5 * depth);
      }
    }
  }
}

export function createVolume(grid, L) {
  const reconstruction = grid === 32 ? createReconstruction(grid) : null;
  const n = reconstruction ? grid * 2 : grid;
  const previous = new Float32Array(n * n);
  const data = new Uint16Array(4 * n**3);
  const field = new THREE.Data3DTexture(data, n, n, n);
  field.type = THREE.HalfFloatType;
  field.minFilter = field.magFilter = THREE.LinearFilter;
  // FFT samples represent cell centres of a periodic field.
  field.wrapS = field.wrapT = field.wrapR = THREE.RepeatWrapping;
  const uniforms = {
    field: { value: field },
    cell: { value: L / n },
    offset: { value: reconstruction ? 0.25 / grid : 0 },
    lengthScale: { value: L },
    exposure: { value: 1 },
    phaseEnabled: { value: true },
    contours: { value: true },
    vortices: { value: false },
    surface: { value: false },
    slice: { value: false },
    plane: { value: null },
    planePeak: { value: 0 },
    axis: { value: 2 },
    section: { value: 0 },
    clipAxis: { value: -1 },
    cutOffset: { value: 0 },
    cutFlip: { value: false },
    screenNormal: { value: -1 },
    screenPosition: { value: 0 },
    hardWall: { value: false },
    barCount: { value: 0 },
    barLo: { value: Array.from({ length: 3 }, () => new THREE.Vector3()) },
    barHi: { value: Array.from({ length: 3 }, () => new THREE.Vector3()) },
    fraction: { value: 0.2 },
    peak: { value: 0 },
  };
  const material = new THREE.ShaderMaterial({
    uniforms, vertexShader, fragmentShader,
    side: THREE.BackSide, transparent: true, premultipliedAlpha: true, depthWrite: false, depthTest: false,
  });
  const mesh = new THREE.Mesh(new THREE.BoxGeometry(L, L, L), material);
  mesh.renderOrder = 1;
  let flow, cores, sampler, wallSampler, wallField, wallCurrent, mask;
  let stats, traced = false, located = false;
  let uploaded = false, lit = false, sliced = false;
  let wall, modeName = 'volume', bars = [];
  const blocks = [];
  function displayWall() {
    const axis = uniforms.axis.value;
    const plane = (uniforms.section.value + 0.5) * grid;
    const cut = Math.min(grid - 1, Math.floor((uniforms.section.value + 0.5) * grid));
    blocks.forEach((block, i) => {
      const bar = bars[i];
      const intersects = bar && (uniforms.hardWall.value ? plane >= bar.lo[axis] && plane <= bar.hi[axis] :
        cut >= bar.lo[axis] && cut < bar.hi[axis]);
      block.visible = !!bar && (modeName === 'volume'
        || (modeName === 'slice' && intersects));
    });
  }
  function boundary(hardWall, current) {
    if (wallCurrent !== current) traced = false;
    wallCurrent = current;
    if (uniforms.hardWall.value === hardWall) return;
    uploaded = traced = located = lit = sliced = false;
    stats = null;
    uniforms.hardWall.value = hardWall;
    if (hardWall && !wallField) {
      wallField = new THREE.Data3DTexture(new Uint16Array(4 * grid ** 3), grid, grid, grid);
      wallField.type = THREE.HalfFloatType;
      wallField.minFilter = wallField.magFilter = THREE.LinearFilter;
      wallField.wrapS = wallField.wrapT = wallField.wrapR = THREE.ClampToEdgeWrapping;
    }
    uniforms.field.value = hardWall ? wallField : field;
    uniforms.cell.value = L / (hardWall ? grid : n);
    uniforms.offset.value = !hardWall && reconstruction ? 0.25 / grid : 0;
  }
  return {
    mesh,
    setWall(V, normal = 'x', screen = null) {
      if (V && (V.length !== grid ** 3 || !['x', 'y', 'z'].includes(normal))) {
        throw new RangeError('expected the native wall field and its normal axis');
      }
      uniforms.screenNormal.value = V && Number.isFinite(screen) && Math.abs(screen) <= L / 2
        ? 'xyz'.indexOf(normal) : -1;
      uniforms.screenPosition.value = uniforms.screenNormal.value < 0 ? 0 : screen / L + 0.5;
      if (uniforms.hardWall.value && V !== mask) {
        uploaded = traced = located = lit = sliced = false;
        stats = null;
      }
      mask = V;
      bars = V ? sampledBars(V, grid, normal) : [];
      uniforms.barCount.value = bars.length;
      bars.forEach(({ lo, hi }, i) => {
        uniforms.barLo.value[i].set(...lo);
        uniforms.barHi.value[i].set(...hi);
        if (!blocks[i]) {
          wall ??= wallMaterial(uniforms);
          const block = new THREE.Mesh(mesh.geometry, wall);
          block.renderOrder = 1.5;
          mesh.add(block);
          blocks.push(block);
        }
        blocks[i].position.set(...lo.map((a, d) => L * ((a + hi[d]) / (2*grid) - 0.5)));
        blocks[i].scale.set(...lo.map((a, d) => (hi[d] - a) / grid));
      });
      displayWall();
    },
    setDisplay({ mode, densityScale, showPhase, section = 0, axis = 'z', fraction, contours, current, clip,
      hardWall = false, wallCurrent: currentOperator }) {
      boundary(hardWall, currentOperator);
      const standalone = mode === 'current';
      mesh.visible = mode !== 'points';
      material.visible = !standalone;
      uniforms.vortices.value = mode === 'vortices';
      uniforms.surface.value = mode === 'surface';
      uniforms.slice.value = mode === 'slice';
      uniforms.contours.value = contours && (mode === 'volume' || mode === 'slice');
      const axisIndex = 'xyz'.indexOf(axis);
      if (axisIndex !== uniforms.axis.value || section !== uniforms.section.value) sliced = false;
      uniforms.axis.value = axisIndex;
      uniforms.section.value = section;
      uniforms.clipAxis.value = clip && (mode === 'volume' || mode === 'surface') ? 'xyz'.indexOf(clip.axis) : -1;
      uniforms.cutOffset.value = clip?.offset ?? 0;
      uniforms.cutFlip.value = clip?.flip ?? false;
      modeName = mode;
      displayWall();
      uniforms.fraction.value = fraction;
      uniforms.phaseEnabled.value = showPhase;
      uniforms.exposure.value = densityScale;
      if (mode === 'slice' && hardWall) wallSampler ??= createWallSection(grid);
      if (mode === 'slice' && !hardWall && !sampler) {
        sampler = createSectionSampler(grid);
        const pixels = new Uint16Array(4 * sampler.size ** 2);
        const plane = new THREE.DataTexture(pixels, sampler.size, sampler.size, THREE.RGBAFormat, THREE.HalfFloatType);
        plane.wrapS = plane.wrapT = THREE.RepeatWrapping;
        plane.minFilter = plane.magFilter = THREE.LinearFilter;
        uniforms.plane.value = plane;
      }

      const showLines = standalone || (mode === 'volume' && current && uniforms.clipAxis.value < 0);
      if (showLines && !flow) {
        flow = createFlow(grid, L, uniforms);
        mesh.add(flow.lines);
      }
      if (flow) {
        flow.lines.visible = showLines;
        flow.setIsolated(standalone);
      }
      if (mode === 'vortices' && !cores) {
        cores = createVortices(grid, L);
        mesh.add(cores.mesh);
      }
      if (cores) cores.mesh.visible = mode === 'vortices';
    },
    sampleSection(point) {
      if (!sliced || !uniforms.slice.value) return null;
      const axis = uniforms.axis.value;
      const u = axis === 0 ? point.y : point.x;
      const v = axis === 2 ? point.y : point.z;
      const probe = uniforms.hardWall.value ? wallSampler : sampler;
      const sample = probe.sample(u / L, v / L);
      const { real, imaginary } = sample;
      const amplitude2 = real ** 2 + imaginary ** 2;
      const density = sample.density ?? amplitude2;
      // Phase is undefined at a node. Suppress round-off there as well.
      const phase = amplitude2 > stats.peak * 1e-12 ? Math.atan2(imaginary, real) : null;
      return { density, phase };
    },
    update(real, imaginary, changed = true) {
      if (changed) {
        uploaded = traced = located = lit = sliced = false;
        stats = null;
      }
      const bounded = uniforms.hardWall.value;
      const texture = uniforms.field.value;
      const samples = bounded ? grid : n;
      const spacing = L / samples;
      const interp = bounded ? null : reconstruction;
      const needsField = mesh.visible && (!uniforms.slice.value || bounded);
      const displayRe = interp?.real ?? real, displayIm = interp?.imaginary ?? imaginary;
      const needsLight = needsField && !uniforms.slice.value && !lit && (uniforms.contours.value || uniforms.surface.value);
      if ((needsField && !uploaded) || needsLight) texture.needsUpdate = true;
      if (needsField && !uploaded) {
        interp?.update(real, imaginary);
        const measured = writeField(texture.image.data, displayRe, displayIm, spacing, bounded ? mask : null);
        uniforms.peak.value = measured.peak;
        uploaded = true;
        if (!interp && !bounded) stats = measured;
      }
      if (needsLight) {
        lightDepth(texture.image.data, samples, spacing, previous);
        lit = true;
      }
      if (uniforms.slice.value && !sliced && bounded) {
        uniforms.planePeak.value = wallSampler.update(real, imaginary, 'xyz'[uniforms.axis.value], uniforms.section.value, bars, mask);
        sliced = true;
      } else if (uniforms.slice.value && !sliced) {
        sampler.update(real, imaginary, 'xyz'[uniforms.axis.value], uniforms.section.value);
        const plane = uniforms.plane.value;
        uniforms.planePeak.value = writeField(plane.image.data, sampler.real, sampler.imaginary, 1).peak;
        plane.needsUpdate = true;
        sliced = true;
      }
      // The readout and point sizes always use native solver values.
      if (!stats) {
        let peak = 0;
        for (let i = 0; i < real.length; i++) {
          peak = Math.max(peak, real[i]**2 + imaginary[i]**2);
        }
        stats = { peak, probability: calculateNorm(real, imaginary, (L / grid) ** 3) };
      }
      if (flow?.lines.visible && !traced) {
        stats.currentVertices = flow.update(real, imaginary, bounded, wallCurrent);
        traced = true;
      }
      if (cores?.mesh.visible && !located) {
        stats.coreVertices = cores.update(real, imaginary);
        located = true;
      }
      if (uniforms.surface.value) {
        stats.enclosed = probabilityAbove(displayRe, displayIm, uniforms.peak.value * uniforms.fraction.value);
      }
      return stats;
    },
    dispose() {
      flow?.dispose();
      cores?.dispose();
      mesh.geometry.dispose();
      material.dispose();
      field.dispose();
      wallField?.dispose();
      uniforms.plane.value?.dispose();
      wall?.dispose();
    },
  };
}
