import * as THREE from 'three';
import { createCurrentLines } from './current.js';
import { phaseRamp } from './shaders.js';

const vertexShader = `
  attribute vec3 tangentLine;
  attribute float taper;
  uniform highp sampler3D field;
  uniform float lengthScale;
  uniform float exposure;
  uniform float offset;
  uniform bool phaseEnabled;
  uniform bool isolated;
  varying vec4 ink;
  varying float across;
  ${phaseRamp}

  void main() {
    // Use the same reconstructed complex field and exposure as the volume.
    vec3 uv = position / lengthScale + 0.5;
    vec3 wave = texture(field, uv - offset).rgb;
    vec3 colour = vec3(0.6, 0.85, 1.0);
    if (phaseEnabled && dot(wave.yz, wave.yz) > 1e-12) colour = phaseColour(atan(wave.z, wave.y) / 6.2831853 + 0.5);
    float alpha = taper * (1.0 - exp(-90.0 * exposure * wave.x));
    // Reduce the contribution of lines behind dense foreground lobes.
    vec3 view = normalize(cameraPosition - position);
    float depth = 0.0;
    for (int j = 0; j < 8; j++) {
      vec3 p = uv + view * (float(j) + 0.5) * 0.08;
      if (any(greaterThan(abs(p-0.5), vec3(0.5)))) break;
      depth += texture(field, p - offset).r;
    }
    float visibility = exp(-depth * exposure * lengthScale * 0.08 * (isolated ? 14.0 : 64.0));
    ink.rgb = mix(colour, vec3(1.0), 0.16 * pow(taper, 4.0));
    ink.a = alpha * visibility * (isolated ? 0.65 : 0.53);
    vec3 pos = (modelViewMatrix * vec4(position, 1.0)).xyz;
    vec3 tangentView = mat3(modelViewMatrix) * tangentLine;
    vec2 axis = pos.xy * tangentView.z - tangentView.xy * pos.z;
    vec2 side = vec2(-axis.y, axis.x) / max(1e-8, length(axis));
    across = taper == 0.0 ? 0.0 : ((gl_VertexID & 1) == 0 ? -1.0 : 1.0);
    pos.xy += lengthScale * 0.0027 * side * across;
    gl_Position = projectionMatrix * vec4(pos, 1.0);
  }
`;

const fragmentShader = `
  varying vec4 ink;
  varying float across;
  void main() {
    // Approximate the integral of the strand over a pixel. A fixed width
    // in pixels would make the same current fade in high-resolution exports.
    vec2 slope = vec2(dFdx(across), dFdy(across));
    float spread = 1.0 + dot(slope, slope);
    float stroke = exp(-6.0 * across * across / spread) * inversesqrt(spread);
    gl_FragColor = sRGBTransferEOTF(vec4(ink.rgb, ink.a * stroke));
    #include <colorspace_fragment>
  }
`;

// The sampler duplicates interior points. Use each pair as the two sides
// of a strip and give them one shared tangent to avoid gaps on tight turns.
function createStrips({ positions, tapers }) {
  const geometry = new THREE.BufferGeometry();
  const tangent = new Float32Array(positions.length);
  const index = new Uint32Array(positions.length);
  const attributes = [
    ['position', positions, 3], ['taper', tapers, 1], ['tangentLine', tangent, 3],
  ];
  for (const [name, buffer, size] of attributes) {
    geometry.setAttribute(name, new THREE.BufferAttribute(buffer, size).setUsage(THREE.DynamicDrawUsage));
  }
  geometry.setIndex(new THREE.BufferAttribute(index, 1).setUsage(THREE.DynamicDrawUsage));

  function upload(count) {
    let k = 0;
    for (let i = 0; i < count; i += 2) {
      const start = tapers[i] === 0;
      const end = tapers[i+1] === 0;
      if (!start) {
        const j = i * 3;
        for (let c = j; c < j+3; c++) {
          tangent[c-3] = tangent[c] = positions[c+3] - positions[c-6];
        }
        index[k++] = i-1;
        index[k++] = i;
        index[k++] = i+1;
      }
      if (!end) {
        index[k++] = i;
        index[k++] = i+2;
        index[k++] = i+1;
      }
    }
    geometry.setDrawRange(0, k);
    geometry.index.needsUpdate = true;
    for (const attribute of Object.values(geometry.attributes)) attribute.needsUpdate = true;
  }
  return { geometry, upload };
}

export function createFlow(n, L, volumeUniforms) {
  const paths = createCurrentLines(n, L, 850, 36);
  const { geometry, upload } = createStrips(paths);
  const { field, lengthScale, offset, exposure, phaseEnabled } = volumeUniforms;
  const isolated = { value: false };
  const material = new THREE.ShaderMaterial({
    vertexShader, fragmentShader,
    uniforms: { field, lengthScale, offset, exposure, phaseEnabled, isolated },
    side: THREE.DoubleSide, forceSinglePass: true,
    transparent: true, depthTest: false, depthWrite: false, blending: THREE.AdditiveBlending,
  });
  const lines = new THREE.Mesh(geometry, material);
  lines.frustumCulled = false;
  lines.renderOrder = 2;
  return {
    lines,
    setIsolated(enabled) {
      isolated.value = enabled;
    },
    update(real, imaginary, hardWall, wallCurrent) {
      const count = paths.update(real, imaginary, hardWall, wallCurrent);
      upload(count);
      return count;
    },
    dispose() {
      geometry.dispose();
      material.dispose();
    },
  };
}
