import * as THREE from 'three';
import { createCoreLines } from './cores.js';

// A screen-facing capsule per connected pair of zeros. Its radius is a
// drawing convention. Only its centreline is a measured property of ψ.
const vertexShader = `
  attribute vec3 start;
  attribute vec3 end;
  uniform float boxLength;
  varying vec2 local;
  varying float span;
  varying float nearSide;

  void main() {
    vec3 a = (modelViewMatrix * vec4(start, 1.0)).xyz;
    vec3 b = (modelViewMatrix * vec4(end, 1.0)).xyz;
    vec2 direction = b.xy - a.xy;
    float radius = boxLength * 0.0048;
    float distanceXY = length(direction);
    vec2 along = distanceXY > 1e-7 ? direction / distanceXY : vec2(1.0, 0.0);
    vec2 across = vec2(-along.y, along.x);
    vec3 v = mix(a, b, position.x);
    float extra = (position.x * 2.0 - 1.0) * 1.8;
    span = distanceXY / radius;
    local = vec2(position.x * span + extra, position.y * 1.8);
    v.xy += radius * (along * extra + across * local.y);
    nearSide = clamp((v.z - modelViewMatrix[3].z) / boxLength + 0.5, 0.0, 1.0);
    gl_Position = projectionMatrix * vec4(v, 1.0);
  }
`;

const fragmentShader = `
  varying vec2 local;
  varying float span;
  varying float nearSide;

  void main() {
    float d = length(local - vec2(clamp(local.x, 0.0, span), 0.0));
    float aa = clamp(0.5 * fwidth(d), 0.02, 0.75);
    float coverage = 1.0 - smoothstep(1.0 - aa, 1.0 + aa, d);
    if (coverage < 0.02) discard;
    // A curved depth profile lets adjacent end caps meet without seams.
    gl_FragDepth = gl_FragCoord.z - 0.000004 * sqrt(max(0.0, 1.0 - d*d));
    vec3 colour = mix(vec3(0.25, 0.67, 0.64), vec3(0.97, 1.0, 0.63), nearSide);
    gl_FragColor = vec4(colour * (0.1 + 1.6 * nearSide * nearSide + 0.22 * (1.0 - d*d)), coverage);
    #include <colorspace_fragment>
  }
`;

export function createVortices(n, L) {
  const cores = createCoreLines(n, L);
  const geometry = new THREE.InstancedBufferGeometry();
  const endpoints = new THREE.InstancedInterleavedBuffer(cores.positions, 6).setUsage(THREE.DynamicDrawUsage);
  geometry.setIndex([0, 1, 2, 2, 1, 3]);
  geometry.setAttribute('position', new THREE.Float32BufferAttribute([
    0, -1, 0, 1, -1, 0, 0, 1, 0, 1, 1, 0,
  ], 3));
  geometry.setAttribute('start', new THREE.InterleavedBufferAttribute(endpoints, 3, 0));
  geometry.setAttribute('end', new THREE.InterleavedBufferAttribute(endpoints, 3, 3));
  geometry.instanceCount = 0;
  const material = new THREE.ShaderMaterial({
    uniforms: { boxLength: { value: L } }, vertexShader, fragmentShader, transparent: true,
  });
  const mesh = new THREE.Mesh(geometry, material);
  mesh.frustumCulled = false;
  mesh.renderOrder = 3;
  return {
    mesh,
    update(real, imaginary) {
      const count = cores.update(real, imaginary);
      geometry.instanceCount = count / 2;
      if (count) {
        endpoints.clearUpdateRanges();
        endpoints.addUpdateRange(0, count * 3);
        endpoints.needsUpdate = true;
      }
      return count;
    },
    dispose() {
      material.dispose();
      geometry.dispose();
    },
  };
}
