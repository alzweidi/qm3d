import * as THREE from "three";

export const vertexShader = `
  attribute float aAmp;
  attribute float aPhase;
  varying float vAmp;
  varying float vPhase;
  uniform float uSizeScale; // focal length in device pixels
  uniform float uSpacing;
  uniform float uMaxPointSize;
  
  void main() {
    vAmp = aAmp;
    vPhase = aPhase;
    vec4 mvPosition = modelViewMatrix * vec4(position, 1.0);
    float dist = max(1.0, -mvPosition.z);
    float sizePx = (0.2 + 0.74 * sqrt(vAmp)) * uSpacing * uSizeScale / dist;
    gl_PointSize = min(sizePx, uMaxPointSize);
    gl_Position = projectionMatrix * mvPosition;
  }
`;

// repeat the first display RGB colour at the phase wrap
export const phaseStops = ['#6255df', '#e75a52', '#ff9a3a', '#ffe497', '#a6ffe9', '#0de0e5', '#0084e6', '#313eba', '#6255df'];

export const phaseRamp = `
  const vec3 spectrum[9] = vec3[9](
    ${phaseStops.map(hex => 'vec3(' + hex.slice(1).match(/../g).map(s => (parseInt(s, 16) / 255).toFixed(5)).join(', ') + ')').join(', ')}
  );
  vec3 phaseColour(float hue) {
    float scaled = fract(hue) * 8.0;
    int i = int(scaled);
    return mix(spectrum[i], spectrum[i + 1], fract(scaled));
  }
`;

export const fragmentShader = `
  #ifdef GL_FRAGMENT_PRECISION_HIGH
  precision highp float;
  #else
  precision mediump float;
  #endif
  
  varying float vAmp;
  varying float vPhase;
  uniform float uShowPhase;

  ${phaseRamp}

  void main() {
    if (vAmp <= 0.0) discard;
    float r = length(gl_PointCoord - vec2(0.5)) * 2.0;
    if (r > 1.0) discard;
    float core = 0.83 * exp(-24.0 * r*r);
    float halo = 0.14 * (1.0 - smoothstep(0.0, 1.0, r));
    float a = (core + halo) * (1.0 - exp(-2.2 * vAmp));
    vec3 colour = uShowPhase > 0.5 ? phaseColour(vPhase / 6.2831853 + 0.5) : vec3(0.6, 0.85, 1.0);
    gl_FragColor = sRGBTransferEOTF(vec4(colour, a));
    #include <colorspace_fragment>
  }
`;

export const shaderUniforms = {
  uSizeScale: { value: 120 },
  uShowPhase: { value: 1 },
  uMaxPointSize: { value: 64 }
};

export function setPhaseColouring(material, enabled) {
  material.uniforms.uShowPhase.value = enabled ? 1 : 0;
}

/**
 * maxPointSize is the device limit in pixels
 * @param {number} maxPointSize
 * @param {boolean} showPhase
 * @returns {THREE.ShaderMaterial} configured shader material
 */
export function createQuantumShaderMaterial(maxPointSize = 64, showPhase = true) {
  return new THREE.ShaderMaterial({
    transparent: true,
    depthWrite: false,
    depthTest: false,
    blending: THREE.AdditiveBlending,
    vertexColors: false,
    uniforms: {
      uSizeScale: { value: 120 },
      uSpacing: { value: 1 },
      uShowPhase: { value: showPhase ? 1 : 0 },
      uMaxPointSize: { value: maxPointSize }
    },
    vertexShader,
    fragmentShader
  });
}
