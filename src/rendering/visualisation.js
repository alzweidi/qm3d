// three.js visualisation setup and management
// scene creation, point cloud rendering, and camera controls

import * as THREE from "three";
import { OrbitControls } from "three/examples/jsm/controls/OrbitControls.js";
import { createQuantumShaderMaterial } from './shaders.js';

/**
 * initialise three.js scene, camera, renderer, and controls
 * @param {HTMLElement} mountElement - DOM element to mount renderer
 * @param {number} L - domain size for camera positioning
 * @returns {Object} three.js objects and references
 */
export function initialiseThreeJS(mountElement, L) {
  // clean up any existing content
  if (mountElement) mountElement.replaceChildren();

  // create scene
  const scene = new THREE.Scene();
  scene.background = new THREE.Color(0x0a0b0d);

  // create camera
  const camera = new THREE.PerspectiveCamera(18, 1, 0.01, 1000);
  camera.position.set(-0.51, 0.46, 0.94).setLength(L * 5.32);
  camera.lookAt(0, 0, 0);

  // create renderer
  const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: false });
  const dpr = Math.min(
    globalThis.window?.devicePixelRatio ?? 1,
    1.5
  );
  renderer.setPixelRatio(dpr);

  if (mountElement) {
    renderer.setSize(mountElement.clientWidth, mountElement.clientHeight || 480);
    mountElement.appendChild(renderer.domElement);
  }

  // get GPU capabilities
  const gl = renderer.getContext();
  const range = gl?.getParameter ?
    gl.getParameter(gl.ALIASED_POINT_SIZE_RANGE) : [1, 64];
  const maxPointSize = range?.[1] ?? 64;

  // create orbit controls
  const controls = new OrbitControls(camera, renderer.domElement);
  controls.enableDamping = false;
  controls.minDistance = L * 0.6;
  controls.maxDistance = L * 16;

  return {
    scene,
    camera,
    renderer,
    controls,
    length: L,
    maxPointSize
  };
}

// The camera, canvas and WebGL context outlive the solver's grid. Keep the
// same framing (including pan and zoom) in units of the box length.
export function resizeDomain(view, L) {
  const { scene, camera, controls, points, volume, boxHelper } = view;
  scene.remove(points, volume.mesh, boxHelper);
  disposeField(view);
  const scale = L / view.length;
  camera.position.multiplyScalar(scale);
  controls.position0.multiplyScalar(scale);
  controls.target.multiplyScalar(scale);
  controls.minDistance = L * 0.6;
  controls.maxDistance = L * 16;
  view.length = L;
  return view;
}

/**
 * create point cloud geometry and material for quantum wave visualisation
 * @param {Float32Array} coord - coordinate array
 * @param {number} N - grid size
 * @param {number} maxPointSize - maximum point size
 * @param {boolean} showPhase - whether to show phase colouring
 * @returns {Object} geometry, material, and attribute references
 */
export function createQuantumPointCloud(coord, N, maxPointSize, showPhase = true) {
  const size = N * N * N;
  
  // create position array
  const positions = new Float32Array(size * 3);
  const amps = new Float32Array(size);
  const phases = new Float32Array(size);
  
  let p = 0;
  for (let z = 0; z < N; z++) {
    for (let y = 0; y < N; y++) {
      for (let x = 0; x < N; x++) {
        positions[p++] = coord[x];
        positions[p++] = coord[y];
        positions[p++] = coord[z];
      }
    }
  }

  // create geometry
  const geometry = new THREE.BufferGeometry();
  geometry.setAttribute('position', new THREE.BufferAttribute(positions, 3));
  
  const ampAttr = new THREE.BufferAttribute(amps, 1);
  const phaseAttr = new THREE.BufferAttribute(phases, 1);
  ampAttr.setUsage(THREE.DynamicDrawUsage);
  phaseAttr.setUsage(THREE.DynamicDrawUsage);
  
  geometry.setAttribute('aAmp', ampAttr);
  geometry.setAttribute('aPhase', phaseAttr);
  geometry.computeBoundingSphere();

  // create material
  const material = createQuantumShaderMaterial(maxPointSize, showPhase);

  material.uniforms.uSpacing.value = coord[1] - coord[0];

  // create points object
  const points = new THREE.Points(geometry, material);
  points.frustumCulled = false;

  return {
    points,
    geometry,
    material,
    ampAttr,
    phaseAttr
  };
}

/**
 * create bounding box helper for the simulation domain
 * @param {number} L - domain size
 * @returns {THREE.Box3Helper} box helper object
 */
export function createBoundingBox(L) {
  const box = new THREE.Box3(
    new THREE.Vector3(-L/2, -L/2, -L/2), 
    new THREE.Vector3(L/2, L/2, L/2)
  );
  const frame = new THREE.Box3Helper(box, new THREE.Color(0x747880));
  frame.material.transparent = true;
  frame.material.opacity = 0.32;
  frame.material.depthWrite = false;

  // Box3Helper scales its local [-1, 1] cube to the physical domain.
  const grid = new THREE.GridHelper(2, 10, 0x393d44, 0x33363b);
  grid.position.y = -1;
  grid.material.transparent = true;
  grid.material.opacity = 0.52;
  grid.material.depthWrite = false;
  const corners = new THREE.Points(frame.geometry, new THREE.PointsMaterial({
    size: 3, sizeAttenuation: false, color: 0xb5b9c0,
  }));
  frame.add(grid, corners);
  frame.setGridVisible = visible => { frame.visible = visible; };
  return frame;
}

/**
 * update point cloud visualisation with current wave function data
 * @param {Float32Array} psiRe - real part of wave function
 * @param {Float32Array} psiIm - imaginary part of wave function
 * @param {THREE.BufferAttribute} ampAttr - amplitude attribute
 * @param {THREE.BufferAttribute} phaseAttr - phase attribute
 * @param {number} initialPeak - peak density at preparation or injection
 * @param {number} densityScale - density scaling factor
 * @param {boolean} showPhase - whether to update phase data
 */
export function updatePointCloud(psiRe, psiIm, ampAttr, phaseAttr, initialPeak, densityScale, showPhase) {
  const amps = ampAttr.array;
  const phasesArr = showPhase ? phaseAttr.array : null;

  const invNorm = densityScale / Math.sqrt(Math.max(1e-20, initialPeak));
  const eps = 1e-4 * initialPeak;

  for (let i = 0; i < psiRe.length; i++) {
    const pr = psiRe[i], pi = psiIm[i];
    const dens = pr*pr + pi*pi;
    
    const amp = dens > eps ? Math.sqrt(dens) * invNorm : 0;
    amps[i] = amp;
    
    if (showPhase && amp > 0) {
      phasesArr[i] = Math.atan2(pi, pr);
    }
  }
  
  ampAttr.needsUpdate = true;
  if (showPhase) phaseAttr.needsUpdate = true;
}

/**
 * handle window resize events
 * @param {THREE.WebGLRenderer} renderer - three.js renderer
 * @param {THREE.PerspectiveCamera} camera - three.js camera
 * @param {HTMLElement} mountElement - mount element
 * @param {THREE.Points} points - points object for shader uniform updates
 */
export function handleResize(renderer, camera, mountElement, points) {
  if (!mountElement || !renderer || !camera) return;
  
  const w = mountElement.clientWidth;
  const h = mountElement.clientHeight || 480;
  const ndpr = Math.min(
    globalThis.window?.devicePixelRatio ?? 1,
    1.5
  );
  
  const currentDpr = renderer.getPixelRatio?.();
  if (currentDpr !== undefined && currentDpr !== ndpr) {
    renderer.setPixelRatio(ndpr);
  }
  
  renderer.setSize(w, h);
  camera.aspect = w / h;
  camera.fov = 2 * Math.atan(Math.tan(9 * Math.PI / 180) / Math.min(1, camera.aspect)) * 180 / Math.PI;
  camera.updateProjectionMatrix();
  
  // update shader uniforms for point sizing
  if (points) {
    const material = points.material;
    const dpr = renderer.getPixelRatio?.() ?? globalThis.window?.devicePixelRatio ?? 1;
    const fovTan = Math.tan((camera.fov * Math.PI/180) * 0.5);

    if (material?.uniforms?.uSizeScale) {
      material.uniforms.uSizeScale.value = (0.5 * h * dpr) / Math.max(1e-4, fovTan);
    }
  }
}

/**
 * render the scene once
 * @param {THREE.WebGLRenderer} renderer - three.js renderer
 * @param {THREE.Scene} scene - three.js scene
 * @param {THREE.PerspectiveCamera} camera - three.js camera
 * @param {OrbitControls} controls - orbit controls
 */
export function renderScene(renderer, scene, camera, controls) {
  if (!controls?.autoRotate) controls?.update();
  if (renderer && scene && camera) {
    renderer.render(scene, camera);
  }
}

function safeDispose(obj) {
  if (obj && typeof obj.dispose === 'function') {
    obj.dispose();
  }
}

function disposeBufferAttributes(geometry) {
  if (!geometry) return;
  const attrs = geometry.attributes;
  if (attrs) {
    for (const attr of Object.values(attrs)) {
      if (attr && typeof attr.dispose === 'function') attr.dispose();
    }
  }
  if (typeof geometry.dispose === 'function') geometry.dispose();
}

function disposePointsResources(points, geometry, material) {
  if (!points) return;
  safeDispose(material);
  disposeBufferAttributes(geometry);
}

function disposeBoxHelper(boxHelper) {
  if (!boxHelper) return;
  for (const child of boxHelper.children) {
    if (child.geometry !== boxHelper.geometry) child.geometry.dispose();
    child.material.dispose();
  }
  boxHelper.geometry?.dispose?.();
  boxHelper.material?.dispose?.();
}

/**
 * clean up three.js resources
 * @param {Object} threeRefs - object containing three.js references
 */
function disposeField(threeRefs) {
  const { points, boxHelper, geometry, material } = threeRefs;
  safeDispose(threeRefs.volume);
  disposePointsResources(points, geometry, material);
  disposeBoxHelper(boxHelper);
}

export function disposeThreeJS(threeRefs) {
  safeDispose(threeRefs.controls);
  disposeField(threeRefs);
  safeDispose(threeRefs.renderer);
}
