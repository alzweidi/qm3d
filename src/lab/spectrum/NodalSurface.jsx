import { useEffect, useMemo, useRef } from 'react';
import * as THREE from 'three';
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js';
import { nodalMesh } from './nodes.js';

function mountScene(mount) {
  const renderer = new THREE.WebGLRenderer({ antialias:true });
  renderer.setSize(512,512,false);
  mount.appendChild(renderer.domElement);
  const scene = new THREE.Scene();
  scene.background = new THREE.Color(0x0c0e11);
  const camera = new THREE.PerspectiveCamera(42,1,0.1,20);
  camera.position.set(1.65,1.04,1.79);
  const controls = new OrbitControls(camera,renderer.domElement);
  controls.enableZoom = false;
  controls.enablePan = false;
  const box = new THREE.BoxGeometry();
  const frame = new THREE.LineSegments(new THREE.EdgesGeometry(box),
    new THREE.LineBasicMaterial({color:0x78818e,transparent:true,opacity:0.55}));
  box.dispose();
  const material = new THREE.ShaderMaterial({
    side:THREE.DoubleSide,transparent:true,depthWrite:false,
    vertexShader:`
      varying vec3 p;
      varying vec3 n;
      void main(){
        p = position;
        n = normalMatrix * normal;
        gl_Position = projectionMatrix * modelViewMatrix * vec4(position,1.);
      }`,
    fragmentShader:`
      varying vec3 p;
      varying vec3 n;
      void main(){
        vec3 normal = normalize(n) * (gl_FrontFacing ? 1. : -1.);
        vec3 tint = gl_FrontFacing ? vec3(.82,.99,.39) : vec3(.39,.65,1.);
        float key = max(dot(normal,normalize(vec3(-.48,.65,.7))),0.);
        vec3 g = p * 8.;
        vec3 d = abs(fract(g-.5)-.5) / max(fwidth(g),vec3(.0001));
        vec3 grid = (1.-smoothstep(vec3(.1),vec3(1.),d)) * step(vec3(.0001),fwidth(g));
        float line = max(grid.x,max(grid.y,grid.z));
        float rim = pow(1.-abs(normal.z),2.);
        gl_FragColor = vec4(tint*(.53+.33*key)+.16*line+.28*rim, .65+.20*line+.14*rim);
      }`,
  });
  const mesh = new THREE.Mesh(new THREE.BufferGeometry(),material);
  scene.add(frame,mesh);
  const render = () => renderer.render(scene,camera);
  controls.addEventListener('change',render);
  return {
    show(data) {
      mesh.geometry.dispose();
      mesh.geometry = new THREE.BufferGeometry();
      if (data?.indices.length) {
        mesh.geometry.setAttribute('position',new THREE.BufferAttribute(data.positions,3));
        mesh.geometry.setIndex(new THREE.BufferAttribute(data.indices,1));
        mesh.geometry.computeVertexNormals();
      }
      render();
    },
    rotate(angle) {
      camera.position.applyAxisAngle(camera.up,angle);
      controls.update();
    },
    dispose() {
      controls.removeEventListener('change',render);
      controls.dispose();
      mesh.geometry.dispose();
      material.dispose();
      frame.geometry.dispose();
      frame.material.dispose();
      renderer.dispose();
      renderer.domElement.remove();
    },
  };
}

export default function NodalSurface({ values, N, index }) {
  const mountRef = useRef(null), viewRef = useRef(null);
  const data = useMemo(() => nodalMesh(values,N),[values,N]);
  useEffect(() => {
    try {
      viewRef.current = mountScene(mountRef.current);
    } catch {
      return;
    }
    return () => {
      viewRef.current.dispose();
      viewRef.current = null;
    };
  },[]);
  useEffect(() => viewRef.current?.show(data),[data]);

  return <>
    <div className="spectrum-nodes">
      <div ref={mountRef} role="img" aria-label={`rotatable zero surface of state ${index}`} />
      <span className="spectrum-gl-error">3d preview needs webgl 2</span>
      {!data?.indices.length && <span>{data ? 'no resolved sign changes' : 'too many faces · use the slice'}</span>}
    </div>
    <div className="spectrum-between">
      <span>drag to rotate</span>
      <div className="slice-axes">
        <button aria-label="rotate left" onClick={() => viewRef.current?.rotate(-Math.PI/8)}>←</button>
        <button aria-label="rotate right" onClick={() => viewRef.current?.rotate(Math.PI/8)}>→</button>
      </div>
    </div>
  </>;
}
