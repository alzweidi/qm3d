import { Plane, Raycaster, Vector2, Vector3 } from 'three';

const coordinate = x => (Math.abs(x) < 0.005 ? 0 : x).toFixed(2);

// A hover reading follows the pointer. On click or tap it follows a fixed
// location in the plane as the field, depth and camera change independently.
export function attachProbe({ camera, volume, renderer, length }, axis, marker) {
  const canvas = renderer.domElement;
  const pointer = new Vector2();
  const plane = new Plane();
  plane.normal.set(0, 0, 0);
  plane.normal[axis] = 1;
  const raycaster = new Raycaster();
  const hit = new Vector3(), projected = new Vector3();
  const label = marker.firstElementChild;
  let pinned = false, hovering = false, press = null;

  function pick(event) {
    const rect = canvas.getBoundingClientRect();
    pointer.set(2 * (event.clientX - rect.left) / rect.width - 1, 1 - 2 * (event.clientY - rect.top) / rect.height);
  }

  function update() {
    if (!pinned && !hovering) {
      marker.hidden = true;
      return;
    }
    const depth = volume.mesh.material.uniforms.section.value * length;
    if (pinned) {
      hit[axis] = depth;
      projected.copy(hit).project(camera);
    } else {
      plane.constant = -depth;
      raycaster.setFromCamera(pointer, camera);
      if (Math.abs(raycaster.ray.direction[axis]) < 1e-7 || !raycaster.ray.intersectPlane(plane, hit)) {
        marker.hidden = true;
        return;
      }
      projected.set(pointer.x, pointer.y, 0);
    }
    const inside = Math.max(Math.abs(hit.x), Math.abs(hit.y), Math.abs(hit.z)) <= 0.500001 * length;
    const visible = Math.max(Math.abs(projected.x), Math.abs(projected.y), Math.abs(projected.z)) <= 1;
    const sample = inside && visible && volume.sampleSection(hit);
    marker.hidden = !sample;
    if (!sample) return;

    const x = (1 + projected.x) * 0.5 * canvas.clientWidth;
    const y = (1 - projected.y) * 0.5 * canvas.clientHeight;
    marker.style.setProperty('--x', (canvas.parentElement.offsetLeft + x) + 'px');
    marker.style.setProperty('--y', (canvas.parentElement.offsetTop + y) + 'px');
    marker.classList.toggle('pinned', pinned);
    const density = sample.density === 0 ? '0' : sample.density.toPrecision(4);
    const phase = sample.phase === null ? '—' : coordinate(sample.phase) + ' rad';
    const coords = [hit.x, hit.y, hit.z].map(coordinate).join(', ');
    label.textContent = '(' + coords + ')\n|ψ|²  ' + density + '\narg ψ  ' + phase;
  }

  function hover(event) {
    if (pinned) return;
    hovering = event.buttons === 0 && event.pointerType !== 'touch';
    pick(event);
    update();
  }

  function leave() {
    hovering = false;
    if (!pinned) marker.hidden = true;
  }

  function down(event) {
    press = event.button === 0 && event.isPrimary ? event : null;
    leave();
  }

  function up(event) {
    const start = press;
    press = null;
    if (!start || start.pointerId !== event.pointerId ||
        Math.hypot(event.clientX - start.clientX, event.clientY - start.clientY) > 5) return;
    pick(event);
    const same = pinned && Math.hypot((pointer.x - projected.x) * canvas.clientWidth / 2,
      (pointer.y - projected.y) * canvas.clientHeight / 2) < 14;
    pinned = false;
    hovering = !same;
    update();
    pinned = !marker.hidden;
    hovering = false;
    marker.classList.toggle('pinned', pinned);
  }

  const handlers = { pointerdown: down, pointerup: up, pointermove: hover, pointerleave: leave, pointercancel: leave };
  for (const [name, fn] of Object.entries(handlers)) canvas.addEventListener(name, fn);
  return {
    update,
    dispose() {
      for (const [name, fn] of Object.entries(handlers)) canvas.removeEventListener(name, fn);
      marker.hidden = true;
    },
  };
}
