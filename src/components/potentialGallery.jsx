import { useMemo, useState } from 'react';
import { CaretDownIcon, GridFourIcon } from '@phosphor-icons/react';
import { createCoordinateArray } from '../physics/quantum.js';
import { createPotentialFunction } from '../physics/potentials.js';
import { compilePotential } from '../physics/expression.js';

const primary = ['free', 'barrier', 'box', 'sphere', 'harmonic', 'doubleSlit'];
const labels = { free: 'free', barrier: 'barrier', box: 'box', sphere: 'sphere', custom: 'formula' };
const sharp = new Set(['barrier', 'step', 'doubleSlit', 'doubleBarrier', 'box', 'sphere']);

// Sample the same cell centres and V as the propagator. The cut contains
// the model's principal axis, except for rings (equator) and slits (look
// across the two openings, with the wall normal going into the page).
export function potentialCut(model, coord, mass, time) {
  const { id, params, centre } = model;
  const field = id === 'custom' ? compilePotential(model.source)
    : createPotentialFunction(id, params, mass, centre);
  const n = coord.length;
  const normal = 'xyz'.indexOf(params.axis ?? params.axes?.[0] ?? 'x');
  let across = normal, depth = (normal + 1) % 3;
  if (id === 'ring') {
    across = (normal + 1) % 3;
    depth = (normal + 2) % 3;
  } else if (id === 'doubleSlit') {
    [across, depth] = [depth, across];
  } else if (params.axes?.length === 2) {
    depth = 'xyz'.indexOf(params.axes[1]);
  } else if (id === 'harmonic' || id === 'custom') {
    const active = id === 'harmonic'
      ? [params.omegaX, params.omegaY, params.omegaZ].map(Boolean)
      : ['x', 'y', 'z'].map(axis => new RegExp('\\b[' + axis + 'r]\\b').test(model.source));
    // A field confined to z would look constant on an xy slice.
    if (active[2] && !active[0]) {
      across = 2;
      depth = 1;
    } else if (active[2] && !active[1]) depth = 2;
  }
  const fixed = 3 - across - depth;
  const values = [0, 0, 0];
  const nearest = axis => Math.max(0, Math.min(n - 1, Math.round((centre[axis] - coord[0]) / (coord[1] - coord[0]))));
  values[fixed] = coord[nearest(fixed)];
  const rows = [];
  let min = 0, max = 0;
  for (const q of coord) {
    values[depth] = q;
    const row = new Float64Array(n);
    for (let j = 0; j < n; j++) {
      values[across] = coord[j];
      const v = field(values[0], values[1], values[2], time);
      if (!Number.isFinite(v) || Math.abs(v) > 1e6) return null;
      row[j] = v;
      min = Math.min(min, v);
      max = Math.max(max, v);
    }
    rows.push(row);
  }
  return { rows, min, max, near: nearest(depth), axes: 'xyz'[across] + 'xyz'[depth] };
}

// The quartic tails can be hundreds of times higher than the central
// barrier. Frame both minima using a smaller patch of the same grid.
function detail(cut, model, coord, mass) {
  const { id, params, centre } = model;
  if (id !== 'doubleWell' && id !== 'ring') return cut;
  const half = id === 'ring' ? 1.25 * params.radius : 0.71 * params.separation;
  const depth = id === 'ring' || !params.omega || !params.height ? half
    : Math.min(half, Math.sqrt(params.height / mass) / params.omega);
  const spans = [half, depth].map((radius, d) => {
    const c = centre['xyz'.indexOf(cut.axes[d])];
    const lo = coord.findIndex(x => x >= c - radius);
    const hi = coord.findLastIndex(x => x <= c + radius) + 1;
    return [lo, hi];
  });
  if (spans.some(([a,b]) => b - a < 4)) return cut;
  const [[left, right], [start, end]] = spans;
  const rows = cut.rows.slice(start, end).map(row => row.subarray(left, right));
  let min = 0, max = 0;
  for (const row of rows) {
    min = Math.min(min, ...row);
    max = Math.max(max, ...row);
  }
  return { rows, min, max, near: cut.near-start, axes: cut.axes };
}

function wireframe(model, coord, mass, time) {
  const cut = potentialCut(model, coord, mass, time);
  if (!cut) return null;
  const { min, max, rows, near } = detail(cut, model, coord, mass);
  const n = rows.length;
  const y = v => max === min ? 14 : +(25 - 22 * (v - min) / (max - min)).toFixed(2);
  const sampled = new Set(Array.from({ length: 9 }, (_, i) => Math.round(i * (n - 1) / 8)));
  sampled.add(near);
  // Include both faces of an arbitrarily positioned wall even if the
  // regular wireframe rows would all pass outside the solid material.
  if (model.id === 'doubleSlit') {
    const faces = rows.flatMap((row, i) => row.some(Boolean) ? [i] : []);
    if (faces.length) {
      sampled.add(faces[0]);
      sampled.add(faces.at(-1));
    }
  }
  const paths = Array.from(sampled).sort((a, b) => a-b).map(i => {
    const row = rows[i];
    const distance = i / (n-1);
    const dx = 60/row.length;
    let d = 'M0 ' + y(row[0]);
    if (sharp.has(model.id)) {
      for (let j = 1; j < row.length; j++) {
        if (row[j] !== row[j-1]) d += 'H' + j*dx + 'V' + y(row[j]);
      }
    } else {
      for (let j = 0; j < row.length; j++) d += 'L' + (j+0.5)*dx + ' ' + y(row[j]);
    }
    d += 'H60';
    return { d, i, distance };
  });
  return { axes: cut.axes, paths, near, zero: y(0) };
}

function PotentialPlot({ model, coord, mass, time }) {
  const drawing = useMemo(() => wireframe(model, coord, mass, time), [model, coord, mass, time]);
  if (!drawing) return <span className="invalid-plot">invalid V</span>;
  const { paths, zero } = drawing;
  return (
    <svg aria-hidden="true" viewBox="0 0 80 42" fill="none" stroke="currentColor" strokeLinejoin="round">
      <title>{'potential energy · ' + drawing.axes + ' slice' + (model.dynamic ? ' · t = ' + time.toFixed(3) : '')}</title>
      <path d={`M18 ${zero}h60l-16 14H2Z`} strokeDasharray="2 2" opacity=".35" />
      {paths.map(({ d, i, distance }) =>
        <path key={i} d={d} transform={`translate(${18-16*distance} ${14*distance})`}
          strokeWidth={i === drawing.near ? 1.55 : 1.05}
          opacity={i === drawing.near ? 1 : 0.36 + distance*0.56} />)}
    </svg>
  );
}

export function PotentialGallery({ options, models, model, select, N, L, mass, time = 0 }) {
  const [expanded, setExpanded] = useState(false);
  const coord = useMemo(() => createCoordinateArray(N, L), [N, L]);
  const quick = primary.includes(model.id) ? primary : [...primary.slice(0, -1), model.id];
  const keys = expanded ? [...primary, ...options.map(p => p.id).filter(id => !primary.includes(id))] : quick;
  return <>
    <div className="potentials" role="group" aria-label="potential gallery">
      {keys.map(id => {
        const { name } = options.find(o => o.id === id);
        const preview = id === model.id ? model : models[id];
        return (
          <button key={id} aria-pressed={id === model.id} aria-label={name} title={name}
            onClick={() => { select(id); setExpanded(false); }}>
            <PotentialPlot model={preview} coord={coord} mass={mass} time={id === 'custom' ? time : 0} />
            {labels[id] ?? name}
          </button>
        );
      })}
    </div>
    <div className="model-row">
      <button className="gallery-toggle" aria-expanded={expanded} onClick={() => setExpanded(!expanded)}>
        <GridFourIcon size={15} />{expanded ? 'show fewer' : 'all ' + options.length + ' models'}
      </button>
      <label className="grid-field">
        <select aria-label="potential model" value={model.id}
          onChange={e => { select(e.target.value); setExpanded(false); }}>
          {options.map(o => <option key={o.id} value={o.id}>{o.name}</option>)}
        </select>
        <CaretDownIcon size={13} />
      </label>
    </div>
    {expanded && <p className="physics-note">height shows potential energy on a slice. each plot has its own scale. ring and double well zoom in on the minima. the dashed frame marks zero.</p>}
  </>;
}
