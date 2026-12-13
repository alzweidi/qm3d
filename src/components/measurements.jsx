import { useState } from 'react';

// Read straight from the sampled potential. A sharp wall narrower than a
// cell must look as coarse here as it does to the propagator.
export function sampleProfile(V, coord, model) {
  const { id, params, centre } = model;
  const n = coord.length;
  let axis = 'xyz'.indexOf(params.axis ?? params.axes?.[0] ?? 'x');
  if (id === 'doubleSlit' || id === 'ring') axis = (axis + 1) % 3;
  const stride = [1, n, n*n];
  const dx = coord[1] - coord[0];
  const indices = centre.map(x => Math.min(n - 1, Math.max(0, Math.round((x - coord[0]) / dx))));
  indices[axis] = 0;
  const offset = indices.reduce((sum, j, d) => sum + j * stride[d], 0);
  const values = Array.from(coord, (_, i) => V[offset + i * stride[axis]]);
  return { values, axis: 'xyz'[axis] };
}

function number(x) {
  if (Math.abs(x) < 5e-7) return '0';
  return Number(x.toPrecision(5)).toString();
}

export function PotentialProfile({ profile }) {
  const [cut, setCut] = useState(0);
  if (!profile) return null;
  const { values, axis } = profile.cuts?.[cut] ?? profile;
  const lo = Math.min(...values), hi = Math.max(...values);
  const min = Math.min(0, lo), max = Math.max(0, hi);
  const y = v => max === min ? 24 : 43 - 38 * (v - min) / (max - min);
  const zero = y(0);
  const path = 'M0 ' + y(values[0]) + values.map((v, i) => 'V' + y(v) + 'H' + (i+1)*280/values.length).join('');
  return (
    <div className="profile">
      <div className="readout">
        {profile.cuts ? (
          <div className="slice-axes" role="group" aria-label="potential profile">
            {profile.cuts.map(({ axis: a }, i) => (
              <button key={a} aria-label={'profile along ' + a} aria-pressed={cut === i} onClick={() => setCut(i)}>{a}</button>
            ))}
          </div>
        ) : <span>{profile.mask ? 'wall mask · ' + axis : 'V(' + axis + ') · grid samples'}</span>}
        <span>{profile.mask ? 'open 0 · solid 1' : number(lo) + ' … ' + number(hi)}</span>
      </div>
      <svg role="img" aria-label={'sampled potential along ' + axis} viewBox="0 0 280 48" preserveAspectRatio="none">
        <path d={'M0 ' + zero + 'H280 M140 0V48'} stroke="#44474c" strokeDasharray="2 4" />
        <path d={path + 'V' + zero + 'H0Z'} fill="var(--accent)" opacity="0.08" />
        <path d={path} stroke="var(--accent)" strokeWidth="1.3" fill="none" />
      </svg>
    </div>
  );
}

export function Observables({ data }) {
  if (!data) return <p className="physics-note">a nonzero wave is needed for expectation values.</p>;
  const { position, momentum, sigmaX, sigmaP, highK } = data;
  return <>
    <div className="energy-lines">
      {[['kinetic', data.kinetic], ['potential', data.potential], ['total energy', data.energy]].map(([name, value]) => (
        <div key={name}><span>{name}</span><span title={String(value)}>{number(value)}</span></div>
      ))}
    </div>
    {data.drift != null && <div className="readout">
      <span>ΔE since t = {data.since.toFixed(4)}</span>
      <span>{data.drift.toExponential(3)}</span>
    </div>}
    <table className="observable-table">
      <thead><tr><th scope="col">axis</th>{['x', 'y', 'z'].map(a => <th key={a} scope="col">{a}</th>)}</tr></thead>
      <tbody>
        {[
          ['⟨x⟩', 'mean position', position], ['⟨p⟩', 'mean momentum', momentum],
          ['Δx', 'position deviation', sigmaX], ['Δp', 'momentum deviation', sigmaP],
          ['Δx Δp', 'uncertainty product', sigmaX.map((s, i) => s*sigmaP[i])],
        ].map(([label, title, row]) =>
          <tr key={label}>
            <th scope="row" title={title}>{label}</th>
            {row.map((v, d) => <td key={['x', 'y', 'z'][d]} title={String(v)}>{Math.abs(v) < 0.0005 ? '0.000' : v.toFixed(3)}</td>)}
          </tr>)}
      </tbody>
    </table>
    <div className="readout"><span>near nyquist</span><span>{(100 * highK).toFixed(3)}%</span></div>
    {highK > 0.01 && <p className="physics-note caution">appreciable weight near the grid limit. try a finer grid and check convergence.</p>}
    <p className="physics-note">at t = {data.time.toFixed(4)}, averaged over the remaining probability. {data.hardWall
      ? 'energy uses the hard-wall operator. momentum and near nyquist describe the fourier distribution on release.'
      : 'positions use the fixed box. wrapping across a face can inflate Δx.'}</p>
  </>;
}

// Check the realised mask, including the two edges of the periodic box.
// A narrow opening may disappear completely between cell centres.
export function slitResolution(values, coord, model) {
  const { params, centre } = model;
  if (params.height === 0) return 'zero height leaves no wall.';
  const q = 'xyz'.indexOf(params.axis);
  const samples = coord.filter(x => Math.abs(x - centre[q]) < params.width/2);
  if (!samples.length || values.every(v => !v)) return 'no solid wall is resolved on this grid.';
  if (Math.abs(centre[q]) + params.width/2 >= coord.length * (coord[1] - coord[0]) / 2) {
    return 'the wall reaches the box edge. move it towards the centre.';
  }
  const gaps = [];
  for (let i = 0; i < values.length; i++) {
    if (values[i] !== 0) continue;
    if (i === 0 || values[i-1] !== 0) gaps.push(0);
    gaps[gaps.length-1]++;
  }
  const expected = params.openings === 'both' ? 2 : params.openings === 'closed' ? 0 : 1;
  if (!values[0] || !values.at(-1) || gaps.length !== expected) {
    return 'the grid cuts off or merges an opening. centre the slits, widen the box or refine the grid.';
  }
  if (samples.length < 3 || gaps.some(width => width < 3)) {
    return 'fewer than three cells span the wall or a slit. refine the grid before comparing patterns.';
  }
  return '';
}

function percent(value) {
  if (value === 0) return '0%';
  if (value < 0.00001) return '<0.001%';
  return (100*value).toFixed(value < 0.01 ? 3 : 2) + '%';
}

export function SlitReadout({ data, L }) {
  if (!data) return null;
  const { axis, transverse, values, screen, beyond, inside, time } = data;
  const peak = values ? Math.max(...values) : 0;
  // Use a common lower bound on the vertical scale so an empty or closed
  // screen never looks as bright as a transmitted beam.
  const limit = Math.max(0.02, peak);
  const path = values?.map((v, i) =>
    (i ? 'L' : 'M') + (i+0.5)*280/values.length + ' ' + (65 - 62*v/limit)).join('');
  return (
    <div className="slit-readout">
      <div className="readout">
        <span>beyond wall <strong>{percent(beyond)}</strong></span>
        <span>in wall <strong>{percent(inside)}</strong></span>
      </div>
      {data.changed && <p className="physics-note caution">the wall changed. this wave still includes the previous run. launch again to compare openings.</p>}
      {!data.changed && time === 0 && (beyond > 0.001 || inside > 0.001) &&
        <p className="physics-note caution">the current wave already overlaps or extends past the wall. run the experiment for a fresh start.</p>}
      {values ? <>
        <div className="readout"><span>screen · {axis} = {number(screen)}</span><span>peak {peak > 0 && peak < 0.0001 ? peak.toExponential(2) : number(peak)}</span></div>
        <svg viewBox="0 0 280 66" preserveAspectRatio="none" role="img" aria-label={'screen density along ' + transverse}>
          <path d="M0 65H280 M70 0V65 M140 0V65 M210 0V65" stroke="#3b3e44" strokeDasharray="2 4" />
          <path d={path + 'V65H0Z'} fill="var(--accent)" opacity=".1" />
          <path d={path} fill="none" stroke="var(--accent)" strokeWidth="1.6" />
        </svg>
        <div className="readout"><span>−{L/2}</span><span>{transverse} = 0</span><span>+{L/2}</span></div>
        <p className="physics-note">density at t = {time.toFixed(3)}, integrated along the slits. the dashed line marks the screen in slice view.</p>
      </> : <p className="physics-note">the screen falls inside the wall or outside the box.</p>}
    </div>
  );
}
