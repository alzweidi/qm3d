import { periodicBackend } from '../engine/periodic.js';
import { useMemo, useRef, useState } from 'react';
import { DownloadSimpleIcon, LinkIcon, UploadSimpleIcon } from '@phosphor-icons/react';
import { createCoordinateArray } from '../physics/quantum.js';
import { createObservables } from '../physics/observables.js';
import { decodeState, encodeState, fileLimit, setupHash, sharedSetup, units } from './state.js';
import { modelAtTime, propagator } from './wave.js';

function save(parts, name, type) {
  const link = document.createElement('a');
  const url = URL.createObjectURL(new Blob(parts, { type }));
  link.href = url;
  link.download = name;
  link.click();
  setTimeout(() => URL.revokeObjectURL(url), 30000);
}

function csv({ N, L, time, real, imaginary, model }, V) {
  const coord = createCoordinateArray(N, L);
  const parts = ['t,x,y,z,real,imaginary,density,' + (model.hardWall ? 'excluded_cell' : 'V') + '\n'];
  let i = 0;
  for (const z of coord) {
    const lines = [];
    for (const y of coord) for (const x of coord) {
      const a = real[i], b = imaginary[i];
      lines.push([time, x, y, z, a, b, a * a + b * b, V[i++]].join(','));
    }
    parts.push(lines.join('\n') + '\n');
  }
  return parts;
}

function readLink() {
  if (!location.hash.startsWith('#setup=')) return null;
  try {
    return { snapshot: sharedSetup(location.hash) };
  } catch {
    return { error: 'couldn’t open the setup. check the link or use a saved file.' };
  }
}

function show(value) {
  return value == null ? '—' : Number(value.toPrecision(6)).toString();
}

export default function Notebook({ snapshot, apply, unitLength, setUnitLength }) {
  const inputRef = useRef(null);
  const [message, setMessage] = useState('');
  const [error, setError] = useState('');
  const [link] = useState(readLink);
  const { L, N, time, real, imaginary, mass, dt } = snapshot;
  const hash = useMemo(() => setupHash({ ...snapshot, unitLength }), [snapshot, unitLength]);
  const data = useMemo(() => {
    try {
      const field = modelAtTime(snapshot);
      const measures = createObservables(N, L)(real, imaginary, field, mass);
      if (measures && snapshot.model.hardWall) {
        measures.kinetic = measures.energy = propagator(snapshot).kinetic(real, imaginary);
        measures.potential = 0;
      }
      return { field, measures };
    } catch (e) {
      return { error: e.message };
    }
  }, [snapshot, L, N, real, imaginary, mass]);
  const u = units(unitLength);
  const m = data.measures;
  const rows = [
    ['box length', L, u.length, 'nm'], ['cell width', L / N, u.length, 'nm'],
    ['time', time, u.time, 'fs'], ['time step', dt, u.time, 'fs'],
    ['mass', mass, 1, 'mₑ'], ['kinetic energy', m?.kinetic, u.energy, 'eV'],
    ['potential energy', m?.potential, u.energy, 'eV'], ['total energy', m?.energy, u.energy, 'eV'],
    ['position spread Δx', m?.sigmaX[0], u.length, 'nm'], ['momentum spread Δpₓ', m?.sigmaP[0], u.momentum, 'kg m/s'],
  ];
  function action(fn) {
    setError('');
    setMessage('');
    try { fn(); } catch (e) { setError(e.message); }
  }
  async function restore(file) {
    if (!file) return;
    setMessage('');
    try {
      if (file.size > fileLimit) throw new Error('file too large');
      apply(decodeState(await file.arrayBuffer()));
    } catch (e) { setError('couldn’t load this file. ' + e.message); }
  }
  async function share() {
    const url = location.href.split('#')[0] + hash;
    setError('');
    try {
      await navigator.clipboard.writeText(url);
      setMessage('setup link copied');
    } catch { setMessage(url); }
  }
  return <div className="lab-split">
    <div className="lab-column">
      {link?.snapshot && <div className="lab-row">
        <button className="lab-primary" onClick={() => apply(link.snapshot)}>load shared setup</button>
        <span className="lab-number">{link.snapshot.wave} · {link.snapshot.model.id} · {link.snapshot.N}³ · t = 0</span>
      </div>}
      {link?.error && <p role="alert">{link.error}</p>}
      <div>
        <h3 className="lab-heading">physical units</h3>
        <p className="lab-note">one unit of length is {show(unitLength)} nm. mass is measured in electron masses. changing this scale reinterprets the same dimensionless solution.</p>
      </div>
      <div className="lab-plot notebook-table">
        <table>
          <thead><tr><th>quantity</th><th>ℏ = 1</th><th>physical</th></tr></thead>
          <tbody>{rows.map(([name, value, scale, unit]) => <tr key={name}>
            <th>{name}</th><td>{show(value)}</td><td>{value == null ? '—' : show(value * scale) + ' ' + unit}</td>
          </tr>)}</tbody>
        </table>
      </div>
      {data.error ? <p role="alert">{data.error}</p> : <div className="lab-stats">
        <span>live solver <strong>{periodicBackend(N)}</strong></span>
        <span>probability <strong>{show(m?.probability ?? 0)}</strong></span>
        <span>near nyquist <strong>{m ? show(100 * m.highK) + '%' : '—'}</strong></span>
      </div>}
      {m?.highK > 0.001 && <p className="lab-warning">the wave reaches the edge of the momentum grid. check convergence before interpreting these values.</p>}
      {snapshot.model.hardWall && <p className="lab-note">dirichlet boundaries · energy uses the confined wave. momentum describes a sudden release into the periodic box.</p>}
      <p className="lab-note">expectations refer to the probability left in the box. for length ℓ the energy scale is ℏ²/(mₑℓ²) and the time scale is mₑℓ²/ℏ.</p>
    </div>
    <div className="lab-controls">
      <label className="lab-field">
        <span>length scale <output>{show(unitLength)} nm</output></span>
        <input aria-label="length scale" type="range" min="-3" max="3" step="0.05" value={Math.log10(unitLength)}
          onChange={e => setUnitLength(10 ** e.target.valueAsNumber)} />
      </label>
      <hr />
      <button className="lab-primary" disabled={!!data.error} onClick={() => action(() =>
        save([encodeState({ ...snapshot, unitLength })], 'wave.qm3d', 'application/octet-stream'))}>
        <DownloadSimpleIcon size={17} /> save experiment
      </button>
      <input hidden type="file" accept=".qm3d" ref={inputRef} onChange={e => {
        restore(e.target.files?.[0]);
        e.target.value = '';
      }} />
      <button className="lab-action" onClick={() => inputRef.current.click()}><UploadSimpleIcon size={17} /> restore experiment</button>
      <p className="lab-note">saves the paused simulator at t = {show(time)} with its wave, potential, solver, packet and view. apply lab results first to save them here. restoring clears the timeline.</p>
      <hr />
      <button className="lab-action" disabled={!hash || !!data.error} onClick={share}><LinkIcon size={17} /> copy setup link</button>
      <p className="lab-note">{hash ? 'starts the named wave at t = 0 under these settings. share the file for this exact instant.' :
        'use a file for this wave. links need a named starting wave and a potential defined at t = 0.'}</p>
      <button className="lab-action" disabled={!data.field} onClick={() => action(() => save(csv(snapshot, data.field), 'wave.csv', 'text/csv'))}>
        <DownloadSimpleIcon size={17} /> export field csv
      </button>
      <p className="lab-note">{(N ** 3).toLocaleString('en-GB')} cells · t, x, y, z, real and imaginary parts of ψ, |ψ|² and {snapshot.model.hardWall ? 'the wall mask (1 = excluded)' : 'V in simulation units'}.</p>
      {message && <p role="status" className="lab-note" style={{ overflowWrap: 'anywhere' }}>{message}</p>}
      {error && <p role="alert">{error}</p>}
    </div>
  </div>;
}
