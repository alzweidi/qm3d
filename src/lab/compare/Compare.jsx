import { useEffect, useMemo, useRef, useState } from 'react';
import { defaultModel, potentials } from '../../components/controls.jsx';
import { orientation } from './analysis.js';
import { Plot } from './plots.jsx';
import './compare.css';

const name = model => model.hardWall ? model.id === 'free' ? 'infinite box' : 'hard slits' :
  potentials.find(p => p.id === model.id).name;
const tick = value => Number(value.toPrecision(6));

function Pair({ snapshot, alternate, apply, options, setOptions, reset, select, active, caption }) {
  const workerRef = useRef(null);
  const applyRef = useRef(apply);
  useEffect(() => { applyRef.current = apply; }, [apply]);
  const [frame, setFrame] = useState(null);
  const [playing, setPlaying] = useState(false);
  // Preserve both worker states and clocks across tabs. A continuous run
  // pauses when hidden. At most the already submitted batch can finish.
  if (!active && playing) setPlaying(false);
  const [batch, setBatch] = useState(2);
  const [index, setIndex] = useState(snapshot.N / 2);
  const [error, setError] = useState('');
  const { L, N, model } = snapshot;
  const { view, axis, depth } = options;
  const surfaces = view === 'landscape';
  const fourier = view === 'fourier';
  const ready = frame && frame.view === view && frame.axis === axis && frame.depth === depth;
  const same = !fourier && !surfaces;
  const range = useMemo(() => frame?.view === 'landscape' ?
    [Math.min(0, frame.left.low, frame.right.low), Math.max(0, frame.left.high, frame.right.high)] : null, [frame]);
  useEffect(() => {
    let worker, live = true;
    function close() {
      live = false;
      workerRef.current = null;
      worker?.terminate();
    }
    function failed(message) {
      if (!live) return;
      close();
      setPlaying(false);
      setError(message);
    }
    try {
      worker = new Worker(new URL('./pair.worker.js', import.meta.url), { type: 'module' });
      worker.onmessage = ({ data }) => {
        if (!live) return;
        if (data.error) failed(data.error);
        else if (data.state) applyRef.current({ ...data.state, continuation: true });
        else setFrame(data.frame);
      };
      worker.onerror = () => failed('the comparison worker stopped. reset to try again.');
      worker.postMessage({ snapshot, alternate });
      workerRef.current = worker;
    } catch {
      queueMicrotask(() => failed('could not start the comparison worker. reset to try again.'));
    }
    return close;
  }, [snapshot, alternate]);
  useEffect(() => {
    workerRef.current?.postMessage({ options });
  }, [options]);
  useEffect(() => {
    if (!active || !playing || !ready) return;
    // Back pressure. Issue the next request only after painting the last
    // reply so the worker never queues an unbounded stream of FFTs.
    const timer = setTimeout(() => workerRef.current?.postMessage({ options, steps: batch }), 35);
    return () => clearTimeout(timer);
  }, [active, playing, ready, frame, batch, options]);
  const [u, v] = orientation(axis).map(i => 'xyz'[i]);
  const set = patch => setOptions(o => ({ ...o, ...patch }));
  const position = cell => ((cell + 0.5 - N / 2) * L / N).toFixed(3);
  const profilePeak = same && ready ? Math.max(...frame.left.marginal, ...frame.right.marginal) : null;
  const peak = same && ready ? Math.max(frame.left.peak, frame.right.peak) : 0;
  return <div className="lab-split">
    <div className="lab-column">
      <div className="lab-row">
        <button disabled={!!error || !ready} className="lab-primary" onClick={() => setPlaying(!playing)}>{playing ? 'pause' : 'play'}</button>
        <button className="lab-action" disabled={!!error || playing || !ready}
          onClick={() => workerRef.current?.postMessage({ options, steps: 1 })}>one step</button>
        {reset}
        <span className="lab-number">t = {tick(frame?.time ?? snapshot.time)}</span>
      </div>
      {error ? <p role="alert">{error}</p> : ready ? <>
        <div className="compare-pair">
          <Plot title={fourier ? 'position' : 'a · ' + name(model)} field={frame.left} axis={axis} N={N}
            peak={peak || frame.left.peak} range={range} profilePeak={profilePeak} index={index} onIndex={setIndex} />
          <Plot title={fourier ? 'momentum' : 'b · ' + caption} field={frame.right} axis={axis} N={N}
            peak={peak || frame.right.peak} range={range} profilePeak={profilePeak} index={index} onIndex={setIndex} spectral={fourier} />
        </div>
        {surfaces ? <p className="lab-note">potential energy at {axis} = {position(depth)}. {model.hardWall
          ? 'hard walls show excluded cells at 1. this mask has no energy scale.'
          : 'height uses a shared scale, with zero dashed.'} profiles sample a row at {v} = {position(index)}. surfaces join adjacent cell centres.</p> :
          <div className="lab-stats">
            <span>p{same ? 'ₐ' : ''} = {tick(frame.left.p)}</span>
            {same ? <span>pᵦ = {tick(frame.right.p)}</span> : <span>Δp bin = {tick(frame.right.step)}</span>}
            <span>Δx cell = {tick(frame.left.step)}</span>
          </div>}
      </> : <p className="lab-note">sampling wave…</p>}
      {!surfaces && <p className="lab-note">colour follows the square root of the projected density along {axis}. the curves integrate over {v} as well.
        {fourier ? ' each map has its own scale. the first momentum bin holds the nyquist mode.' : ' the maps share one scale and the curves share another. both runs start from identical waves.'} move over either plot to read a bin.</p>}
    </div>
    <div className="lab-controls">
      <label className="lab-field">compare
        <select value={view} onChange={e => set({ view: e.target.value })}>
          <option value="fourier">position + momentum</option>
          <option value="pair">two simulations</option>
          <option value="landscape">potential landscapes</option>
        </select>
      </label>
      <p className="lab-note">a · {name(model)} · {N}³ · Δt = {tick(snapshot.dt)}</p>
      {!fourier && select}
      <label className="lab-field">plane
        <select value={axis} onChange={e => set({ axis: e.target.value })}>
          <option value="z">xy</option><option value="y">xz</option><option value="x">yz</option>
        </select>
      </label>
      {surfaces && <label className="lab-field"><span>depth {axis}<output>{position(depth)}</output></span>
        <input type="range" min="0" max={N - 1} step="1" value={depth} onChange={e => set({ depth: e.target.valueAsNumber })} />
      </label>}
      <label className="lab-field">
        <span>{surfaces ? 'profile row ' + v : 'read bin along ' + u}<output>{index + 1} / {N}</output></span>
        <input type="range" min="0" max={N - 1} value={index} onChange={e => setIndex(e.target.valueAsNumber)} />
      </label>
      <label className="lab-field"><span>steps per update<output>{batch}</output></span>
        <input type="range" min="1" max="12" value={batch} onChange={e => setBatch(e.target.valueAsNumber)} />
      </label>
      <hr />
      <div className="lab-row">
        {(fourier ? [0] : [0, 1]).map(i => <button key={i} className="lab-action" disabled={playing || !!error || !ready}
          onClick={() => workerRef.current?.postMessage({ take: i })}>{fourier ? 'use this wave' : 'use wave ' + 'ab'[i]}</button>)}
      </div>
      <p className="lab-note">{fourier ? 'both plots use wave a. ' : 'changing b restarts the pair. '}both runs start at t = {tick(snapshot.time)} with the same simulator wave. pause and use a wave to keep its result.</p>
      {!fourier && snapshot.time > 0 && <p className="lab-note">the change in potential for b happens at this starting time. for a comparison from launch, open the lab at t = 0.</p>}
      {model.hardWall && <p className="lab-note">{fourier ? 'momentum shows the fourier distribution on release.' : 'a retains hard boundaries. b uses periodic boundaries unless labelled hard.'}</p>}
    </div>
  </div>;
}

// Selecting the same family used to run a second copy with all the same
// parameters and no indication the two charts were identical.
export function comparisonTarget(model, other) {
  if (model.id !== other.id) return { alternate: other, caption: name(other) };
  if (model.hardWall) return {
    alternate: { id: model.id, params: model.params, centre: model.centre },
    caption: model.id === 'free' ? 'periodic free space' : 'finite wall · same openings',
  };
  if (model.id === 'doubleSlit') {
    const openings = model.params.openings === 'both' ? 'closed' : 'both';
    const alternate = { ...model, params: { ...model.params, openings } };
    return { alternate, caption: openings === 'closed' ? 'closed wall' : 'both slits' };
  }
  const alternate = defaultModel(model.id);
  const identical = alternate.centre.every((x, i) => x === model.centre[i]) &&
    Object.entries(alternate.params).every(([k, value]) => model.params[k] === value) &&
    model.source === alternate.source;
  return { alternate, caption: name(model) + (identical ? ' · identical control' : ' · defaults') };
}

export default function Compare({ snapshot, models, apply, active = true }) {
  const [second, setSecond] = useState(snapshot.model.id === 'free' ? 'harmonic' : 'free');
  const [revision, setRevision] = useState(0);
  const [options, setOptions] = useState({ view: 'fourier', axis: 'z', depth: snapshot.N / 2 });
  const { alternate, caption } = useMemo(() => comparisonTarget(snapshot.model, models[second]),
    [snapshot, models, second]);
  const reference = comparisonTarget(snapshot.model, snapshot.model).caption;
  return <Pair key={second + revision} snapshot={snapshot} alternate={alternate} apply={apply}
    options={options} setOptions={setOptions} active={active} caption={caption}
    reset={<button className="lab-action" onClick={() => setRevision(v => v + 1)}>reset pair</button>}
    select={<label className="lab-field">b · potential
        <select value={second} onChange={e => setSecond(e.target.value)}>
          {potentials.map(p => <option key={p.id} value={p.id}>{p.id === snapshot.model.id ? reference : p.name}</option>)}
        </select>
      </label>} />;
}
