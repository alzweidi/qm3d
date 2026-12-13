import { useEffect, useMemo, useRef, useState } from 'react';
import { grids, maxSteps, resultPatch, runSettings, solver, sourceWave, stepSize, unstableResult } from './propagation.js';
import './compute.css';

const number = n => Number(n.toPrecision(5)).toString();

function launch() {
  return new Worker(new URL('./compute.worker.js', import.meta.url), { type: 'module' });
}

function Slice({ cells, n, peak, label }) {
  const canvasRef = useRef(null);
  useEffect(() => {
    const context = canvasRef.current.getContext('2d');
    if (!context) return;
    const image = context.createImageData(n, n);
    for (let i = 0; i < n * n; i++) {
      const j = 4 * ((n - 1 - Math.floor(i / n)) * n + i % n);
      const a = Math.sqrt(cells[i] / (peak || 1));
      image.data[j] = 11 + 222 * a ** 1.8;
      image.data[j + 1] = 15 + 237 * a;
      image.data[j + 2] = 18 + 149 * Math.sin(a * 2.1);
      image.data[j + 3] = 255;
    }
    context.putImageData(image, 0, 0);
  }, [cells, n, peak]);
  return <figure className="compute-slice">
    <canvas width={n} height={n} ref={canvasRef} aria-label={label + ' xy density slice'} role="img" />
    <figcaption>{label}</figcaption>
  </figure>;
}

function Run({ job, apply, ready, width, canVerify }) {
  const { N, L, source, time, steps } = job;
  const [progress, setProgress] = useState(null);
  const [error, setError] = useState('');
  const [result, setResult] = useState(null);
  const [optIn, setOptIn] = useState(false);
  const [verify, setVerify] = useState(false);
  const [checking, setChecking] = useState(false);
  const workerRef = useRef(null);
  useEffect(() => () => workerRef.current?.terminate(), []);
  const initial = useMemo(() => {
    const value = sourceWave(job);
    const pair = [0, 0];
    return Float32Array.from({ length: N ** 2 }, (_, i) => {
      value(N ** 3 / 2 + i, pair);
      return pair[0] ** 2 + pair[1] ** 2;
    });
  }, [job, N]);
  const peak = Math.max(initial.reduce((a, b) => Math.max(a, b), 0),
    result?.slice.reduce((a, b) => Math.max(a, b), 0) ?? 0);

  function stop() {
    workerRef.current?.terminate();
    workerRef.current = null;
    setProgress(null);
    setChecking(false);
  }
  function run() {
    setResult(null);
    setError('');
    setProgress(0);
    try {
      const worker = launch();
      workerRef.current = worker;
      worker.onmessage = ({ data }) => {
        if (workerRef.current !== worker) return;
        if (data.checking) {
          setChecking(true);
          setProgress(data.checked);
        }
        else if (data.step) setProgress(data.step);
        else {
          stop();
          if (data.error) setError(data.error);
          else setResult(data.result);
        }
      };
      worker.onerror = () => {
        if (workerRef.current !== worker) return;
        stop();
        setError('the worker stopped unexpectedly. try a smaller grid');
      };
      worker.postMessage({ ...job, verify: canVerify && verify, allowLarge: optIn });
    } catch (cause) {
      stop();
      setError(cause.message);
    }
  }
  function applyResult() {
    apply(resultPatch(job, result));
  }
  const drift = result && (result.probability - result.initial) / result.initial;
  const unstable = result && unstableResult(result, width);
  return <div className="lab-column">
    <h3 className="lab-heading">3d propagation</h3>
    <div className="lab-plot compute-preview">
      <Slice label={'start · t = ' + number(time)} cells={initial} n={N} peak={peak} />
      {result && <Slice label={'finish · t = ' + number(result.time)} cells={result.slice} n={N} peak={peak} />}
    </div>
    <div className="lab-stats">
      <span>x → y ↑ · z = {number(L / (2 * N))}</span>
      <span>brightness ∝ |ψ| · peak |ψ|² {number(peak)}</span>
    </div>
    {N === 256 && <label className="lab-row lab-note">
      <input type="checkbox" checked={optIn} disabled={progress !== null} onChange={e => setOptIn(e.target.checked)} />
      allow a 128 mib gpu wave buffer{job.model.id !== 'free' && ', a 128 mib potential buffer'} plus transfer and driver memory
    </label>}
    {canVerify && <label className="lab-row lab-note">
      <input type="checkbox" checked={verify} disabled={progress !== null} onChange={e => {
        setVerify(e.target.checked);
        setResult(null);
        setError('');
      }} />
      check every complex cell against a second run on the cpu · fp64{N >= 128 && ` · ${16*N**3/2**20} mib extra, may take minutes`}
    </label>}
    <div className="lab-row">
      {progress === null ?
        <button className="lab-primary" onClick={run} disabled={!ready || (N === 256 && !optIn)}>
          {result ? 'run again' : 'run in worker'}
        </button> :
        <>
          <button className="lab-action" onClick={stop}>stop</button>
          <progress className="compute-progress" value={progress} max={steps} aria-label="compute progress" />
          <span className="lab-number">{checking && 'cpu check · '}{progress} / {steps}</span>
        </>}
      {result?.real && <button className="lab-action" disabled={unstable} onClick={applyResult}>open result in simulator</button>}
      {result && <span className="lab-number">{result.backend} · {(result.ms / 1000).toFixed(3)} s</span>}
    </div>
    {error && <p role="alert">{error}</p>}
    {result?.reason && <p className="lab-warning">webgpu failed. the cpu completed this run. {result.reason}</p>}
    {unstable && <p role="alert">the probability or wave error check failed. try the cpu or fewer steps.</p>}
    {result && <div className="compute-data">
      <span>∫ |ψ|² d³x <strong>{result.probability.toPrecision(9)}</strong></span>
      <span>relative ΔP <strong>{drift.toExponential(3)}</strong></span>
      <span>⟨x⟩ <strong>{result.mean.toPrecision(9)}</strong></span>
      {result.error != null && <span>complex l² error <strong>{result.error.toExponential(3)}</strong></span>}
      {result.cpuError != null && <span>relative l² vs cpu <strong>{result.cpuError.toExponential(3)}</strong></span>}
      <span>numerical tolerance <strong>{result.tolerance.toExponential(1)}</strong></span>
    </div>}
    {result && <p className="lab-note">
      {result.cycles === 1 && steps > 1 && 'free evolution uses one fourier round trip for the entire interval. '}
      {result.cpuError != null && 'relative l² includes phase and compares with the final cpu wave. '}
      the tolerance checks {width ? 'probability gain' : 'probability drift'} and any displayed wave errors. {N >= 128 ?
        'check sensitivity by varying the grid and time step at fixed duration.' :
        'check the grid and time step separately in accuracy.'}
    </p>}
    <p className="lab-note">{source === 'benchmark' ?
      'equal amplitudes in the zero mode and (3, −2, 1). the error compares every complex cell with the exact free solution, including phase.' :
      source === 'packet' ? 'a normalised gaussian starts at x = −l/6 with σ = l/14 and kₓ = 8π/l, where l is the box length.' :
      'the run uses a copy of the paused state, including its remaining probability.'}
      {' '}timings include setup, propagation and readback. changing the setup discards this run.</p>
  </div>;
}

export default function Compute({ snapshot, apply }) {
  const [limits, setLimits] = useState(null);
  const [failure, setFailure] = useState('');
  const [processor, setProcessor] = useState('auto');
  const [source, setSource] = useState(snapshot.wave ? 'live' : 'packet');
  const [grid, setGrid] = useState(snapshot.N);
  const [choice, setChoice] = useState(snapshot.model.hardWall ? 'free' : 'current');
  const [steps, setSteps] = useState(8);
  const [scale, setScale] = useState(snapshot.dtScale);
  const [fixed, setFixed] = useState(false);
  const live = source === 'live';
  const settings = runSettings(snapshot, source, choice, grid, scale);
  const { model, dtScale } = settings;
  const { gpu, width, dynamic, order } = solver(settings);
  const backend = gpu ? processor : 'cpu';
  useEffect(() => {
    let worker;
    try {
      worker = launch();
      worker.onmessage = ({ data }) => {
        if (data.limits) setLimits(data.limits);
        else setFailure(data.error);
        worker.terminate();
      };
      worker.onerror = () => setFailure('unable to start the compute worker');
      worker.postMessage({ probe: true });
    } catch (error) {
      queueMicrotask(() => setFailure(error.message));
    }
    return () => worker?.terminate();
  }, []);
  const available = grids.filter(n =>
    (backend !== 'cpu' && limits?.gpu.includes(n)) || (backend !== 'gpu' && limits?.cpu.includes(n)));
  const N = live ? snapshot.N : available.includes(grid) ? grid : snapshot.N;
  const count = Math.min(steps, maxSteps(N));
  const stepGrid = fixed && N > 64 ? snapshot.N : N;
  const job = { ...settings, N, backend, steps: count, stepGrid };
  const dt = stepSize(job);
  const gridReady = available.includes(N);
  const canVerify = limits?.gpu.includes(N) && (N !== 128 || limits.cpu.includes(N)) &&
    (backend === 'gpu' || (backend === 'auto' && !limits.software));
  return <div className="lab-split">
    <Run key={[N, source, model.id, backend, count, dtScale, stepGrid].join('/')} job={job} apply={apply} ready={gridReady}
      width={width} canVerify={canVerify} />
    <div className="lab-controls">
      <label className="lab-field">processor
        <select value={backend} disabled={!gpu} onChange={e => setProcessor(e.target.value)}>
          <option value="auto">auto · hardware or cpu</option>
          <option value="gpu" disabled={!limits?.gpu.length}>webgpu · fp32</option>
          <option value="cpu">cpu · fp64</option>
        </select>
      </label>
      {failure ? <p role="alert">{failure}</p> : <p className="lab-note">{!limits ? 'checking worker support…' :
        model.hardWall ? 'hard walls use the simulator’s cpu solver. only the paused state keeps this boundary.' :
        !gpu ? 'fourth-order steps require the cpu worker.' :
        !limits.gpu.length ? 'webgpu unavailable. using the cpu worker.' :
        limits.software ? 'software webgpu detected. auto prefers the cpu.' :
        'webgpu available. auto falls back to the cpu on supported grids.'}</p>}
      <label className="lab-field">initial state
        <select value={source} onChange={e => setSource(e.target.value)}>
          <option value="live" disabled={!snapshot.wave}>paused wave</option>
          <option value="packet">gaussian packet</option>
          <option value="benchmark">analytic benchmark</option>
        </select>
      </label>
      <label className="lab-field">potential
        <select value={source === 'benchmark' ? 'free' : live ? 'current' : choice} disabled={source !== 'packet'}
          onChange={e => setChoice(e.target.value)}>
          <option value="current" disabled={!live && !!snapshot.model.hardWall}>
            current · {snapshot.model.id}{snapshot.model.hardWall ? ' · hard wall' : ''}
          </option>
          <option value="free">free space</option>
        </select>
      </label>
      <label className="lab-field">grid
        <select value={N} disabled={live || !limits} onChange={e => setGrid(Number(e.target.value))}>
          {grids.map(n => <option key={n} value={n} disabled={!available.includes(n)}>{n}³</option>)}
        </select>
      </label>
      <p className="lab-note">{live ? 'the paused wave keeps its grid, field, time step and boundary settings. choose a fresh state for larger grids.' :
        '128³ and 256³ return a slice and diagnostics only. 256³ requires a hardware adapter and reported memory headroom.'}</p>
      <label className="lab-field"><span>steps <output>{count}</output></span>
        <input type="range" aria-label="compute steps" min="1" max={maxSteps(N)} value={count}
          style={{ '--fill': (count - 1) * 100 / (maxSteps(N) - 1) + '%' }} onChange={e => setSteps(Number(e.target.value))} />
      </label>
      {N > 64 && <label className="lab-row lab-note">
        <input type="checkbox" checked={fixed} onChange={e => setFixed(e.target.checked)} />
        use the {snapshot.N}³ spacing for Δt across refinements
      </label>}
      <label className="lab-field"><span>time step · Δt / Δx²{stepGrid !== N && ' at ' + stepGrid + '³'} <output>{dtScale}</output></span>
        <input type="range" aria-label="compute step scale" disabled={live} min="0.001" max="0.15" step="0.001" value={dtScale}
          style={{ '--fill': (dtScale - 0.001) * 100 / 0.149 + '%' }} onChange={e => setScale(Number(e.target.value))} />
      </label>
      <div className="lab-stats"><span>Δt {number(dt)}</span><span>duration {number(count * dt)}</span></div>
      {stepGrid !== N && <p className="lab-note">only the time step uses the coarser spacing. halve Δt and double the steps to test time error on the fine grid.</p>}
      <p className="lab-note">{order === 4 ? 'fourth' : 'second'}-order split step · {dynamic ? 'time-dependent' : 'static'} field · {width ?
        'absorbing layer. a decrease in probability is expected when the wave reaches the edges.' :
        model.hardWall ? 'hard wall. the absorbing layer is inactive.' : 'periodic boundaries. the absorbing layer is inactive.'}</p>
      {dynamic && <p className="lab-note">both half steps use the field at the midpoint. check that Δt resolves the fastest drive. the cpu comparison uses identical sample times.</p>}
    </div>
  </div>;
}
