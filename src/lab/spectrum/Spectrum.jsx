import { useEffect, useRef, useState } from 'react';
import { potentialModels } from '../../physics/potentials.js';
import { superpose } from './solver.js';
import { drawSlice } from './slice.js';
import NodalSurface from './NodalSurface.jsx';
import './spectrum.css';

const precision = x => Math.abs(x) < 1e-12 ? '0' : Number(x.toPrecision(7)).toString();
const residual = x => x.toExponential(1);
const percent = x => Math.abs(x) < 1e-5 ? '< 0.001%' : Number((100*x).toPrecision(4)) + '%';
const caution = state => state.highK >= 0.01 || Math.abs(state.deviation) >= 0.01;

function Preview({ N, L, values, index }) {
  const canvasRef = useRef(null);
  const [axis, setAxis] = useState('z');
  const [nodes, setNodes] = useState(false);
  const [section, setSection] = useState(N/2);
  const plane = { x: 'yz', y: 'zx', z: 'xy' }[axis];
  useEffect(() => {
    if (nodes) return;
    const context = canvasRef.current.getContext('2d');
    if (!context) return;
    const image = context.createImageData(384, 384);
    drawSlice(image.data, 384, N, values, axis, section);
    context.putImageData(image, 0, 0);
  }, [N, values, axis, section,nodes]);

  return <div className="spectrum-preview">
    <div className="spectrum-between">
      <div className="spectrum-view">
        <button aria-pressed={!nodes} onClick={() => setNodes(false)}>{plane} slice</button>
        <button aria-pressed={nodes} onClick={() => setNodes(true)}>3d nodes</button>
      </div>
      <span><i>−</i> <b>+</b> · ψ{index}</span>
    </div>
    {nodes ? <NodalSurface values={values} N={N} index={index} /> : <>
    <canvas width={384} height={384} ref={canvasRef} role="img"
      aria-label={`signed amplitude of state ${index}, ${plane} plane with white zero crossings`} />
    <div className="spectrum-between">
      <div className="slice-axes">
        {['x','y','z'].map(a => <button key={a} aria-pressed={a === axis}
          onClick={() => setAxis(a)}>{a}</button>)}
      </div>
      <span>{axis} = {Number(((section + 0.5 - N/2)*L/N).toPrecision(4))}</span>
    </div>
    <input type="range" aria-label="slice position" min={0} max={N-1} value={section}
      style={{ '--fill': section*100/(N-1) + '%' }} onChange={e => setSection(+e.target.value)} />
    </>}
  </div>;
}

function Levels({ states, selected, select }) {
  const low = states[0].energy, high = states.at(-1).energy;
  const state = states[selected];
  const span = high - low;
  return <div className="spectrum-levels">
    <div className="spectrum-between">
      <strong>energy</strong><span>ΔE₀ = {precision(states[selected].energy - low)}</span>
    </div>
    <div className="spectrum-chart">
      <div className="spectrum-scale">
        {span > 0 && <span>{precision(high)}</span>}
        <span>{precision(low)}</span>
      </div>
      {states.map(({ energy, id }, i) => <button key={id} onClick={() => select(i)}
        aria-label={`inspect state ${i}, energy ${precision(energy)}`} aria-pressed={i === selected}>
        <span style={{ bottom: (span ? 100*(energy - low)/span : 0) + '%' }} />
        <small>ψ{i}</small>
      </button>)}
    </div>
    <div className="spectrum-reading">
      <div className="spectrum-between"><span>state</span><strong>{selected === 0 ? 'ground' : `excited · ${selected}`}</strong></div>
      <div className="spectrum-between"><span>grid energy</span><strong>{precision(state.energy)}</strong></div>
      <div className="spectrum-between"><span>grid residual ‖Hψ − Eψ‖</span><strong>{residual(state.residual)}</strong></div>
      <div className="spectrum-between"><span>near nyquist</span><strong>{percent(state.highK)}</strong></div>
      {state.reference != null && <>
        <div className="spectrum-between"><span>unbounded trap · same rank</span><strong>{precision(state.reference)}</strong></div>
        <div className="spectrum-between"><span>absolute difference</span><strong>{percent(Math.abs(state.deviation))}</strong></div>
      </>}
    </div>
  </div>;
}

function Convergence({ history, target }) {
  const logs = history.map(x => Math.log10(Math.max(x, 1e-16)));
  const threshold = Math.log10(target);
  const min = Math.min(...logs, threshold) - 0.5;
  const max = Math.max(...logs, threshold) + 0.5;
  const y = n => 72*(max-n)/(max-min);
  const path = logs.map((v,i) => (i ? 'L' : 'M') + i*400/Math.max(1,logs.length-1) + ',' + y(v)).join('');
  return <div className="spectrum-trace">
    <div className="spectrum-between"><span>maximum residual · log scale</span><strong>{residual(history.at(-1))}</strong></div>
    {logs.length > 1 ? <svg viewBox="0 0 400 72" preserveAspectRatio="none" role="img" aria-label="maximum residual by iteration">
      <path d={`M0,${y(threshold)}H400`} stroke="var(--muted)" strokeDasharray="3 5" />
      <path d={path} fill="none" stroke="var(--accent)" strokeWidth="1.5" vectorEffect="non-scaling-stroke" />
    </svg> : <p className="lab-note">{logs[0] <= threshold ? 'initial modes meet the target' : 'evaluating the initial modes'}</p>}
    <div className="spectrum-between"><span>target {target.toExponential(0)}</span><span>{history.length-1} iterations</span></div>
  </div>;
}

function Results({ result, N, L, apply }) {
  const { states, tolerance } = result;
  const [selected, setSelected] = useState(0);
  const [mix, setMix] = useState(false);
  const [parts, setParts] = useState(() => states.map((_,i) => ({ amplitude: i < 2 ? 1 : 0, phase: 0 })));
  const weight = parts.reduce((sum, p) => sum + p.amplitude**2, 0);
  const valid = (!mix || weight > 0) && states.every((s,i) =>
    s.residual <= tolerance || (mix ? !parts[i].amplitude : i !== selected));
  const affected = states.flatMap((s,i) => caution(s) && (i === selected || (mix && parts[i].amplitude)) ? [i] : []);
  const coarse = affected.some(i => states[i].highK >= 0.01);
  const shifted = affected.some(i => Math.abs(states[i].deviation) >= 0.01);
  function update(index, change) {
    setParts(parts.map((part,i) => i === index ? { ...part, ...change } : part));
  }
  function send() {
    const coefficients = mix ? parts : parts.map((_, i) => ({ amplitude: Number(i === selected), phase: 0 }));
    apply({ ...superpose(states, coefficients, (L/N)**3), wave: 'eigenstate', absorbing: false });
  }

  return <>
    <div className="spectrum-plots lab-plot">
      <Levels states={states} selected={selected} select={setSelected} />
      <Preview N={N} L={L} values={states[selected].values} index={selected} />
    </div>
    {affected.length > 0 && <p role="status" className="spectrum-caution lab-warning">
      {affected.map(i => 'ψ' + i).join(', ')} · check spatial accuracy before preparing.
      {coarse && ' at least 1% of the probability lies near the momentum limit.'}
      {shifted && ' the energy differs by at least 1% from the corresponding unbounded trap level.'}
      {' '}{N < 64 ? 'try 64³ with the same box.' : 'try a smaller cell size while keeping the wave clear of the box edges.'}
      {shifted && ' check the trap centre and box size too.'}
    </p>}
    <div className="spectrum-actions">
      {states.length > 1 && <label><input type="checkbox" checked={mix} onChange={e => setMix(e.target.checked)} /> superposition</label>}
      <button className="lab-primary" disabled={!valid} onClick={send}>
        {mix ? 'prepare superposition' : `prepare state ${selected}`}
      </button>
    </div>
    <div className="spectrum-table" data-mix={mix}>
      <div className="spectrum-line">
        <span>state</span><span>grid energy</span><span>residual</span>
        {mix && <><span>amplitude</span><span>phase</span><span>weight</span></>}
      </div>
      {states.map(({ energy, id, residual: error }, i) => <div key={id} className="spectrum-line">
        <button aria-label={`state ${i}`} aria-pressed={selected === i} onClick={() => setSelected(i)}>
          <span>ψ{i}</span><span className={caution(states[i]) ? 'spectrum-warn' : ''}>{precision(energy)}</span><span className={error > tolerance ? 'spectrum-warn' : ''}>{residual(error)}</span>
        </button>
        {mix && <>
          <label>
            <input type="range" min="0" max="1" step="0.01" aria-label={`state ${i} amplitude`}
              style={{ '--fill': parts[i].amplitude*100 + '%' }} value={parts[i].amplitude}
              onChange={e => update(i, { amplitude: +e.target.value })} />
            {parts[i].amplitude.toFixed(2)}
          </label>
          <label>
            <input type="range" min="-180" max="180" step="1" aria-label={`state ${i} phase in degrees`}
              style={{ '--fill': (0.5+parts[i].phase/(2*Math.PI))*100 + '%' }}
              value={Math.round(parts[i].phase*180/Math.PI)}
              onChange={e => update(i, { phase: +e.target.value*Math.PI/180 })} />
            {Math.round(parts[i].phase*180/Math.PI)}°
          </label>
          <span>{weight ? (100*parts[i].amplitude**2/weight).toFixed(1) + '%' : '—'}</span>
        </>}
      </div>)}
    </div>
    {mix && <p className="lab-note">the preview shows the selected basis state. weights are proportional to squared amplitudes.
      {!weight && ' raise at least one amplitude to prepare a state.'}</p>}
  </>;
}

const defaults = { count: 4, tolerance: 1e-5, maxIterations: 150 };

export default function Spectrum({ snapshot, apply }) {
  const { N, L, mass, model } = snapshot;
  const [settings, setSettings] = useState(defaults);
  const [job, setJob] = useState(() => N <= 32 ? defaults : null);
  const [result, setResult] = useState(null);
  const [error, setError] = useState('');
  const [history, setHistory] = useState([]);
  useEffect(() => {
    if (!job) return;
    let worker, live = true;
    function receive(data) {
      if (!live) return;
      if (data.progress) {
        setHistory(h => [...h, data.progress.worst]);
        return;
      }
      if (data.error) setError(data.error);
      if (data.result) setResult(data.result);
      setJob(null);
    }
    try {
      worker = new Worker(new URL('./solver.worker.js', import.meta.url), { type: 'module' });
      worker.onmessage = ({ data }) => receive(data);
      worker.onerror = () => receive({ error: 'the spectrum worker stopped. try fewer states or a smaller grid.' });
      worker.postMessage({ N, L, mass, model, ...job });
    } catch {
      queueMicrotask(() => receive({ error: 'could not start the spectrum worker in this browser.' }));
    }
    return () => { live = false; worker?.terminate(); };
  }, [N, L, mass, model, job]);

  function start() {
    setHistory([]);
    setResult(null);
    setError('');
    setJob(settings);
  }

  function configure(patch) {
    // changing the tolerance invalidates the last pass and its preparation
    setSettings({ ...settings, ...patch });
    setHistory([]);
    setResult(null);
    setError('');
  }

  const modelName = model.hardWall ? (model.id === 'free' ? 'infinite box' : 'hard slits')
    : potentialModels.find(m => m.id === model.id)?.name ?? 'custom';
  return <div className="lab-split spectrum">
    <div>
      <div className="spectrum-between">
        <h2 className="lab-heading">energy levels</h2>
        <span>{modelName} · {N}³ · m = {mass}</span>
      </div>
      {result ? <Results result={result} N={N} L={L} apply={apply} /> :
        <div className="spectrum-empty lab-plot" role="status">
          {error || (job ? `solving · ${Math.max(0,history.length-1)} / ${job.maxIterations} iterations`
            : history.length ? 'calculation cancelled' : 'solve for the lowest states of this potential')}
          {job && <progress max={job.maxIterations} value={Math.max(0,history.length-1)} />}
        </div>}
    </div>
    <div className="lab-controls">
      <label className="lab-field">states
        <select disabled={!!job} value={settings.count} onChange={e => configure({ count: +e.target.value })}>
          {[1,2,3,4,5,6,7].map(n => <option key={n} value={n}>{n === 1 ? 'ground only' : `lowest ${n}`}</option>)}
        </select>
      </label>
      <label className="lab-field">residual target
        <select disabled={!!job} value={settings.tolerance} onChange={e => configure({ tolerance: +e.target.value })}>
          {[1e-3,1e-5,1e-7].map(t => <option key={t} value={t}>{t.toExponential(0)}</option>)}
        </select>
      </label>
      <label className="lab-field">iteration limit
        <select disabled={!!job} value={settings.maxIterations} onChange={e => configure({ maxIterations: +e.target.value })}>
          {[50,150,300,600].map(n => <option key={n}>{n}</option>)}
        </select>
      </label>
      <button className="lab-action" onClick={job ? () => setJob(null) : start}>{job ? 'cancel' : 'solve spectrum'}</button>
      {(job || result) && history.length > 0 && <Convergence history={history} target={(job || result).tolerance} />}
      {result && !result.converged && <p className="spectrum-warn" role="status">
        iteration limit reached. only levels within tolerance can be prepared. try more iterations or more states.
      </p>}
      <p className="lab-note">{model.hardWall ? 'dirichlet boundaries' : 'periodic boundaries'} · preparing a state switches off absorption. a low residual tests the discrete eigenvalue equation. near nyquist measures probability in the outer 20% of any momentum axis{model.hardWall ? ' on release into a periodic box' : ''}. check for changes with grid and box size.</p>
      <p className="lab-note">select a level to inspect its signed amplitude. white lines mark sign changes in the slice. in 3d the surface faces the positive lobe in lime and the negative lobe in blue. faint tails are suppressed.</p>
    </div>
  </div>;
}
