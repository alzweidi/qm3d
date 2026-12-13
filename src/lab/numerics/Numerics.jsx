import { useEffect, useState } from 'react';
import { LongRun } from './LongRun.jsx';
import { exportReport } from './report.js';
import './numerics.css';

const fmt = x => Number(x.toPrecision(5)).toString();
const pct = x => fmt(100*x) + '%';
const error = x => x === 0 ? '0' : x.toExponential(3);

const methods = { convergence:'step & grid', adaptive:'adaptive run', longRun:'long run', benchmark:'absorber' };

function Endpoints({ result }) {
  const { grids, changes } = result;
  const columns = [
    ['aligned','phase-aligned wave'], ['probability','probability'], ['energy','mean energy'],
    ['position','mean position'], ['momentum','mean momentum'],
  ];
  if (grids.some(g => g.values.beyond != null)) columns.push(['beyond','beyond wall']);
  return <div>
    <div className="num-table">
      <table>
        <caption>differences at the same time</caption>
        <thead><tr><th scope="col">quantity</th>
          {changes.map(({pair}) => <th key={pair} scope="col">{pair}</th>)}
        </tr></thead>
        <tbody>{columns.map(([key,label]) => <tr key={key}>
          <th scope="row">{label}</th>
          {changes.map(row => <td key={row.pair}>{row[key] == null ? '—' : error(row[key])}</td>)}
        </tr>)}</tbody>
      </table>
    </div>
    <p className="lab-note">the aligned gap removes one global phase and keeps the original norm scale. observable differences are absolute and use vector lengths for mean position and momentum. expectations use the surviving wave. dashes indicate negligible probability.</p>
    <details className="num-details">
      <summary>grid values at Δt/4</summary>
      <div className="num-table">
        <table>
          <thead><tr><th scope="col">grid</th>
            {grids.map(g => <th key={g.size} scope="col">{g.size}³</th>)}
          </tr></thead>
          <tbody>
            {columns.filter(([key]) => !['aligned','position','momentum'].includes(key)).map(([key,label]) =>
              <tr key={key}><th scope="row">{label}</th>
                {grids.map(g => <td key={g.size}>{g.values[key] == null ? '—' : fmt(g.values[key])}</td>)}
              </tr>)}
            {result.continuumEnergy != null && <tr><th scope="row">stationary wave gap</th>
              {grids.map(g => <td key={g.size}>{error(g.values.stationaryGap)}</td>)}
            </tr>}
            <tr><th scope="row">near nyquist</th>
              {grids.map(g => <td key={g.size}>{g.values.highK == null ? '—' : pct(g.values.highK)}</td>)}
            </tr>
            {result.reference && <tr><th scope="row">Δt/2 ↔ Δt/4</th>
              {grids.map(g => <td key={g.size}>{error(g.timeGap)}</td>)}
            </tr>}
          </tbody>
        </table>
      </div>
      <p className="lab-note">near nyquist is the fraction of surviving probability in the outer 20% of any momentum axis.
        {result.reference && ' the last row compares the two time steps on each grid using relative wave difference.'}</p>
    </details>
  </div>;
}

function Probe({ probe }) {
  if (!probe) return null;
  const { rms, suspect, invalid, sampleTime } = probe;
  if (invalid) return <p role="alert" className="lab-warning">{invalid} off-grid checks found invalid or excessive values at t = {fmt(sampleTime)}. check the formula between cells before using this wave.</p>;
  return <p className={suspect ? 'lab-warning' : 'lab-note'} role={suspect ? 'status' : undefined}>
    {suspect && 'the potential varies between samples. refine the grid and check the formula. '}
    off-grid phase difference · {error(rms)} rad over Δt. compares the formula with linear interpolation at t = {fmt(sampleTime)}, weighted by the starting density. finer time steps alone cannot resolve spatial detail.
  </p>;
}

function Comparison({ snapshot, result }) {
  const { first, second, cross, uneven, suspect, initial, spatial, observed, order, other, time, reference } = result;
  const middle = Math.max(snapshot.N,other);
  const grids = Math.min(snapshot.N,other) + '³ ↔ ' + middle + '³';
  const fine = reference && middle + '³ ↔ ' + reference.size + '³';
  const bars = [
    ['Δt ↔ Δt/2',first], ['Δt/2 ↔ Δt/4',second],
    ...(cross == null ? [] : [['Δt/3 ↔ Δt/4',cross]]),
    ...(uneven == null ? [] : [['unequal steps ↔ Δt/4',uneven]]),
    [grids + ' · start',initial], [grids + ' · end',spatial],
    ...(reference ? [[fine + ' · start',reference.initial],[fine + ' · end',reference.spatial]] : []),
  ];
  const sampled = result.preparation === 'independent';
  return <>
    <div className="lab-plot num-plot">
      <div className="num-row"><strong>relative wave difference</strong><span>log scale · t = {fmt(time)}</span></div>
      {bars.map(([label,x]) => <div key={label} className="num-bar">
        <div className="num-row"><span>{label}</span><strong>{error(x)}</strong></div>
        <div className="num-track"><i style={{ width: Math.min(100,Math.max(0,(Math.log10(x)+16)*100/17)) + '%' }} /></div>
      </div>)}
      <div className="num-row num-axis"><span>10⁻¹⁶</span><span>10⁻¹²</span><span>10⁻⁸</span><span>10⁻⁴</span><span>10¹</span></div>
    </div>
    <div className="lab-stats">
      <span>expected order <strong>{order}</strong></span>
      <span>observed <strong>{suspect ? 'unreliable' : observed == null ? Math.max(first,second) < 1e-12 ? 'below measurement floor' : 'indeterminate' : fmt(observed)}</strong></span>
      {result.splitEstimate != null && <span>estimated Δt/4 error <strong>{error(result.splitEstimate)}</strong></span>}
    </div>
    <Probe probe={result.probe} />
    {suspect && <p className="lab-warning" role="status">independent drive samples disagree with step halving. the solver may be sampling the same part of each cycle. reduce Δt until you can resolve the fastest oscillation, then repeat.</p>}
    {cross != null && !suspect && <p className="lab-note">the extra checks sample the drive at different times. faster oscillations can still escape detection.</p>}
    {observed != null && Math.abs(observed-order) > 0.5 &&
      <p className="lab-warning">the measured order differs from the splitting order. try a smaller step or a longer interval.</p>}
    {initial > 1e-3 && <p className="lab-warning">{sampled ?
      'the sampled preparations already differ across grids.' :
      'the coarser grid loses ' + pct(initial**2) + ' of the initial probability in projection.'} this affects the final comparison.</p>}
    {(reference?.spatial ?? spatial) > 0.01 && <p className="lab-warning">
      the two finest grids differ by {pct(reference?.spatial ?? spatial)} of the initial wave norm at the endpoint. check the differences in the quantity you plan to measure below.
    </p>}
    {reference?.shrinking === false && <p className="lab-warning">the spatial gap is not shrinking. check the grid sampling of the potential and the starting wave.</p>}
    {reference?.timeSensitive && <p className="lab-warning">the time step affects the wave more than the finest grid change. reduce Δt and repeat.</p>}
    {result.grids?.some(g => g.absorbing !== result.grids[0].absorbing) &&
      <p className="lab-warning">the absorber misses every cell on the coarsest grid. the finer grids can lose probability, which affects the comparison. widen the layer or disable absorption and repeat.
        {result.grids.some(g => g.order !== order) && ' grids that sample the absorber use second order.'}</p>}
    {result.grids?.some(g => g.values.highK >= 0.01) && <p className="lab-warning">at least one grid has 1% or more of its surviving probability near the momentum limit. inspect the grid values.</p>}
    <p className="lab-note">{sampled ? 'each grid samples the original preparation independently.' :
      'all grids start from the paused field by fourier transfer. finer grids cannot recover detail already lost.'}
      {' '}spatial comparisons use Δt/4 in the same box. wave differences include phase and are relative to the starting norm. the time estimate assumes the expected order and excludes spatial error.</p>
    {result.continuumEnergy != null && <p className="lab-note">the unbounded oscillator has energy {fmt(result.continuumEnergy)}. the stationary wave gap compares each result with the sampled initial state times exp(−iEt). box, grid and time errors can all contribute.</p>}
    {result.grids && <Endpoints result={result} />}
  </>;
}

function AdaptiveRun({ result, apply }) {
  const { trials, rejected, time, probability, minStep, maxStep, tolerance, peak, real, imaginary } = result;
  const logs = trials.map(r => Math.log10(Math.max(1e-16,r.error)));
  const threshold = Math.log10(tolerance);
  const hi = Math.max(threshold,...logs)+0.5, lo = Math.min(threshold,...logs)-0.5;
  const y = v => 150*(hi-v)/(hi-lo);
  const width = 500/trials.length;
  const acceptedBars = [], rejectedBars = [];
  trials.forEach(({accepted},i) => {
    (accepted ? acceptedBars : rejectedBars).push(`M${(i+0.5)*width},150V${y(logs[i])}`);
  });
  return <>
    <div className="lab-plot num-plot">
      <div className="num-row"><strong>local error estimates</strong><span>log scale · target {error(tolerance)}</span></div>
      <svg viewBox="0 0 500 150" preserveAspectRatio="none" role="img" aria-label="local error per attempted step with dashed tolerance">
        <path d={acceptedBars.join('')} stroke="var(--accent)" strokeWidth={Math.min(24,width*0.7)} />
        <path d={rejectedBars.join('')} stroke="#f2b584" strokeWidth={Math.min(24,width*0.7)} />
        <path d={`M0,${y(threshold)}H500`} stroke="var(--soft)" strokeDasharray="3 4" />
      </svg>
      <div className="num-row"><span className="num-lime">{trials.length-rejected} accepted</span><span className="num-amber">{rejected} rejected</span></div>
    </div>
    <div className="lab-stats">
      <span>time <strong>{fmt(time)}</strong></span>
      <span>probability <strong>{fmt(probability)}</strong></span>
      <span>accepted h <strong>{fmt(minStep)} – {fmt(maxStep)}</strong></span>
      <span>peak accepted error <strong>{error(peak)}</strong></span>
    </div>
    {result.suspect && <p className="lab-warning" role="status">an independent drive check found a larger error than step halving predicted. the drive may be under-resolved. repeat with a smaller Δt before relying on the result.</p>}
    <Probe probe={result.probe} />
    <button className="lab-primary" disabled={!!result.probe?.invalid} onClick={() => apply({real,imaginary,time,continuation:true})}>use evolved wave</button>
    <p className="lab-note">the simulator resumes with its original fixed step. local estimates cannot bound the total error or detect every unresolved drive.</p>
  </>;
}

function Absorber({ snapshot, result, apply }) {
  const { current, best, rows, k, time } = result;
  const settings = r => r.width ? `${pct(r.width)} · ${r.strength}` : 'off';
  function applyLayer() {
    const { real, imaginary, time } = snapshot;
    apply({ real, imaginary, time, continuation:true, absorbing:true, absorbFrac:best.width, absorbStrength:best.strength });
  }
  return <>
    <div className="lab-plot num-plot">
      <div className="num-row"><strong>normal incidence</strong><span>k = {fmt(k)} · t = {fmt(time)}</span></div>
      {[[current,'current'],[best,'best tested']].map(([row,name]) => <div className="num-bar" key={name}>
        <div className="num-row"><span>{name} · {settings(row)}</span><strong>{pct(row.absorbed)} absorbed</strong></div>
        <div className="num-track num-cap">
          <i style={{width:pct(row.absorbed)}} /><i style={{width:pct(row.backward)}} /><i style={{width:pct(row.forward)}} />
        </div>
        <div className="num-row"><span className="num-amber">backward {pct(row.backward)}</span>
          <span className="num-blue">forward {pct(row.forward)}</span><span>unassigned {pct(row.ambiguous)}</span></div>
      </div>)}
    </div>
    <button className="lab-primary" disabled={current.id === best.id} onClick={applyLayer}>
      {current.id === best.id ? 'best tested layer already active' : `use ${pct(best.width)} width · strength ${best.strength}`}
    </button>
    <p className="lab-note">the best tested layer leaves the least probability within your width limit. a wider layer also removes probability closer to the centre. check it clears your experiment.</p>
    <p className="lab-note">backward momentum estimates surviving reflection. forward includes slow tails and periodic wraparound. zero and nyquist modes have no assigned direction.</p>
    <details>
      <summary>all {rows.length} trials</summary>
      <div className="num-table"><table>
        <thead><tr>{['width','strength','absorbed','backward','forward','unassigned'].map(h => <th key={h}>{h}</th>)}</tr></thead>
        <tbody>{rows.map(row => <tr key={row.id} className={best.id === row.id ? 'num-lime' : ''}>
          <td>{pct(row.width)}</td><td>{row.strength}</td><td>{pct(row.absorbed)}</td><td>{pct(row.backward)}</td>
          <td>{pct(row.forward)}</td><td>{pct(row.ambiguous)}</td>
        </tr>)}</tbody>
      </table></div>
    </details>
  </>;
}

const panels = { convergence:Comparison, adaptive:AdaptiveRun, longRun:LongRun, benchmark:Absorber };

export default function Numerics({ snapshot, apply, navigate }) {
  const hardWall = snapshot.model?.hardWall === true;
  const [method, setMethod] = useState(hardWall ? 'adaptive' : 'convergence');
  const [settings, setSettings] = useState({ steps:8, runSteps:128, unsplit:true, refine:false, tolerance:1e-6, mode:Math.round(snapshot.N*0.1875), maxWidth:0.3 });
  const [busy, setBusy] = useState(!hardWall);
  const [status, setStatus] = useState(null);
  const [result, setResult] = useState(null);
  const [message, setMessage] = useState('');
  const Panel = panels[method];
  const damped = snapshot.absorbing && snapshot.absorbStrength>0 && snapshot.absorbFrac*snapshot.N>0.5;
  const closed = !damped && !snapshot.model?.dynamic;
  const uniform = ['constant','free'].includes(snapshot.model?.id);
  useEffect(() => {
    if (!busy) return;
    let worker, live = true;
    function receive(data) {
      if (!live) return;
      if (data.status) {
        setStatus(data.status);
        return;
      }
      if (data.result) setResult(data.result);
      if (data.error) setMessage(data.error);
      setBusy(false);
    }
    try {
      worker = new Worker(new URL('./numerics.worker.js', import.meta.url), {type:'module'});
      worker.onmessage = ({data}) => receive(data);
      worker.onerror = () => receive({ error:'the accuracy worker stopped. try a shorter run.' });
      worker.postMessage({ snapshot, settings, method });
    } catch {
      queueMicrotask(() => receive({ error:'could not start the accuracy worker in this browser.' }));
    }
    return () => { live = false; worker?.terminate(); };
  }, [busy, method, settings, snapshot]);

  function reset(run = false) {
    setBusy(run);
    setStatus(null);
    setResult(null);
    setMessage('');
  }
  function field(name, label, choices, format = String) {
    return <label className="lab-field">{label}
      <select value={settings[name]} disabled={busy}
        onChange={e => { reset(); setSettings({ ...settings, [name]:+e.target.value }); }}>
        {choices.map(n => <option key={n} value={n}>{format(n)}</option>)}
      </select>
    </label>;
  }

  return <div className="lab-split numerics">
    <div className="lab-column">
      <div className="lab-row num-methods">{Object.entries(methods).map(([id,name]) =>
        <button key={id} className="lab-action" aria-pressed={method === id}
          disabled={hardWall && (id === 'convergence' || id === 'benchmark')}
          onClick={() => { if (method !== id) { setMethod(id); reset(); } }}>{name}</button>)}</div>
      {snapshot.model?.id === 'doubleSlit' && hardWall && navigate &&
        <button className="lab-action" onClick={() => navigate('refine')}>refine hard-slit preset</button>}
      {hardWall && <p className="lab-note">fourier transfer can put amplitude inside a hard wall. the free-space absorber test also assumes periodic edges. use adaptive run or long run to check time steps on the original grid.</p>}
      {result ? <Panel result={result} snapshot={snapshot} apply={apply} /> :
        <div className="lab-plot num-idle">
          {busy ? <><span role="status">{status?.stage ?? 'preparing wave'}</span>
            <progress value={status?.progress ?? 0} max={1} aria-label="calculation progress" /></> :
            message ? <p role="alert">{message}</p> :
              <button className="lab-primary" onClick={() => reset(true)}>{method === 'longRun' || method === 'adaptive' ? 'start' : 'run'} {methods[method]}</button>}
        </div>}
    </div>
    <div className="lab-controls">
      <div className="lab-stats"><span>{snapshot.N}³</span><span>Δt {fmt(snapshot.dt)}</span><span>m {snapshot.mass}</span></div>
      {method === 'longRun' ? <>
        {field('runSteps','duration',[32,128,512,2048,8192],n => `${n} Δt · to t = ${fmt(snapshot.time+n*snapshot.dt)}`)}
        <p className="lab-note">compare Δt with half steps at 16 times. both start from this paused wave. long runs on 64³ can take several minutes.</p>
        {closed && !uniform && <>
          <label className="num-refine">
            <input type="checkbox" disabled={busy} checked={settings.unsplit}
              onChange={e => { reset(); setSettings({ ...settings, unsplit:e.target.checked }); }} />
            include unsplit reference
          </label>
          <p className="lab-note">chebyshev propagation evolves the full sampled hamiltonian. it costs extra time and isolates errors from splitting and time stepping. spatial errors remain.</p>
        </>}
        {closed && uniform && <p className="lab-note">a single {hardWall ? 'sine' : 'fourier'} phase per mode gives a reference at each checkpoint.</p>}
        {!closed && <p className="lab-note">the unsplit reference requires a static potential with absorption off. this run keeps your current settings.</p>}
      </> : method === 'benchmark' ? <>
        {field('mode','incident carrier',[0.125,0.1875,0.25,0.3125,0.375].map(f => f*snapshot.N),
          n => `k = ${fmt(2*Math.PI*n/snapshot.L)} · mode ${n}`)}
        {field('maxWidth','maximum width per face',[0.1,0.15,0.2,0.25,0.3],pct)}
        <p className="lab-note">test the quartic absorber with a free, right-moving gaussian packet across one axis. this uses your grid, mass and time step. the live wave stays untouched.</p>
      </> : <>
        {field('steps','duration',[1,4,8,16,32],n => `${n} Δt · to t = ${fmt(snapshot.time+n*snapshot.dt)}`)}
        {method === 'adaptive' ? <>
          {field('tolerance','local tolerance',[1e-4,1e-6,1e-8,1e-10],t => t.toExponential(0))}
          <p className="lab-note">each trial compares a full step with two half steps. driven fields also use three equal steps and two unequal steps. the two half steps are kept only when every estimate meets the target relative to the starting norm.</p>
        </> : <>
          <label className="num-refine">
            <input type="checkbox" disabled={busy} checked={settings.refine}
              onChange={e => { reset(); setSettings({ ...settings, refine:e.target.checked }); }} />
            include 128³ reference
          </label>
          {settings.refine && <p className="lab-note">the third grid and extra time steps can use several hundred MiB and take minutes. try one Δt first.</p>}
          <p className="lab-note">compare Δt, Δt/2 and Δt/4 on the paused grid, then check spatial resolution from 32³ to {settings.refine ? '128³' : '64³'}. driven fields add Δt/3 and unequal steps to detect missed oscillations.</p>
        </>}
      </>}
      <button className="lab-action" onClick={() => reset(!busy)}>{busy ? 'cancel' : 'run check'}</button>
      {result && <>
        <button className="lab-action" onClick={() => exportReport(snapshot,method,settings,result)}>export report · json</button>
        <p className="lab-note">includes settings, results and the starting wave checksum. save the paused wave in notebook to repeat this run.</p>
      </>}
    </div>
  </div>;
}
