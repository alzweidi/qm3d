import { useEffect, useState } from 'react';
import { basisLabels, defaults, dimension, exportChain, limit } from './chain.js';
import './many.css';

const colours = ['#d9f874','#83c5ff','#fcad75','#d7a5ff','#73e5d0','#ff8799','#ffd071','#bbc3cf'];
const fmt = (n,d=5) => Number(n.toPrecision(d)).toString().replace('-', '−');
const tiny = n => n === 0 ? '0' : n.toExponential(2).replace('e-', 'e−');
const ket = state => '|' + state.join(' ') + '⟩';
const selections = [1,2,3,4,5,6,7,8];

function Population({ frames, index, particles }) {
  const current = frames[index];
  const max = Math.min(particles,Math.ceil(2*Math.max(...frames.flatMap(f => f.mean)))/2);
  const x = f => 48+594*f;
  const y = n => 235-210*n/max;
  return <div className="lab-plot chain-plot">
    <svg viewBox="0 0 680 274" role="img" aria-label="mean occupation by site over time">
      {[0,0.25,0.5,0.75,1].map(f => <g key={f}>
        <line x1="48" x2="642" y1={y(max*f)} y2={y(max*f)} stroke="var(--line)" />
        <text x="39" y={y(max*f)+5} textAnchor="end">{fmt(max*f,4)}</text>
        <text x={x(f)} y="258" textAnchor="middle">{fmt(f*frames.at(-1).time,4)}</text>
      </g>)}
      <text x="665" y="258">t</text>
      <line x1={x(index/(frames.length-1))} x2={x(index/(frames.length-1))} y1="15" y2="235"
        stroke="var(--soft)" strokeDasharray="4 5" />
      {current.mean.map((n,k) => <g key={colours[k]}>
        <polyline fill="none" stroke={colours[k]} strokeWidth="1.8" strokeLinejoin="round"
          points={frames.map((f,i) => x(i/(frames.length-1))+','+y(f.mean[k])).join(' ')} />
        <circle cx={x(index/(frames.length-1))} cy={y(n)} r="4" fill={colours[k]} stroke="#111" />
      </g>)}
    </svg>
    <div className="chain-legend">{current.mean.map((n,k) =>
      <span key={colours[k]} style={{color:colours[k]}}>site {k+1} <strong>{fmt(n,4)}</strong></span>)}</div>
  </div>;
}

function Correlations({ frame, basis }) {
  const [cell, setCell] = useState([0,1]);
  const {covariance,real,imaginary,norm} = frame;
  const count = covariance.length;
  const scale = Math.max(1e-12,...covariance.flat().map(Math.abs));
  const [a,b] = cell;
  const states = basis.map((state,i) => ({state,p:(real[i]**2+imaginary[i]**2)/norm}))
    .sort((l,r) => r.p-l.p).slice(0,5);
  return <div className="chain-observables">
    <div>
      <h4>number covariance</h4>
      <div className="chain-matrix" style={{gridTemplateColumns:'17px repeat('+count+', 1fr)'}}>
        <span />
        {covariance.map((_,j) => <span key={selections[j]}>{j+1}</span>)}
        {covariance.flatMap((row,i) => [<span key={'row'+selections[i]}>{i+1}</span>, ...row.map((c,j) =>
          <button key={selections[i]+','+selections[j]} aria-label={'sites '+(i+1)+' and '+(j+1)+' covariance '+fmt(c)}
            aria-pressed={a===i && b===j}
            onClick={() => setCell([i,j])} onFocus={() => setCell([i,j])}
            style={{background:'rgb('+(c>=0?'217 248 116':'131 197 255')+' / '+Math.abs(c)/scale+')'}} />)])}
      </div>
      <div className="chain-value">c({a+1}, {b+1}) = {fmt(covariance[a][b],7)}</div>
      <p className="lab-note">select two sites. lime is positive, blue is negative. scale ±{fmt(scale,4)}.</p>
    </div>
    <div>
      <h4>leading configurations</h4>
      {states.map(({state,p}) => <div className="chain-state" key={ket(state)}>
        <span>{ket(state)}</span><span>{(100*p).toFixed(3)}%</span>
        <div><div style={{width:Math.min(100,100*p)+'%'}} /></div>
      </div>)}
      <p className="lab-note">each entry counts bosons at one site, from left to right. equal occupations can share the same curve above.</p>
    </div>
  </div>;
}

function Checks({ result }) {
  const { stats, energies, residuals, preparation } = result;
  const levels = energies.map((energy, level) => ({ energy, level, residual:residuals[level] }));
  return <details className="chain-checks">
    <summary>energy levels & numerical checks</summary>
    <div className="lab-stats">
      <span>max |Δ norm²| <strong>{tiny(stats.normDrift)}</strong></span>
      <span>max |ΔE| <strong>{tiny(stats.energyDrift)}</strong></span>
      <span>max |ΔN| <strong>{tiny(stats.numberDrift)}</strong></span>
      <span>max |VᵀV − I| entry <strong>{tiny(stats.orthogonality)}</strong></span>
      <span>max residual <strong>{tiny(stats.maxResidual)}</strong></span>
      <span>state error estimate <strong>{tiny(stats.stateErrorEstimate)}</strong></span>
      <span>energy spread <strong>{fmt(stats.energySpread,8)}</strong></span>
      {preparation.kind === 'ground' && <>
        <span>initial gap <strong>{fmt(preparation.gap,8)}</strong></span>
        <span>initial ground residual <strong>{tiny(preparation.residual)}</strong></span>
      </>}
    </div>
    <p className="lab-note">drifts compare all {stats.intervals+1} samples to the preparation. each residual is ‖Hv − Ev‖₂ evaluated with the original hamiltonian. the state estimate includes reconstruction and accumulated eigenpair defects through the final time. rounding and uncertainty in the preparation are excluded.</p>
    <div className="lab-plot notebook-table"><table>
      <thead><tr><th>level</th><th>energy</th><th>residual</th></tr></thead>
      <tbody>{levels.map(({energy,level,residual}) => <tr key={level}><th>{level}</th><td>{fmt(energy,10)}</td><td>{tiny(residual)}</td></tr>)}</tbody>
    </table></div>
  </details>;
}

function Results({ result }) {
  const { settings, frames, stats, basis } = result;
  const [index, setIndex] = useState(stats.intervals);
  const frame = frames[index];
  return <>
    <Population frames={frames} particles={settings.particles} index={index} />
    <label className="lab-field">
      <span>inspect time <span className="lab-number">t = {fmt(frame.time,6)}</span></span>
      <input aria-label="inspect chain time" type="range" min="0" max={stats.intervals}
        value={index} onChange={e => setIndex(+e.target.value)} />
    </label>
    {stats.phasePerSample > Math.PI/2 && <p role="status" className="lab-warning">the fastest possible beat has fewer than four samples per period. shorten the duration to resolve the curves. each sample uses direct evolution.</p>}
    <div className="lab-stats">
      <span>mean energy <strong>{fmt(frame.energy,8)}</strong></span>
      <span>return probability <strong>{(100*frame.fidelity).toFixed(3)}%</strong></span>
      <span>on-site pairs <strong>{fmt(frame.pairs,6)}</strong></span>
    </div>
    <Correlations frame={frame} basis={basis} />
    <Checks result={result} />
    <div className="lab-row">
      <button className="lab-action" onClick={() => exportChain(result)}>export chain · json</button>
      <span className="lab-note">all amplitudes, levels, diagnostics and observables</span>
    </div>
  </>;
}

function Slider({ label, value, onChange, min, max, step=0.1 }) {
  return <label className="lab-field">
    <span>{label}<span className="lab-number">{fmt(value)}</span></span>
    <input type="range" aria-label={label} min={min} max={max} step={step} value={value}
      onChange={e => onChange(+e.target.value)} />
  </label>;
}

export default function Many() {
  const [settings,setSettings] = useState(defaults);
  const [running,setRunning] = useState(true);
  const [result,setResult] = useState(null);
  const [error,setError] = useState('');
  const {sites,particles,initial} = settings;
  const basis = basisLabels(sites,particles);

  useEffect(() => {
    if (!running) return;
    let worker,live = true;
    function finish(data) {
      if (!live) return;
      setResult(data.result ?? null);
      setError(data.error ?? '');
      setRunning(false);
    }
    try {
      worker = new Worker(new URL('./many.worker.js',import.meta.url), { type:'module' });
      worker.onmessage = ({ data }) => finish(data);
      worker.onerror = () => finish({ error:'the chain worker stopped. try a smaller system.' });
      worker.postMessage(settings);
    } catch (cause) {
      queueMicrotask(() => finish({ error:cause.message }));
    }
    return () => { live = false; worker?.terminate(); };
  },[running,settings]);

  function change(patch,run=false) {
    setResult(null);
    setError('');
    setRunning(run);
    setSettings({ ...settings,...patch });
  }
  function size(field,label,first) {
    const valid = n => field === 'sites' ? dimension(n,particles) : dimension(sites,n);
    return <label className="lab-field">{label}
      <select value={settings[field]} onChange={e => change({[field]:+e.target.value, initial:initial===limit?limit:0})}>
        {selections.slice(first-1).map(n => <option key={n} value={n} disabled={!valid(n)}>{n}</option>)}
      </select>
    </label>;
  }
  function slider(field,label,min,max,step) {
    return <Slider value={settings[field]} label={label} min={min} max={max} step={step}
      onChange={value => change({[field]:value})} />;
  }
  return <div className="lab-split">
    <div className="lab-column">
      <div>
        <h3 className="lab-heading">bose–hubbard chain</h3>
        <p className="lab-note">mean occupation of each site · {particles} boson{particles===1?'':'s'} · {basis.length} configurations · open ends</p>
      </div>
      {result && <Results result={result} />}
      {!result && <p className={error?'lab-warning':'lab-note'} role={error?'alert':'status'}>
        {error || (running?'diagonalising the full hamiltonian…':'solve the chain to update the occupations and correlations.')}
      </p>}
    </div>
    <div className="lab-controls">
      <div className="lab-row">
        <button className="lab-action" onClick={() => change(defaults,true)}>reset</button>
        <button className="lab-action" onClick={() => change({...defaults,sites:2,particles:2,initial:1,interaction:3},true)}>two sites</button>
        <button className="lab-action" onClick={() => change({...defaults,initial:limit,interaction:6,particles:4},true)}>quench</button>
      </div>
      <div className="chain-size">{size('sites','sites',2)}{size('particles','bosons',1)}</div>
      <label className="lab-field">initial state
        <select value={initial} onChange={e => change({initial:+e.target.value})}>
          <option value={limit}>ground state → change U</option>
          {basis.map((state,k) => <option value={k} key={ket(state)}>{ket(state)}</option>)}
        </select>
      </label>
      {initial===limit && slider('initialU','initial interaction U₀',-8,8)}
      {slider('hopping','hopping J',0,4)}
      {slider('interaction',initial===limit?'final interaction U':'interaction U',-8,8)}
      {slider('adjacent','neighbour interaction V',-8,8)}
      {slider('tilt','energy rise per site F',-4,4)}
      {slider('duration','duration',0.25,24,0.25)}
      <button className="lab-primary" onClick={() => change({},!running)}>{running?'cancel':'solve chain'}</button>
      <p className="lab-note">hopping contributes −J between neighbours. each on-site pair costs U and each pair on adjacent sites costs V. the tilt is zero at the chain centre. ℏ = 1.</p>
      <p className="lab-note">this closed single-band model has its own state and clock. all configurations in the chosen sector are included, up to 210. multiple bosons can occupy any site.</p>
    </div>
  </div>;
}
