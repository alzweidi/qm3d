import { useEffect, useState } from 'react';
import { analyse, floor, pairInput, project, spinInput } from './pulse.js';

const number = n => Number(n.toPrecision(5)).toString().replace('-', '−');
const percent = n => number(100*n) + '%';
const rad = a => Math.PI * a / 180;

function Profile({ profile, L }) {
  const peak = Math.max(...profile.map(row => row[2]));
  const x = i => 74 + 496 * (i + 0.5) / profile.length;
  const y = d => 228 - 196*d/peak;
  const path = k => profile.map((row, i) => (i ? 'L' : 'M') + x(i) + ',' + y(row[k])).join('');
  return <div className="lab-plot spin-beam">
    <div className="spin-legend"><span>+ output</span><span>− output</span><span>either</span></div>
    <svg viewBox="0 0 600 275" role="img" aria-label="position density along z, resolved by spin outcome">
      {[0, 0.5, 1].map(f => <g key={f}>
        <line x1="74" x2="570" y1={y(peak*f)} y2={y(peak*f)} stroke="var(--line)" />
        <text x="68" y={y(peak*f)+4} textAnchor="end" fill="var(--muted)">{Number((peak*f).toPrecision(3))}</text>
        <text x={74+496*f} y="250" textAnchor="middle" fill="var(--muted)">{number((f-0.5)*L)}</text>
      </g>)}
      <text x="74" y="18" fill="var(--muted)">p(z)</text>
      <text x="322" y="271" textAnchor="middle" fill="var(--muted)">z</text>
      <line x1="322" x2="322" y1="30" y2="228" stroke="var(--line)" strokeDasharray="4 4" />
      <g fill="none" strokeWidth="2" strokeLinejoin="round">
        <path d={path(2)} stroke="white" strokeOpacity=".7" />
        <path d={path(1)} stroke="#90bbff" />
        <path d={path(0)} stroke="var(--accent)" />
      </g>
    </svg>
  </div>;
}

function PulseStats({ data, spin, result, L }) {
  const { reduced, purity, entropy, survival, overlap, atLimit } = data;
  return <>
    <Profile profile={data.profile} L={L} />
    <div className="lab-stats">
      <span>t <strong>{number(result.time)}</strong></span>
      <span>survival <strong>{percent(survival)}</strong></span>
      <span>+ <strong>{percent(data.plus)}</strong></span>
      <span>− <strong>{percent(data.minus)}</strong></span>
    </div>
    <dl className="spin-results spin-pulse-stats">
      <div><dt>orbital overlap |⟨−|+⟩|</dt><dd>{overlap == null ? '—' : number(overlap)}</dd></div>
      <div><dt>spin purity</dt><dd>{number(purity)}</dd></div>
      <div><dt>{spin.pure ? 'spin–space entanglement' : 'spin entropy'}</dt><dd>{number(entropy)} bits</dd></div>
      <div><dt>spin ρ↑↑</dt><dd>{number(reduced.up)}</dd></div>
      <div><dt>spin ρ↑↓</dt><dd>{number(reduced.re)} {reduced.im < 0 ? '−' : '+'} {number(Math.abs(reduced.im))}i</dd></div>
      <div><dt>spin ρ↓↓</dt><dd>{number(reduced.down)}</dd></div>
    </dl>
    {atLimit > 1e-4 && <p className="lab-warning" role="status">{percent(atLimit)} reaches the z momentum limit before or during the kick. the grid can fold that weight into other momenta. reduce the kick or increase resolution.</p>}
    <p className="lab-note">survival is relative to the wave at launch. each curve integrates to the corresponding probability among survivors. the spin density matrix uses the z basis. orbital overlap compares the two normalised z-spin branches.</p>
  </>;
}

function Slider({ label, min, max, value, change, display = value }) {
  return <label className="lab-field">
    <span>{label}<span className="lab-number">{display}</span></span>
    <input aria-label={label} type="range" min={min} max={max} step="1" value={value}
      style={{ '--fill': 100 * (value - min) / (max - min) + '%' }}
      onChange={e => change(e.target.valueAsNumber)} />
  </label>;
}

export default function Pulse({ snapshot, spin, beam, pair, setPair, apply, source, setSource }) {
  const { N, L, dt } = snapshot;
  const [settings, setSettings] = useState({ shift: 3, steps: 16 });
  const [running, setRunning] = useState(!!snapshot.wave);
  const [step, setStep] = useState(0);
  const [angle, setAngle] = useState(0);
  const [result, setResult] = useState(null);
  const [error, setError] = useState('');
  const selectedPair = source === 'plus' || source === 'minus';
  const beta = selectedPair ? pair.beta : angle;
  const input = selectedPair ? pairInput({
    ...pair, theta: rad(pair.theta), phi: rad(pair.phi), alpha: rad(pair.alpha),
  }, source === 'plus' ? 1 : -1) : spinInput(source === 'beam' ?
    { theta: rad(beam.theta), phi: 0, t: 0, omega: 0, tilt: 0 } :
    { ...spin, theta: rad(spin.theta), phi: rad(spin.phi), tilt: rad(spin.tilt) });
  const data = result && input && analyse(result, input, rad(beta));

  // Only momentum and drift affect the two branch orbitals. Changing a
  // spin preparation or analyser reuses the same pair of propagated waves.
  useEffect(() => {
    if (!running) return;
    let worker, live = true;
    function fail(message) {
      if (!live) return;
      setError(message);
      setRunning(false);
    }
    try {
      worker = new Worker(new URL('./pulse.worker.js', import.meta.url), { type: 'module' });
      worker.onmessage = ({ data }) => {
        if (!live) return;
        if (data.step) setStep(data.step);
        else if (data.error) fail(data.error);
        else {
          setResult(data.result);
          setRunning(false);
        }
      };
      worker.onerror = () => fail('the pulse worker stopped. try a shorter drift.');
      worker.postMessage({ snapshot, settings });
    } catch (cause) {
      queueMicrotask(() => fail(cause.message));
    }
    return () => { live = false; worker?.terminate(); };
  }, [running, settings, snapshot]);

  function edit(change) {
    setRunning(false);
    setResult(null);
    setError('');
    setStep(0);
    setSettings({ ...settings, ...change });
  }
  function send(sign) {
    try { apply(project(result, input, rad(beta), sign)); }
    catch (cause) { setError(cause.message); }
  }

  return <div className="lab-split">
    <section className="spin-stage lab-column">
      <h3 className="lab-heading">spin &amp; position</h3>
      {error && <p role="alert">{error}</p>}
      {!snapshot.wave ? <p className="lab-note">prepare a wave in the simulator before applying a pulse.</p> :
        !input ? <p className="lab-warning">that outcome of a has negligible probability. change the preparation or the analyser in spin pair.</p> :
        running ? <div role="status" className="lab-row">
          <progress value={step} max={settings.steps || 1} />
          <span>evolving both spin branches · {step} / {settings.steps}</span>
        </div> : data ? <PulseStats data={data} spin={input} result={result} L={L} /> :
          result ? <p className="lab-warning">too little of the wave remains for a conditional measurement.</p> :
            <p className="lab-note">run the pulse to calculate both spin branches.</p>}
      <div>
        <p className="spin-formula">ψ↑ → exp(+iqz) ψ↑    ·    ψ↓ → exp(−iqz) ψ↓</p>
        <p className="lab-note">an instantaneous magnetic gradient kicks the two z-spin components in opposite directions. both then evolve under the simulator’s scalar potential with its mass, time step and boundary settings. q is a whole number of momentum bins so the kick is periodic across the box.</p>
      </div>
    </section>
    <div className="lab-controls">
      <label className="lab-field">spin preparation
        <select value={source} onChange={e => setSource(e.target.value)}>
          <option value="spin">spin ½ · current spinor</option>
          <option value="beam">stern–gerlach · initial spin</option>
          <option value="plus">spin pair · b given a+</option>
          <option value="minus">spin pair · b given a−</option>
        </select>
      </label>
      <p className="lab-note">{selectedPair ? 'using the current pair after measuring a at ' + pair.alpha + '°. ' +
        (input ? 'selection probability ' + percent(input.selected) + '.' : '') :
        source === 'beam' ? 'initial angle ' + beam.theta + '° with zero phase. this short pulse replaces the finite magnet.' :
        'spinor from spin ½ at its own t = ' + number(spin.t) + '. change the spin there to update this result.'}
        {' '}the orbital starts at simulator t = {number(snapshot.time)}.</p>
      <Slider label="momentum kick in bins" min={-N/4} max={N/4} value={settings.shift}
        display={settings.shift + ' · q = ' + number(2*Math.PI*settings.shift/L)} change={shift => edit({ shift })} />
      <Slider label="drift steps" min={0} max={128} value={settings.steps}
        display={settings.steps + ' · Δt total ' + number(dt * settings.steps)} change={steps => edit({ steps })} />
      <button className="lab-action" disabled={!snapshot.wave || (!input && !running)}
        onClick={() => { edit({}); setRunning(!running); }}>{running ? 'cancel pulse' : 'run pulse'}</button>
      <hr />
      <Slider label={selectedPair ? 'analyser b from z' : 'analyser from z'} min={-180} max={180} value={beta}
        display={beta + '°'} change={next => selectedPair ? setPair({ ...pair, beta: next }) : setAngle(next)} />
      <div className="lab-row">
        <button className="lab-primary" disabled={!data?.canProject || data.plus <= floor} onClick={() => send(1)}>use + wave</button>
        <button className="lab-action" disabled={!data?.canProject || data.minus <= floor} onClick={() => send(-1)}>use − wave</button>
      </div>
      {data && !data.canProject && <p className="lab-warning">mixed input. choose a z measurement at 0° or 180° for a pure orbital.</p>}
      <p className="lab-note">the analyser rotates in the xz plane. selecting an outcome returns its normalised orbital to the simulator at the final time. the spin measurement ends the two-component evolution.</p>
    </div>
  </div>;
}
