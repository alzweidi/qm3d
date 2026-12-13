import { useEffect, useState } from 'react';
import { Bloch, Beam, Ring, Pair, fmt } from './figures.jsx';
import Pulse from './Pulse.jsx';
import './spin.css';

const polar = ['initial polar angle θ', 0, 180, 1, '°'];
const phase = ['initial phase φ', -180, 180, 1, '°'];

const experiments = {
  spin: {
    label: 'spin ½', title: 'larmor precession', Figure: Bloch,
    start: { theta: 70, phi: 35, tilt: 0, omega: 1, t: 0 },
    fields: {
      theta: polar, phi: phase,
      tilt: ['field axis from z', -180, 180, 1, '°'],
      omega: ['signed frequency ω', -4, 4, 0.05],
    },
    equation: 'H = ω n·σ / 2     ·     ω = −γB',
    note: 'a uniform field rotates the spin about the blue axis in the xz plane. the bars give spin-up probabilities for three separate measurements. after a full 2π rotation the spinor changes sign while every probability returns to its starting value.',
  },
  beam: {
    label: 'stern–gerlach', title: 'beam splitting', Figure: Beam,
    start: { theta: 90, force: 2.5, duration: 2, mass: 2, sigma: 0.9, t: 4 },
    fields: {
      theta: polar, force: ['gradient force F', -5, 5, 0.1],
      duration: ['time in magnet τ', 0, 6, 0.1], mass: ['mass m', 0.5, 5, 0.1],
      sigma: ['initial width σ₀', 0.3, 2.5, 0.05],
    },
    equation: 'H = p² / 2m − Fz σᶻ  (t < τ)     ·     σ²(t) = σ₀² + t² / (4m²σ₀²)',
    note: 'a neutral beam starts at rest along z. a fixed-axis gradient exerts opposite forces until τ, then both packets drift freely. the white line sums both spin densities. the vertical and horizontal scales adapt to the packets.',
  },
  loop: {
    label: 'aharonov–bohm', title: 'phase around a flux tube', Figure: Ring,
    start: { flux: 0.25, radius: 2, mode: 1, offset: 0 },
    fields: {
      flux: ['flux f in units of h/q', -2, 2, 0.01], offset: ['path phase offset δ', -180, 180, 1, '°'],
      radius: ['ring radius R', 0.5, 5, 0.05], mode: ['closed ring mode n', -3, 3, 1],
    },
    equation: 'Δφ = q ∮ A·dℓ = 2πf     ·     Eₙ = (n − f)² / (2R²)',
    note: 'the magnetic field stays inside the tube. two equal paths recombine at a balanced splitter, giving cos²((Δφ + δ)/2) at port a. the readouts below the plot describe a separate closed ring with the same static flux. q = m = 1.',
  },
  pair: {
    label: 'spin pair', title: 'entanglement & dephasing', Figure: Pair,
    start: { theta: 45, phi: 0, visibility: 1, rate: 0.2, alpha: 90, beta: 90, t: 0 },
    fields: {
      theta: ['state angle θ', 0, 90, 1, '°'], phi: phase,
      visibility: ['pure fraction v', 0, 1, 0.01], rate: ['dephasing γ per spin', 0, 1, 0.01],
      alpha: ['analyser a from z', -180, 180, 1, '°'], beta: ['analyser b from z', -180, 180, 1, '°'],
    },
    equation: '|ψ⟩ = cos θ |00⟩ + exp(iφ) sin θ |11⟩     ·     ρ₀ = v |ψ⟩⟨ψ| + (1 − v) I/4',
    note: 'each spin dephases independently. the corner coherences decay as exp(−2γt) while populations stay fixed. compare measurements along x (90°) and z (0°). concurrence ranges from zero for separable states to one for maximal entanglement.',
  },
};

function Slider({ field, value, change }) {
  const [label, min, max, step, unit = ''] = field;
  return (
    <label className="lab-field">
      <span>{label} <span className="lab-number">{fmt(value, step === 1 ? 0 : 2)}{unit}</span></span>
      <input type="range" aria-label={label} value={value} min={min} max={max} step={step}
        style={{ '--fill': `${100 * (value - min) / (max - min)}%` }}
        onChange={event => change(event.target.valueAsNumber)} />
    </label>
  );
}

const endTime = 12;

function Study({ experiment, state, save, openPulse, sendPhase }) {
  const { fields, title, Figure, start, equation, note } = experiment;
  const [playingFrom, setPlayingFrom] = useState(null);
  const change = (key, value) => save(prev => ({ ...prev, [key]: value }));
  useEffect(() => {
    if (playingFrom === null) return;
    let frame, first;
    function tick(now) {
      first ??= now;
      const t = Math.min(endTime, playingFrom + (now - first) / 1000);
      save(prev => ({ ...prev, t }));
      if (t < endTime) frame = requestAnimationFrame(tick);
      else setPlayingFrom(null);
    }
    frame = requestAnimationFrame(tick);
    return () => cancelAnimationFrame(frame);
  }, [playingFrom, save]);

  const values = Object.fromEntries(Object.entries(state).map(([key, value]) =>
    [key, fields[key]?.[4] === '°' ? value * Math.PI / 180 : value]));
  return (
    <div className="lab-split">
      <section className="spin-stage">
        <h3 className="lab-heading">{title}</h3>
        <Figure {...values} />
        <p className="spin-formula">{equation}</p>
        <p className="lab-note">{note}</p>
      </section>
      <div className="lab-controls">
        <div className="lab-row">
          {'t' in state && <button className="lab-primary" onClick={() =>
            setPlayingFrom(playingFrom !== null ? null : state.t === endTime ? 0 : state.t)}>
            {playingFrom !== null ? 'pause' : state.t === endTime ? 'replay' : 'play'}
          </button>}
          <button className="lab-action" onClick={() => { setPlayingFrom(null); save(start); }}>reset</button>
          {openPulse && <button className="lab-action" onClick={openPulse}>use with 3d wave</button>}
          {sendPhase && <button className="lab-action" onClick={sendPhase}>send phase to detector</button>}
        </div>
        {sendPhase && <p className="lab-note">send the total phase difference to two coherent slits four widths apart. this transfers the phase only. the detector models diffraction after the paths recombine.</p>}
        {'t' in state && <Slider field={['time t', 0, endTime, 0.01]} value={state.t}
          change={t => { setPlayingFrom(null); change('t', t); }} />}
        {Object.entries(fields).map(([key, field]) =>
          <Slider key={key} field={field} value={state[key]} change={v => change(key, v)} />)}
      </div>
    </div>
  );
}

export default function Spin({ active: visible = true, snapshot, apply, navigate }) {
  const [active, setActive] = useState('spin');
  const [spin, setSpin] = useState(experiments.spin.start);
  const [beam, setBeam] = useState(experiments.beam.start);
  const [loop, setLoop] = useState(experiments.loop.start);
  const [pair, setPair] = useState(experiments.pair.start);
  const [source, setSource] = useState(null);
  function openPulse(next) {
    setSource(next);
    setActive('pulse');
  }
  function sendPhase() {
    // Flux steps of 0.01 h/q and integer offset degrees fit 0.2° ticks.
    const ticks = Math.round(5 * (360 * loop.flux + loop.offset));
    const phase = (ticks - 1800 * Math.floor((ticks + 900)/1800)) / 5;
    navigate('detector', { separation: 4, phase, distinguishability: 0 });
  }
  const model = { spin, beam, loop, pair };
  const setter = { spin: setSpin, beam: setBeam, loop: setLoop, pair: setPair };
  return (
    <div className="spin-lab">
      <div className="spin-switch" role="group" aria-label="spin models">
        {Object.entries(experiments).map(([id, { label }]) =>
          <button key={id} className="lab-action" aria-pressed={active === id} onClick={() => setActive(id)}>{label}</button>)}
        {snapshot && <button className="lab-action" aria-pressed={active === 'pulse'}
          onClick={() => openPulse(source ?? 'spin')}>3d pulse</button>}
      </div>
      <p className="lab-note">{active === 'pulse' ? 'paused 3d wave · impulsive stern–gerlach coupling · ℏ = 1' :
        'analytical model · ℏ = 1 · its clock is independent of the 3d simulation'}</p>
      {visible && active !== 'pulse' && <Study key={active} experiment={experiments[active]} state={model[active]} save={setter[active]}
        sendPhase={navigate && active === 'loop' ? sendPhase : null}
        openPulse={snapshot && active !== 'loop' ? () => openPulse(active === 'pair' ? 'plus' : active) : null} />}
      {source && <div hidden={active !== 'pulse'}>
        <Pulse snapshot={snapshot} apply={apply} spin={spin} pair={pair} setPair={setPair} beam={beam}
          source={source} setSource={setSource} />
      </div>}
    </div>
  );
}
