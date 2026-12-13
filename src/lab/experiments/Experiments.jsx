import { useEffect, useMemo, useRef, useState } from 'react';
import { catalogue, defaults, number, readRecipe, recipeHash } from './catalogue.js';
import { beamSpectrum, prepare } from './prepare.js';
import { releaseInfo } from './release.js';
import './experiments.css';

const green = 'var(--accent)', blue = '#8eb8ff';
const ids = Object.keys(catalogue);
const fieldsById = Object.fromEntries(ids.map(id => [id, defaults(id)]));
const order = id => String(ids.indexOf(id) + 1).padStart(2, '0');
const unit = x => Math.max(0, Math.min(1, x));

function sample({ domain: [min, max], curves, yMax, peaks = [] }, count) {
  const xs = Array.from({ length: count + 1 }, (_, i) => min + i * (max - min) / count);
  for (const peak of peaks) {
    xs.push(peak);
    for (let d = 1e-7; d < 0.05; d *= 1.8) {
      if (peak - d > min) xs.push(peak - d);
      if (peak + d < max) xs.push(peak + d);
    }
  }
  if (peaks.length) xs.sort((a, b) => a - b);
  const data = Object.values(curves).map(fn => xs.map(x => fn(x)));
  const top = yMax ?? (Math.max(...data.flat()) || 1) * 1.04;
  const paths = data.map(ys => ys.map((y, i) => {
    const sx = (xs[i] - min) / (max - min);
    return (i ? 'L' : 'M') + (sx * 800).toFixed(3) + ',' + (220 * (1 - y / top)).toFixed(3);
  }).join(''));
  return { paths, top, primary: data[0] };
}

// Every thumbnail is a plot of its model under the default preparation.
const signatures = Object.fromEntries(ids.map(id => [
  id, sample(catalogue[id].evaluate(fieldsById[id]), 80).paths[0],
]));

function Picker({ selected, choose }) {
  return (
    <>
      <nav aria-label="experiment library" className="xp-index">
        {ids.map(id =>
          <button key={id} aria-current={selected === id ? 'true' : undefined} onClick={() => choose(id)}>
            <span>{order(id)}</span>
            {catalogue[id].name}
            <svg viewBox="0 -18 800 258" preserveAspectRatio="none" aria-hidden="true">
              <path d={signatures[id]} stroke="currentColor" strokeWidth="1.3" fill="none" vectorEffect="non-scaling-stroke" />
            </svg>
          </button>)}
      </nav>
      <div className="xp-mobile">
        <select aria-label="choose experiment" value={selected} onChange={event => choose(event.target.value)}>
          {ids.map(id => <option key={id} value={id}>{order(id)} · {catalogue[id].name}</option>)}
        </select>
        <button className="lab-action" aria-label="previous experiment" onClick={() => choose(ids.at(ids.indexOf(selected) - 1))}>←</button>
        <button className="lab-action" aria-label="next experiment" onClick={() => choose(ids[(ids.indexOf(selected) + 1) % ids.length])}>→</button>
      </div>
    </>
  );
}

const ticks = [0, 0.25, 0.5, 0.75, 1];

function Chart({ result }) {
  const { domain: [min, max], curves, axis, marker, stripe } = result;
  const [probe, setProbe] = useState(null);
  const { paths, top, primary } = useMemo(() => sample(result, 640), [result]);
  const ratio = probe ?? unit((marker - min) / (max - min));
  const x = min + ratio * (max - min);
  const labels = Object.entries(curves);
  const readout = labels.map(([name, fn]) => name + ' ' + number(fn(x))).join(', ');
  return (
    <div className="lab-plot xp-chart">
      <div className="xp-legend">
        {labels.map(([name, fn]) =>
          <span key={name}>{name}<strong>{number(fn(x))}</strong></span>)}
        <span>{axis}<strong>{number(x)}</strong></span>
      </div>
      <div className="xp-plot">
        {ticks.map(t => <span key={t} className="xp-y" style={{ bottom: t * 100 + '%' }}>{Number((top * t).toPrecision(3))}</span>)}
        <svg viewBox="0 0 800 220" preserveAspectRatio="none" aria-label={Object.keys(curves).join(' and ') + ' against ' + axis} role="img">
          <defs>
            <linearGradient id="xp-area" x1="0" y1="0" x2="0" y2="1">
              <stop stopColor={green} stopOpacity=".28" /><stop offset="1" stopColor={green} stopOpacity=".015" />
            </linearGradient>
          </defs>
          {ticks.map(t => <path key={t} d={`M0 ${t * 220}H800 M${t * 800} 0V220`} stroke="#ffffff1b" vectorEffect="non-scaling-stroke" />)}
          <path d={paths[0] + 'L800 220H0Z'} fill="url(#xp-area)" />
          {paths.map((path, i) =>
            <path key={labels[i][0]} d={path} fill="none" stroke={i ? blue : green} strokeWidth={i ? '1.35' : '1.8'}
              strokeDasharray={i ? '4 4' : undefined} vectorEffect="non-scaling-stroke" />)}
        </svg>
        {stripe && <div className="xp-screen" aria-hidden="true"
          style={{ background: 'linear-gradient(to right,' + primary.map(v => `rgb(219 252 112 / ${Math.sqrt(v / top).toFixed(4)})`).join(',') + ')' }} />}
        <div className="xp-cross" style={{ left: 100 * ratio + '%' }}>
          {labels.map(([name, fn], i) =>
            <div key={name} style={{ bottom: 100 * fn(x) / top + '%', background: i ? blue : green }} />)}
        </div>
        <input type="range" aria-label="inspect plot" min="0" max="10000" step="1" value={Math.round(10000 * ratio)}
          aria-valuetext={axis + ' ' + number(x) + ', ' + readout}
          onChange={e => setProbe(e.target.valueAsNumber / 10000)}
          onPointerMove={e => {
            const rect = e.currentTarget.getBoundingClientRect();
            if (rect.width) setProbe(unit((e.clientX - rect.left) / rect.width));
          }}
          onPointerLeave={() => setProbe(null)} onBlur={() => setProbe(null)} />
        <div className="xp-x">
          {ticks.map(t => <span key={t} style={{ left: t * 100 + '%' }}>{Number((min + t * (max - min)).toFixed(3))}</span>)}
        </div>
      </div>
    </div>
  );
}

function quickSteps(id, result) {
  if (id === 'slits') return { 'indistinguishable': ['marker', 0], 'mark both paths': ['marker', 1] };
  if (id === 'revival') return { 'half revival': ['fraction', 0.5], 'full revival': ['fraction', 1] };
  if (id === 'resonance') return Object.fromEntries(result.peaks.slice(0, 3).map((e, i) =>
    ['peak ' + (i + 1), ['energy', Number(e.toFixed(8))]]));
  if (id === 'wells') return { 'equal wells': ['bias', 0] };
  if (id === 'drive') return { 'on resonance': ['frequency', 1] };
  return {};
}

function BeamReadout({ values }) {
  const { sigma, forward, below, above } = beamSpectrum(values);
  const percent = x => Number((100 * x).toPrecision(4)) + '%';
  return <div className="xp-beam">
    <span>3d launch · σₓ = {sigma} · shares of total probability</span>
    <div className="lab-stats">
      <span>forward <strong>{percent(forward)}</strong></span>
      <span>forward below barrier <strong>{percent(below)}</strong></span>
      <span>forward at or above <strong>{percent(above)}</strong></span>
    </div>
    {forward < 0.9 && <p className="lab-warning">only {percent(forward)} starts in positive x momentum modes. raise the incident energy for a more directional beam.</p>}
    {above > 0.01 && <p className="lab-warning">some forward modes can cross above the barrier. lower the energy or raise the barrier to isolate tunnelling.</p>}
  </div>;
}

function ReleaseReadout({ id, values }) {
  const info = useMemo(() => releaseInfo(id, values), [id, values]);
  return <div className="xp-beam">
    {id === 'lattice' ? <>
      <span>release at t = {values.time} · {info.sites} sites · add {number(info.offset)} to the simulator x coordinate</span>
      <div className="lab-stats">
        <span>packet ⟨x⟩ <strong>{number(info.actual)}</strong></span>
        <span>retained ⟨x⟩ <strong>{number(info.represented)}</strong></span>
        <span>outside window <strong>{number(100*info.lost)}%</strong></span>
      </div>
    </> : <span>release at t = {values.time} · 3d probability on the right <strong>{number(100*info.represented)}%</strong></span>}
    {info.warnings.map(note => <p className="lab-warning" key={note}>{note}</p>)}
  </div>;
}

function Experiment({ id, values, save, apply, runSlits, navigate, active }) {
  const [playing, setPlaying] = useState(false);
  const progressRef = useRef(0);
  const [link, setLink] = useState('');
  const study = catalogue[id];
  const result = useMemo(() => study.evaluate(values), [study, values]);
  const shortcuts = Object.entries(quickSteps(id, result));
  const { animate, fields } = study;
  const sweep = fields[animate];

  function change(name, v) {
    setPlaying(false);
    setLink('');
    save(prev => ({ ...prev, [id]: { ...prev[id], [name]: v } }));
  }
  useEffect(() => {
    if (!active || !playing) return;
    let frame, start, last;
    const { min, max, step } = sweep;
    function run(now) {
      start ??= now - progressRef.current;
      progressRef.current = now - start;
      const fraction = Math.min(1, (now - start) / 10000);
      const value = Number((min + step * Math.round(fraction * (max - min) / step)).toFixed(8));
      if (value !== last) {
        last = value;
        save(prev => ({ ...prev, [id]: { ...prev[id], [animate]: value } }));
      }
      if (fraction < 1) frame = requestAnimationFrame(run);
      else setPlaying(false);
    }
    frame = requestAnimationFrame(run);
    return () => cancelAnimationFrame(frame);
  }, [active, playing, id, animate, sweep, save]);

  async function copy() {
    setPlaying(false);
    const url = location.href.split('#')[0] + recipeHash(id, values);
    try {
      await navigator.clipboard.writeText(url);
      setLink('copied');
    } catch {
      setLink(url);
    }
  }

  function launch() {
    if (id === 'slits') runSlits();
    else apply(prepare(id, values));
  }

  function openDetector() {
    setPlaying(false);
    navigate('detector', {
      separation: values.spacing, phase: values.phase * 180, distinguishability: values.marker,
    });
  }

  return (
    <section className="xp-study">
      <div className="xp-title">
        <h3 className="lab-heading">{study.title}</h3>
        <div className="lab-row">
          <button className="lab-action" onClick={() => { progressRef.current = 0; setPlaying(v => !v); setLink(''); }}>
            {playing ? 'stop sweep' : 'sweep ' + sweep.label}
          </button>
          <button className="lab-action" onClick={() => { setPlaying(false); setLink(''); save(prev => ({ ...prev, [id]: defaults(id) })); }}>reset</button>
          <button className="lab-action" onClick={copy}>{link === 'copied' ? 'link copied' : 'copy link'}</button>
        </div>
      </div>
      {link && link !== 'copied' && <input aria-label="experiment link" type="text" readOnly value={link} onFocus={e => e.target.select()} />}
      <Chart result={result} />
      <dl className="xp-stats">
        {Object.entries(result.stats).map(([key, value]) =>
          <div key={key}><dt>{key}</dt><dd>{value}</dd></div>)}
      </dl>
      <div className="xp-fields">
        {Object.entries(fields).map(([key, { label, min, max, step, unit }]) => (
          <label className="lab-field" key={key}>
            <span>{label}<span className="lab-number">{values[key]}{unit}</span></span>
            <input type="range" aria-label={label} min={min} max={max} step={step} value={values[key]}
              style={{ '--fill': (values[key] - min) * 100 / (max - min) + '%' }}
              onChange={e => change(key, e.target.valueAsNumber)} />
          </label>
        ))}
      </div>
      {(id === 'tunnel' || id === 'resonance') && <BeamReadout values={values} />}
      {(id === 'wells' || id === 'lattice') && <ReleaseReadout id={id} values={values} />}
      {(study.action || shortcuts.length > 0) && <div className="lab-row xp-actions">
        {shortcuts.map(([label, [key, v]]) =>
          <button key={label} className="lab-action" onClick={() => change(key, v)}>{label}</button>)}
        {id === 'slits' && <button className="lab-primary" onClick={openDetector}>open detector</button>}
        {study.action && <button className={id === 'slits' ? 'lab-action' : 'lab-primary'} onClick={launch}>{study.action}</button>}
        {id === 'slits' && <button className="lab-action" onClick={() => runSlits(true)}>run with hard wall</button>}
        {id === 'slits' && navigate && <button className="lab-action" onClick={() => navigate('refine')}>refine hard-slit preset</button>}
      </div>}
      <div className="xp-notes">
        <p>{study.theory}</p>
        <p className="lab-note">{study.text}</p>
        <p className="lab-note">{study.transfer}</p>
      </div>
    </section>
  );
}

export default function Experiments({ apply, runSlits, navigate, active = true }) {
  const [recipe] = useState(() => readRecipe(globalThis.location?.hash));
  const [selected, setSelected] = useState(recipe.id);
  const [states, setStates] = useState(() => ({ ...fieldsById, [recipe.id]: recipe.values }));
  return (
    <>
      {recipe.error && <p className="lab-warning">{recipe.error}</p>}
      <div className="xp-layout">
        <div>
          <Picker selected={selected} choose={setSelected} />
          <p className="lab-note">reduced models · ℏ = m = 1</p>
        </div>
        <Experiment key={selected} id={selected} values={states[selected]} save={setStates} active={active}
          apply={apply} runSlits={runSlits} navigate={navigate} />
      </div>
    </>
  );
}
