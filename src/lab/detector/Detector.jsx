import { useEffect, useMemo, useRef, useState } from 'react';
import {
  detectorCSV, detectorHash, diffraction, emptyRun, fire, positionScreen, readDetectorHash,
  replayLimit, visibility, waveChecksum,
} from './model.js';
import './detector.css';

const number = new Intl.NumberFormat('en-GB', { maximumFractionDigits: 4 });
const percent = n => n && n < 0.0001 ? (n * 100).toExponential(2) + '%' : number.format(n * 100) + '%';

function Slider({ label, value, change, display, min = 0, max = 1, step = 0.01 }) {
  return <label className="lab-field">
    <span className="det-line">{label}<span>{display}</span></span>
    <input type="range" aria-label={label} aria-valuetext={display}
      min={min} max={max} step={step} value={value}
      style={{ '--fill': (value - min) * 100 / (max - min) + '%' }}
      onChange={event => change(Number(event.target.value))} />
  </label>;
}

function Plate({ detector, run, theory, efficiency }) {
  const canvasRef = useRef(null);
  const { rows, columns, probabilities } = detector;
  useEffect(() => {
    const canvas = canvasRef.current;
    const ctx = canvas.getContext('2d');
    if (!ctx) return;
    ctx.clearRect(0, 0, canvas.width, canvas.height);
    const pitch = canvas.width / columns;
    const data = theory ? probabilities : run.counts;
    let peak = 0;
    for (const n of data) peak = Math.max(peak, n);
    if (!peak || !efficiency) return;
    const colours = Array.from({ length: 256 }, (_, i) => {
      const t = i / 255;
      return 'rgb(' + [16 + 226 * t ** 1.5, 22 + 233 * t, 27 + 143 * Math.sin(t * 2.15)].join(' ') + ')';
    });
    for (let i = 0; i < data.length; i++) {
      if (!data[i]) continue;
      const intensity = Math.sqrt(data[i] / peak);
      const x = i % columns * pitch, y = (rows - 1 - Math.floor(i / columns)) * pitch;
      if (theory) {
        ctx.fillStyle = colours[Math.round(255 * intensity)];
        ctx.fillRect(x, y, pitch, pitch);
      } else {
        ctx.fillStyle = colours[Math.round(110 + 145 * intensity)];
        ctx.beginPath();
        ctx.arc(x + pitch / 2, y + pitch / 2, pitch * (0.27 + 0.19 * intensity), 0, 2 * Math.PI);
        ctx.fill();
      }
    }
    if (!theory && run.latest >= 0) {
      ctx.strokeStyle = '#faffd8';
      ctx.lineWidth = 2;
      ctx.beginPath();
      ctx.arc((0.5 + run.latest % columns) * pitch,
        (rows - 0.5 - Math.floor(run.latest / columns)) * pitch,
        Math.max(14, pitch * 0.6), 0, 2 * Math.PI);
      ctx.stroke();
    }
  }, [columns, rows, probabilities, theory, efficiency, run]);
  return <canvas ref={canvasRef} width={1536} height={1536 * rows / columns}
    role="img" aria-label={theory ? 'predicted detector pattern' : 'accumulated detector hits'} />;
}

function Histogram({ detector, run, efficiency }) {
  const { columns, marginal, width, horizontal } = detector;
  const predicted = marginal.map(p => p * efficiency);
  const sampled = run.marginal.map(n => n / (run.trials || 1));
  const peak = Math.max(...predicted, ...sampled);
  const bar = 640 / columns;
  const height = p => p * 88 / (peak || 1);
  const step = Array.from(predicted, (p, i) => 'V' + (92 - height(p)) + 'H' + ((i + 1) * bar)).join('');
  const bars = Array.from(sampled, (p, i) => 'M' + (i + 0.5) * bar + ' 92v-' + height(p)).join('');
  return <div className="det-hist">
    <div className="det-line"><span>hits per trial · peak {percent(peak)}</span>
      <span className="det-legend"><i /> sample <i /> theory</span>
    </div>
    <svg viewBox="0 0 640 96" preserveAspectRatio="none" role="img"
      aria-label={'sampled and predicted probability per trial along ' + horizontal}>
      <path d="M0 4H640 M0 48H640 M320 4V92" stroke="#323438" strokeDasharray="2 4" />
      <path d={bars} stroke="#92c9dd" strokeWidth={bar * 0.85} />
      <path d={'M0 92' + step} fill="none" stroke="var(--accent)" strokeWidth="1.5" vectorEffect="non-scaling-stroke" />
    </svg>
    <div className="det-line"><span>−{number.format(width / 2)}</span>
      <span>{horizontal} →</span><span>+{number.format(width / 2)}</span></div>
  </div>;
}

function downloadCSV(detector, run, efficiency, settings) {
  const csv = detectorCSV(detector, run, efficiency, settings);
  const url = URL.createObjectURL(new Blob([csv], { type: 'text/csv;charset=utf-8' }));
  const link = document.createElement('a');
  link.href = url;
  link.download = 'qm3d-' + settings.source + '-' + run.seed + '.csv';
  link.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

function Exposure({ detector, seed, efficiency, settings, replay, active }) {
  const [run, setRun] = useState(() => fire(detector, emptyRun(detector, seed), efficiency, replay));
  const [message, setMessage] = useState('');
  const [stream, setStream] = useState(false);
  const [rate, setRate] = useState(1200);
  const [showTheory, setShowTheory] = useState(false);
  // Preserve the exposure on tab changes, but never resume a stream until
  // the user explicitly starts it again.
  if (!active && stream) setStream(false);
  async function share() {
    setStream(false);
    const url = location.href.split('#')[0] + detectorHash(settings, seed, efficiency, run.trials);
    try {
      await navigator.clipboard.writeText(url);
      setMessage(run.trials > replayLimit ? 'setup link copied' : 'replay link copied');
    } catch {
      setMessage(url);
    }
  }
  const theory = !run.trials || showTheory;
  const chance = detector.acceptance * efficiency;
  useEffect(() => {
    if (!active || !stream) return;
    const burst = Math.max(1, rate / 24);
    const timer = setInterval(() => {
      setRun(previous => fire(detector, previous, efficiency, burst));
    }, 1000 * burst / rate);
    return () => clearInterval(timer);
  }, [active, detector, efficiency, stream, rate]);
  function shoot(n) {
    setMessage('');
    setShowTheory(false);
    setRun(previous => fire(detector, previous, efficiency, n));
  }
  return <div className="det-exposure">
    <div className="lab-row det-toolbar">
      <button className="lab-primary" onClick={() => { setMessage(''); setShowTheory(false); setStream(!stream); }}>
        {stream ? 'pause stream' : 'start stream'}
      </button>
      <button className="lab-action" onClick={() => shoot(1)}>fire one</button>
      <button className="lab-action" onClick={() => shoot(1000)}>+1,000</button>
      <select aria-label="trials per second" value={rate} onChange={e => setRate(Number(e.target.value))}>
        {[8, 120, 1200, 12000].map(n => <option key={n} value={n}>{number.format(n)} / s</option>)}
      </select>
      <button className="lab-action" disabled={!run.trials && !stream} onClick={() => {
        setStream(false);
        setShowTheory(false);
        setMessage('');
        setRun(emptyRun(detector, seed));
      }}>clear</button>
      {settings.source === 'far-field' && <button className="lab-action" onClick={share}>
        {run.trials > replayLimit ? 'copy setup' : 'copy link'}
      </button>}
      <button className="lab-action" onClick={() => downloadCSV(detector, run, efficiency, settings)}>save csv</button>
    </div>
    {message && <p role="status" className="lab-note det-link">{message}</p>}
    {settings.source === 'far-field' && run.trials > replayLimit &&
      <p className="lab-note">above one million trials, links save the setup only. save a csv to keep every count.</p>}
    <div className="lab-plot det-plot">
      <div className="det-line">
        <span>{theory ? 'theory preview' : 'detected hits'} · {detector.horizontal} → {detector.vertical} ↑ · {settings.units}</span>
        <button disabled={!run.trials} onClick={() => setShowTheory(!showTheory)}>
          {theory ? 'show hits' : 'show theory'}
        </button>
      </div>
      <div className={detector.columns === detector.rows ? 'det-square' : undefined}>
        <Plate detector={detector} run={run} theory={theory} efficiency={efficiency} />
        <Histogram detector={detector} run={run} efficiency={efficiency} />
      </div>
    </div>
    <div className="det-totals">
      <span>trials<strong>{number.format(run.trials)}</strong></span>
      <span>hits<strong>{number.format(run.hits)}</strong></span>
      <span>hit rate<strong>{run.trials ? percent(run.hits / run.trials) : '—'}</strong></span>
      <span>expected<strong>{percent(chance)}</strong></span>
    </div>
    <p className="lab-note">{!chance ? 'no signal at this setting. ' : ''}
      {theory ? 'brightness follows the square root of relative probability.' :
        'each dot marks a pixel. brighter dots have more hits. the ring marks the latest hit in a burst.'}
      {' '}the histogram sums over {detector.vertical} and includes missed trials in its denominator.</p>
  </div>;
}

export default function Detector({ snapshot, detectorPlane, unitLength, setup, active = true, onSetupChange }) {
  const [link] = useState(() => setup ?? (detectorPlane ? null : readDetectorHash(location.hash)));
  const [replay, setReplay] = useState(link?.trials ?? 0);
  const [live, setLive] = useState(!!detectorPlane && !setup);
  const [axis, setAxis] = useState(detectorPlane?.axis ?? 'x');
  const [gated, setGated] = useState(!!detectorPlane);
  const N = snapshot?.N ?? 0;
  const [position, setPosition] = useState(detectorPlane?.cell ?? Math.floor(N / 2));
  const slice = gated ? Math.min(N - 1, position) : null;
  const [paths, setPaths] = useState(link?.paths ?? 'both');
  const [separation, setSeparation] = useState(link?.separation ?? 5);
  const [phase, setPhase] = useState(Math.round((link?.phase ?? 0) * 5) / 5);
  const [distinguishability, setDistinguishability] = useState(link?.distinguishability ?? 0);
  const [decoherence, setDecoherence] = useState(link?.decoherence ?? 0);
  const [efficiency, setEfficiency] = useState(link?.efficiency ?? 1);
  const [pixels, setPixels] = useState(link?.resolution ?? 192);
  const [bin, setBin] = useState(1);
  const [seed, setSeed] = useState(String(link?.seed ?? 1947));
  // The experiment uses 0.1 slit widths and 0.01π. Accept legacy links
  // between these increments without snapping the slider to a different value.
  const spacingStep = Number.isInteger((link?.separation ?? 1) * 10) ? 0.1 : 0.05;
  const phaseStep = Math.round((link?.phase ?? 0) * 5) % 9 === 0 ? 1.8 : 0.2;
  function edit(setter) {
    return value => {
      setter(value);
      onSetupChange?.();
    };
  }
  const resolution = live ? N / bin : pixels;
  const checksum = useMemo(() => live ? waveChecksum(snapshot) : null, [snapshot, live]);
  const settings = live
    ? { source: 'snapshot', units: 'grid units', axis, slice: slice ?? 'all', resolution, N,
      L: snapshot.L, time: snapshot.time, mass: snapshot.mass, length_unit_nm: unitLength ?? snapshot.unitLength, model: snapshot.model?.id,
      wave_fnv1a: checksum, rng: 'mulberry32', version: 1 }
    : { source: 'far-field', units: 'mm', paths, separation, phase_deg: phase, distinguishability, decoherence,
      resolution, width_nm: 40, height_nm: 60, wavelength_nm: 0.05, distance_m: 0.5, rng: 'mulberry32', version: 1 };
  const detector = useMemo(() => live
    ? positionScreen(snapshot, { axis, slice, resolution })
    : diffraction({ paths, resolution, separation, phase: phase * Math.PI / 180, distinguishability, decoherence }),
  [live, snapshot, axis, slice, resolution, paths, separation, phase, distinguishability, decoherence]);
  // Changing the notebook's length unit only relabels the live cells.
  const exposure = live ? ['snapshot', axis, slice, resolution, checksum] : settings;
  return <div className="lab-split det-lab">
    <Exposure key={JSON.stringify([exposure, seed, efficiency])} detector={detector} settings={settings}
      seed={Number(seed)} efficiency={efficiency} replay={replay} active={active} />
    <div className="lab-controls" onChangeCapture={() => setReplay(0)}>
      {link?.invalid && <p role="alert">invalid detector link. using the default setup.</p>}
      <label className="lab-field">source
        <select value={live ? 'snapshot' : 'far-field'} onChange={e => edit(setLive)(e.target.value === 'snapshot')}>
          <option value="far-field">two paths · far field</option>
          <option value="snapshot" disabled={!snapshot}>live wave · snapshot</option>
        </select>
      </label>
      {live ? <>
        <div className="det-pair">
          <label className="lab-field">normal
            <select aria-label="detector normal" value={axis} onChange={e => setAxis(e.target.value)}>
              {[...'xyz'].map(a => <option key={a}>{a}</option>)}
            </select>
          </label>
          <label className="lab-field">depth
            <select value={gated ? 'slice' : 'all'} onChange={e => setGated(e.target.value === 'slice')}>
              <option value="all">full volume</option>
              <option value="slice">one layer</option>
            </select>
          </label>
        </div>
        {gated && <Slider label={'position along ' + axis} value={slice} change={setPosition}
          display={number.format((slice + 0.5 - N / 2) * snapshot.L / N)} max={N - 1} step={1} />}
        <p className="lab-note">at t = {number.format(snapshot.time)}, each trial measures a fresh copy of the surviving wave.
          {' '}{gated ? 'a hit must fall in the selected layer of thickness ' + number.format(snapshot.L / N) + '.' :
          'the detector sums |ψ|² through the full depth.'} this measures position at one instant, without tracking crossings.</p>
      </> : <>
        <label className="lab-field">open slits
          <select value={paths} onChange={e => edit(setPaths)(e.target.value)}>
            <option value="both">both slits</option>
            <option value="left">left only</option>
            <option value="right">right only</option>
          </select>
        </label>
        {paths === 'both' ? <>
          <Slider label="centre spacing" value={separation} change={edit(setSeparation)}
            min={1} max={10} step={spacingStep} display={number.format(separation) + ' × width · ' + number.format(separation * 40) + ' nm'} />
          <Slider label="right slit phase" value={phase} change={edit(setPhase)}
            min={-180} max={180} step={phaseStep} display={number.format(phase) + '°'} />
          <Slider label="which-path information" value={distinguishability}
            change={edit(setDistinguishability)} display={percent(distinguishability)} />
          <Slider label="decoherence" value={decoherence} change={edit(setDecoherence)} display={percent(decoherence)} />
          <div className="det-line det-contrast">ideal visibility
            <span>{percent(visibility({ paths, distinguishability, decoherence }))}</span>
          </div>
          <p className="lab-note">which-path tags make the slits distinguishable. at 100% the fringes vanish. decoherence separately reduces the remaining contrast.</p>
          {resolution < 4.8 * separation && distinguishability < 1 && decoherence < 1 &&
            <p className="lab-warning">fewer than two pixels per fringe. raise the resolution to distinguish the bands.</p>}
        </> : <p className="lab-note">either slit alone gives the same far-field intensity. translating one aperture changes only the phase.</p>}
        <p className="lab-note">independent far-field model · 40 × 60 nm slits, λ = 0.05 nm, screen 0.5 m away. each trial starts after transmission. arrivals outside the screen count as misses.</p>
      </>}
      <Slider label="efficiency" value={efficiency} change={setEfficiency} display={percent(efficiency)} />
      <div className="det-pair">
        <label className="lab-field">resolution
          {live ? <select value={bin} onChange={e => setBin(Number(e.target.value))}>
            {[1, 2, 4, 8].filter(n => n <= N).map(n => <option key={n} value={n}>{N / n} × {N / n}</option>)}
          </select> : <select value={pixels} onChange={e => setPixels(Number(e.target.value))}>
            {[32, 64, 128, 192, 256].map(n => <option key={n} value={n}>{n} × {n / 2}</option>)}
          </select>}
        </label>
        <label className="lab-field">seed
          <input type="text" inputMode="numeric" maxLength={9} value={seed} placeholder="0"
            onChange={e => setSeed(e.target.value.replace(/\D/g, ''))} />
        </label>
      </div>
      <p className="lab-note">changing the setup clears the run. {live ?
        'save the paused wave in the notebook. the csv includes a checksum and detector settings.' :
        'copy link pauses the stream and shares the settings, seed and trial count.'}</p>
    </div>
  </div>;
}
