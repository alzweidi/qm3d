import { CaretDownIcon, SkipBackIcon } from '@phosphor-icons/react';

export function Playback({ rate, setRate, remember, setRemember, timeline, seek }) {
  const { times, cursor } = timeline;
  return <>
    <label className="grid-field">target speed
      <select aria-label="target speed" value={rate} onChange={e => setRate(Number(e.target.value))}>
        <option value={0}>steps per frame</option>
        {[0.01, 0.05, 0.1, 0.25, 0.5, 1, 2].map(v => <option key={v} value={v}>{v} t / sec</option>)}
      </select>
      <CaretDownIcon size={13} />
    </label>
    {rate > 0 && <p className="physics-note">simulation time per real second. slow frames may limit speed. Δt stays fixed.</p>}
    <label className="toggle">record timeline
      <input type="checkbox" aria-label="record timeline" checked={remember} onChange={e => setRemember(e.target.checked)} />
    </label>
    {remember && <>
      <div className="range-field">
        <button className="timeline-back" disabled={cursor < 1} onClick={() => seek(cursor - 1)}><SkipBackIcon /> rewind</button>
        <span className="value">t = {(times[cursor] ?? 0).toFixed(5)}</span>
        <input aria-label="timeline" type="range" min="0" max={Math.max(1, times.length - 1)} value={Math.max(0, cursor)}
          disabled={times.length < 2} style={{ '--fill': (times.length < 2 ? 0 : cursor / (times.length - 1) * 100) + '%' }}
          onChange={e => seek(e.target.valueAsNumber)} />
      </div>
      <p className="physics-note">{times.length} stored · up to 48 MiB. playing from here replaces later frames. changing the physics or switching recording off clears history.</p>
    </>}
  </>;
}

function Trace({ samples, label, read, colour }) {
  const values = samples.map(read);
  const min = Math.min(...values), max = Math.max(...values);
  const start = samples[0].time, span = samples.at(-1).time - start;
  return <div className="live-trace">
    <div>{label}<span>{min.toPrecision(5)} – {max.toPrecision(5)}</span></div>
    <svg viewBox="0 0 280 40" preserveAspectRatio="none" role="img" aria-label={label + ' history'}>
      <path d="M0 20H280" stroke="#35363a" strokeDasharray="2 4" />
      <polyline fill="none" stroke={colour} strokeWidth="1.6" vectorEffect="non-scaling-stroke"
        points={samples.map(({ time }, i) => (time - start) / span * 280 + ',' +
          (max - min > 1e-11 ? 37 - 34 * (values[i] - min) / (max - min) : 20)).join(' ')} />
    </svg>
  </div>;
}

export function Trends({ samples }) {
  if (!samples || samples.length < 2) return <p className="physics-note">play or step to plot the energy and uncertainty over time.</p>;
  return <div className="trends">
    <Trace samples={samples} label="energy" read={v => v.energy} colour="#dbfc70" />
    <Trace samples={samples} label="Δx" read={v => v.sigmaX[0]} colour="#82d6fc" />
    <Trace samples={samples} label="Δpₓ" read={v => v.sigmaP[0]} colour="#c4a3ff" />
    <div className="readout">t = {samples[0].time.toFixed(4)}<span>{samples.at(-1).time.toFixed(4)}</span></div>
  </div>;
}
