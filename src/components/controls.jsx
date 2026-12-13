import { useState } from 'react';
import {
  BoundingBoxIcon, CaretDownIcon, ChartLineIcon, ClockCounterClockwiseIcon, CubeIcon, EyeIcon, GridFourIcon, WaveSineIcon,
} from '@phosphor-icons/react';
import { useProfilerControls } from '../profiler/store.js';

import { Playback, Trends } from './playback.jsx';
import { potentialModels } from '../physics/potentials.js';
import { PotentialGallery } from './potentialGallery.jsx';
import { Observables, PotentialProfile, SlitReadout } from './measurements.jsx';

export const potentials = [...potentialModels, { id: 'custom', name: 'custom formula', params: [] }];
function Section({ icon: Icon, title, children, expanded = false, onToggle }) {
  return (
    <details className="section" open={expanded} onToggle={onToggle}>
      <summary><Icon size={19} />{title}<CaretDownIcon className="chevron" size={15} /></summary>
      <div className="section-body">{children}</div>
    </details>
  );
}

function ValueInput({ name, value, min, max, step, digits, onChange, scale = 1 }) {
  const [draft, setDraft] = useState(null);
  function bounded(text) {
    const clamped = Math.max(min, Math.min(max, Number(text) / scale));
    // Keep the typed readout and its range slider on the same increments.
    if (step === 'any') return clamped;
    const snapped = min + Math.round((clamped - min) / step) * step;
    return Number(snapped.toFixed(8));
  }
  return (
    <input aria-label={name} type="number" min={min * scale} max={max * scale}
      step={step === 'any' ? step : step * scale}
      value={draft ?? (value * scale).toFixed(digits)}
      onChange={e => {
        const text = e.target.value;
        setDraft(text);
        if (step === 'any' && text !== '') onChange(bounded(text));
      }}
      onFocus={e => e.target.select()}
      onBlur={() => {
        if (step !== 'any' && draft) onChange(bounded(draft));
        setDraft(null);
      }}
      onKeyDown={e => { if (e.key === 'Enter') e.target.blur(); }} />
  );
}

function Range({ label, value, min, max, step, onChange, digits = 2, unit = '', name = label, scale = 1 }) {
  const fill = 100 * (value - min) / (max - min);
  return (
    <div className="range-field">
      <span>{label}</span>
      <span className={unit ? "value percent" : "value"}>
        <ValueInput name={name + ' value'} value={value} digits={digits} min={min} max={max}
          step={step} scale={scale} onChange={onChange} />{unit}
      </span>
      <input type="range" aria-label={name} min={min} max={max} step={step}
        style={{ '--fill': `${fill}%` }} value={value}
        onChange={e => onChange(e.target.valueAsNumber)} />
    </div>
  );
}

function Vector({ title, name, limit, values, setters }) {
  return (
    <fieldset className="vector">
      <legend>{title}</legend>
      <div>{['x', 'y', 'z'].map((axis, i) =>
        <label key={axis} className="coordinate">
          <span>{axis}</span>
          <ValueInput name={name + axis} value={values[i]} min={-limit} max={limit}
            step="any" digits={2} onChange={setters[i]} />
        </label>
      )}</div>
    </fieldset>
  );
}

function Toggle({ label, checked, onChange }) {
  return (
    <label className="toggle">{label}
      <input type="checkbox" aria-label={label} checked={checked} onChange={e => onChange(e.target.checked)} />
    </label>
  );
}

export function defaultModel(id) {
  if (id === 'custom') return {
    id, params: {}, centre: [0, 0, 0], source: '0.5*r^2 + 0.4*x*cos(2*t)', dynamic: true,
  };
  const params = Object.fromEntries(potentialModels.find(p => p.id === id).params.map(p => [p.key, p.value]));
  return { id, params, centre: [0, 0, 0] };
}

const starterModels = Object.fromEntries(potentials.map(p => [p.id, defaultModel(p.id)]));

function Choice({ label, name = label, value, onChange, options, disabled = false }) {
  return (
    <label className="grid-field">{label}
      <select aria-label={name} value={value} disabled={disabled} onChange={e => onChange(e.target.value)}>
        {options.map(o => <option key={o.id} value={o.id}>{o.name}</option>)}
      </select>
      <CaretDownIcon size={13} />
    </label>
  );
}

function ExpressionEditor({ model, apply }) {
  const [source, setSource] = useState(model.source);
  const [problem, setProblem] = useState('');
  function submit(event) {
    event.preventDefault();
    setProblem(apply(source));
  }
  return (
    <form className="expression" onSubmit={submit}>
      <label>V(x, y, z, t)
        <textarea aria-label="potential formula" rows={2} value={source} maxLength={256}
          spellCheck="false" autoCapitalize="off" onChange={e => { setSource(e.target.value); setProblem(''); }} />
      </label>
      {problem && <p className="physics-note caution" role="alert">{problem}</p>}
      <div><span>{model.dynamic ? 'time dependent' : 'static'}</span>
        <button type="submit" disabled={source === model.source}>apply formula</button>
      </div>
      <p className="physics-note">use x, y, z, r, t and pi. write products with * and powers with ^. try 4*step(0.5-abs(x)).</p>
      {model.dynamic && <p className="physics-note">choose Δt much shorter than the fastest drive period. check the result in lab → accuracy.</p>}
    </form>
  );
}

function OscillatorControls({ model, prepare }) {
  const [numbers, setNumbers] = useState([0, 0, 0]);
  const omega = ['omegaX', 'omegaY', 'omegaZ'].map(key => model.params[key]);
  const confined = omega.every(w => w > 0);
  const energy = numbers.reduce((sum, n, i) => sum + omega[i] * (n + 0.5), 0);
  return (
    <details className="sub-controls">
      <summary>oscillator eigenstate<CaretDownIcon size={13} /></summary>
      <fieldset className="vector">
        <legend>quantum numbers</legend>
        <div>{['x', 'y', 'z'].map((axis, i) => (
          <label key={axis} className="coordinate">
            <span>n{axis}</span>
            <select aria-label={'quantum number ' + axis} value={numbers[i]}
              onChange={e => setNumbers(numbers.map((n, j) => i === j ? Number(e.target.value) : n))}>
              {[0, 1, 2, 3, 4, 5, 6].map(n => <option key={n} value={n}>{n}</option>)}
            </select>
          </label>
        ))}</div>
      </fieldset>
      {confined ? <>
        <div className="readout"><span>unbounded trap</span><span>E = {energy.toFixed(4)}</span></div>
        <p className="physics-note">replaces ψ and resets time. compare the grid energy in observables. switch off absorption for stationary states.</p>
      </> : <p className="physics-note caution">set all three frequencies above zero to confine the wave.</p>}
      <button className="prepare-state" disabled={!confined} onClick={() => prepare(numbers)}>prepare state</button>
    </details>
  );
}

function PotentialControls({ model, change, apply, profile, L, dx, prepare, slitData, runSlits, sampleScreen }) {
  const { id, params, centre } = model;
  const definition = potentials.find(p => p.id === id);
  const lengths = ['width', 'widthX', 'widthY', 'widthZ', 'gap', 'slitWidth', 'radius', 'sigma', 'softening'];
  const coarse = lengths.some(key => params[key] < 2*dx) || params.period < 4*dx;
  const normal = 'xyz'.indexOf(params.axis);
  const transverse = 'xyz'[(normal + 1) % 3];
  const along = 'xyz'[(normal + 2) % 3];
  return <>
    {model.hardWall && id === 'free' && <>
      <div className="readout">infinite box <span>ψ = 0 on all faces</span></div>
      <p className="physics-note">inside the box V = 0. sine modes reflect from the walls. turn off absorption to conserve probability.</p>
      <button className="prepare-state" onClick={() => change(defaultModel('free'))}>release into free space</button>
    </>}
    {id !== 'free' && <>
      {id === 'doubleSlit' ? <>
        <Choice label="openings" value={params.openings}
          onChange={v => model.hardWall ? runSlits(true, v) : change({ ...model, params: { ...params, openings: v } })}
          options={definition.params.find(p => p.key === 'openings').options.map(o => ({
            id: o, name: o === 'both' || o === 'closed' ? o : o + ' ' + transverse,
          }))} />
        <div className="slit-preset">
          <button className="prepare-state" onClick={() => runSlits(false)}>run double slit experiment</button>
          <button className="prepare-state" onClick={() => runSlits(true)}>run with hard wall</button>
          <p className="physics-note">both launch a new beam along x on 64³ with the chosen openings and pause at t = 1.75. the first uses a finite barrier. the hard wall excludes solid cells and prevents wraparound.</p>
          {model.hardWall && <p className="physics-note caution">hard wall active · changing openings relaunches the beam. the initial wave tapers to zero before the wall. new packets exclude solid cells.</p>}
        </div>
        <SlitReadout data={slitData} L={L} />
        {slitData?.screen != null && sampleScreen &&
          <button className="prepare-state" onClick={sampleScreen}>sample this screen</button>}
      </> : id === 'custom' ? <ExpressionEditor model={model} apply={apply} /> : (
        <div className="potential-explanation">
          <div>{definition.formula}</div>
          <p className="physics-note">{definition.description}</p>
        </div>
      )}
      <PotentialProfile profile={profile} />
      {id === 'doubleSlit' && profile?.warning && <p className="physics-note caution">{profile.warning}</p>}
      {id !== 'doubleSlit' && coarse && <p className="physics-note caution">a feature is close to the grid spacing. increase grid size or widen it.</p>}
      {id === 'doubleSlit' && <p className="physics-note">the wall faces {params.axis}. the slits run along {along} and are separated along {transverse}. {model.hardWall
        ? 'thickness ' + params.width + ' · slit width ' + params.slitWidth + ' · middle strip ' + params.gap
        : 'a finite wall can transmit some probability.'}</p>}
      {!model.hardWall && definition.params.filter(p => p.key !== 'openings').map(({ key, label, options, min, max, step }) => {
        const update = v => change({ ...model, params: { ...params, [key]: v } });
        return options
          ? <Choice key={key} label={label} value={params[key]} onChange={update}
            options={options.map(o => ({ id: o, name: o }))} />
          : <Range key={key} label={label} value={params[key]} min={min} max={max} step={step} onChange={update} />;
      })}
      {!model.hardWall && id !== 'custom' && id !== 'constant' &&
        <Vector title="potential centre" name="potential centre " limit={L / 2} values={centre}
          setters={centre.map((_, i) => v => change({ ...model, centre: centre.map((x, j) => i === j ? v : x) }))} />}
      {id !== 'custom' && <button className="model-reset" onClick={() => change(defaultModel(id))}>{model.hardWall ? 'return to finite wall' : 'reset model'}</button>}
      {id === 'harmonic' && <OscillatorControls model={model} prepare={prepare} />}
    </>}
  </>;
}

export default function Controls({
  N, setN, L, setL, dtScale, setDtScale, dt, kMax, stepsPerFrame, setStepsPerFrame,
  absorbFrac, setAbsorbFrac, absorbStrength, setAbsorbStrength,
  sigma, setSigma, k0x, setK0x, k0y, setK0y, k0z, setK0z,
  amp, setAmp, x0, setX0, y0, setY0, z0, setZ0,
  mode = 'volume', current = true, setCurrent, contours = true, setContours,
  densityScale, setDensityScale, showPhase, setShowPhase,
  revision = 0, model = defaultModel('free'), selectModel, changeModel, applyFormula, profile, prepare, models = starterModels, slitData, runSlits, sampleScreen,
  mass = 1, setMass, order = 2, setOrder, absorbing = true, setAbsorbing,
  phase = 0, setPhase, widths = null, setWidths, measurements, setInspecting, playback, trends, clip, setClip,
}) {
  const { enabled, setEnabled } = useProfilerControls();
  const dx = L / N;
  const activeCap = absorbing && absorbFrac * N > 0.5 && absorbStrength > 0;
  const packetWidths = widths ?? [sigma, sigma, sigma];
  // Analytical preparations can lie between the usual width increments.
  const widthStep = v => Math.abs(v * 20 - Math.round(v * 20)) < 1e-8 ? 0.05 : 'any';
  const risky = packetWidths.some((s, i) => Math.abs([k0x, k0y, k0z][i]) + 3 / (2*s) >= Math.PI / dx);
  return (
    <aside aria-label="parameters" className="inspector">
      <Section icon={CubeIcon} title="potential" expanded>
        <PotentialGallery options={potentials} models={models} model={model} select={selectModel}
          N={N} L={L} mass={mass} time={profile?.time} />
        <PotentialControls key={model.id + revision} model={model} change={changeModel} slitData={slitData} runSlits={runSlits} sampleScreen={sampleScreen}
          apply={applyFormula} profile={profile} dx={dx} L={L} prepare={prepare} />
      </Section>
      <Section icon={ChartLineIcon} title="observables" onToggle={event => setInspecting?.(event.currentTarget.open)}>
        <Observables data={measurements} />
        {measurements && <Trends samples={trends} />}
      </Section>
      {playback && <Section icon={ClockCounterClockwiseIcon} title="playback">
        <Playback {...playback} />
      </Section>}
      <Section icon={WaveSineIcon} title="wave packet" expanded>
        {widths ? widths.map((width, i) => (
          <Range key={'xyz'[i]} label={'width σ' + 'xyz'[i]} min={0.15} max={2} step={widthStep(width)} value={width}
            onChange={v => setWidths(widths.map((w, j) => j === i ? v : w))} />
        )) : <Range label="width σ" min={0.15} max={2} step={widthStep(sigma)} value={sigma} onChange={setSigma} />}
        <Range label="amplitude" min={0.1} max={3} step={0.1} value={amp} onChange={setAmp} />
        <Vector title="centre" name="centre " limit={L / 2} values={[x0, y0, z0]} setters={[setX0, setY0, setZ0]} />
        <Vector title="wave vector" name="k0" limit={kMax} values={[k0x, k0y, k0z]} setters={[setK0x, setK0y, setK0z]} />
        {risky && <p className="physics-note caution">the packet’s momentum spread reaches the grid limit. widen σ, reduce k or refine the grid.</p>}
        <details className="sub-controls">
          <summary>phase &amp; widths<CaretDownIcon size={13} /></summary>
          <Toggle label="independent widths" checked={!!widths} onChange={v => {
            if (!v) setSigma(packetWidths[0]);
            setWidths(v ? packetWidths : null);
          }} />
          <Range label="initial phase" min={-180} max={180} step={1} value={phase} onChange={setPhase} unit="°" digits={0} />
          <p className="physics-note">σ is the spread of the packet’s probability density. amplitude and phase set its coefficient before the sum is normalised.</p>
        </details>
      </Section>
      <Section icon={GridFourIcon} title="simulation" expanded>
        <label className="grid-field">grid size
          <select aria-label="grid n" value={N} onChange={e => setN(Number(e.target.value))}>
            <option value={32}>32³</option>
            <option value={64}>64³</option>
          </select>
          <CaretDownIcon size={13} />
        </label>
        <Range label="domain length" name="domain l" min={4} max={16} step={0.5} value={L} onChange={setL} digits={1} />
        <p className="physics-note">changing the grid or domain reloads the last example at t = 0.{model.hardWall && model.id === 'doubleSlit' && ' this also restores the finite wall.'}</p>
        <Range label="mass m" min={0.25} max={5} step={0.05} value={mass} onChange={setMass} />
        {model.hardWall ? <div className="readout">integrator <span>{model.id === 'free' ? 'sine modes' : 'split crank–nicolson'}</span></div> : <Choice label="integrator" value={order} onChange={v => setOrder(Number(v))}
          options={[{ id: 2, name: 'strang · 2nd' }, { id: 4, name: 'yoshida · 4th' }]}
          disabled={activeCap || model.dynamic} />}
        {!model.hardWall && (activeCap || model.dynamic) && <p className="physics-note">fourth order needs periodic boundaries and a static potential.</p>}
        <Range label="dt scale" min={0.001} max={0.15} step={0.001} value={dtScale} onChange={setDtScale} digits={3} />
        {playback?.rate ? <p className="physics-note">target speed set in playback · {playback.rate} t / sec</p> :
          <Range label="steps per frame" min={1} max={4} step={1} value={stepsPerFrame} onChange={setStepsPerFrame} digits={0} />}
        <div className="readout">Δt = {dt.toFixed(6)}<span>Δx = {(L / N).toFixed(4)}</span></div>
      </Section>
      <Section icon={BoundingBoxIcon} title="absorbing boundary">
        <Toggle label="absorb outgoing waves" checked={absorbing} onChange={setAbsorbing} />
        {absorbing && <>
          <Range label="cap width" min={0} max={0.3} step={0.01} value={absorbFrac} onChange={setAbsorbFrac} scale={100} digits={0} unit="%" />
          <Range label="cap strength" min={0} max={8} step={0.1} value={absorbStrength} onChange={setAbsorbStrength} digits={1} />
        </>}
        {activeCap && N * absorbFrac < 4 && <p className="physics-note caution">fewer than four cells span the absorber. widen it or increase grid size.</p>}
        {absorbing && absorbFrac > 0 && N * absorbFrac <= 0.5 && <p className="physics-note caution">no grid samples inside the absorber. increase the width.</p>}
        <p className="physics-note">
          {activeCap && 'a quartic layer near each outer face removes probability. '}
          {model.hardWall
            ? 'the outer faces reflect any wave that reaches them.'
            : 'periodic boundaries. waves leaving a face reappear at the opposite face.'}
        </p>
      </Section>
      <Section icon={EyeIcon} title="display">
        {mode !== 'surface' && <Range label="density scale" min={0.4} max={2} step={0.05} value={densityScale} onChange={setDensityScale} />}
        {(mode === 'volume' || mode === 'slice') && <Toggle label="density contours" checked={contours} onChange={setContours} />}
        {clip && (mode === 'volume' || mode === 'surface') && <>
          <Choice label="clip wave" value={clip.axis} onChange={axis => setClip({ ...clip, axis })}
            options={['off', 'x', 'y', 'z'].map(id => ({ id, name: id }))} />
          {clip.axis !== 'off' && <>
            <Range label={'cut along ' + clip.axis} min={-0.5} max={0.5} step={0.005} scale={L}
              value={clip.offset} onChange={offset => setClip({ ...clip, offset })} />
            <Toggle label="keep positive side" checked={clip.flip} onChange={flip => setClip({ ...clip, flip })} />
            <p className="physics-note">cuts the rendered wave only. measurements still cover the whole box.</p>
          </>}
        </>}
        {mode === 'volume' && clip?.axis && clip.axis !== 'off' ? <p className="physics-note">current lines are hidden while clipping.</p> : mode === 'volume' && <Toggle label="probability current" checked={current} onChange={setCurrent} />}
        <Toggle label="phase hue" checked={showPhase} onChange={setShowPhase} />
        <Toggle label="profiler hud" checked={enabled} onChange={setEnabled} />
      </Section>
    </aside>
  );
}
