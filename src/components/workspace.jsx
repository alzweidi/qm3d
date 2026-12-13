import { phaseStops } from '../rendering/shaders.js';
import { useRef } from 'react';
import {
  ArrowCounterClockwiseIcon, ArrowsInSimpleIcon, ArrowsOutSimpleIcon,
  FlaskIcon, BookOpenIcon, CameraIcon, CameraRotateIcon, CaretDownIcon, StackIcon, CrosshairIcon, GithubLogoIcon, GridNineIcon, FrameCornersIcon,
  MouseLeftClickIcon, MouseRightClickIcon, MouseScrollIcon, PauseIcon,
  PlayIcon, PlusIcon, RecordIcon, SkipForwardIcon, StopIcon, XIcon,
} from '@phosphor-icons/react';

function Guide({ dialogRef }) {
  return (
    <dialog ref={dialogRef} aria-labelledby="guide-heading" className="guide">
      <div className="guide-top">
        <h2 id="guide-heading">field guide</h2>
        <button className="icon-button" aria-label="close guide" onClick={() => dialogRef.current.close()}><XIcon /></button>
      </div>
      <div className="guide-body">
        <h3>follow the knot</h3>
        <p>start with the trefoil. switch from volume to vortices to find the knot where ψ vanishes. press play to watch it deform. choose the wave name again to restart with the same potential.</p>
        <p>try linked rings to see two separate cores threaded through each other. switch to slice, select y and face the plane. follow the colours around each point where the upright ring crosses the plane.</p>
        <p>drag to orbit, scroll to zoom and right-drag to pan. on a touchscreen, use one finger to orbit and two to zoom or pan. auto orbit moves the camera even when time is paused. the crosshair stops it and restores the camera.</p>
        <h3>read the field</h3>
        <p>colour follows the phase of ψ from −π to π. p measures the probability left in the box. it starts at 1 and falls as the boundary absorbs the wave.</p>
        <p>volume accumulates probability density |ψ|² along each viewing ray. switch off density contours and probability current in display for a plain projection.</p>
        <p>current traces the direction of probability flow at this instant. follow each strand from its long faint tail towards the bright end. these lines do not track individual particles.</p>
        <p>vortices highlights places where the phase winds once around a zero of ψ. the line thickness helps with visibility. weak or tightly spaced cores may be missing. the vortex pair starts with a double winding, which this view omits.</p>
        <p>surface follows a percentage of the current peak density. the second number estimates how much of the remaining probability lies at or above that density. points shows individual grid samples, with larger dots at higher densities.</p>
        <h3>inspect a slice</h3>
        <p>choose x, y or z to cut across that axis. use the frame icon to face the plane. the fine lines trace 5%, 25%, 50% and 75% of the slice’s peak density.</p>
        <p>hover to read the coordinates (x, y, z), density and phase. click or tap to pin the reading and press play to see how it changes. tap the marker again to release it. phase is undefined at a zero of ψ.</p>
        <h3>try a stationary wave</h3>
        <p>choose orbital and the harmonic potential. reset the model, set mass to 1 and turn off absorption. the density should hold its shape while the phase turns and probability circulates.</p>
        <p>or open oscillator eigenstate under harmonic. choose three quantum numbers and prepare the wave. the ground state (0, 0, 0) has energy 1.5 at unit frequencies. compare with total energy in observables. a small box can cut off the tails of excited states.</p>
        <h3>make interference</h3>
        <p>the wave packet controls set up your next packet. clear the example wave with the circular arrow. set the centre and wave vector, then add a packet. reverse the signs of x and k₀ₓ and add a second one. use the step button to watch them meet.</p>
        <p>σ sets the standard deviation of the probability density before truncation. open phase &amp; widths to shape each axis and set the phase at the centre. amplitude multiplies a unit packet. each addition normalises the sum.</p>
        <h3>change the potential</h3>
        <p>open all 18 models for the full gallery. height shows potential energy on a slice through the grid. each plot has its own scale. changing a potential keeps the current wave and clock. q runs along the selected axis and ρ measures distance from it.</p>
        <h3>compare one and two slits</h3>
        <p>choose double slit and run double slit experiment. a broad packet approaches the wall from the left. the reflected part stays on the left and the transmitted part spreads out to the right. the run pauses at t = 1.75 while the fringes cross the dashed line.</p>
        <p>the screen reads instantaneous probability density integrated along the slits. choose one opening or close both, then run the experiment again for a comparison with the same beam. the wall has finite height and some probability can pass through. at later times the periodic edges can also return part of the wave.</p>
        <p>choose run with hard wall for an impenetrable screen. the incident beam tapers to zero before it reaches the barrier. closing both openings gives exactly zero probability downstream. changing openings in this mode starts a new flight.</p>
        <p>choose custom formula to drive a trap. try 0.5*((x-sin(t))^2+y^2+z^2). r is the distance from the origin. use pi, sin, cos, tan, sinh, cosh, tanh, exp, log, sqrt, abs, min, max and step. step(u) equals 1 for u ≥ 0 and 0 otherwise.</p>
        <h3>measure the wave</h3>
        <p>observables gives the energy, mean position and momentum, and their standard deviations along each axis. the averages refer to the probability still in the box. near nyquist counts the share of momentum modes by probability within the outer 20% of any frequency axis.</p>
        <p>repeat an experiment on a finer grid and with half the time step. compare at the same t. sharp walls, narrow packets and strong driving need particular care. position and its uncertainty use ordinary box coordinates, so a wave crossing a periodic boundary can look very spread out.</p>
        <h3>work in the lab</h3>
        <p>open lab to pause and copy the current wave. switching tabs keeps your counts, settings and calculations until you close the lab or apply a result. notebook saves the paused simulator wave. to save a result, apply it first and reopen notebook.</p>
        <p>the double slit chart and detector share the same far-field settings. the 3d preset uses a fixed wall and coherent beam. choose sample this screen to count detections from the actual 3d wave.</p>
        <p>accuracy compares time steps and spatial grids. try one step with the 128³ reference, inspect the grid values and export the report. save the corresponding wave in notebook. use adaptive run to test the time step inside hard walls.</p>
        <p>in spin &amp; pairs, 3d pulse separates two spin components of the paused wave. choose an analyser and keep one outcome to continue with its orbital. wave revival opens the selected instant in a reflecting cube. the double well and lattice release their amplitudes into free flight.</p>
        <p>open playback to record recent states and scrub through time. playing from the past replaces the later frames. observables plots energy and uncertainty while it is open.</p>
        <h3>tune the solver</h3>
        <p>one nonrelativistic particle evolves under H = −∇²/(2m) + V with ħ = 1. strang splitting samples a changing potential at the midpoint. fourth-order yoshida splitting uses three steps and requires a static potential with absorption off.</p>
        <p>the grid spacing is Δx = L / N and the time step is Δt = scale × Δx². more steps per frame make time pass faster. changing grid size or domain reloads the last example.</p>
        <p>the default grid is periodic. absorption near each face reduces wraparound. the infinite box and hard slits use reflecting faces instead. density scale changes only the view. press p for the frame profiler.</p>
      </div>
    </dialog>
  );
}

export function Header({ isRecording, isCapturingShot, recTimeLabel, onCapture, onRecord, openLab }) {
  const dialogRef = useRef(null);
  return (
    <header className="app-header">
      <h1>
        <span className="mark" aria-hidden="true">{[0, 1, 2, 3, 4, 5].map(i => <i key={i} style={{ '--i': i }} />)}</span>
        qm3d
      </h1>
      <span className="tagline">quantum wave simulator</span>
      <div className="header-tools">
        <button onClick={openLab} className="open-lab" aria-label="open lab" disabled={isRecording} title={isRecording ? 'stop recording to open the lab' : 'pause and open the lab'}>
          <FlaskIcon size={17} /><span>lab</span>
        </button>
        <button disabled={isCapturingShot} onClick={onCapture} aria-label="screenshot" title="save screenshot">
          <CameraIcon size={18} /><span>{isCapturingShot ? 'saving…' : 'screenshot'}</span>
        </button>
        <button onClick={onRecord} className={isRecording ? 'recording' : ''} aria-label={isRecording ? 'stop recording' : 'start recording'} title={isRecording ? 'stop recording' : 'start recording'}>
          {isRecording ? <StopIcon weight="fill" /> : <RecordIcon size={18} />}
          <span>{isRecording ? recTimeLabel : 'record'}</span>
        </button>
        <div className="separator" />
        <button onClick={() => dialogRef.current.showModal()} aria-label="guide" title="field guide"><BookOpenIcon size={19} /><span>guide</span></button>
        <a href="https://github.com/alzweidi/qm3d" target="_blank" rel="noreferrer" title="source on github" aria-label="github"><GithubLogoIcon weight="fill" size={21} /></a>
      </div>
      <Guide dialogRef={dialogRef} />
    </header>
  );
}

const examples = { trefoil: 'trefoil', linked: 'linked rings', vortex: 'vortex pair', orbital: 'orbital', collision: 'collision', gaussian: 'gaussian' };

export function WavePicker({ wave, loadWave, potential }) {
  return (
    <h2>
      <label className="wave-picker" title="load a starting wave">
        {examples[wave] ?? wave ?? 'empty'} <CaretDownIcon size={16} />
        <select aria-label="load starting wave" value="" onChange={e => loadWave(e.target.value)}>
          <option disabled hidden value="">load starting wave</option>
          {Object.entries(examples).map(([id, name]) => <option key={id} value={id}>{name}</option>)}
        </select>
      </label>
      <span className="potential-name">{potential}</span>
    </h2>
  );
}

export function ViewTools({
  mode, setMode, length, section, setSection, fraction, setFraction,
  axis, setAxis, faceSlice, enclosedRef,
  reset, orbit, toggleOrbit, grid, toggleGrid, expanded, toggleExpanded,
}) {
  const slicing = mode === 'slice';
  const value = Math.round((slicing ? section : fraction) * 100);
  const readout = slicing ? `${axis} = ${(section * length).toFixed(2)}` : `${value}% of peak`;
  return (
    <div className="view-tools">
      <label className="render-mode" title="rendering mode">
        <StackIcon size={17} /><span>{mode}</span><CaretDownIcon size={12} />
        <select aria-label="rendering mode" value={mode} onChange={e => setMode(e.target.value)}>
          <option value="volume">volume</option>
          <option value="current">current</option>
          <option value="vortices">vortices</option>
          <option value="surface">surface</option>
          <option value="slice">slice</option>
          <option value="points">points</option>
        </select>
      </label>
      {(slicing || mode === 'surface') && (
        <div className="view-slider">
          {slicing ? (
            <div className="slice-axes" role="group" aria-label="slice orientation">
              {['x', 'y', 'z'].map(a => (
                <button key={a} aria-label={`slice along ${a}`} aria-pressed={axis === a} onClick={() => setAxis(a)}>{a}</button>
              ))}
              <button title="face slice" aria-label="face slice" onClick={faceSlice}><FrameCornersIcon size={16} /></button>
            </div>
          ) : <span>density</span>}
          <span className="view-value">{readout}</span>
          <input type="range" aria-label={slicing ? 'slice depth' : 'surface density'} aria-valuetext={readout}
            min={slicing ? -50 : 1} max={slicing ? 50 : 95} value={value}
            style={{ '--fill': `${slicing ? value + 50 : 100 * (value - 1) / 94}%` }}
            onChange={e => (slicing ? setSection : setFraction)(e.target.valueAsNumber / 100)} />
          {!slicing && <span className="view-caption" ref={enclosedRef} title="estimated share of probability above the threshold" />}
        </div>
      )}
      <button className="icon-button" aria-label="auto orbit" title="auto orbit" aria-pressed={orbit} onClick={toggleOrbit}><CameraRotateIcon /></button>
      <button className="icon-button" aria-label="reset camera" title="reset camera" onClick={reset}><CrosshairIcon /></button>
      <button className="icon-button" aria-label="show grid" title="toggle box and grid" aria-pressed={grid} onClick={toggleGrid}><GridNineIcon /></button>
      <button className="icon-button" aria-label={expanded ? 'exit focus view' : 'focus view'} title={expanded ? 'exit focus view (esc)' : 'focus view'} onClick={toggleExpanded}>
        {expanded ? <ArrowsInSimpleIcon /> : <ArrowsOutSimpleIcon />}
      </button>
    </div>
  );
}

export function Transport({ running, toggleRunning, onStep, onClear, onAdd }) {
  return (
    <div className="transport-wrap">
      <div className="transport" role="group" aria-label="playback">
        <button className="play" onClick={toggleRunning} aria-label={running ? 'pause' : 'run'} title={running ? 'pause (space)' : 'run (space)'}>
          {running ? <PauseIcon weight="fill" size={20} /> : <PlayIcon weight="fill" size={20} />}
        </button>
        <button className="icon-button" onClick={onStep} disabled={running} aria-label="step forward" title="step forward">
          <SkipForwardIcon weight="fill" />
        </button>
        <button className="icon-button" onClick={onClear} aria-label="reset ψ" title="clear wave">
          <ArrowCounterClockwiseIcon />
        </button>
        <div className="separator" />
        <button className="add" onClick={onAdd}><PlusIcon size={17} weight="bold" />add packet</button>
      </div>
      <div className="hints">
        <span><MouseLeftClickIcon />orbit</span>
        <span><MouseScrollIcon />zoom</span>
        <span><MouseRightClickIcon />pan</span>
      </div>
    </div>
  );
}

export function PhaseKey() {
  return (
    <div className="phase-key" aria-label="phase in radians">
      <div>phase</div><div className="spectrum" style={{ background: `linear-gradient(to right, ${phaseStops.join(',')})` }} />
      <div className="ticks"><span>−π</span><span>0</span><span>π</span></div>
    </div>
  );
}
