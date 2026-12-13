// main quantum wave engine component
// orchestrates physics simulation, rendering, and user interface

import { lazy, Suspense, useCallback, useEffect, useMemo, useRef, useState } from "react";
import Controls, { potentials, defaultModel } from './controls.jsx';
import { Header, PhaseKey, Transport, ViewTools, WavePicker } from './workspace.jsx';
import { seedWave } from '../initialStates.js';
import { checkedTime } from '../lab/clock.js';
import { createVolume } from '../rendering/volume.js';
import { attachProbe } from '../rendering/probe.js';
import { runFFTSelfTests } from '../physics/fft.js';
import { createCoordinateArray, renormalize } from '../physics/quantum.js';
import { confineIncident } from '../physics/walls.js';
import { createEvolution, injectGaussian } from '../physics/evolution.js';
import { prepareOscillator } from '../physics/oscillator.js';
import { createObservables } from '../physics/observables.js';
import { compilePotential } from '../physics/expression.js';
import { sampleProfile, slitResolution } from './measurements.jsx';
import { measureSlits, slitExperiment, slitScreen } from '../physics/slits.js';
import {
  initialiseThreeJS,
  resizeDomain,
  createQuantumPointCloud,
  createBoundingBox,
  updatePointCloud,
  handleResize,
  renderScene,
  disposeThreeJS
} from '../rendering/visualisation.js';
import { captureScreenshot, getCaptureSize, saveCapture, startRecording } from '../rendering/capture.js';
import { setPhaseColouring } from '../rendering/shaders.js';
import ProfilerHUD from '../profiler/ProfilerHUD.jsx';
import { useProfilerEnabled } from '../profiler/store.js';

import { createHistory, createPacer, resumeMetadata } from '../lab/history.js';

const Lab = lazy(() => import('../lab/Lab.jsx'));
const changedWall = Symbol('changed wall');

function waveNumberLimits(dx) {
  const nyquist = Math.PI / dx;
  const targetPPW = 8;
  return {
    kMax: 0.9 * nyquist,
    kDefault: Math.min(0.6 * nyquist, (2 * Math.PI) / (targetPPW * dx)),
  };
}

export default function QuantumWaveEngine() {
  // simulation parameters
  const [N, setN] = useState(32);
  const [L, setL] = useState(10);
  const dx = useMemo(() => L / N, [L, N]);
  const [dtScale, setDtScale] = useState(0.08);
  const dt = dtScale * dx * dx;
  const { kMax, kDefault } = waveNumberLimits(dx);
  const [stepsPerFrame, setStepsPerFrame] = useState(1);

  const [rate, setRate] = useState(0);
  const [remember, setRemember] = useState(false);
  const [timeline, setTimeline] = useState({ times: [], cursor: -1 });
  const [history] = useState(() => createHistory());
  const [trends, setTrends] = useState([]);
  const [clip, setClip] = useState({ axis: 'off', offset: 0, flip: false });
  const [lab, setLab] = useState(null);
  const [revision, setRevision] = useState(0);
  const [unitLength, setUnitLength] = useState(1);
  const pendingStateRef = useRef(null);
  const [mass, setMass] = useState(1);
  const [order, setOrder] = useState(2);
  const [absorbing, setAbsorbing] = useState(true);
  const [absorbFrac, setAbsorbFrac] = useState(0.15);
  const [absorbStrength, setAbsorbStrength] = useState(3);

  // wave packet parameters
  const [phase, setPhase] = useState(0);
  const [widths, setWidths] = useState(null);
  const [sigma, setSigma] = useState(0.6);
  const [k0x, setK0x] = useState(kDefault);
  const [k0y, setK0y] = useState(0);
  const [k0z, setK0z] = useState(0);
  const [amp, setAmp] = useState(1);
  const [x0, setX0] = useState(-L / 4);
  const [y0, setY0] = useState(0);
  const [z0, setZ0] = useState(0);

  // visualisation
  const [mode, setMode] = useState('volume');
  const [current, setCurrent] = useState(true);
  const [orbit, setOrbit] = useState(false);
  const overlayRef = useRef(null);
  const [contours, setContours] = useState(true);
  const [section, setSection] = useState(0);
  const [axis, setAxis] = useState('z');
  const [fraction, setFraction] = useState(0.2);
  const enclosedRef = useRef(null);
  const markerRef = useRef(null);
  const probeRef = useRef(null);
  const [wave, setWave] = useState('trefoil');
  const initialWaveRef = useRef('trefoil');
  const probabilityRef = useRef(null);
  const [densityScale, setDensityScale] = useState(1.2);
  const [showPhase, setShowPhase] = useState(true);
  const [running, setRunning] = useState(false);
  const [potential, setPotential] = useState('free');
  const [models, setModels] = useState(() => Object.fromEntries(potentials.map(p => [p.id, defaultModel(p.id)])));
  const model = models[potential];
  const capWidth = absorbing && absorbFrac * N > 0.5 && absorbStrength > 0 ? absorbFrac : 0;
  const effectiveOrder = model.dynamic || model.hardWall || capWidth > 0 ? 2 : order;
  const [physicsError, setPhysicsError] = useState('');
  const [inspecting, setInspecting] = useState(false);
  const [measurements, setMeasurements] = useState(null);
  const [profile, setProfile] = useState(null);
  const [slitData, setSlitData] = useState(null);
  const pendingBeamRef = useRef(false);
  const beamModelRef = useRef(null);
  const flightRef = useRef(null);
  const lastSampleRef = useRef(0);
  const referenceRef = useRef(null);
  const [grid, setGrid] = useState(true);
  const [expanded, setExpanded] = useState(false);
  const [empty, setEmpty] = useState(false);
  const [captureError, setCaptureError] = useState('');
  const elapsedRef = useRef(0);
  const clockRef = useRef(null);
  const axesRef = useRef(null);
  const [isRecording, setIsRecording] = useState(false);
  const [isCapturingShot, setIsCapturingShot] = useState(false);
  const [recordElapsedSec, setRecordElapsedSec] = useState(0);
  const profilerEnabled = useProfilerEnabled();

  // refs for dom and three.js
  const mountRef = useRef(null);
  const threeRef = useRef({});
  const initialPeakRef = useRef(null);
  const recorderRef = useRef(null);

  const [hidden, setHidden] = useState(() => !!globalThis.document?.hidden);
  const [fps, setFps] = useState(null);

  const toggleRunning = useCallback(() => {
    setFps(null);
    setRunning(r => !r);
  }, []);

  useEffect(() => {
    function onKey(event) {
      if (lab) return;
      if (event.key === 'Escape' && !event.target.closest?.('dialog')) setExpanded(false);
      if (event.code !== 'Space' || event.repeat || event.altKey || event.metaKey || event.ctrlKey) return;
      if (event.target !== document.body) return;
      event.preventDefault();
      toggleRunning();
    }
    window.addEventListener('keydown', onKey);
    return () => window.removeEventListener('keydown', onKey);
  }, [toggleRunning, lab]);

  const recTimeLabel = useMemo(() => {
    const s = recordElapsedSec;
    const mm = String(Math.floor(s / 60)).padStart(2, '0');
    const ss = String(s % 60).padStart(2, '0');
    return `${mm}:${ss}`;
  }, [recordElapsedSec]);

  // physics arrays
  const psiReRef = useRef(null);
  const psiImRef = useRef(null);
  const coord = useMemo(() => createCoordinateArray(N, L), [N, L]);
  const evolution = useMemo(() => {
    try {
      return createEvolution(coord, L, {
        dt, mass, model, width: capWidth, strength: absorbStrength, order: effectiveOrder,
      });
    } catch (error) {
      // A domain change can expose a previously unsampled singularity.
      return { error: error.message };
    }
  }, [coord, L, dt, mass, model, capWidth, absorbStrength, effectiveOrder]);

  const measure = useMemo(() => inspecting ? createObservables(N, L) : null, [inspecting, N, L]);
  const refresh = useCallback((force = true) => {
    const slits = model.id === 'doubleSlit';
    if (!force && ((!measure && !evolution.dynamic && !slits)
      || performance.now() - lastSampleRef.current < (slits ? 120 : 300))) return;
    lastSampleRef.current = performance.now();
    try {
      if (evolution.error) throw new Error(evolution.error);
      const time = elapsedRef.current;
      const field = evolution.sample(time);
      if (slits) {
        const data = measureSlits(psiReRef.current, psiImRef.current, coord, model);
        setSlitData({ ...data, time, model, changed: !!beamModelRef.current && beamModelRef.current !== model });
      } else if (force) setSlitData(null);
      if (force || evolution.dynamic) {
        if (model.id === 'free') setProfile(null);
        else {
          const profile = sampleProfile(field, coord, model);
          profile.mask = model.hardWall;
          if (slits) profile.warning = slitResolution(profile.values, coord, model);
          if (model.id === 'custom') {
            profile.time = time;
            profile.cuts = ['x', 'y', 'z'].map(axis =>
              sampleProfile(field, coord, { ...model, params: { axis } }));
          }
          setProfile(profile);
        }
      }
      if (measure) {
        const data = measure(psiReRef.current, psiImRef.current, field, mass);
        if (data && model.hardWall) {
          data.hardWall = true;
          data.energy = data.kinetic = evolution.kinetic(psiReRef.current, psiImRef.current);
          data.potential = 0;
        }
        if (data && !evolution.dynamic && !capWidth) {
          // Compare like with like. Reopening the panel, changing the
          // propagator or preparing a new wave starts a new interval.
          const ref = referenceRef.current;
          if (ref?.evolution !== evolution || ref.measure !== measure) {
            referenceRef.current = { evolution, measure, time, energy: data.energy };
          }
          data.drift = data.energy - referenceRef.current.energy;
          data.since = referenceRef.current.time;
        } else referenceRef.current = null;
        const sample = data ? { ...data, time } : null;
        setMeasurements(sample);
        setTrends(previous => {
          if (!sample) return [];
          const earlier = previous.filter(v => v.evolution === evolution && v.time < time);
          return [...earlier.slice(-149), { ...sample, evolution }];
        });
      } else referenceRef.current = null;
    } catch (error) {
      setRunning(false);
      setProfile(null);
      setMeasurements(null);
      setPhysicsError(error.message);
    }
  }, [coord, evolution, model, measure, mass, capWidth]);

  function changeModel(next) {
    setPhysicsError('');
    setModels(previous => ({
      ...previous, ...(model.hardWall && { [model.id]: defaultModel(model.id) }), [next.id]: next,
    }));
  }

  function applyFormula(source) {
    try {
      const next = { ...model, source, dynamic: compilePotential(source).timeDependent };
      createEvolution(coord, L, { dt, mass, model: next }).sample(elapsedRef.current);
      changeModel(next);
      return '';
    } catch (error) {
      return error.message;
    }
  }

  const updateVisualisation = useCallback((fieldChanged = true) => {
    const { ampAttr, phaseAttr, volume, points } = threeRef.current;
    const real = psiReRef.current, imaginary = psiImRef.current;
    const { probability, peak, coreVertices, currentVertices, enclosed } = volume.update(real, imaginary, fieldChanged);
    initialPeakRef.current ??= peak;
    probabilityRef.current.textContent = probability > 0 && probability < 0.0001
      ? probability.toExponential(2) : probability.toFixed(4);
    if (enclosedRef.current) {
      enclosedRef.current.textContent = enclosed == null ? '—' : `≈ ${(100 * enclosed).toFixed(1)}% of p inside`;
    }
    if (overlayRef.current) {
      overlayRef.current.hidden = mode === 'vortices' ? !!coreVertices : !!currentVertices;
    }
    if (points.visible) {
      updatePointCloud(real, imaginary, ampAttr, phaseAttr, initialPeakRef.current, densityScale, showPhase);
    }
  }, [densityScale, showPhase, mode]);

  const initialiseVisualisation = useCallback(() => {
    const previous = threeRef.current;
    const threeObjects = previous.renderer
      ? resizeDomain(previous, L)
      : initialiseThreeJS(mountRef.current, L);
    const pointCloudObjects = createQuantumPointCloud(
      coord, N, threeObjects.maxPointSize, true
    );
    const boxHelper = createBoundingBox(L);
    const volume = createVolume(N, L);
    threeObjects.scene.add(volume.mesh);

    threeObjects.scene.add(pointCloudObjects.points);
    threeObjects.scene.add(boxHelper);

    threeRef.current = {
      ...threeObjects,
      ...pointCloudObjects,
      volume,
      boxHelper
    };

    if (!previous.renderer) {
      handleResize(threeObjects.renderer, threeObjects.camera, mountRef.current, pointCloudObjects.points);
    } else {
      pointCloudObjects.material.uniforms.uSizeScale.value = previous.material.uniforms.uSizeScale.value;
    }
  }, [L, coord, N]);

  // initialise arrays when n or l changes
  useEffect(() => {
    const newSize = N * N * N;
    psiReRef.current = new Float64Array(newSize);
    psiImRef.current = new Float64Array(newSize);
    beamModelRef.current = null;

    initialPeakRef.current = null;
    seedWave(initialWaveRef.current, psiReRef.current, psiImRef.current, coord, L);
    elapsedRef.current = 0;
    clockRef.current.textContent = '0.000';
    initialiseVisualisation();
  }, [N, L, coord, initialiseVisualisation]);

  // Apply the new slider bounds in the same render as the grid change.
  function resizeGrid(nextN, nextL) {
    if (N === nextN && L === nextL) return;
    if (model.hardWall && model.id === 'doubleSlit') changeModel(defaultModel('doubleSlit'));
    changeGrid(nextN, nextL);
  }

  function changeGrid(nextN, nextL) {
    if (nextN === N && nextL === L) return;
    const next = waveNumberLimits(nextL / nextN);
    const clampPosition = (v) => Math.max(-nextL / 2, Math.min(nextL / 2, v));
    const clampK = (v) => Math.max(-next.kMax, Math.min(next.kMax, v));
    setRunning(false);
    setPhysicsError('');
    setModels(previous => Object.fromEntries(Object.entries(previous).map(([id, m]) =>
      [id, { ...m, centre: m.centre.map(clampPosition) }])));
    setWave(initialWaveRef.current);
    setEmpty(false);
    setN(nextN);
    setL(nextL);
    setX0(clampPosition);
    setY0(clampPosition);
    setZ0(clampPosition);
    // Grid refinement must not change the incident momentum or its energy.
    setK0x(clampK);
    setK0y(clampK);
    setK0z(clampK);
  }

  // Keep the paused field separate from disposable worker buffers. Each tab
  // starts from exactly the same full-precision wave and Hamiltonian.
  function openLab(initialTab = 'experiments', detectorPlane = null) {
    setRunning(false);
    setFps(null);
    const { camera, controls } = threeRef.current;
    setLab({ initialTab, detectorPlane, snapshot: {
      N, L, dtScale, dt, mass, order, absorbing, absorbFrac, absorbStrength, model,
      real: psiReRef.current.slice(), imaginary: psiImRef.current.slice(), time: elapsedRef.current,
      wave, initialWave: initialWaveRef.current, stepsPerFrame, rate, unitLength,
      phase, widths, sigma, k0x, k0y, k0z, amp, x0, y0, z0,
      mode, current, contours, section, axis, fraction, grid, densityScale, showPhase, clip,
      camera: camera.position?.toArray(), target: controls.target?.toArray(),
      remaining: flightRef.current?.remaining ?? 0,
      initialPeak: initialPeakRef.current ?? undefined,
      beamChanged: wave === 'beam' && beamModelRef.current !== model,
    } });
  }

  function applyState(patch) {
    const next = {
      ...lab.snapshot, unitLength, remaining: 0, time: 0, initialPeak: undefined, beamChanged: false,
      ...(patch.continuation && resumeMetadata(lab.snapshot, patch)), ...patch,
    };
    changeGrid(next.N, next.L);
    changeModel(next.model);
    setPotential(next.model.id);
    setRunning(false);
    setOrbit(false);
    setMass(next.mass);
    setOrder(next.order);
    setDtScale(next.dtScale);
    setAbsorbing(next.absorbing);
    setAbsorbFrac(next.absorbFrac);
    setAbsorbStrength(next.absorbStrength);
    setStepsPerFrame(next.stepsPerFrame);
    setRate(next.rate);
    setUnitLength(next.unitLength);
    setMode(next.mode);
    setCurrent(next.current);
    setContours(next.contours);
    setSection(next.section);
    setAxis(next.axis);
    setFraction(next.fraction);
    setGrid(next.grid);
    setClip(next.clip);
    setDensityScale(next.densityScale);
    setShowPhase(next.showPhase);
    setWave(next.wave);
    setEmpty(!next.wave);
    setWidths(next.widths);
    setSigma(next.sigma);
    setPhase(next.phase);
    setAmp(next.amp);
    const lim = waveNumberLimits(next.L / next.N).kMax;
    const clamp = (x, bound) => Math.max(-bound, Math.min(bound, x));
    setX0(clamp(next.x0, next.L / 2));
    setY0(clamp(next.y0, next.L / 2));
    setZ0(clamp(next.z0, next.L / 2));
    setK0x(clamp(next.k0x, lim));
    setK0y(clamp(next.k0y, lim));
    setK0z(clamp(next.k0z, lim));
    initialWaveRef.current = next.initialWave;
    pendingStateRef.current = next;
    setTrends([]);
    setRevision(v => v + 1);
    setLab(null);
  }

  function runSlits(hard = false, openings) {
    setLab(null);
    setRate(0);
    const { N, L, packet, mass, dtScale, absorbFrac, absorbStrength } = slitExperiment;
    const setup = defaultModel('doubleSlit');
    setup.params.openings = openings ?? (lab ? 'both' : model.params.openings);
    if (hard === true) setup.hardWall = true;
    changeGrid(N, L);
    changeModel(setup);
    setPotential(setup.id);
    setClip({ axis: 'off', offset: 0, flip: false });
    setMass(mass);
    setDtScale(dtScale);
    setOrder(2);
    setAbsorbing(true);
    setAbsorbFrac(absorbFrac);
    setAbsorbStrength(absorbStrength);
    setStepsPerFrame(2);
    setWidths(packet.widths);
    setX0(packet.centre[0]);
    setY0(packet.centre[1]);
    setZ0(packet.centre[2]);
    setK0x(packet.k[0]);
    setK0y(packet.k[1]);
    setK0z(packet.k[2]);
    setAmp(packet.amplitude);
    setPhase(0);
    setMode('slice');
    setSection(0);
    setAxis('z');
    setOrbit(false);
    setGrid(false);
    setShowPhase(false);
    setCurrent(false);
    setDensityScale(1.2);
    setContours(false);
    setWave('beam');
    setTrends([]);
    setEmpty(false);
    setFps(null);
    // Wait until the new grid, optics and Hamiltonian agree before injecting.
    pendingBeamRef.current = true;
    if (window.matchMedia?.('(max-width: 780px)').matches) {
      mountRef.current.parentElement.scrollIntoView({ block: 'start' });
    }
    setRunning(true);
  }

  // Sample once after a configuration change and when playback stops.
  useEffect(() => {
    const id = requestAnimationFrame(() => refresh());
    return () => cancelAnimationFrame(id);
  }, [refresh, running, revision]);

  const renderOnce = useCallback(() => {
    const { renderer, scene, camera, controls } = threeRef.current;
    renderScene(renderer, scene, camera, controls);
    probeRef.current?.update();
    recorderRef.current?.renderFrame(scene, camera, threeRef.current.points);
  }, []);

  const renderDirect = useCallback(() => {
    const { renderer, scene, camera } = threeRef.current;
    if (renderer && scene && camera) {
      renderer.render(scene, camera);
      probeRef.current?.update();
      recorderRef.current?.renderFrame(scene, camera, threeRef.current.points);
    }
  }, []);

  useEffect(() => {
    const { points, volume, material, controls, camera } = threeRef.current;
    const launching = pendingBeamRef.current;
    const next = pendingStateRef.current;
    if (next) {
      pendingStateRef.current = null;
      psiReRef.current.set(next.real);
      psiImRef.current.set(next.imaginary);
      elapsedRef.current = next.time;
      clockRef.current.textContent = next.time.toFixed(dt < 0.001 ? 6 : 3);
      initialPeakRef.current = next.initialPeak ?? null;
      referenceRef.current = null;
      beamModelRef.current = next.wave === 'beam' ? (next.beamChanged ? changedWall : model) : null;
      flightRef.current = next.remaining > 0 ? { evolution, remaining: next.remaining } : null;
      controls.autoRotate = false;
      if (next.face) {
        controls.target.set(0, 0, 0);
        camera.position.set(0, 0, 0);
        camera.position[next.axis] = 4.35 * L;
      } else if (next.camera && next.target) {
        controls.target.fromArray(next.target);
        camera.position.fromArray(next.camera);
      }
    } else if (launching) {
      pendingBeamRef.current = false;
      beamModelRef.current = model;
      psiReRef.current.fill(0);
      psiImRef.current.fill(0);
      injectGaussian(psiReRef.current, psiImRef.current, coord, L, slitExperiment.packet);
      if (model.hardWall) confineIncident(psiReRef.current, psiImRef.current, coord, L, model);
      flightRef.current = { evolution, remaining: slitExperiment.steps };
      elapsedRef.current = 0;
      clockRef.current.textContent = '0.000';
      initialPeakRef.current = null;
      referenceRef.current = null;
      controls.autoRotate = false;
      controls.target.set(0, 0, 0);
      camera.position.set(0, 0, 4.35 * L);
    } else if (flightRef.current?.evolution !== evolution) {
      flightRef.current = null;
    }
    points.visible = mode === 'points';
    setPhaseColouring(material, showPhase);
    volume.setDisplay({ mode, densityScale, showPhase, section, axis, fraction, contours, current, clip,
      hardWall: !!model.hardWall, wallCurrent: evolution.current });
    if (model.id === 'doubleSlit') {
      volume.setWall(evolution.sample(elapsedRef.current), model.params.axis, slitScreen(coord, model));
    } else volume.setWall(null);
    updateVisualisation(launching || !!next);
    threeRef.current.boxHelper.setGridVisible?.(grid);
    renderOnce();
  }, [N, L, coord, model, evolution, empty, grid, mode, dt, clip, revision, section, axis, fraction, contours, current, densityScale, showPhase, updateVisualisation, renderOnce]);

  useEffect(() => {
    if (mode !== 'slice' || empty) return;
    const probe = attachProbe(threeRef.current, axis, markerRef.current);
    probeRef.current = probe;
    return () => {
      probe.dispose();
      probeRef.current = null;
    };
  }, [N, L, mode, axis, empty]);

  function faceSlice(direction) {
    const { camera, controls } = threeRef.current;
    setOrbit(false);
    controls.autoRotate = false;
    controls.target.set(0, 0, 0);
    camera.position.set(0, 0, 0);
    camera.position[direction] = 4.35 * L;
    renderOnce();
  }

  function changeAxis(direction) {
    setAxis(direction);
    // If the new plane would be edge-on, turn to face it.
    const { camera, controls } = threeRef.current;
    const alignment = Math.abs(camera.position[direction] - controls.target[direction]);
    if (alignment < 0.15 * camera.position.distanceTo(controls.target)) faceSlice(direction);
  }

  // handle window resize
  useEffect(() => {
    const onWindowResize = () => {
      const { renderer, camera, points } = threeRef.current;
      handleResize(renderer, camera, mountRef.current, points);
      renderOnce();
    };

    const observer = typeof ResizeObserver === 'undefined' ? null : new ResizeObserver(onWindowResize);
    observer?.observe(mountRef.current);
    globalThis.window?.addEventListener('resize', onWindowResize);

    return () => {
      observer?.disconnect();
      globalThis.window?.removeEventListener('resize', onWindowResize);
      recorderRef.current?.stop().catch(console.error);
      recorderRef.current = null;
      disposeThreeJS(threeRef.current);
      threeRef.current = {};
    };
  }, [renderOnce]);


  useEffect(() => {
    if (isRecording) {
      const id = setInterval(() => setRecordElapsedSec((v) => v + 1), 1000);
      return () => clearInterval(id);
    }
    return undefined;
  }, [isRecording]);

  const captureFrame = useCallback((force = true) => {
    if (!remember) return;
    const view = history.capture(evolution, psiReRef.current, psiImRef.current, elapsedRef.current,
      flightRef.current?.remaining ?? 0, force);
    if (view) setTimeline(view);
  }, [remember, history, evolution]);

  useEffect(() => {
    history.clear();
    const id = requestAnimationFrame(() => {
      if (remember) captureFrame();
      else setTimeline({ times: [], cursor: -1 });
    });
    return () => cancelAnimationFrame(id);
  }, [history, captureFrame, remember, revision]);

  useEffect(() => {
    if (!running) captureFrame();
  }, [running, captureFrame]);

  function seek(index) {
    const frame = history.restore(index, evolution, psiReRef.current, psiImRef.current);
    if (!frame) return;
    setRunning(false);
    setTimeline(frame);
    elapsedRef.current = frame.time;
    if (referenceRef.current?.time > frame.time) referenceRef.current = null;
    flightRef.current = frame.remaining ? { evolution, remaining: frame.remaining } : null;
    clockRef.current.textContent = frame.time.toFixed(dt < 0.001 ? 6 : 3);
    setPhysicsError('');
    updateVisualisation();
    renderOnce();
    refresh();
  }

  const advance = useCallback((steps, continuous = false) => {
    let stop = false;
    try {
      if (evolution.error) throw new Error(evolution.error);
      for (let s = 0; s < steps; s++) {
        checkedTime(elapsedRef.current + dt);
        elapsedRef.current = evolution.step(psiReRef.current, psiImRef.current, elapsedRef.current);
        if (beamModelRef.current && beamModelRef.current !== model) beamModelRef.current = changedWall;
        if (flightRef.current && --flightRef.current.remaining === 0) {
          flightRef.current = null;
          stop = true;
          break;
        }
      }
      setPhysicsError('');
    } catch (error) {
      stop = true;
      setPhysicsError(error.message);
    }
    if (stop) setRunning(false);
    // Keep the last fully completed step, including any loss through the absorber.
    clockRef.current.textContent = elapsedRef.current.toFixed(dt < 0.001 ? 6 : 3);
    updateVisualisation();
    renderOnce();
    captureFrame(stop || !continuous);
    refresh(stop || !continuous);
    return !stop;
  }, [evolution, model, updateVisualisation, renderOnce, refresh, dt, captureFrame]);

  // animation loop
  useEffect(() => {
    if (lab) return;
    let raf = 0;
    const pace = createPacer(rate, dt);

    // Count completed intervals over wall time. Averaging reciprocal frame
    // times overweights fast frames and hides intermittent stalls.
    let start, frames = 0;
    const updateFps = (t) => {
      if (start == null) {
        start = t;
        frames = 0;
        return;
      }
      frames++;
      if (t - start < 350) return;
      setFps(1000 * frames / (t - start));
      start = t;
      frames = 0;
    };

    let lastOrbitTime;
    const tick = (now) => {
      if (typeof document !== 'undefined' && document.hidden) {
        raf = 0;
        return;
      }

      const t = Number.isFinite(now) ? now : (globalThis.performance?.now?.() ?? Date.now());

      if (orbit) {
        controls.update(lastOrbitTime ? Math.min(0.1, (t - lastOrbitTime) / 1000) : 0);
        lastOrbitTime = t;
      }
      if (running) {
        // State updates are asynchronous. Stop this loop immediately so
        // a pending React render cannot allow another batch of steps.
        const count = rate ? pace(t) : stepsPerFrame;
        if (count || orbit) updateFps(t);
        if (!count && orbit) renderDirect();
        if (count && !advance(count, true)) {
          raf = 0;
          return;
        }
      }
      raf = requestAnimationFrame(tick);
    };

    const updateAxes = () => {
      const basis = threeRef.current.camera.matrixWorldInverse?.elements;
      if (!basis || !axesRef.current) return;
      for (let i = 0; i < 3; i++) {
        const axis = axesRef.current.children[i];
        const x = basis[4 * i], y = -basis[4 * i + 1];
        axis.firstElementChild.setAttribute('x2', 36 + x * 24);
        axis.firstElementChild.setAttribute('y2', 36 + y * 24);
        axis.lastElementChild.setAttribute('x', 36 + x * 33);
        axis.lastElementChild.setAttribute('y', 36 + y * 33);
      }
    };

    const onControlsChange = () => {
      if (!running || (rate && !orbit)) renderDirect();
      updateAxes();
    };

    const { controls } = threeRef.current;
    controls.autoRotate = orbit;
    controls.autoRotateSpeed = 1.4;
    controls?.addEventListener?.('change', onControlsChange);
    updateAxes();

    const onVis = () => {
      if (typeof document !== 'undefined') {
        setHidden(document.hidden);
        if (document.hidden) {
          setFps(null);
          start = undefined;
        } else if ((running || orbit) && !raf) {
          lastOrbitTime = undefined;
          raf = requestAnimationFrame(tick);
        }
      }
    };

    if (typeof document !== 'undefined') {
      document.addEventListener('visibilitychange', onVis);
    }

    if (running || orbit) {
      raf = requestAnimationFrame(tick);
    } else {
      renderOnce();
    }

    return () => {
      controls.autoRotate = false;
      cancelAnimationFrame(raf);
      controls?.removeEventListener?.('change', onControlsChange);
      if (typeof document !== 'undefined') {
        document.removeEventListener('visibilitychange', onVis);
      }
    };
  }, [running, orbit, stepsPerFrame, advance, renderOnce, renderDirect, rate, dt, lab]);

  function handleAddPacket() {
    const added = injectGaussian(psiReRef.current, psiImRef.current, coord, L, {
      centre: [x0, y0, z0], widths: widths ?? [sigma, sigma, sigma],
      k: [k0x, k0y, k0z], amplitude: amp, phase: phase * Math.PI / 180,
    }, model.hardWall ? evolution.sample(0) : null);
    if (!added) {
      setPhysicsError('these waves cancel. adjust the phase or amplitude to add the packet.');
      return;
    }
    setPhysicsError('');
    setEmpty(false);
    setWave('custom');
    beamModelRef.current = null;
    flightRef.current = null;
    history.clear();
    captureFrame();
    setTrends([]);
    referenceRef.current = null;
    initialPeakRef.current = null;
    updateVisualisation();
    renderOnce();
    refresh();
  }

  function restart(kind, warning = '') {
    beamModelRef.current = null;
    flightRef.current = null;
    referenceRef.current = null;
    setRunning(false);
    setPhysicsError(warning);
    setEmpty(!kind);
    setTrends([]);
    setWave(kind);
    elapsedRef.current = 0;
    clockRef.current.textContent = '0.000';
    history.clear();
    captureFrame();
    initialPeakRef.current = null;
    updateVisualisation();
    renderOnce();
    refresh();
  }

  function prepare(numbers) {
    try {
      const { retained, energy } = prepareOscillator(psiReRef.current, psiImRef.current, coord, mass, model, numbers);
      const inspect = measure ?? createObservables(N, L);
      const sampled = inspect(psiReRef.current, psiImRef.current, evolution.sample(0), mass);
      restart('|' + numbers.join(', ') + '⟩', Math.abs(retained - 1) > 0.005 || Math.abs(sampled.energy / energy - 1) > 0.005
        ? 'the grid misses part of this state or samples it too coarsely. check the domain and grid size.' : '');
    } catch (error) {
      setPhysicsError(error.message);
    }
  }

  function loadWave(kind) {
    if (kind) {
      initialWaveRef.current = kind;
      seedWave(kind, psiReRef.current, psiImRef.current, coord, L);
      if (model.hardWall) {
        const blocked = evolution.sample(0);
        for (let i = 0; i < blocked.length; i++) if (blocked[i]) psiReRef.current[i] = psiImRef.current[i] = 0;
        renormalize(psiReRef.current, psiImRef.current, dx ** 3);
      }
    } else {
      psiReRef.current.fill(0);
      psiImRef.current.fill(0);
    }
    restart(kind);
  }

  async function handleScreenshot() {
    const { scene, camera, points, renderer } = threeRef.current;
    if (!scene || !camera) return;
    const { width, height } = getCaptureSize(mountRef.current, 3840);
    try {
      setCaptureError('');
      setIsCapturingShot(true);
      const blob = await captureScreenshot({ scene, camera, points, renderer, width, height, ssaa: points.visible ? 2 : 1 });
      saveCapture(blob);
    } catch (e) {
      setCaptureError('couldn’t save the screenshot');
      console.error(e);
    } finally {
      setIsCapturingShot(false);
    }
  }

  async function handleStartRecording() {
    if (recorderRef.current) return;
    const { scene, camera, points } = threeRef.current;
    if (!scene || !camera) return;
    const { width, height } = getCaptureSize(mountRef.current, 1920, { video: true });
    let session;
    try {
      setCaptureError('');
      session = startRecording({ scene, camera, points, width, height, ssaa: points.visible ? 2 : 1, videoBitsPerSecond: 35_000_000 });
      recorderRef.current = session;
      session.renderFrame(scene, camera, points);
      setRecordElapsedSec(0);
      setIsRecording(true);
      const blob = await session.done;
      if (recorderRef.current === session) saveCapture(blob);
    } catch (e) {
      if (!session || recorderRef.current === session) {
        setCaptureError('recording failed. check browser support.');
        console.error(e);
      }
    } finally {
      if (recorderRef.current === session) {
        recorderRef.current = null;
        setIsRecording(false);
      }
    }
  }

  function handleStopRecording() {
    recorderRef.current?.stop();
  }

  // Open shared recipes in the lab for inspection before replacing a wave.
  const [sharedTab] = useState(() => {
    const hash = globalThis.location?.hash ?? '';
    if (hash.startsWith('#experiment=')) return 'experiments';
    if (hash.startsWith('#detector=')) return 'detector';
    if (hash.startsWith('#setup=')) return 'notebook';
    return null;
  });
  const openedLinkRef = useRef(false);
  useEffect(() => {
    if (!sharedTab || openedLinkRef.current) return;
    const id = requestAnimationFrame(() => {
      openedLinkRef.current = true;
      openLab(sharedTab);
    });
    return () => cancelAnimationFrame(id);
  });

  // run self-tests on mount
  useEffect(() => {
    // avoid running FFT self-tests during unit/component test runs
    if (import.meta?.env?.MODE !== 'test' && import.meta?.env?.DEV) {
      runFFTSelfTests();
    }
  }, []);

  const status = hidden ? 'idle' : running ? 'running' : 'paused';
  return (
    <div className={expanded ? 'workspace focus-view' : 'workspace'}>
      {lab && <Suspense fallback={null}>
        <Lab {...lab} models={models} close={() => setLab(null)} apply={applyState} runSlits={runSlits}
          unitLength={unitLength} setUnitLength={setUnitLength} />
      </Suspense>}
      <Header openLab={() => openLab()} isRecording={isRecording} isCapturingShot={isCapturingShot} recTimeLabel={recTimeLabel}
        onCapture={handleScreenshot} onRecord={isRecording ? handleStopRecording : handleStartRecording} />
      <main className="workbench">
        <section className="stage" aria-label="wave simulation">
          <div className={mode === 'slice' ? 'viewport slicing' : 'viewport'} ref={mountRef} />
          {mode === 'slice' && !empty && <div ref={markerRef} className="slice-probe" hidden>
            <output aria-label="slice reading" aria-live="off" />
          </div>}
          {mode === 'slice' && !empty && <span className="probe-hint">tap the plane to pin a reading</span>}
          <div className="scene-info">
            <WavePicker wave={wave} loadWave={loadWave} potential={model.hardWall
              ? potential === 'free' ? 'infinite box' : 'hard slits' : potentials.find(p => p.id === potential).name} />
            <div className="telemetry">
              <span className={status}>{status}</span>
              <span>t = <span ref={clockRef}>0.000</span></span>
              <span title="total probability in the box">p = <span ref={probabilityRef}>1.0000</span></span>
              {running && !hidden && <span>{fps == null ? '–' : fps.toFixed(1)} fps</span>}
            </div>
            {profilerEnabled && <ProfilerHUD />}
          </div>
          <ViewTools mode={mode} setMode={next => { setMode(next); setFps(null); }} length={L}
            axis={axis} setAxis={changeAxis} faceSlice={() => faceSlice(axis)} enclosedRef={enclosedRef}
            section={section} setSection={setSection} fraction={fraction} setFraction={setFraction}
            orbit={orbit} toggleOrbit={() => setOrbit(v => !v)}
            reset={() => {
              setOrbit(false);
              threeRef.current.controls.autoRotate = false;
              threeRef.current.controls.reset();
              renderOnce();
            }}
            grid={grid} toggleGrid={() => setGrid(v => !v)}
            expanded={expanded} toggleExpanded={() => setExpanded(v => !v)} />
          {empty && <p className="empty-note">add a packet to start</p>}
          {!empty && (mode === 'vortices' || mode === 'current') && <p ref={overlayRef} className="overlay-note" hidden>
            {mode === 'vortices' ? 'no isolated vortex cores resolved' : 'no current resolved'}
          </p>}
          {physicsError && <div className="physics-error" role="alert">{physicsError}
            <button aria-label="dismiss error" onClick={() => setPhysicsError('')}>×</button>
          </div>}
          {captureError && <button className="capture-error" onClick={() => setCaptureError('')}>{captureError} ×</button>}
          <svg ref={axesRef} className="axes" viewBox="0 0 72 72" aria-label="camera orientation">
            {['x', 'y', 'z'].map(axis => (
              <g key={axis} className={axis}>
                <line x1="36" y1="36" stroke="currentColor" strokeWidth="1.5" />
                <text fill="currentColor" textAnchor="middle" dominantBaseline="central">{axis}</text>
              </g>
            ))}
            <circle cx="36" cy="36" r="2.5" fill="#d6d8da" />
          </svg>
          <Transport running={running} toggleRunning={toggleRunning} onStep={() => advance(1)}
            onClear={() => loadWave(null)} onAdd={handleAddPacket} />
          {showPhase && <PhaseKey />}
        </section>
        <Controls
          N={N} setN={n => resizeGrid(n, L)}
          L={L} setL={l => resizeGrid(N, l)}
          dtScale={dtScale} setDtScale={setDtScale}
          dt={dt}
          kMax={kMax}
          stepsPerFrame={stepsPerFrame} setStepsPerFrame={setStepsPerFrame}
          absorbFrac={absorbFrac} setAbsorbFrac={setAbsorbFrac}
          absorbStrength={absorbStrength} setAbsorbStrength={setAbsorbStrength}
          sigma={sigma} setSigma={setSigma}
          k0x={k0x} setK0x={setK0x}
          k0y={k0y} setK0y={setK0y}
          k0z={k0z} setK0z={setK0z}
          amp={amp} setAmp={setAmp}
          x0={x0} setX0={setX0}
          y0={y0} setY0={setY0}
          z0={z0} setZ0={setZ0}
          current={current} setCurrent={setCurrent}
          mode={mode} contours={contours} setContours={setContours}
          densityScale={densityScale} setDensityScale={setDensityScale}
          showPhase={showPhase} setShowPhase={setShowPhase}
          revision={revision} model={model} models={models} profile={profile} changeModel={changeModel} applyFormula={applyFormula} prepare={prepare}
          slitData={slitData?.model === model ? slitData : null} runSlits={runSlits}
          sampleScreen={!isRecording && !empty ? () => {
            const x = slitScreen(coord, model);
            if (x != null) openLab('detector', { axis: model.params.axis, cell: Math.round((x - coord[0]) / dx) });
          } : null}
          selectModel={id => {
            if (model.hardWall && id !== model.id) changeModel(defaultModel(model.id));
            setPotential(id);
            setPhysicsError('');
          }}
          mass={mass} setMass={setMass} order={effectiveOrder} setOrder={setOrder}
          absorbing={absorbing} setAbsorbing={setAbsorbing}
          widths={widths} setWidths={setWidths} phase={phase} setPhase={setPhase}
          playback={{ rate, setRate, remember, setRemember, timeline, seek }}
          trends={trends} clip={clip} setClip={setClip}
          measurements={measurements} setInspecting={open => {
            setInspecting(open);
            if (!open) setTrends([]);
          }}
        />
      </main>
    </div>
  );
}
