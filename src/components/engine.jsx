// main quantum wave engine component
// orchestrates physics simulation, rendering, and user interface

import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import Controls from './controls.jsx';
import { runFFTSelfTests } from '../physics/fft.js';
import { 
  presetFree, 
  presetPlaneBarrier, 
  presetBoxWell, 
  presetSphere, 
  presetHarmonic 
} from '../physics/potentials.js';
import {
  createCoordinateArray,
  createKSpaceArrays,
  buildKineticExponentials,
  buildPotentialExponentials,
  createAbsorbingBoundary,
  timeStep,
  addPacket3D,
  renormalize,
  calculateNorm,
} from '../physics/quantum.js';
import {
  initialiseThreeJS,
  createQuantumPointCloud,
  createBoundingBox,
  updatePointCloud,
  handleResize,
  renderScene,
  disposeThreeJS
} from '../rendering/visualisation.js';
import { captureScreenshot, startRecording } from '../rendering/capture.js';
import { setPhaseColouring } from '../rendering/shaders.js';
import ProfilerHUD from '../profiler/ProfilerHUD.jsx';
import { useProfilerEnabled } from '../profiler/store.js';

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

  // absorbing boundaries
  const [absorbFrac, setAbsorbFrac] = useState(0.15);
  const [absorbStrength, setAbsorbStrength] = useState(3);

  // wave packet parameters
  const [sigma, setSigma] = useState(0.6);
  const [k0x, setK0x] = useState(kDefault);
  const [k0y, setK0y] = useState(0);
  const [k0z, setK0z] = useState(0);
  const [amp, setAmp] = useState(1);
  const [x0, setX0] = useState(-L / 4);
  const [y0, setY0] = useState(0);
  const [z0, setZ0] = useState(0);

  // visualisation
  const [densityScale, setDensityScale] = useState(1.2);
  const [showPhase, setShowPhase] = useState(true);
  const [running, setRunning] = useState(true);
  const [isRecording, setIsRecording] = useState(false);
  const [isCapturingShot, setIsCapturingShot] = useState(false);
  const [recordElapsedSec, setRecordElapsedSec] = useState(0);
  const profilerEnabled = useProfilerEnabled();

  // refs for dom and three.js
  const mountRef = useRef(null);
  const threeRef = useRef({});
  const maxDRef = useRef(1e-9);
  const recorderRef = useRef(null);
  const recordTimerRef = useRef(null);

  const [hidden, setHidden] = useState(() => !!globalThis.document?.hidden);
  const [fps, setFps] = useState(0);
  const fpsEMARef = useRef(0);
  const lastTimeRef = useRef(0);
  const lastUiUpdateRef = useRef(0);

  function toggleRunning() {
    setFps(0);
    setRunning(r => !r);
  }

  const recTimeLabel = useMemo(() => {
    const s = recordElapsedSec;
    const mm = String(Math.floor(s / 60)).padStart(2, '0');
    const ss = String(s % 60).padStart(2, '0');
    return `${mm}:${ss}`;
  }, [recordElapsedSec]);

  const getCaptureSize = useCallback((baseWidth) => {
    const el = mountRef.current;
    if (!el) return { width: baseWidth, height: Math.round(baseWidth * 9 / 16) };
    const w = el.clientWidth || 1;
    const h = el.clientHeight || 480;
    const aspect = h / Math.max(1, w);
    return { width: baseWidth, height: Math.round(baseWidth * aspect) };
  }, []);

  // physics arrays
  const size = useMemo(() => N * N * N, [N]);
  const psiReRef = useRef(new Float32Array(size));
  const psiImRef = useRef(new Float32Array(size));
  const potentialRef = useRef(new Float32Array(size));
  const expKRef = useRef(new Float32Array(2 * size));
  const expVhRef = useRef(new Float32Array(2 * size));
  const capS2Ref = useRef(new Float32Array(size));
  const capActiveRef = useRef(false);
  const normFrameCounterRef = useRef(0);
  const normCheckEveryRef = useRef(60);
  const normThresholdRef = useRef(1e-4);
  const autoRenormRef = useRef(true);

  // scratch arrays for computations
  const gXRef = useRef(new Float32Array(N));
  const gYRef = useRef(new Float32Array(N));
  const gZRef = useRef(new Float32Array(N));
  const pXRef = useRef(new Float32Array(N));
  const pYRef = useRef(new Float32Array(N));
  const pZRef = useRef(new Float32Array(N));
  const scratchReRef = useRef(new Float32Array(N));
  const scratchImRef = useRef(new Float32Array(N));

  // coordinate and k-space arrays
  const coord = useMemo(() => createCoordinateArray(N, L), [N, L]);
  const kArrays = useMemo(() => createKSpaceArrays(N, L), [N, L]);

  const updateVisualisation = useCallback(() => {
    const { ampAttr, phaseAttr } = threeRef.current;
    if (ampAttr && phaseAttr) {
      updatePointCloud(
        psiReRef.current,
        psiImRef.current,
        ampAttr,
        phaseAttr,
        maxDRef,
        densityScale,
        showPhase
      );
    }
  }, [densityScale, showPhase]);

  const rebuildPotentialExponentials = useCallback(() => {
    buildPotentialExponentials(
      expVhRef.current,
      potentialRef.current,
      capS2Ref.current,
      dt,
      absorbStrength
    );
  }, [dt, absorbStrength]);

  const initialiseVisualisation = useCallback(() => {
    disposeThreeJS(threeRef.current);

    const threeObjects = initialiseThreeJS(mountRef.current, L);
    const pointCloudObjects = createQuantumPointCloud(
      coord, N, threeObjects.maxPointSize, true
    );
    const boxHelper = createBoundingBox(L);

    threeObjects.scene.add(pointCloudObjects.points);
    threeObjects.scene.add(boxHelper);

    threeRef.current = {
      ...threeObjects,
      ...pointCloudObjects,
      boxHelper
    };

    handleResize(
      threeObjects.renderer,
      threeObjects.camera,
      mountRef.current,
      pointCloudObjects.points
    );
  }, [L, coord, N]);

  // update potential exponentials
  useEffect(() => {
    rebuildPotentialExponentials();
  }, [dt, absorbStrength, rebuildPotentialExponentials]);

  // initialise arrays when n or l changes
  useEffect(() => {
    const newSize = N * N * N;
    psiReRef.current = new Float32Array(newSize);
    psiImRef.current = new Float32Array(newSize);
    potentialRef.current = new Float32Array(newSize);
    expKRef.current = new Float32Array(2 * newSize);
    expVhRef.current = new Float32Array(2 * newSize);

    gXRef.current = new Float32Array(N);
    gYRef.current = new Float32Array(N);
    gZRef.current = new Float32Array(N);
    pXRef.current = new Float32Array(N);
    pYRef.current = new Float32Array(N);
    pZRef.current = new Float32Array(N);
    scratchReRef.current = new Float32Array(N);
    scratchImRef.current = new Float32Array(N);

    potentialRef.current.fill(0);
    psiReRef.current.fill(0);
    psiImRef.current.fill(0);
    maxDRef.current = 1e-9;

    initialiseVisualisation();
  }, [N, L, initialiseVisualisation]);

  // Apply the new slider bounds in the same render as the grid change.
  function changeGrid(nextN, nextL) {
    const next = waveNumberLimits(nextL / nextN);
    const clampPosition = (v) => Math.max(-nextL / 2, Math.min(nextL / 2, v));
    const clampK = (v) => Math.max(-next.kMax, Math.min(next.kMax, v));
    setN(nextN);
    setL(nextL);
    setX0(clampPosition);
    setY0(clampPosition);
    setZ0(clampPosition);
    setK0x(v => Math.abs(v - kDefault) < 1e-6 ? next.kDefault : clampK(v));
    setK0y(clampK);
    setK0z(clampK);
  }

  const absorbStrengthRef = useRef(absorbStrength);
  useEffect(() => {
    absorbStrengthRef.current = absorbStrength;
  }, [absorbStrength]);

  // update absorbing boundaries
  useEffect(() => {
    capS2Ref.current = createAbsorbingBoundary(N, absorbFrac);
    let hasCap = false;
    const cap = capS2Ref.current;
    for (let i = 0; i < cap.length; i++) {
      if (cap[i] > 0) { hasCap = true; break; }
    }
    capActiveRef.current = hasCap;
    rebuildPotentialExponentials();
  }, [N, absorbFrac, rebuildPotentialExponentials]);

  // update kinetic exponentials
  useEffect(() => {
    buildKineticExponentials(expKRef.current, kArrays, N, dt);
  }, [N, L, dt, kArrays]);

  const renderOnce = useCallback(() => {
    const { renderer, scene, camera, controls } = threeRef.current;
    renderScene(renderer, scene, camera, controls);
  }, []);

  const renderDirect = useCallback(() => {
    const { renderer, scene, camera } = threeRef.current;
    if (renderer && scene && camera) {
      renderer.render(scene, camera);
    }
  }, []);

  // A grid change creates a new material, so apply the current phase setting again.
  useEffect(() => {
    setPhaseColouring(threeRef.current.material, showPhase);
    updateVisualisation();
    renderOnce();
  }, [N, L, showPhase, updateVisualisation, renderOnce]);

  // handle window resize
  useEffect(() => {
    const onWindowResize = () => {
      const { renderer, camera, points } = threeRef.current;
      handleResize(renderer, camera, mountRef.current, points);
      renderOnce();
    };

    globalThis.window?.addEventListener('resize', onWindowResize);

    return () => {
      globalThis.window?.removeEventListener('resize', onWindowResize);
      disposeThreeJS(threeRef.current);
    };
  }, [renderOnce]);


  useEffect(() => {
    if (isRecording) {
      const id = setInterval(() => setRecordElapsedSec((v) => v + 1), 1000);
      recordTimerRef.current = id;
      return () => {
        clearInterval(id);
        recordTimerRef.current = null;
      };
    }
    return undefined;
  }, [isRecording]);

  // animation loop
  useEffect(() => {
    let raf = 0;

    const updateFps = (t) => {
      if (lastTimeRef.current) {
        const dtMs = Math.max(0.1, t - lastTimeRef.current);
        const instFps = 1000 / dtMs;
        const alpha = 0.15;
        const ema = fpsEMARef.current ? (fpsEMARef.current + alpha * (instFps - fpsEMARef.current)) : instFps;
        fpsEMARef.current = ema;
        const lu = lastUiUpdateRef.current || 0;
        if (!lu || (t - lu) >= 250) {
          setFps(ema);
          lastUiUpdateRef.current = t;
        }
      }
      lastTimeRef.current = t;
    };

    const stepPhysics = () => {
      for (let s = 0; s < stepsPerFrame; s++) {
        timeStep(
          psiReRef.current,
          psiImRef.current,
          expVhRef.current,
          expKRef.current,
          N,
          scratchReRef.current,
          scratchImRef.current
        );
      }
    };

    const recordFrameIfNeeded = () => {
      const { scene, camera } = threeRef.current;
      if (recorderRef.current && scene && camera) {
        recorderRef.current.renderFrame(scene, camera);
      }
    };

    const tick = (now) => {
      if (typeof document !== 'undefined' && document.hidden) {
        raf = 0;
        return;
      }

      const t = Number.isFinite(now) ? now : (globalThis.performance?.now?.() ?? Date.now());

      if (running) {
        updateFps(t);
        const { controls } = threeRef.current;
        controls?.update();
        stepPhysics();

        normFrameCounterRef.current = (normFrameCounterRef.current + 1) % Math.max(1, normCheckEveryRef.current);
        if (normFrameCounterRef.current === 0) {
          const isCapActive = (absorbStrengthRef.current > 0) && capActiveRef.current;
          if (autoRenormRef.current && !isCapActive) {
            const cellVol = dx * dx * dx;
            const norm = calculateNorm(psiReRef.current, psiImRef.current, cellVol);
            const relErr = Math.abs(norm - 1);
            if (relErr > normThresholdRef.current) {
              renormalize(psiReRef.current, psiImRef.current, cellVol);
            }
          }
        }

        updateVisualisation();
        renderOnce();
        recordFrameIfNeeded();
        raf = requestAnimationFrame(tick);
      }
    };

    const onControlsChange = () => {
      if (!running) renderDirect();
      {
        const { scene, camera } = threeRef.current;
        if (recorderRef.current && scene && camera) {
          recorderRef.current.renderFrame(scene, camera);
        }
      }
    };

    const { controls } = threeRef.current;
    controls?.addEventListener?.('change', onControlsChange);

    const onVis = () => {
      if (typeof document !== 'undefined') {
        setHidden(document.hidden);
        if (document.hidden) {
          setFps(0);
          lastTimeRef.current = 0;
        } else if (running && !raf) {
          lastTimeRef.current = 0;
          raf = requestAnimationFrame(tick);
        }
      }
    };

    if (typeof document !== 'undefined') {
      document.addEventListener('visibilitychange', onVis);
    }

    if (running) {
      lastTimeRef.current = 0;
      raf = requestAnimationFrame(tick);
    } else {
      renderOnce();
    }

    return () => {
      cancelAnimationFrame(raf);
      controls?.removeEventListener?.('change', onControlsChange);
      if (typeof document !== 'undefined') {
        document.removeEventListener('visibilitychange', onVis);
      }
    };
  }, [running, stepsPerFrame, dt, densityScale, showPhase, N, dx, updateVisualisation, renderOnce, renderDirect]);

  // potential preset functions
  function handlePresetFree() {
    presetFree(potentialRef.current);
    rebuildPotentialExponentials();
  }

  function handlePresetPlaneBarrier() {
    presetPlaneBarrier(potentialRef.current, coord, N);
    rebuildPotentialExponentials();
  }

  function handlePresetBoxWell() {
    presetBoxWell(potentialRef.current, coord, N, L);
    rebuildPotentialExponentials();
  }

  function handlePresetSphere() {
    presetSphere(potentialRef.current, coord, N, L);
    rebuildPotentialExponentials();
  }

  function handlePresetHarmonic() {
    presetHarmonic(potentialRef.current, coord, N);
    rebuildPotentialExponentials();
  }

  function handleAddPacket() {
    const clampK = (v) => Math.max(-kMax, Math.min(kMax, v));
    const kkx = clampK(k0x);
    const kky = clampK(k0y);
    const kkz = clampK(k0z);
    addPacket3D(
      psiReRef.current,
      psiImRef.current,
      coord,
      N,
      x0, y0, z0,
      sigma, sigma, sigma,
      kkx, kky, kkz,
      amp,
      gXRef.current,
      gYRef.current,
      gZRef.current,
      pXRef.current,
      pYRef.current,
      pZRef.current
    );
    const cellVol = dx * dx * dx;
    renormalize(psiReRef.current, psiImRef.current, cellVol);
    updateVisualisation();
    renderOnce();
  }

  function handleResetPsi() {
    psiReRef.current.fill(0);
    psiImRef.current.fill(0);
    maxDRef.current = 1e-9;
    updateVisualisation();
    renderOnce();
  }

  async function handleScreenshot() {
    const { scene, camera, points, renderer } = threeRef.current;
    if (!scene || !camera) return;
    const { width, height } = getCaptureSize(3840);
    const ts = new Date();
    const pad = (n) => String(n).padStart(2, '0');
    const filename = `quantum_screenshot_${ts.getFullYear()}${pad(ts.getMonth() + 1)}${pad(ts.getDate())}_${pad(ts.getHours())}${pad(ts.getMinutes())}${pad(ts.getSeconds())}.png`;
    try {
      setIsCapturingShot(true);
      await captureScreenshot({ scene, camera, points, renderer, width, height, dpr: 1, ssaa: 2, filename });
    } catch (e) {
      console.error(e);
    } finally {
      setIsCapturingShot(false);
    }
  }

  function handleStartRecording() {
    if (recorderRef.current) return;
    const { scene, camera, points } = threeRef.current;
    if (!scene || !camera) return;
    const { width, height } = getCaptureSize(1920);
    try {
      const session = startRecording({ scene, camera, points, width, height, dpr: 1, fps: 60, ssaa: 2, videoBitsPerSecond: 35000000 });
      recorderRef.current = session;
      setRecordElapsedSec(0);
      setIsRecording(true);
    } catch (e) {
      console.error(e);
      recorderRef.current = null;
      setIsRecording(false);
    }
  }

  async function handleStopRecording() {
    const session = recorderRef.current;
    if (!session) return;
    try {
      const blob = await session.stop();
      recorderRef.current = null;
      setIsRecording(false);
      if (typeof document !== 'undefined') {
        const ts = new Date();
        const pad = (n) => String(n).padStart(2, '0');
        const filename = `quantum_recording_${ts.getFullYear()}${pad(ts.getMonth() + 1)}${pad(ts.getDate())}_${pad(ts.getHours())}${pad(ts.getMinutes())}${pad(ts.getSeconds())}.webm`;
        const url = URL.createObjectURL(blob);
        const a = document.createElement('a');
        a.href = url;
        a.download = filename;
        document.body.appendChild(a);
        a.click();
        setTimeout(() => {
          URL.revokeObjectURL(url);
          a.remove();
        }, 0);
      }
    } catch (e) {
      console.error(e);
      recorderRef.current = null;
      setIsRecording(false);
    }
  }

  // run self-tests on mount
  useEffect(() => {
    // avoid running FFT self-tests during unit/component test runs
    if (import.meta?.env?.MODE !== 'test' && import.meta?.env?.DEV) {
      runFFTSelfTests();
    }
  }, []);

  const isRunningHud = running && !hidden;
  const fpsLabel = hidden ? 'idle' : running ? `fps ${fps.toFixed(1)}` : 'paused';
  const barPct = isRunningHud ? Math.min(100, Math.max(0, (fps / 60) * 100)) : 0;
  let barVar = '--error';
  if (isRunningHud) {
    if (fps >= 55) barVar = '--success';
    else if (fps >= 30) barVar = '--warning';
  }

  return (
    <div className="w-full max-w-6xl mx-auto p-4 md:p-6">
      <h1 className="text-2xl md:text-3xl font-semibold text-white tracking-tight mb-2">
        interactive quantum wave simulator: 3d (split-step fft)
      </h1>
      <p className="text-slate-300 mb-4">
        add a 3d gaussian packet, choose a potential, and orbit the volume. points encode |ψ| by size and arg(ψ) by hue.
      </p>

      <div className="grid lg:grid-cols-3 gap-4 md:gap-6">
        <div className="lg:col-span-2 card p-4">
          <div className="relative w-full" style={{ height: "min(60vh, 600px)" }}>
            <div 
              ref={mountRef} 
              className="absolute inset-0 w-full h-full" 
            />
            {!profilerEnabled && (
              <div className="absolute left-2 top-2 z-10 pointer-events-none select-none">
                <div className="px-2 py-1 rounded-md border text-xs font-medium" style={{ background: "rgba(0,0,0,0.4)", borderColor: "rgba(255,255,255,0.1)" }}>
                  <span className="text-slate-100">{fpsLabel}</span>
                  <div className="mt-1 h-1 w-24 bg-slate-500/30 rounded">
                    <div 
                      className="h-1 rounded" 
                      style={{ 
                        width: `${barPct}%`,
                        background: `var(${barVar})`
                      }}
                    />
                  </div>
                </div>
              </div>
            )}
            <ProfilerHUD />
          </div>
          <div className="flex gap-2 mt-3 flex-wrap">
            <button 
              className={`btn ${running ? 'btn--primary' : 'btn--secondary'}`} 
              onClick={toggleRunning}
            >
              {running ? "pause" : "run"}
            </button>
            <button 
              className="btn btn--secondary" 
              onClick={handleResetPsi}
            >
              reset ψ
            </button>
            <button 
              className="btn btn--primary" 
              onClick={handleAddPacket}
            >
              add packet
            </button>
            <button 
              className="btn btn--ghost" 
              onClick={handlePresetFree}
            >
              free
            </button>
            <button 
              className="btn btn--ghost" 
              onClick={handlePresetPlaneBarrier}
            >
              plane barrier
            </button>
            <button 
              className="btn btn--ghost" 
              onClick={handlePresetBoxWell}
            >
              box well
            </button>
            <button 
              className="btn btn--ghost" 
              onClick={handlePresetSphere}
            >
              spherical well
            </button>
            <button 
              className="btn btn--ghost" 
              onClick={handlePresetHarmonic}
            >
              harmonic
            </button>
            <button 
              className="btn btn--secondary" 
              onClick={handleScreenshot}
              disabled={isCapturingShot}
            >
              {isCapturingShot ? "saving..." : "screenshot"}
            </button>
            <button 
              className="btn btn--primary" 
              onClick={handleStartRecording}
              disabled={isRecording}
            >
              {isRecording ? "recording..." : "start recording"}
            </button>
            <button 
              className="btn btn--secondary" 
              onClick={handleStopRecording}
              disabled={!isRecording}
            >
              stop recording
            </button>
            {isRecording && (
              <div className="flex items-center gap-2 ml-auto">
                <span className="w-2 h-2 bg-red-500 rounded-full inline-block" />
                <span className="text-red-500 font-medium">REC {recTimeLabel}</span>
              </div>
            )}
          </div>
        </div>

        <Controls
          N={N} setN={n => changeGrid(n, L)}
          L={L} setL={l => changeGrid(N, l)}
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
          densityScale={densityScale} setDensityScale={setDensityScale}
          showPhase={showPhase} setShowPhase={setShowPhase}
          running={running} onToggleRunning={toggleRunning}
          onAddPacket={handleAddPacket}
          onResetPsi={handleResetPsi}
          onPresetFree={handlePresetFree}
          onPresetPlaneBarrier={handlePresetPlaneBarrier}
          onPresetBoxWell={handlePresetBoxWell}
          onPresetSphere={handlePresetSphere}
          onPresetHarmonic={handlePresetHarmonic}
        />
      </div>

      <div className="card p-3 md:p-4 text-slate-400 text-xs mt-4 leading-relaxed space-y-2">
        <p>
          tips: keep n=32 for smooth interactivity. use smaller <code>dt</code> for accuracy. the fft implies periodic boundaries. the cap mitigates wrap-around by damping outgoing flux. harmonic and spherical wells are good sanity checks (bound states, breathing modes).
        </p>
        <details className="mt-2">
          <summary className="cursor-pointer text-slate-300 hover:text-white font-medium">help: controls explained</summary>
          <div className="mt-2 text-slate-400 prose prose-sm prose-invert max-w-none">
            <p>mouse/touch navigation: left-drag orbits, wheel/trackpad zooms, right-drag pans. this only moves the camera, not the physics.</p>
            <p>points encode probability density and phase: size ∝ |ψ|, colour hue maps phase arg(ψ) from -π to π around the colour wheel.</p>
            <p><strong>grid n (32/64):</strong> samples along x, y, z (n³ total). larger n resolves finer structure but needs more memory/compute.</p>
            <p><strong>domain l:</strong> physical side length of the cube. spatial step is dx = l/n. increasing l makes the same packet look smaller.</p>
            <p><strong>dt scale:</strong> sets time step via dt = dtScale × dx². smaller dt reduces splitting error.</p>
            <p><strong>steps per frame:</strong> how many physics steps between renders.</p>
            <p><strong>periodic boundaries:</strong> the fft method is periodic. waves exiting one face re-enter at the opposite face unless absorbed (see cap).</p>
            <p><strong>σ (sigma):</strong> spatial width of gaussian packet. smaller σ spreads faster (fourier uncertainty trade-off).</p>
            <p><strong>centre x/y/z:</strong> where you drop the packet inside the box (clamped to ±l/2).</p>
            <p><strong>k0x/y/z:</strong> wave-vector components. set the direction and speed the blob travels.</p>
            <p><strong>amplitude:</strong> linear scale of the packet you add.</p>
            <p><strong>cap width:</strong> thickness of the absorbing sponge near the box faces. reduces wrap-around reflections.</p>
            <p><strong>cap strength:</strong> how strongly the cap damps outgoing flux each step. too high can nibble the interior.</p>
            <p><strong>potentials:</strong> free (v=0 everywhere), plane barrier (step on +x side), box well (cubic trap), spherical well (round trap), harmonic (spring to centre).</p>
            <p><strong>density scale:</strong> multiplies point size after auto-normalisation.</p>
            <p><strong>phase hue:</strong> toggles colour-by-phase.</p>
            <p><strong>profiler HUD:</strong> small overlay with frame-time histogram and FPS (min/avg/max). shows dropped frames for the recent window and total since enable. toggle in Controls or press <kbd>P</kbd>. state persists across reloads. disabled by default in production unless explicitly enabled.</p>
          </div>
        </details>
      </div>
    </div>
  );
}
