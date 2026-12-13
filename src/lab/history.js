// Worker messages contain structured clones. Compare the wall parameters,
// not object identities, before carrying the calibrated stop time forward.
export function resumeMetadata(snapshot, patch) {
  const { initialPeak, remaining, model, time, dt } = snapshot;
  if (snapshot.wave !== 'beam') return { initialPeak };
  const next = patch.model ?? model;
  const sameWall = model.id === 'doubleSlit' && next.id === model.id &&
    !!model.hardWall === !!next.hardWall &&
    model.centre.every((v, i) => v === next.centre[i]) &&
    Object.entries(model.params).every(([k, v]) => v === next.params[k]);
  const beamChanged = snapshot.beamChanged || !sameWall;
  const steps = (patch.time - time) / dt;
  const keepStop = !beamChanged && remaining > 0 && steps >= 0 && Math.abs(steps - Math.round(steps)) < 1e-7 &&
    ['N', 'L', 'mass', 'dtScale', 'absorbing', 'absorbFrac', 'absorbStrength']
      .every(key => patch[key] === undefined || patch[key] === snapshot[key]);
  return { initialPeak, beamChanged, remaining: keepStop ? Math.max(0, remaining - Math.round(steps)) : 0 };
}

// Store the actual complex field. Reversing an absorbing evolution would
// amplify numerical noise and cannot recover probability that has escaped.
export function createHistory(bytes = 48 * 1024 ** 2) {
  let frames = [], cursor = -1, owner, lastCapture;
  const view = () => ({
    cursor, times: frames.map(frame => frame.time),
  });
  function clear() {
    frames = [];
    owner = undefined;
    cursor = -1;
    return view();
  }
  function capture(key, real, imaginary, time, remaining, force = true, now = performance.now()) {
    if (owner !== key) clear();
    if (!force && frames.length && now - lastCapture < 140) return null;
    if (frames[cursor]?.time === time) return null;
    lastCapture = now;
    owner = key;
    const limit = Math.max(1, Math.min(120, Math.floor(bytes / (real.byteLength + imaginary.byteLength))));
    frames.length = cursor + 1;
    const frame = frames.length >= limit ? frames.shift() :
      { real: new Float64Array(real.length), imaginary: new Float64Array(imaginary.length) };
    frame.real.set(real);
    frame.imaginary.set(imaginary);
    frame.time = time;
    frame.remaining = remaining;
    frames.push(frame);
    cursor = frames.length - 1;
    return view();
  }
  function restore(index, key, real, imaginary) {
    if (key !== owner || !frames[index]) return null;
    cursor = index;
    const frame = frames[index];
    real.set(frame.real);
    imaginary.set(frame.imaginary);
    return { ...view(), time: frame.time, remaining: frame.remaining };
  }
  return { capture, restore, clear };
}

// Limit backlog after dropped frames or a hidden tab. Never stretch the
// integrator's time step to keep up with wall time.
export function createPacer(rate, dt) {
  let previous, credit = 0;
  return now => {
    if (!rate) return 0;
    if (previous != null) credit += Math.min(100, Math.max(0, now - previous)) * rate / (1000 * dt);
    previous = now;
    const steps = Math.min(6, Math.floor(credit));
    credit %= 1;
    return steps;
  };
}
