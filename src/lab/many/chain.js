// The 210-state cap applies to the entire fixed-number sector. There is
// no local occupation cutoff. Basis order matches the Rust enumeration.
export const limit = 210;
export const defaults = {
  sites: 4, particles: 3, hopping: 1, interaction: 2, adjacent: 0, tilt: 0,
  duration: 6, initial: 0, initialU: 0,
};

export function dimension(sites, particles) {
  if (!Number.isInteger(sites) || sites < 2 || sites > 8 ||
      !Number.isInteger(particles) || particles < 1 || particles > 8) return 0;
  let d = 1;
  for (let i=1; i<sites; i++) d = d*(particles+i)/i;
  return d <= limit ? d : 0;
}

export function basisLabels(sites, particles) {
  const basis = [];
  if (!dimension(sites,particles)) return basis;
  function visit(prefix, left) {
    if (prefix.length === sites-1) basis.push([...prefix,left]);
    else for (let n=left; n>=0; n--) visit([...prefix,n],left-n);
  }
  visit([], particles);
  return basis;
}

const errors = {
  1:'check the particle count, configuration, couplings and duration.',
  2:'the eigensystem or conservation checks did not pass. reduce the system size.',
  3:'the initial ground state is degenerate or unresolved. choose a configuration or increase hopping.',
};

export function solveChain(wasm, settings) {
  const { sites, particles, hopping, interaction, adjacent, tilt, duration, initial, initialU } = settings;
  const d = dimension(sites, particles);
  if (!d || !Number.isInteger(initial) || initial < 0 || (initial >= d && initial !== limit) ||
      ![hopping, interaction, adjacent, tilt, duration, initialU].every(Number.isFinite)) throw new Error(errors[1]);
  const count = wasm.many_count(sites,particles);
  if (!count) throw new Error(errors[1]);
  const output = wasm.alloc(count);
  if (!output) throw new Error('unable to reserve memory for this chain.');
  try {
    const code = wasm.many(sites,particles,hopping,interaction,adjacent,tilt,duration,initial,initialU,output,count);
    if (code) throw new Error(errors[code] || 'invalid solver buffer.');
    const data = new Float64Array(wasm.memory.buffer,output,count);
    const [states, intervals, maxResidual, orthogonality, normDrift, energyDrift, numberDrift,
      initialEnergy, energySpread, prepGap, prepResidual, scale, defectRate, reconstruction] = data;
    if (states !== d || intervals < 1 || intervals > 512) throw new Error('incompatible chain solver.');
    let pos = 14;
    const take = n => {
      const values = Array.from(data.subarray(pos,pos+n));
      pos += n;
      return values;
    };
    const energies = take(d), residuals = take(d);
    const basis = Array.from({length:d}, () => take(sites));
    const frames = Array.from({ length:intervals+1 }, () => {
      const [time,norm,energy,fidelity,pairs] = take(5);
      return { time,norm,energy,fidelity,pairs, mean:take(sites),
        covariance:Array.from({length:sites}, () => take(sites)), real:take(d), imaginary:take(d) };
    });
    const phasePerSample = (energies[d-1]-energies[0])*duration/intervals;
    return {
      format:'qm3d-bose-hubbard', version:1, method:'full symmetric Jacobi eigensystem, spectral evolution',
      precision:'float64', boundary:'open', units:'hbar=1', settings,
      preparation: initial === limit ? { kind:'ground', interaction:initialU, gap:prepGap, residual:prepResidual }
        : { kind:'fock', occupation:basis[initial] },
      stats:{ states, intervals, maxResidual, orthogonality, normDrift, energyDrift, numberDrift,
        initialEnergy, energySpread, phasePerSample, scale, defectRate, reconstruction,
        stateErrorEstimate: reconstruction + duration*defectRate },
      energies, residuals, basis, frames,
    };
  } finally {
    wasm.release(output,count);
  }
}

export function exportChain(result) {
  const url = URL.createObjectURL(new Blob([JSON.stringify(result)], {type:'application/json'}));
  const link = document.createElement('a');
  link.href = url;
  link.download = 'qm3d-bose-hubbard.json';
  link.click();
  setTimeout(() => URL.revokeObjectURL(url),30000);
}
