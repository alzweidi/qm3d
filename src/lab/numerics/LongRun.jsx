const fmt = x => Number(x.toPrecision(6)).toString();
const error = x => x == null ? '—' : x === 0 ? '0' : x.toExponential(3);
const referenceNames = {fourier:'fourier reference',sine:'sine reference',chebyshev:'chebyshev'};
const labels = {split:'Δt',fine:'Δt/2',reference:'reference'};

function History({ result }) {
  const {records,reference,dynamic,continuumEnergy} = result;
  const series = [
    ['gap','Δt ↔ Δt/2','var(--accent)'],
    reference ? ['fineError','Δt/2 ↔ reference','#89baff'] :
      dynamic ? ['uneven','Δt/2 ↔ unequal','#89baff'] : ['aligned','phase aligned','#89baff'],
  ];
  if (continuumEnergy != null) series.push(['continuumGap','output ↔ exact phase','#f2b584']);
  const logs = series.flatMap(([key]) => records.map(row=>Math.log10(Math.max(1e-16,row[key]))));
  const lo = Math.floor(Math.min(...logs)), hi = Math.max(lo+2,Math.ceil(Math.max(...logs)));
  const x = i => 4 + 492*i/(records.length-1);
  const y = v => 5 + (hi-Math.log10(Math.max(1e-16,v)))*140/(hi-lo);
  return <div className="lab-plot num-plot num-history">
    <div className="num-row"><strong>relative wave difference</strong><span>16 checks · log scale</span></div>
    <div className="num-chart">
      <div><span>1e{hi}</span><span>1e{lo}</span></div>
      <svg viewBox="0 0 500 150" preserveAspectRatio="none" role="img" aria-label="wave differences over the run">
        {[5,40,75,110,145].map(h => <path key={h} d={`M0,${h}H500`} stroke="#292c30" />)}
        {series.map(([key,,colour]) =>
          <polyline key={key} stroke={colour} fill="none" strokeWidth="1.8" vectorEffect="non-scaling-stroke"
            points={records.map((row,i) => `${x(i)},${y(row[key])}`).join(' ')} />)}
      </svg>
      <div className="num-row"><span>t = {fmt(records[0].time)}</span><span>t = {fmt(result.time)}</span></div>
    </div>
    <div className="num-row">{series.map(([key,label,colour]) => <span key={key} style={{color:colour}}>{label}</span>)}</div>
  </div>;
}

export function LongRun({ result, apply }) {
  const {real,imaginary,time,records,reference,diagnostics,selected,recovery} = result;
  const peak = key => Math.max(...records.map(row => row[key]));
  const blocked = result.depleted || result.unstable || result.probe?.invalid || result.suspect;
  const name = reference ? referenceNames[reference] : 'Δt/2';
  return <>
    <History result={result} />
    <div className="lab-stats">
      <span>integrator <strong>{result.splitBackend}</strong></span>
      <span>peak step gap <strong>{error(peak('gap'))}</strong></span>
      <span>phase aligned <strong>{error(peak('aligned'))}</strong></span>
      {recovery != null && <span>round trip <strong>{error(recovery)}</strong></span>}
      {reference && <span>peak Δt/2 error vs {name} <strong>{error(peak('fineError'))}</strong></span>}
    </div>
    {result.continuumEnergy != null && <p className="lab-note">the exact phase uses the unbounded oscillator energy {fmt(result.continuumEnergy)}. peak gap {error(peak('continuumGap'))} includes the finite box and spatial sampling.</p>}
    <div className="num-table">
      <table>
        <caption>checks on the {result.absorbing ? 'surviving' : 'full'} wave</caption>
        <thead><tr><th scope="col">path</th><th scope="col">final p</th>
          <th scope="col">{result.absorbing ? 'max p gain' : 'max |Δp| / p₀'}</th>
          <th scope="col">{result.dynamic || result.absorbing ? 'final E' : 'max |ΔE|'}</th></tr></thead>
        <tbody>{Object.entries(diagnostics).map(([id,d]) => <tr key={id} className={selected===id ? 'num-lime' : ''}>
          <th scope="row">{labels[id]}</th><td>{fmt(d.last.probability)}</td>
          <td>{error(d.probabilityDrift ?? d.probabilityGain)}</td>
          <td>{d.energyDrift == null && d.last.energy != null ? fmt(d.last.energy) : error(d.energyDrift)}</td>
        </tr>)}</tbody>
      </table>
    </div>
    {result.absorbing && <p className="lab-note">loss through the absorber is expected. each gain compares adjacent readings relative to initial probability. reverse evolution is disabled.</p>}
    {result.dynamic && <p className="lab-note">the drive can change energy. unequal steps sample different times to check for missed cycles.</p>}
    {recovery != null && <p className="lab-note">round trip measures the error after reversing the Δt path. even a large phase error can reverse cleanly. every check uses the same spatial grid.</p>}
    {result.probe?.suspect && <p role="alert" className="lab-warning">{result.probe.invalid ? 'invalid off-grid values' : 'strong variation between cells'} at t = {fmt(result.probe.sampleTime)}. review the formula and grid.</p>}
    {result.suspect && <p role="alert" className="lab-warning">unequal steps disagree with step halving. reduce Δt to resolve the drive.</p>}
    {result.depleted && <p role="alert" className="lab-warning">negligible probability remains. choose a shorter interval.</p>}
    {result.unstable && <p role="alert" className="lab-warning">probability or reverse recovery failed the 10⁻⁸ consistency check. reduce the duration or Δt.</p>}
    {peak('gap')>0.01 && <p className="lab-warning">the time paths differed by more than 1% of the starting wave norm. reduce Δt and repeat.</p>}
    {records.some(r => r[selected].highK>=0.01) && <p className="lab-warning">at least 1% of the output probability approached the grid momentum limit. check a finer grid.</p>}
    <details className="num-details">
      <summary>all checkpoints</summary>
      <div className="num-table">
        <table>
          <thead><tr><th scope="col">t</th><th scope="col">step gap</th><th scope="col">aligned</th>
            {reference && <th scope="col">Δt/2 ↔ ref</th>}
            {result.dynamic && <th scope="col">unequal</th>}
            {result.continuumEnergy != null && <th scope="col">exact phase gap</th>}</tr></thead>
          <tbody>{records.map(row => <tr key={row.step}><td>{fmt(row.time)}</td>
            <td>{error(row.gap)}</td><td>{error(row.aligned)}</td>
            {reference && <td>{error(row.fineError)}</td>}
            {result.dynamic && <td>{error(row.uneven)}</td>}
            {result.continuumEnergy != null && <td>{error(row.continuumGap)}</td>}</tr>)}</tbody>
        </table>
      </div>
    </details>
    <button className="lab-primary" disabled={!!blocked} onClick={() => apply({real,imaginary,time,continuation:true})}>use {name} wave</button>
    <p className="lab-note">the highlighted path becomes the paused wave at t = {fmt(time)}. playback resumes with the original Δt and integrator. peaks refer to sampled times only.</p>
  </>;
}
