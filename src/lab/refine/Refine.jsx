import { useEffect, useRef, useState } from 'react';
import { apertures, comparison, grids, report } from './model.js';
import './refine.css';

const pct = value => (100*value).toFixed(5)+'%';
const points = value => (100*value).toPrecision(4)+' pp';
const colours = ['#b0b5bf','#6bd5ff','#ffb579','#ca9dff','#dcfc70'];

function Profile({ rows }) {
  const peak = Math.max(0,...rows.flatMap(r=>r.screen));
  return <div className="lab-plot slit-study-profile">
    <div className="lab-stats">
      <span>screen · x = 3.625</span>
      {rows.map((r,i)=><span key={r.n} style={{color:colours[i]}}>━ {r.n}³</span>)}
    </div>
    <svg viewBox="0 0 660 246" role="img" aria-label="density along the screen, integrated parallel to the slits">
      {[0,1,2,3,4].map(i=><g key={i}>
        <path stroke="#25282c" d={`M${40+145*i} 22v184 M40 ${22+46*i}h580`} />
        <text x={40+145*i} y="229" textAnchor="middle">{4*i-8}</text>
      </g>)}
      {rows.map(({screen,n},i)=><polyline key={n} fill="none" stroke={colours[i]} strokeWidth="1.7"
        points={screen.map((v,j)=>[40+(j+0.5)*580/n,206-184*v/(peak||1)].join(',')).join(' ')} />)}
      <text x="40" y="14">{peak>0 ? peak.toPrecision(5) : rows.length ? 'zero density' : 'awaiting calculation'}</text>
      <text x="635" y="229">y</text>
    </svg>
    <p className="lab-note">instantaneous density integrated along z. each curve uses its own cell centres and the same vertical scale.</p>
  </div>;
}

function Value({label,children}) {
  return <td><span aria-hidden="true" className="slit-field-name">{label}</span>{children}</td>;
}

function download(settings,rows) {
  const url = URL.createObjectURL(new Blob([JSON.stringify(report(settings,rows),null,2)],{type:'application/json'}));
  const link = document.createElement('a');
  link.href = url;
  link.download = 'qm3d-hard-slits-'+settings.openings+'-'+settings.max+'.json';
  link.click();
  setTimeout(()=>URL.revokeObjectURL(url),30000);
}

export default function Refine({ snapshot }) {
  const model = snapshot.model;
  const [openings,setOpenings] = useState(model.id === 'doubleSlit' ? model.params?.openings ?? 'both' : 'both');
  const [max,setMax] = useState(128);
  const [verify,setVerify] = useState(true);
  const [rows,setRows] = useState([]);
  const [status,setStatus] = useState('');
  const [error,setError] = useState('');
  const workerRef = useRef(null);
  const settings = { openings,max,verify };
  const diff = comparison(rows);
  useEffect(()=>()=> {
    workerRef.current?.terminate();
    workerRef.current = null;
  },[]);
  function stop() {
    workerRef.current?.terminate();
    workerRef.current = null;
    setStatus('');
  }
  function reset() {
    stop();
    setRows([]);
    setError('');
  }
  function start() {
    reset();
    setStatus('starting');
    let job;
    try {
      job = new Worker(new URL('./refine.worker.js',import.meta.url),{type:'module'});
    } catch {
      setError('could not start a numerical worker in this browser.');
      stop();
      return;
    }
    workerRef.current = job;
    job.onmessage = ({data})=>{
      if (workerRef.current !== job) return;
      if (data.status) setStatus(data.status);
      if (data.row) setRows(previous=>[...previous,data.row]);
      if (data.error) setError(data.error);
      if (data.done || data.error) stop();
    };
    job.onerror = ()=>{
      if (workerRef.current !== job) return;
      setError('calculation interrupted. try a smaller grid.');
      stop();
    };
    try {
      job.postMessage(settings);
    } catch {
      stop();
      setError('could not send the settings to the slit worker. try again.');
    }
  }
  return <div className="lab-split slit-study">
    <section className="lab-column">
      <h3 className="lab-heading">hard slits · grid refinement</h3>
      <Profile rows={rows} />
      {rows.length > 0 && <div className="lab-plot notebook-table">
        <table aria-label="slit refinement results">
          <thead><tr><th>grid</th><th>steps</th><th>remaining</th><th>beyond</th><th>in wall</th>{verify && <th>shift on halving Δt</th>}</tr></thead>
          <tbody>{rows.map(r=><tr key={r.n}><th scope="row"><span className="slit-field-name" aria-hidden="true">grid</span>{r.n}³</th><Value label="steps">{r.steps}</Value>
            <Value label="remaining">{pct(r.probability)}</Value><Value label="beyond">{pct(r.beyond)}</Value><Value label="in wall">{pct(r.solid)}</Value>
            {r.coarse && <Value label="step shift">{points(Math.abs(r.beyond-r.coarse.beyond))}</Value>}</tr>)}</tbody>
        </table>
      </div>}
      {diff && <p className="lab-note">the last two grids differ by <strong>{points(diff.change)}</strong> in probability beyond the wall. pp means percentage points. this change includes time discretisation and gives no bound on the remaining error.</p>}
      {diff?.timeSensitive && <p className="lab-warning">time-step sensitivity exceeds the change between grids. reduce Δt before interpreting that difference.</p>}
      {error && <p role="alert">{error}</p>}
    </section>
    <aside className="lab-controls">
      <p className="lab-note">rebuild the standard incident beam at each resolution. the paused wave stays untouched. the solver separates motion along the slits exactly for this geometry.</p>
      <label className="lab-field">openings<select value={openings} onChange={e=>{reset();setOpenings(e.target.value);}}>
        {apertures.map(a=><option key={a}>{a}</option>)}
      </select></label>
      <label className="lab-field">finest grid<select value={max} onChange={e=>{reset();setMax(Number(e.target.value));}}>
        {grids.slice(1).map(n=><option value={n} key={n}>{n}³</option>)}
      </select></label>
      <label><input type="checkbox" checked={verify} onChange={e=>{reset();setVerify(e.target.checked);}} /> repeat with half steps</label>
      <p className="lab-note">Δt = Δx² / 8. {verify ? 'the table shows the finer run and the change in probability beyond the wall when halving Δt.' : 'time and space refine together. repeat with half steps to check time sensitivity.'}</p>
      {max>=256 && <p className="lab-warning">the largest grids can take several minutes. you can cancel or switch panels while they run.</p>}
      <button className="lab-primary" onClick={status ? reset : start}>{status ? 'cancel · '+status : 'run refinement'}</button>
      {!status && rows.at(-1)?.n === max && <button className="lab-action" onClick={()=>download(settings,rows)}>export slit report · json</button>}
      <hr />
      <p className="lab-note">t = 1.75 · L = 16 · m = 1. hard faces with a quartic absorber inside the box. beyond measures the probability at x ≥ 0.5 relative to the initial total. crossing back or entering the absorber changes this reading.</p>
      <p className="lab-note">rust / wasm · float64</p>
    </aside>
  </div>;
}
