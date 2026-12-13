import { lazy, Suspense, useEffect, useRef, useState } from 'react';
import { ArrowLeftIcon, FlaskIcon } from '@phosphor-icons/react';
import './lab.css';

const sections = {
  experiments: ['experiments', lazy(() => import('./experiments/Experiments.jsx'))],
  detector: ['detector', lazy(() => import('./detector/Detector.jsx'))],
  spectrum: ['spectrum', lazy(() => import('./spectrum/Spectrum.jsx'))],
  compare: ['compare', lazy(() => import('./compare/Compare.jsx'))],
  spin: ['spin & pairs', lazy(() => import('./spin/Spin.jsx'))],
  many: ['bosons', lazy(() => import('./many/Many.jsx'))],
  compute: ['compute', lazy(() => import('./compute/Compute.jsx'))],
  numerics: ['accuracy', lazy(() => import('./numerics/Numerics.jsx'))],
  refine: ['slit precision', lazy(() => import('./refine/Refine.jsx'))],
  notebook: ['notebook', lazy(() => import('./Notebook.jsx'))],
};

export default function Lab({ snapshot, close, apply, runSlits, initialTab = 'experiments', ...props }) {
  const dialogRef = useRef(null);
  const [tab, setTab] = useState(initialTab);
  const [visited, setVisited] = useState([initialTab]);
  const [detector, setDetector] = useState({ revision: 0, setup: null });
  const editedRef = useRef(false);
  useEffect(() => {
    const node = dialogRef.current;
    node.showModal();
    return () => node.close();
  }, []);
  function navigate(id, setup) {
    if (!Object.hasOwn(sections, id)) return;
    // A tab switch just reveals the last measurement. An explicit handoff
    // replaces the exposure only when the optics have actually changed.
    if (id === 'detector' && setup) {
      const changed = Object.keys(setup).some(key => detector.setup?.[key] !== setup[key]);
      if (changed || editedRef.current) {
        editedRef.current = false;
        setDetector({ revision: detector.revision + 1, setup });
      }
    }
    if (!visited.includes(id)) setVisited([...visited, id]);
    setTab(id);
    dialogRef.current.scrollTop = 0;
    dialogRef.current.querySelector('[data-panel="' + id + '"]').scrollIntoView({ block: 'nearest', inline: 'nearest' });
  }
  return (
    <dialog className="lab" ref={dialogRef} aria-labelledby="lab-title" onCancel={close}>
      <div className="lab-top">
        <h2 id="lab-title"><FlaskIcon size={24} />qm3d lab</h2>
        <span className="lab-origin">{snapshot.wave ?? 'empty'} · {snapshot.N}³ · t = {Number(snapshot.time.toPrecision(6))}</span>
        <button className="lab-action" onClick={close}><ArrowLeftIcon /> simulator</button>
      </div>
      <nav className="lab-nav" aria-label="lab">
        {Object.entries(sections).map(([id, [label]]) => <button key={id} data-panel={id}
          aria-current={tab === id ? 'page' : undefined} onClick={() => navigate(id)}>{label}</button>)}
      </nav>
      {visited.map(id => {
        const [label, Panel] = sections[id];
        const active = tab === id;
        const source = id === 'detector' ? {
          setup: detector.setup, onSetupChange: () => { editedRef.current = true; },
        } : {};
        return <div key={id} className={active ? 'lab-panel' : undefined} hidden={!active}>
          <Suspense fallback={<p className="lab-note">loading {label}…</p>}>
            <Panel key={id === 'detector' ? detector.revision : id} {...props} {...source}
              active={active} snapshot={snapshot} apply={apply} navigate={navigate} runSlits={runSlits} />
          </Suspense>
        </div>;
      })}
    </dialog>
  );
}
