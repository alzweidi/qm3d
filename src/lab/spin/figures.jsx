import { precess, splitBeam, fluxLoop, spinPair } from './models.js';

const { PI, cos, sin, hypot } = Math;
const green = 'var(--accent)', blue = '#90bbff', muted = 'var(--muted)';
export const fmt = (v, digits = 3) => Number(v.toFixed(digits)).toFixed(digits).replace('-', '−');
const percent = p => fmt(p * 100, 1) + '%';
const complex = ([real, imag]) => `${fmt(real)} ${imag < -0.0005 ? '−' : '+'} ${fmt(Math.abs(imag))}i`;

function Stats({ data }) {
  return (
    <dl className="spin-results">
      {Object.entries(data).map(([key, value]) =>
        <div key={key}><dt>{key}</dt><dd>{value}</dd></div>)}
    </dl>
  );
}

function Bars({ labels, values }) {
  return (
    <div className="spin-bars">
      {labels.map((name, i) => (
        <div key={name}>
          <div><span>{name}</span><span>{percent(values[i])}</span></div>
          <div className="spin-track"><div style={{ width: values[i] * 100 + '%' }} /></div>
        </div>
      ))}
    </div>
  );
}

function path(steps, point) {
  const coords = [];
  for (let i = 0; i <= steps; i++) {
    const [x, y] = point(i / steps);
    coords.push(x.toFixed(2) + ',' + y.toFixed(2));
  }
  return 'M' + coords.join('L');
}

// Orthogonal projection, camera 20° above the xy plane and 55° from +x.
function project([x, y, z], radius = 119) {
  const horizontal = x * cos(0.96) + y * sin(0.96);
  return [
    174 + radius * (y * cos(0.96) - x * sin(0.96)),
    158 - radius * (z * cos(0.35) - horizontal * sin(0.35)),
  ];
}

function circleAt(tilt, h) {
  const r = Math.sqrt(Math.max(0, 1 - h * h));
  return path(120, f => {
    const x = r * cos(2 * PI * f);
    return project([x * cos(tilt) + h * sin(tilt), r * sin(2 * PI * f), h * cos(tilt) - x * sin(tilt)]);
  });
}

const grid = [-0.8, -0.5, 0, 0.5, 0.8].map(h => circleAt(0, h)).join('') +
  [0, 1, 2, 3, 4, 5].map(n => path(100, f => {
    const x = cos(f * 2 * PI), angle = n * PI / 6;
    return project([x * cos(angle), x * sin(angle), sin(f * 2 * PI)]);
  })).join('');

const axes = { x: [1, 0, 0], y: [0, 1, 0], z: [0, 0, 1] };

export function Bloch(props) {
  const { tilt, omega } = props;
  const { vector, up, down, positive } = precess(props);
  const axis = [sin(tilt), 0, cos(tilt)];
  const [x, y] = project(vector);
  const [bx, by] = project(axis, 143);
  const [cx, cy] = project(axis, -143);
  const parallel = vector[0] * axis[0] + vector[2] * axis[2];
  return (
    <>
      <div className="lab-plot spin-composite">
        <svg viewBox="0 0 348 316" role="img" aria-label="bloch sphere showing the spin direction and its orbit">
          <defs>
            <radialGradient id="spin-light" cx=".36" cy=".24" r=".76">
              <stop stopColor="#374247" stopOpacity=".66" />
              <stop offset="1" stopColor="#17191c" stopOpacity=".25" />
            </radialGradient>
          </defs>
          <circle cx="174" cy="158" r="119" fill="url(#spin-light)" stroke="#ffffff38" />
          <path d={grid} fill="none" stroke="#ffffff19" strokeWidth=".8" />
          {Object.entries(axes).map(([name, unit]) => {
            const [tx, ty] = project(unit, 147);
            const [ex, ey] = project(unit, 130);
            return (
              <g key={name}>
                <path d={`M174 158 L${ex} ${ey}`} stroke="#a8aeb5" strokeDasharray="2 4" />
                <text x={tx} y={ty + 5} textAnchor="middle" fill="var(--soft)">{name}</text>
              </g>
            );
          })}
          <line x1={cx} y1={cy} x2={bx} y2={by} stroke={blue} strokeWidth="1.5" opacity=".8" />
          <circle cx={bx} cy={by} r="3.5" fill={blue} />
          {omega !== 0 && <path d={circleAt(tilt, parallel)} fill="none" stroke={green} opacity=".6" strokeDasharray="3 3" />}
          <line x1="174" y1="158" x2={x} y2={y} stroke={green} strokeWidth="2.6" />
          <circle cx="174" cy="158" r="3" fill="white" />
          <circle cx={x} cy={y} r="12" fill={green} opacity=".16" />
          <circle cx={x} cy={y} r="5.5" fill={green} />
        </svg>
        <div className="spin-companion">
          <p>spin-up probability</p>
          <Bars labels={['x', 'y', 'z']} values={positive} />
          <div className="spin-legend"><span>spin</span><span>field axis</span></div>
        </div>
      </div>
      <Stats data={{ '↑ amplitude': complex(up), '↓ amplitude': complex(down), 'mean energy': fmt(omega * parallel / 2) }} />
    </>
  );
}

export function Beam(props) {
  const { centre, width, up, density } = splitBeam(props);
  const range = Math.ceil((Math.abs(centre) + 4 * width) * 2) / 2;
  const yMax = Math.max(up, 1 - up, Math.exp(-0.5 * (centre / width) ** 2)) / (Math.sqrt(2 * PI) * width);
  const peak = Math.max(yMax, ...[centre, -centre].map(z => density(z).reduce((a, b) => a + b)));
  const scale = peak * 1.12;
  const makeCurve = which => path(600, f => {
    const [a, b] = density(range * (2 * f - 1));
    const v = which === 'up' ? a : which === 'down' ? b : a + b;
    return [53 + 472 * f, 222 - 189 * v / scale];
  });
  const colours = { up: green, down: blue };
  return (
    <>
      <div className="lab-plot spin-beam">
        <div className="spin-legend">
          <span>↑ {percent(up)}</span><span>↓ {percent(1 - up)}</span><span>total density</span>
        </div>
        <svg viewBox="0 0 548 264" role="img" aria-label="probability densities along z for spin up, spin down and their sum">
          {[0, 0.5, 1].map(f => (
            <g key={f} transform={`translate(0 ${222 - 189 * f})`}>
              <line x1="53" x2="525" stroke="#ffffff22" />
              <text fill={muted} x="45" y="4" textAnchor="end">{fmt(f * scale, 3)}</text>
            </g>
          ))}
          {[-1, -0.5, 0, 0.5, 1].map(f => (
            <g key={f} transform={`translate(${289 + 236 * f} 0)`}>
              <line y1="33" y2="222" stroke={f ? '#ffffff15' : '#ffffff42'} strokeDasharray="3 4" />
              <text fill={muted} y="243" textAnchor="middle">{Number((f * range).toFixed(2))}</text>
            </g>
          ))}
          <text fill={muted} x="53" y="19">ρ(z)</text>
          <text fill={muted} x="289" y="260" textAnchor="middle">z</text>
          {Object.entries(colours).map(([name, colour]) =>
            <path key={name} d={makeCurve(name) + 'L525 222H53Z'} fill={colour} fillOpacity=".24" stroke={colour} strokeWidth="1.2" />)}
          <path d={makeCurve('total')} stroke="white" strokeWidth="1.8" fill="none" />
        </svg>
      </div>
      <Stats data={{
        region: props.t < props.duration ? 'magnet' : 'free drift',
        '↑ centre': fmt(centre), '↓ centre': fmt(-centre), 'width σ': fmt(width),
      }} />
    </>
  );
}

export function Ring(props) {
  const { phase, potential, momentum, energy, bright } = fluxLoop(props);
  const { flux, offset } = props;
  const fringe = path(240, f => [12 + 176 * f, 57 - 46 * cos(PI * (4 * f - 2) + offset / 2) ** 2]);
  return (
    <>
      <div className="lab-plot spin-composite">
        <svg viewBox="0 0 338 292" role="img" aria-label="two paths around a confined flux, from left to right">
          <defs>
            <pattern id="spin-tube" patternUnits="userSpaceOnUse" width="6" height="6">
              <path d="M0 6L6 0" stroke="#ffffff21" />
            </pattern>
          </defs>
          <circle cx="169" cy="146" r="54" fill="url(#spin-tube)" stroke="#777b80" />
          <circle cx="169" cy="146" r="101" fill="none" stroke="#ffffff0c" strokeWidth="18" />
          <path d="M68 146 A101 101 0 0 1 270 146" stroke={blue} strokeWidth="2" fill="none" />
          <path d="M68 146 A101 101 0 0 0 270 146" stroke={green} strokeWidth="2" fill="none" />
          <path d="M163 40l12 5-12 5z" fill={blue} />
          <path d="M163 242l12 5-12 5z" fill={green} />
          <path d="M18 146H68M270 146l37 -37M270 146l37 37" stroke="#aeb3bb" fill="none" />
          <path d="M38 141l12 5-12 5z" fill="#aeb3bb" />
          <path d="M60 146l8 -8 8 8-8 8z M262 146l8 -8 8 8-8 8z" fill="white" />
          <circle cx="307" cy="109" r={3 + bright * 5} fill={green} />
          <circle cx="307" cy="183" r={3 + (1 - bright) * 5} fill={blue} />
          <text x="320" y="113" fill={green}>a</text>
          <text x="320" y="187" fill={blue}>b</text>
          <g textAnchor="middle">
            <text x="169" y="141" fill="white">Φ / Φ₀</text>
            <text x="169" y="162" fill="white">{fmt(flux, 2)}</text>
            <text x="169" y="24" fill={blue}>−πf</text>
            <text x="169" y="279" fill={green}>+πf + δ</text>
          </g>
        </svg>
        <div className="spin-companion">
          <p>output probability</p>
          <Bars labels={['port a', 'port b']} values={[bright, 1 - bright]} />
          <svg viewBox="0 0 200 80" role="img" aria-label="port a probability versus flux">
            <path d="M12 11V57H188V11H12 M100 11V57" stroke="#ffffff22" fill="none" />
            <path d={fringe} stroke={green} strokeWidth="1.4" fill="none" />
            <circle cx={100 + 44 * flux} cy={57 - 46 * bright} r="3" fill="white" />
            <g fill={muted} textAnchor="middle" fontSize="11">
              <text x="12" y="73">−2</text><text x="100" y="73">flux f</text><text x="188" y="73">+2</text>
            </g>
          </svg>
        </div>
      </div>
      <Stats data={{ 'loop phase Δφ': fmt(phase / PI, 2) + 'π', 'potential Aφ': fmt(potential), 'momentum pφ': fmt(momentum), 'energy Eₙ': fmt(energy) }} />
    </>
  );
}

const states = ['00', '01', '10', '11'];

export function Pair(props) {
  const { matrix, outcomes, concurrence, purity, correlation } = spinPair(props);
  return (
    <>
      <div className="lab-plot spin-composite">
        <table className="spin-matrix" aria-label="two-spin density matrix">
          <thead><tr><th>ρ</th>{states.map(s => <th key={s}>{s}</th>)}</tr></thead>
          <tbody>
            {matrix.map((row, i) => (
              <tr key={states[i]}>
                <th>{states[i]}</th>
                {row.map(([re, im], j) => {
                  const strength = hypot(re, im);
                  const hue = i === j ? '219 252 112' : '144 187 255';
                  return (
                    <td key={states[j]} title={complex([re, im])}
                      style={{ background: `rgb(${hue} / ${0.03 + strength * 0.4})` }}>
                      {strength < 0.0005 ? <span>0</span> : fmt(re, 3)}
                      {Math.abs(im) >= 0.0005 && <div>{im > 0 ? '+' : ''}{fmt(im, 3)}i</div>}
                    </td>
                  );
                })}
              </tr>
            ))}
          </tbody>
        </table>
        <div className="spin-companion">
          <p>joint probability · a, b</p>
          <Bars labels={['+ +', '+ −', '− +', '− −']} values={outcomes} />
          <div className="spin-legend"><span>population</span><span>coherence</span></div>
        </div>
      </div>
      <Stats data={{ 'purity tr(ρ²)': fmt(purity), concurrence: fmt(concurrence), 'correlation ⟨ab⟩': fmt(correlation) }} />
    </>
  );
}
