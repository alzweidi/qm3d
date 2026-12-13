import { useEffect, useRef } from 'react';
import { orientation } from './analysis.js';

const number = v => Number(v.toPrecision(4)).toString();
const stops = [[11, 12, 14], [28, 45, 73], [67, 147, 173], [166, 222, 188], [226, 253, 115], [255, 255, 224]];

function drawDensity(canvas, map, peak) {
  const ctx = canvas.getContext('2d'), n = canvas.width;
  const pixels = ctx.createImageData(n, n);
  for (let i = 0; i < map.length; i++) {
    const v = peak ? 5 * Math.sqrt(map[i] / peak) : 0;
    const m = Math.min(4, Math.floor(v));
    const index = 4 * (i % n + (n - 1 - Math.floor(i / n)) * n);
    for (let c = 0; c < 3; c++) pixels.data[index + c] = stops[m][c] + (v - m) * (stops[m + 1][c] - stops[m][c]);
    pixels.data[index + 3] = 255;
  }
  ctx.putImageData(pixels, 0, 0);
}

function drawSurface(canvas, field, N, range) {
  const ctx = canvas.getContext('2d');
  ctx.clearRect(0, 0, canvas.width, canvas.height);
  const [lo, hi] = range;
  const height = value => (value - lo) / (hi - lo || 1);
  const point = (x, y) => {
    const z = height(field[x + y * N]);
    return [28 + (x * 437 + y * 144) / (N - 1), 465 - y * 189 / (N - 1) - z * 217];
  };
  // Draw the back strips first. Colour and height share one energy scale
  // across the two cuts, including zero even for constant potentials.
  ctx.lineWidth = 1;
  for (let y = N - 2; y >= 0; y--) for (let x = 0; x < N - 1; x++) {
    const value = field[x + y * N], t = height(value);
    const hue = value < 0 ? 201 : value > 0 ? 78 : 176;
    ctx.beginPath();
    ctx.moveTo(...point(x, y));
    ctx.lineTo(...point(x + 1, y));
    ctx.lineTo(...point(x + 1, y + 1));
    ctx.lineTo(...point(x, y + 1));
    ctx.closePath();
    ctx.fillStyle = 'hsl(' + hue + ' 35% ' + (10 + 25 * t) + '%)';
    ctx.strokeStyle = 'hsl(' + hue + ' 55% ' + (40 + 32 * t) + '%)';
    ctx.fill();
    ctx.stroke();
  }
  if (lo <= 0 && hi >= 0) {
    ctx.setLineDash([5, 7]);
    ctx.strokeStyle = '#fbfff2a0';
    ctx.lineWidth = 1.5;
    const zero = 465 - height(0) * 217;
    ctx.beginPath();
    ctx.moveTo(28, zero);
    ctx.lineTo(465, zero);
    ctx.lineTo(609, zero - 189);
    ctx.stroke();
    ctx.setLineDash([]);
  }
}

export function Plot({ field, title, axis, spectral, N, peak, profilePeak, index, onIndex, range }) {
  const canvasRef = useRef(null);
  const [u, v] = orientation(axis).map(i => (spectral ? 'p' : '') + 'xyz'[i]);
  const { map, marginal, start, step } = field;
  const values = range ? map.slice(index * N, (index + 1) * N) : marginal;
  const low = range ? range[0] : 0;
  const span = (range ? range[1] - low : profilePeak ?? Math.max(...values)) || 1;
  const at = i => (i + 0.5) / N * 420;
  const level = i => 75 - (values[i] - low) / span * 68;
  useEffect(() => {
    if (range) drawSurface(canvasRef.current, map, N, range);
    else drawDensity(canvasRef.current, map, peak);
  }, [range, N, map, peak]);
  function read(e) {
    const rect = e.currentTarget.getBoundingClientRect();
    onIndex(Math.max(0, Math.min(N - 1, Math.floor((e.clientX - rect.left) / rect.width * N))));
  }
  return <div className="lab-plot compare-plot">
    <div className="compare-caption"><strong>{title}</strong><span>{u} → {v} {range ? '↗' : '↑'}</span></div>
    <canvas ref={canvasRef} width={range ? 640 : N} height={range ? 510 : N} aria-label={title}
      onPointerMove={range ? undefined : read} onPointerDown={range ? undefined : read} />
    <div className="compare-caption">
      {range ? <><span>V min {number(field.low)}</span><span>max {number(field.high)}</span></> :
        <><span>{u} = {number(start + step * index)}</span><span>ρ({u}) = {number(values[index])}</span></>}
    </div>
    <svg viewBox="0 0 420 82" role="img" aria-label={title + ' profile'} onPointerMove={read} onPointerDown={read}>
      <path d="M0 7H420M0 41H420M0 75H420" stroke="#303339" strokeDasharray="3 5" />
      <polyline points={Array.from(values, (_, i) => at(i) + ',' + level(i)).join(' ')}
        stroke={spectral ? '#8bd7ff' : '#dbfc70'} fill="none" strokeWidth="1.8" />
      {!range && <>
        <line x1={at(index)} x2={at(index)} y1="0" y2="82" stroke="#ffffff80" />
        <circle cx={at(index)} cy={level(index)} r="4" fill="white" />
      </>}
    </svg>
  </div>;
}
