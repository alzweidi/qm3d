// Sample a cell-centred periodic plane. Interpolate the signed amplitude
// before assigning colours so opposite lobes actually meet at zero.
export function drawSlice(rgba, size, N, values, axis, section) {
  const a = 'xyz'.indexOf(axis);
  const u = N**((a+1)%3), v = N**((a+2)%3);
  const offset = section * N**a;
  let peak = 0;
  for (const x of values) peak = Math.max(peak, Math.abs(x));
  const prior = new Float64Array(size);
  for (let j = 0; j < size; j++) {
    const y = N - (j+0.5)*N/size - 0.5;
    const iy = Math.floor(y), fy = y - iy;
    const bottom = offset + ((iy+N)%N)*v, top = offset + ((iy+1)%N)*v;
    let left = 0;
    for (let i = 0; i < size; i++) {
      const x = (i+0.5)*N/size - 0.5;
      const ix = Math.floor(x), fx = x - ix;
      const lo = ((ix+N)%N)*u, hi = ((ix+1)%N)*u;
      const b = (1-fx)*values[bottom+lo] + fx*values[bottom+hi];
      const t = (1-fx)*values[top+lo] + fx*values[top+hi];
      const sample = ((1-fy)*b + fy*t)/peak;
      const k = 4*(i+j*size);
      const intensity = Math.sqrt(Math.abs(sample));
      const node = (i > 0 && (left < 0) !== (sample < 0) && Math.abs(sample-left) > 1e-4)
        || (j > 0 && (prior[i] < 0) !== (sample < 0) && Math.abs(sample-prior[i]) > 1e-4);
      rgba[k] = node ? 245 : 12 + intensity*(sample < 0 ? 97 : 207);
      rgba[k+1] = node ? 245 : 14 + intensity*(sample < 0 ? 155 : 238);
      rgba[k+2] = node ? 245 : 17 + intensity*(sample < 0 ? 238 : 95);
      rgba[k+3] = 255;
      prior[i] = left = sample;
    }
  }
}
