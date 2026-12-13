// Consistent body diagonal across all cubes. Adjacent cells share the
// same face diagonal, so triangles on either side meet without cracks.
const tetrahedra = [
  [0,1,3,7], [0,3,2,7], [0,2,6,7], [0,6,4,7], [0,4,5,7], [0,5,1,7],
];

// Include the physical faces half a cell beyond the outer samples. The
// values there are linear interpolants across the periodic seam.
function paddedField(values, n) {
  const m = n+2;
  const a = new Float64Array(m**3);
  for (let z = 0; z < n; z++) for (let y = 0; y < n; y++) {
    const i = n*(y+n*z);
    a.set(values.subarray(i,i+n),1+m*(y+1+m*(z+1)));
  }
  for (let axis = 0; axis < 3; axis++) {
    const stride = m**axis, u = m**((axis+1)%3), v = m**((axis+2)%3);
    for (let j = 0; j < m; j++) for (let k = 0; k < m; k++) {
      const i = j*u+k*v;
      a[i] = a[i+(n+1)*stride] = (a[i+stride]+a[i+n*stride])/2;
    }
  }
  return a;
}

export function nodalMesh(values, n) {
  const m = n+2, size = m**3;
  const field = paddedField(values,n);
  let peak = 0;
  for (const value of values) peak = Math.max(peak,Math.abs(value));
  const offsets = [0,1,m,m+1,m*m,m*m+1,m*m+m,m*m+m+1];
  const vertices = [], triangles = [];
  const cache = new Map();
  const coord = Float64Array.from({length:m}, (_,i) => Math.max(-0.5,Math.min(0.5,(i-0.5)/n-0.5)));
  const strides = [1,m,m*m];
  const component = (id,stride) => coord[Math.floor(id/stride)%m];

  function edge(a,b) {
    if (field[a] === 0) b = a;
    else if (field[b] === 0) a = b;
    const key = Math.min(a,b)*size + Math.max(a,b);
    const saved = cache.get(key);
    if (saved !== undefined) return saved;
    const t = a === b ? 0 : field[a]/(field[a]-field[b]);
    const index = vertices.length/3;
    for (const stride of strides) {
      vertices.push((1-t)*component(a,stride) + t*component(b,stride));
    }
    cache.set(key,index);
    return index;
  }

  // Orient each normal towards positive ψ. Shared indices also let the
  // renderer average facet normals when shading the surface.
  function face(a,b,c,negative,positive) {
    if (a === b || a === c || b === c) return;
    let orientation = 0;
    for (let d = 0; d < 3; d++) {
      const u = (d+1)%3, v = (d+2)%3;
      const nu = vertices[3*b+u]-vertices[3*a+u], nv = vertices[3*b+v]-vertices[3*a+v];
      const cross = nu*(vertices[3*c+v]-vertices[3*a+v]) - nv*(vertices[3*c+u]-vertices[3*a+u]);
      orientation += cross*(component(positive,strides[d])-component(negative,strides[d]));
    }
    if (orientation > 0) triangles.push(a,b,c);
    if (orientation < 0) triangles.push(a,c,b);
  }

  const negative = [], positive = [];
  for (let z = 0; z <= n; z++) for (let y = 0; y <= n; y++) for (let x = 0; x <= n; x++) {
    const start = x+m*(y+m*z);
    let minimum = Infinity, maximum = -Infinity;
    for (const offset of offsets) {
      const value = field[start+offset];
      minimum = Math.min(minimum,value);
      maximum = Math.max(maximum,value);
    }
    if (minimum >= 0 || maximum < 0 || maximum-minimum < 1e-4*peak) continue;
    for (const tet of tetrahedra) {
      negative.length = positive.length = 0;
      for (const corner of tet) {
        const index = start+offsets[corner];
        (field[index] < 0 ? negative : positive).push(index);
      }
      if (!negative.length || !positive.length) continue;
      const a = negative[0], b = positive[0];
      if (negative.length === 2) {
        const c = negative[1], d = positive[1];
        const u = edge(a,b), v = edge(a,d), w = edge(c,b), q = edge(c,d);
        face(u,v,w,a,b);
        face(w,v,q,a,b);
      } else {
        const side = negative.length === 3 ? negative : positive;
        const tip = negative.length === 3 ? b : a;
        face(edge(tip,side[0]),edge(tip,side[1]),edge(tip,side[2]),a,b);
      }
    }
    // Bound the preview memory for highly oscillatory unconverged states.
    if (triangles.length > 3*240000) return null;
  }
  return { positions:new Float32Array(vertices), indices:new Uint32Array(triangles) };
}
