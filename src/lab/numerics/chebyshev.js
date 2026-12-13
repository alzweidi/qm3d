import { rustPolynomial } from '../../engine/methods.js';
import { fft3d } from '../../physics/fft.js';

// exp(−i α A) = J₀(α) I + 2 Σ (−i)ⁿ Jₙ(α) Tₙ(A) for spectrum(A) ⊂ [−1,1].
// keeping α ≤ 4 limits cancellation in the Bessel series. at degree 26 the
// operator norm of the truncation error is below 4e−20 per piece in exact
// arithmetic. see README.md for the bound.
const degree = 26;

function coefficients(alpha) {
  let first = 1;
  return Array.from({length:degree+1}, (_,n) => {
    if (n) first *= alpha/(2*n);
    let term = first, sum = first;
    for (let k=1; k<=24; k++) {
      term *= -alpha*alpha/(4*k*(k+n));
      sum += term;
    }
    return n ? 2*sum : sum;
  });
}

// apply T directly. the periodic solver shares only the transform with
// the stepper. hard apertures use the compact Hamiltonian without Cayley factors.
function fourierKinetic(n,L,mass) {
  const re = new Float64Array(n), im = re.slice();
  const k = re.map((_,i) => (2*Math.PI*Math.min(i,n-i)/L)**2 / (2*mass));
  const kinetic = new Float64Array(n**3);
  let i = 0;
  for (const z of k) for (const y of k) for (const x of k) kinetic[i++] = x+y+z;
  return (source,out) => {
    const {real,imaginary} = out;
    real.set(source.real);
    imaginary.set(source.imaginary);
    fft3d(real,imaginary,n,false,re,im);
    for (let j=0; j<real.length; j++) {
      real[j] *= kinetic[j];
      imaginary[j] *= kinetic[j];
    }
    fft3d(real,imaginary,n,true,re,im);
  };
}

export function chebyshev(snapshot,solver,interval,checkpoints) {
  const {N,L,mass,time,model} = snapshot;
  if (solver.dynamic || (snapshot.absorbing && snapshot.absorbStrength > 0 && snapshot.absorbFrac*N > 0.5))
    throw new RangeError('chebyshev evolution requires a static hermitian hamiltonian');
  const size = N**3;
  const potential = model.hardWall ? null : solver.sample(time);
  let min = 0, max = 0;
  if (potential) {
    min = max = potential[0];
    for (const v of potential) {
      min = Math.min(min,v);
      max = Math.max(max,v);
    }
  }
  // each compact directional eigenvalue is d/(1−d/12) for 0 ≤ d ≤ 4
  const compact = model.hardWall && model.id === 'doubleSlit';
  const maxKinetic = 3*(compact ? 6 : Math.PI**2)/(2*mass*(L/N)**2);
  const radius = (maxKinetic + (max-min))/2, centre = min + radius;
  const pieces = Math.ceil(radius*interval/4);
  const actions = pieces*degree*checkpoints;
  if (!(radius > 0 && pieces > 0 && actions <= 131072)) {
    throw new RangeError('too many hamiltonian applications. reduce the run length or turn off the unsplit reference.');
  }
  const h = interval/pieces;
  const info = { degree, pieces, actions, interval, centre, radius };
  const rust = rustPolynomial(snapshot,potential ?? solver.sample(time),h);
  if (rust) return { advance:rust, info };
  const coefficientsByDegree = coefficients(radius*h);
  const c = Math.cos(centre*h), s = Math.sin(centre*h);
  const kinetic = model.hardWall ? (source,out) => {
    solver.complexAction(source.real,source.imaginary,out.real,out.imaginary);
  } : fourierKinetic(N,L,mass);
  const shift = new Float64Array(size);
  for (let j=0;j<size;j++) shift[j] = potential ? (potential[j]-min)-radius : -radius;
  const storage = () => ({real:new Float64Array(size),imaginary:new Float64Array(size)});
  let previous = storage(), current = storage(), next = storage();

  function advance(wave) {
    const {real,imaginary} = wave;
    previous.real.fill(0);
    previous.imaginary.fill(0);
    current.real.set(real);
    current.imaginary.set(imaginary);
    for (let j=0; j<size; j++) {
      real[j] *= coefficientsByDegree[0];
      imaginary[j] *= coefficientsByDegree[0];
    }
    for (let n=1; n<=degree; n++) {
      kinetic(current,next);
      const a = (n===1 ? 1 : 2)/radius;
      const weight = (n&2 ? -1 : 1)*coefficientsByDegree[n];
      // accumulate (−i)ⁿ Tₙ with T₁ = A and Tₙ = 2 A Tₙ₋₁ − Tₙ₋₂
      for (let j=0; j<size; j++) {
        const x = next.real[j] = a*(next.real[j]+shift[j]*current.real[j])-previous.real[j];
        const y = next.imaginary[j] = a*(next.imaginary[j]+shift[j]*current.imaginary[j])-previous.imaginary[j];
        real[j] += weight*(n&1 ? y : x);
        imaginary[j] += weight*(n&1 ? -x : y);
      }
      const recycled = previous;
      previous = current;
      current = next;
      next = recycled;
    }
    for (let j=0; j<size; j++) {
      const x = real[j], y = imaginary[j];
      real[j] = c*x + s*y;
      imaginary[j] = c*y - s*x;
    }
  }
  return { advance, info };
}
