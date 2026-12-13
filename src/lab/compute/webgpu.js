import { createAbsorbingBoundary, createCoordinateArray } from '../../physics/quantum.js';
import { referenceWave } from './reference.js';
import { collector, solver, sourceWave, potentialField, validateJob } from './propagation.js';

// One workgroup owns a complete FFT line. After the bit-reversed load,
// each active lane owns a disjoint butterfly. The barriers are uniform.
// Dispatch boundaries synchronise different axes across workgroups.
export function shaderSource(n) {
  return `
const n = ${n}u;
override axis: u32 = 0u;
override inverse: bool = false;
@group(0) @binding(0) var<storage, read_write> wave: array<vec2f>;
@group(0) @binding(1) var<storage, read> factors: array<vec2f>;
@group(0) @binding(2) var<storage, read> halfKick: array<vec2f>;
var<workgroup> line: array<vec2f, ${n}>;

fn multiply(a: vec2f, b: vec2f) -> vec2f {
  return vec2f(a.x*b.x - a.y*b.y, a.y*b.x + a.x*b.y);
}

@compute @workgroup_size(${n})
fn fft(@builtin(workgroup_id) group: vec3u, @builtin(local_invocation_index) lane: u32) {
  var i = lane + n*(group.x + n*group.y);
  if (axis == 1u) { i = group.x + n*(lane + n*group.y); }
  if (axis == 2u) { i = group.x + n*(group.y + n*lane); }
  line[reverseBits(lane) >> ${32 - Math.log2(n)}u] = wave[i];
  workgroupBarrier();
  for (var span = 1u; span < n; span *= 2u) {
    if (lane < n/2u) {
      let j = lane % span;
      let a = 2u*(lane - j) + j;
      var w = factors[j*n/(2u*span)];
      if (inverse) { w.y = -w.y; }
      let even = line[a];
      let odd = multiply(w, line[a + span]);
      line[a] = even + odd;
      line[a + span] = even - odd;
    }
    workgroupBarrier();
  }
  wave[i] = line[lane] * select(1.0, 1.0/f32(n), inverse);
}

@compute @workgroup_size(${n})
fn kinetic(@builtin(workgroup_id) group: vec3u, @builtin(local_invocation_index) x: u32) {
  let i = x + n*(group.x + n*group.y);
  let yz = multiply(factors[n + group.x], factors[n + group.y]);
  wave[i] = multiply(wave[i], multiply(factors[n + x], yz));
}

@compute @workgroup_size(${n})
fn kick(@builtin(workgroup_id) group: vec3u, @builtin(local_invocation_index) x: u32) {
  let i = x + n*(group.x + n*group.y);
  wave[i] = multiply(wave[i], halfKick[i]);
}
`;
}

// Tabulate twiddles and exp(−ik² Δt/2m) once in double precision before
// rounding to f32. The separable kinetic multiplier needs just O(n) storage.
export function factors({ N, L, mass }, dt) {
  const data = new Float32Array(4 * N);
  for (let i = 0; i < N; i++) {
    const angle = -2 * Math.PI * i / N;
    const k = 2 * Math.PI * Math.min(i, N - i) / L;
    const phase = -dt * k ** 2 / (2 * mass);
    data[2 * i] = Math.cos(angle);
    data[2 * i + 1] = Math.sin(angle);
    data[2 * (N + i)] = Math.cos(phase);
    data[2 * (N + i) + 1] = Math.sin(phase);
  }
  return data;
}

async function kernels(device, N, field) {
  const module = device.createShaderModule({ code: shaderSource(N) });
  const layout = device.createBindGroupLayout({
    entries: ['storage', 'read-only-storage', 'read-only-storage'].map((type, binding) =>
      ({ binding, visibility: GPUShaderStage.COMPUTE, buffer: { type } })),
  });
  const pipelineLayout = device.createPipelineLayout({ bindGroupLayouts: [layout] });
  const pipeline = (entryPoint, constants = {}) => device.createComputePipelineAsync({
    layout: pipelineLayout, compute: { module, entryPoint, constants },
  });
  const kick = field ? await pipeline('kick') : null;
  const transforms = await Promise.all([
    ...[0, 1, 2].map(axis => pipeline('fft', { axis, inverse: 0 })),
    pipeline('kinetic'),
    ...[2, 1, 0].map(axis => pipeline('fft', { axis, inverse: 1 })),
  ]);
  return { layout, passes: kick ? [kick, ...transforms, kick] : transforms };
}

// Generate an FP64 midpoint potential in bounded slabs. Validate the start
// and every endpoint as the live CPU simulator does, even though only the
// midpoint contributes a kick. The same slab acts on both sides of the FFT.
export function kickSampler(job, dt) {
  const { N, L, absorbStrength } = job;
  const { width, dynamic } = solver(job);
  const field = potentialField(job);
  if (!width && !field) return null;
  const coord = createCoordinateArray(N, L);
  // Absorption is restricted to live jobs on the two simulator grids.
  const cap = width ? createAbsorbingBoundary(N, width) : null;
  function sample(phase, start, time, first) {
    for (let j = 0; j < phase.length/2; j++) {
      const i = start + j;
      const x = coord[i % N], y = coord[Math.floor(i / N) % N], z = coord[Math.floor(i / (N*N))];
      if (dynamic) {
        if (first) field(x, y, z, time);
        field(x, y, z, time + dt);
      }
      const angle = field ? -0.5 * dt * field(x, y, z, time + dt / 2) : 0;
      const decay = cap ? Math.exp(-0.5 * dt * absorbStrength * cap[i]) : 1;
      phase[2*j] = decay * Math.cos(angle);
      phase[2*j + 1] = decay * Math.sin(angle);
    }
  }
  return { sample, dynamic };
}

async function propagate(device, job, dt, progress, checking) {
  const { N, L, steps } = job;
  const size = N ** 3;
  const chunk = Math.min(size, 1024 * 1024);
  const kick = kickSampler(job, dt);
  const hasKick = !!kick;
  // Exact on this Fourier grid. No intermediate samples are requested.
  // For free flight U(Δt)^m = U(m Δt), avoiding m−1 FP32 round trips.
  const cycles = hasKick ? steps : 1;
  const { layout, passes } = await kernels(device, N, hasKick);
  const storage = GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST;
  const allocate = (size, usage) => device.createBuffer({ size, usage });
  const wave = allocate(8 * size, storage | GPUBufferUsage.COPY_SRC);
  const table = allocate(16 * N, storage);
  const potential = allocate(hasKick ? 8 * size : 8, storage);
  const staging = allocate(8 * chunk, GPUBufferUsage.COPY_DST | GPUBufferUsage.MAP_READ);
  const group = device.createBindGroup({
    layout, entries: [wave, table, potential].map((buffer, binding) => ({ binding, resource: { buffer } })),
  });
  const queue = device.queue;
  queue.writeBuffer(table, 0, factors(job, hasKick ? dt : steps * dt));
  const make = sourceWave(job), pair = [0, 0];
  const values = new Float32Array(2 * chunk);
  let initial = 0;
  for (let start = 0; start < size; start += chunk) {
    for (let j = 0; j < chunk; j++) {
      const i = start + j;
      make(i, pair);
      values[2 * j] = pair[0];
      values[2 * j + 1] = pair[1];
      initial += pair[0] ** 2 + pair[1] ** 2;
    }
    queue.writeBuffer(wave, 8 * start, values);
    await queue.onSubmittedWorkDone();
  }
  let time = job.time;
  for (let i = 0; i < cycles; i++) {
    if (kick && (!i || kick.dynamic)) {
      for (let start = 0; start < size; start += chunk) {
        kick.sample(values, start, time, i === 0);
        queue.writeBuffer(potential, 8 * start, values);
        await queue.onSubmittedWorkDone();
      }
    }
    const encoder = device.createCommandEncoder();
    const pass = encoder.beginComputePass();
    pass.setBindGroup(0, group);
    for (const pipeline of passes) {
      pass.setPipeline(pipeline);
      pass.dispatchWorkgroups(N, N);
    }
    pass.end();
    queue.submit([encoder.finish()]);
    await queue.onSubmittedWorkDone();
    // Match the simulator's floating-point clock, including non-binary Δt.
    for (let j = 0; j < steps / cycles; j++) time += dt;
    progress(hasKick ? i + 1 : steps);
  }
  // All dispatches are complete. Retire the kick before allocating a
  // second wave, then compare the FP32 result slab by slab during readback.
  potential.destroy();
  table.destroy();
  let reference;
  if (job.verify && N > 64) {
    checking();
    reference = referenceWave(job, checking);
  }
  const result = collector(job, steps * dt, reference);
  for (let start = 0; start < size; start += chunk) {
    const encoder = device.createCommandEncoder();
    encoder.copyBufferToBuffer(wave, 8 * start, staging, 0, 8 * chunk);
    queue.submit([encoder.finish()]);
    await staging.mapAsync(GPUMapMode.READ);
    const data = new Float32Array(staging.getMappedRange());
    for (let j = 0; j < chunk; j++) result.sample(start + j, data[2 * j], data[2 * j + 1]);
    staging.unmap();
  }
  return { ...result.finish(initial * (L / N) ** 3, time), cycles };
}

export async function propagateGPU(adapter, job, progress, checking = () => {}) {
  const dt = validateJob({ ...job, backend: 'gpu' });
  const device = await adapter.requestDevice();
  try {
    device.pushErrorScope('out-of-memory');
    device.pushErrorScope('validation');
    const result = await propagate(device, job, dt, progress, checking);
    const invalid = await device.popErrorScope(), allocation = await device.popErrorScope();
    if (invalid || allocation) throw new Error((invalid || allocation).message || 'gpu allocation failed');
    return result;
  } finally {
    device.destroy();
  }
}
