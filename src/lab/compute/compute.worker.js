import { capabilities, comparePrecision, propagateCPU, solver, tolerance, unstableResult, validateJob } from './propagation.js';
import { propagateGPU } from './webgpu.js';

self.onmessage = async ({ data: job }) => {
  const progress = step => self.postMessage({ step });
  try {
    if (!job.probe) validateJob(job);
    const useGPU = job.probe || (job.backend !== 'cpu' && solver(job).gpu);
    const adapter = useGPU ? await navigator.gpu?.requestAdapter().catch(() => null) : null;
    const limits = capabilities(adapter, navigator);
    if (job.probe) {
      self.postMessage({ limits });
      return;
    }
    const started = performance.now();
    let backend = 'cpu', reason = null, result, reference;
    const preferCPU = job.backend === 'auto' && limits.software && limits.cpu.includes(job.N);
    if (!preferCPU && job.backend !== 'cpu' && limits.gpu.includes(job.N)) {
      try {
        result = await propagateGPU(adapter, job, progress);
        result.tolerance = tolerance(job, true);
        if (job.verify && job.N <= 64) {
          self.postMessage({ checking: true });
          reference = propagateCPU(job, () => {});
          result.cpuError = comparePrecision(result, reference);
        }
        if (job.backend === 'auto' && unstableResult(result, solver(job).width)) {
          throw new Error('webgpu exceeded the numerical tolerance');
        }
        backend = limits.software ? 'webgpu · software' : 'webgpu';
      } catch (error) {
        if (job.backend === 'gpu') throw error;
        result = null;
        reason = error.message;
      }
    } else if (job.backend === 'gpu') throw new Error('webgpu cannot run this grid on this device');
    if (!result) {
      if (!limits.cpu.includes(job.N)) throw new Error(reason || 'grid exceeds the cpu memory budget');
      result = reference ?? propagateCPU(job, progress);
      result.tolerance = tolerance(job, false);
    }
    const buffers = [result.slice, result.real, result.imaginary].filter(Boolean).map(a => a.buffer);
    self.postMessage({ result: { ...result, backend, reason, ms: performance.now() - started } }, buffers);
  } catch (error) {
    self.postMessage({ error: error.message || 'worker failed. try a smaller grid' });
  }
};
