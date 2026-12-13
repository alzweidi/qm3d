// Run with node scripts/verify-gpu.mjs [--allow-256]. Full Chromium gets
// an isolated temporary profile. No software adapter or CPU fallback counts.
import { chromium, expect } from '@playwright/test';
import { createServer } from 'vite';

const large = process.argv.includes('--allow-256');
const server = await createServer({
  logLevel: 'error',
  server: { host: '127.0.0.1', port: 0, hmr: false, watch: null },
});
let browser;

try {
  await server.listen();
  browser = await chromium.launch({ channel: 'chromium' });
  const page = await browser.newPage();
  const problems = [];
  page.on('pageerror', error => problems.push(error.message));
  page.on('console', message => { if (message.type() === 'error') problems.push(message.text()); });
  await page.goto(server.resolvedUrls.local[0]);
  const hardware = await page.evaluate(async () => {
    const adapter = await navigator.gpu?.requestAdapter();
    if (!adapter || adapter.info.isFallbackAdapter !== false) return null;
    const { vendor, architecture } = adapter.info;
    return { vendor, architecture, memoryGiB: navigator.deviceMemory, processors: navigator.hardwareConcurrency };
  });
  if (!hardware) throw new Error('a verified non-fallback WebGPU adapter is required');
  console.log({ ...hardware, chromium: browser.version() });

  const lab = page.locator('dialog.lab');
  const combo = name => lab.getByRole('combobox', { name, exact: true });
  const button = name => page.getByRole('button', { name, exact: true });
  async function openCompute() {
    await button('open lab').click();
    await lab.locator('[data-panel="compute"]').click();
    await expect(lab.getByText(/webgpu available/)).toBeVisible();
    await combo('processor').selectOption('gpu');
  }
  async function run() {
    await button('run in worker').click();
    await lab.locator('.compute-data, [role="alert"]').first().waitFor({ timeout: 240000 });
    await expect(lab.getByRole('alert')).toHaveCount(0);
    await expect(lab.locator('.lab-column')).toContainText('webgpu · ');
    await expect(lab.locator('.lab-column')).not.toContainText('software');
    const read = async label => Number(await lab.locator('.compute-data span').filter({ hasText: label }).locator('strong').innerText());
    const limit = await read('numerical tolerance');
    const relativeChange = await read('relative ΔP');
    return { limit, relativeChange, read };
  }

  await openCompute();
  await combo('initial state').selectOption('benchmark');
  await lab.getByLabel('compute steps').fill('8');
  for (const N of [32, 64, 128, ...(large ? [256] : [])]) {
    await expect(combo('grid').locator('option[value="' + N + '"]')).toBeEnabled();
    await combo('grid').selectOption('' + N);
    if (N === 256) {
      await expect(button('run in worker')).toBeDisabled();
      await lab.getByRole('checkbox', { name: /allow a 128 mib/ }).check();
    }
    const { limit, relativeChange, read } = await run();
    const error = await read('complex l² error');
    console.log({ test: 'free two modes', N, steps: 8, relativeChange, error, limit });
    expect(Math.abs(relativeChange)).toBeLessThan(limit);
    expect(error).toBeLessThan(limit);
  }
  await button('simulator').click();
  await page.getByLabel('grid n').selectOption('64');
  await page.getByLabel('potential model').selectOption('barrier');
  await expect(page.getByLabel('absorb outgoing waves')).toBeChecked();
  await openCompute();
  await lab.getByLabel('compute steps').fill('24');
  await lab.getByRole('checkbox', { name: /check every complex cell/ }).check();
  const { limit, relativeChange, read } = await run();
  const cpuError = await read('relative l² vs cpu');
  console.log({ test: 'absorbing barrier', N: 64, steps: 24, relativeChange, cpuError, limit });
  expect(cpuError).toBeLessThan(limit);
  expect(relativeChange).toBeLessThan(0);

  // Verify the opt-in at every large grid, then compare all complex
  // amplitudes of a non-separable 3d field. A phase or index error that
  // leaves the central density slice unchanged must still be detected.
  await button('simulator').click();
  await page.getByLabel('potential model').selectOption('gaussian');
  await openCompute();
  await combo('initial state').selectOption('packet');
  for (const N of [128, ...(large ? [256] : [])]) {
    await combo('grid').selectOption('' + N);
    await lab.getByLabel('compute steps').fill('8');
    await lab.getByRole('checkbox', { name: /use the 64³ spacing/ }).check();
    if (N === 256) {
      await expect(button('run in worker')).toBeDisabled();
      await lab.getByRole('checkbox', { name: /128 mib potential buffer/ }).check();
    }
    await lab.getByRole('checkbox', { name: /check every complex cell/ }).check();
    const { limit, relativeChange, read } = await run();
    const cpuError = await read('relative l² vs cpu');
    console.log({ test:'3d gaussian potential', N, steps:8, time:0.015625, relativeChange, cpuError, limit });
    expect(cpuError).toBeLessThan(limit);
    expect(Math.abs(relativeChange)).toBeLessThan(limit);
  }

  // At fixed physical time a harmonic centre follows the classical orbit
  // for any initial packet in the unbounded trap. Our launch is a little
  // under five widths from one periodic face. Leave room for its tails.
  await button('simulator').click();
  await page.getByLabel('grid n').selectOption('32');
  await page.getByLabel('potential model').selectOption('harmonic');
  await openCompute();
  await combo('initial state').selectOption('packet');
  const exact = -10/6 * Math.cos(0.5) + 8*Math.PI/10 * Math.sin(0.5);
  for (const N of [128, ...(large ? [256] : [])]) {
    await combo('grid').selectOption('' + N);
    await lab.getByRole('checkbox', { name: /use the 32³ spacing/ }).check();
    for (const steps of [64, 128]) {
      await lab.getByLabel('compute steps').fill(String(steps));
      await lab.getByLabel('compute step scale').fill(String(0.08*64/steps));
      await expect(lab.getByText('duration 0.5', { exact:true })).toBeVisible();
      if (N === 256) await lab.getByRole('checkbox', { name: /128 mib potential buffer/ }).check();
      const { limit, relativeChange, read } = await run();
      const mean = await read('⟨x⟩');
      console.log({ test:'harmonic centre', N, steps, time:0.5, relativeChange, mean, exact, difference:mean-exact });
      expect(Math.abs(relativeChange)).toBeLessThan(limit);
      expect(Math.abs(mean-exact)).toBeLessThan(0.0002);
    }
  }

  // Independent field with a negative near-Nyquist frequency in x, positive
  // y frequency and nonzero constant V. The exact state has a known phase.
  // Also compare the entire returned slice for a spatially varying 128³ job.
  const checks = await page.evaluate(async large => {
    function runJob(job, backend) {
      return new Promise((resolve, reject) => {
        const worker = new Worker('/src/lab/compute/compute.worker.js', { type: 'module' });
        const timer = setTimeout(() => finish(null, 'timed out'), 240000);
        function finish(value, error) {
          clearTimeout(timer);
          worker.terminate();
          if (error) reject(new Error(error));
          else resolve(value);
        }
        worker.onmessage = ({ data }) => {
          if (data.error || data.result) finish(data.result, data.error);
        };
        worker.onerror = event => finish(null, event.message);
        worker.postMessage({ ...job, backend });
      });
    }

    const N = 64, L = 11.5, mass = 1.3, offset = -3.75, steps = 27, dtScale = 0.137;
    const real = new Float64Array(N ** 3), imaginary = new Float64Array(N ** 3);
    const tau = 2 * Math.PI;
    for (let i = 0; i < real.length; i++) {
      const x = i % N, y = Math.floor(i / N) % N, z = Math.floor(i / N ** 2);
      const angle = tau * (-27 * (x + 0.5) + 16 * (y + 0.5) - 5 * (z + 0.5)) / N;
      real[i] = Math.cos(angle) / L ** 1.5;
      imaginary[i] = Math.sin(angle) / L ** 1.5;
    }
    const plane = await runJob({
      source: 'live', N, L, mass, dtScale, steps, time: 0.32, real, imaginary, verify: true,
      model: { id: 'constant', params: { offset }, centre: [0, 0, 0] },
    }, 'gpu');
    const energy = (27 ** 2 + 16 ** 2 + 5 ** 2) * (tau / L) ** 2 / (2 * mass) + offset;
    const angle = -energy * dtScale * steps * (L / N) ** 2;
    let sum = 0;
    for (let i = 0; i < real.length; i++) {
      const a = real[i] * Math.cos(angle) - imaginary[i] * Math.sin(angle);
      const b = real[i] * Math.sin(angle) + imaginary[i] * Math.cos(angle);
      sum += (plane.real[i] - a) ** 2 + (plane.imaginary[i] - b) ** 2;
    }
    const packet = {
      source: 'packet', N: 128, L, mass, dtScale, steps: 8, time: 0,
      model: { id: 'barrier', centre: [-1.5, 0, 0], params: { axis: 'x', height: 7.25, width: 1 } },
    };
    const gpu = await runJob(packet, 'gpu'), cpu = await runJob(packet, 'cpu');
    let difference = 0, norm = 0;
    for (let i = 0; i < gpu.slice.length; i++) {
      difference += (gpu.slice[i] - cpu.slice[i]) ** 2;
      norm += cpu.slice[i] ** 2;
    }
    // Linear time dependence integrates exactly by midpoint quadrature.
    // Start at a nonzero time, checking the sign and both half-kicks.
    const slope = 127;
    const driven = await runJob({
      source:'live', N, L, mass, dtScale, steps, time:0.32, real, imaginary, verify:true,
      model:{ id:'custom', source:'-3.75+127*t' },
    }, 'gpu');
    const integrated = angle - slope * (driven.time ** 2 - 0.32 ** 2) / 2;
    let dynamicError = 0;
    for (let i = 0; i < real.length; i++) {
      const a = real[i] * Math.cos(integrated) - imaginary[i] * Math.sin(integrated);
      const b = real[i] * Math.sin(integrated) + imaginary[i] * Math.cos(integrated);
      dynamicError += (driven.real[i] - a) ** 2 + (driven.imaginary[i] - b) ** 2;
    }
    const variable = await runJob({
      ...packet, N:large ? 256 : 128, steps:3, stepGrid:64, verify:true, allowLarge:large,
      model:{ id:'custom', source:'(x*y+z^2)*cos(128*t)+7*x*z' },
    }, 'gpu');
    const loss = await runJob({
      source:'live', N, L, mass, dtScale, steps:8, time:0.32, real, imaginary, verify:true,
      model:{ id:'custom', source:'x*y+z^2+15*sin(42*t)' },
      absorbing:true, absorbStrength:6, absorbFrac:0.2,
    }, 'gpu');
    return {
      plane: { backend: plane.backend, cpuError: plane.cpuError, exactError: Math.sqrt(sum * (L / N) ** 3), limit: plane.tolerance },
      packet: { backend: gpu.backend, cpuBackend: cpu.backend, relativeSliceError: Math.sqrt(difference / norm), limit: gpu.tolerance },
      driven: { backend:driven.backend, cpuError:driven.cpuError, exactError:Math.sqrt(dynamicError*(L/N)**3), limit:driven.tolerance },
      variable: { backend:variable.backend, cpuError:variable.cpuError, limit:variable.tolerance },
      loss: { backend:loss.backend, cpuError:loss.cpuError, limit:loss.tolerance, probability:loss.probability },
    };
  }, large);
  const { plane, packet, driven, variable, loss } = checks;
  console.log({ test: '64³ high-frequency mode', ...plane });
  console.log({ test: '128³ barrier density slice', ...packet });
  console.log({ test: '64³ linear drive', ...driven });
  console.log({ test: (large ? '256³' : '128³') + ' non-separable driven potential', ...variable });
  console.log({ test: '64³ driven field with absorption', ...loss });
  for (const result of [driven, variable, loss]) {
    expect(result.backend).toBe('webgpu');
    expect(result.cpuError).toBeLessThan(result.limit);
  }
  expect(loss.probability).toBeLessThan(1);
  expect(driven.exactError).toBeLessThan(driven.limit);
  expect(plane.backend).toBe('webgpu');
  expect(plane.exactError).toBeLessThan(plane.limit);
  expect(plane.cpuError).toBeLessThan(plane.limit);
  expect(packet.backend).toBe('webgpu');
  expect(packet.cpuBackend).toBe('cpu');
  expect(packet.relativeSliceError).toBeLessThan(packet.limit);
  expect(problems).toEqual([]);
} finally {
  await browser?.close();
  await server.close();
}
