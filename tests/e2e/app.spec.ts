import { readFile, stat } from 'node:fs/promises';
import { test, expect, type Page } from '@playwright/test';

function button(page: Page, name: string) {
  return page.getByRole('button', { name, exact: true });
}

test.beforeEach(async ({ page }) => {
  await page.goto('/');
  await expect(page.locator('canvas')).toBeVisible({ timeout: 20_000 });
  await expect(button(page, 'run')).toBeEnabled();
});

test.afterEach(async ({ page }) => {
  const errors = (await page.consoleMessages())
    .filter(message => message.type() === 'error')
    .map(message => message.text());
  expect(errors, 'console errors').toEqual([]);
  expect(await page.pageErrors(), 'uncaught page errors').toEqual([]);
});

test('loads the seeded simulation paused', async ({ page }) => {
  await expect(button(page, 'free space')).toHaveAttribute('aria-pressed', 'true');
  await expect(button(page, 'step forward')).toBeEnabled();
  await expect(page.getByText('paused', { exact: true })).toBeVisible();
});

test.describe('volume snapshots', () => {
  test.use({ deviceScaleFactor: 1 });
  test.describe.configure({ timeout: 100_000 });

  for (const [potential, snapshot] of [
    ['free space', 'free-packet.png'],
    ['plane barrier', 'barrier.png'],
    ['harmonic', 'harmonic.png'],
  ]) {
    test(`${potential} after three simulation steps`, async ({ page }) => {
      const preset = button(page, potential);
      await preset.click();
      await expect(preset).toHaveAttribute('aria-pressed', 'true');

      // step by hand so the frame rate can't change the simulation time
      const step = button(page, 'step forward');
      for (let i = 0; i < 3; i++) await step.click();
      await expect(button(page, 'run')).toBeEnabled();
      await expect(page.locator('canvas')).toHaveScreenshot(snapshot, { maxDiffPixelRatio: 0.02 });
    });
  }
});

// crop out the controls and clock so only the field can change
async function fieldImage(page: Page) {
  const bounds = await page.locator('canvas').boundingBox();
  if (!bounds) throw new Error('The simulation canvas has no visible bounds');
  const size = Math.floor(Math.min(bounds.width, bounds.height) * 0.65);
  const x = Math.floor(bounds.x + (bounds.width - size) / 2);
  const y = Math.floor(bounds.y + (bounds.height - size) / 2);
  return page.screenshot({ clip: { x, y, width: size, height: size } });
}

test('explores the same paused wave at different densities and depths', async ({ page }) => {
  const mode = page.getByLabel('rendering mode');
  const volume = await fieldImage(page);
  await mode.selectOption('surface');
  const share = page.getByText(/% of p inside/);
  await expect(share).toBeVisible();
  const initialShare = await share.textContent();
  const surface = await fieldImage(page);
  expect(surface.equals(volume)).toBe(false);
  const density = page.getByLabel('surface density');
  await density.fill('55');
  await expect(density).toHaveAttribute('aria-valuetext', '55% of peak');
  await expect(share).not.toHaveText(initialShare!);
  expect((await fieldImage(page)).equals(surface)).toBe(false);

  await mode.selectOption('slice');
  const middle = await fieldImage(page);
  const depth = page.getByLabel('slice depth');
  await depth.fill('-20');
  await expect(depth).toHaveAttribute('aria-valuetext', 'z = -2.00');
  expect((await fieldImage(page)).equals(middle)).toBe(false);
  await mode.selectOption('points');
  expect((await fieldImage(page)).equals(volume)).toBe(false);
  await mode.selectOption('volume');
  await expect.poll(async () => (await fieldImage(page)).equals(volume)).toBe(true);
});

test('restarts a collision on a finer grid and preserves display choices', async ({ page }) => {
  await page.getByLabel('load starting wave').selectOption('collision');
  await button(page, 'harmonic').click();
  await page.locator('canvas').evaluate(canvas => canvas.setAttribute('data-before-grid', 'true'));
  await page.getByText('display', { exact: true }).click();
  await page.getByLabel('density contours').uncheck();
  await page.getByLabel('phase hue').uncheck();
  await page.getByLabel('grid n').selectOption('64');
  await expect(button(page, 'harmonic')).toHaveAttribute('aria-pressed', 'true');
  await expect(page.locator('canvas')).toHaveAttribute('data-before-grid', 'true');
  await expect(page.getByLabel('phase hue')).not.toBeChecked();
  await expect(page.getByLabel('density contours')).not.toBeChecked();
  await expect(page.getByRole('heading', { name: /collision/ })).toBeVisible();
  const initial = await fieldImage(page);
  await button(page, 'step forward').click();
  await expect.poll(async () => (await fieldImage(page)).equals(initial)).toBe(false);
  await page.getByLabel('load starting wave').selectOption('collision');
  await expect.poll(async () => (await fieldImage(page)).equals(initial)).toBe(true);
});

test('pins a slice measurement across steps and rotates through all three axes', async ({ page }) => {
  const mode = page.getByLabel('rendering mode');
  await mode.selectOption('slice');
  await button(page, 'face slice').click();
  await page.locator('canvas').click();
  const measurement = page.getByLabel('slice reading');
  await expect(measurement).toContainText('|ψ|²');
  await expect(measurement).toContainText('rad');
  const pinned = await measurement.textContent();
  await button(page, 'step forward').click();
  await expect(measurement).toBeVisible();
  await expect(measurement).not.toHaveText(pinned!);
  await page.getByLabel('slice depth').fill('15');
  await expect(measurement).toContainText('1.50)');
  await button(page, 'slice along x').click();
  await expect(measurement).toBeHidden();
  await page.locator('canvas').click();
  await expect(measurement).toContainText('(1.50,');
  await button(page, 'slice along y').click();
  await page.locator('canvas').click();
  await expect(measurement).toContainText(', 1.50,');
  await page.locator('canvas').click();
  await expect(measurement).toBeHidden();
  await expect(page.getByText('0.008', { exact: true })).toBeVisible();
});

test('clears the wave, adds a packet and toggles playback', async ({ page }) => {
  const canvas = page.locator('canvas');
  const initial = await canvas.screenshot();
  await button(page, 'reset ψ').click();
  await expect.poll(async () => (await canvas.screenshot()).equals(initial)).toBe(false);

  const cleared = await canvas.screenshot();
  await button(page, 'add packet').click();
  await expect.poll(async () => (await canvas.screenshot()).equals(cleared)).toBe(false);

  await button(page, 'run').click();
  await expect(button(page, 'pause')).toBeEnabled();
  await expect(button(page, 'step forward')).toBeDisabled();
  await button(page, 'pause').click();
  await expect(button(page, 'step forward')).toBeEnabled();
  await expect(page.getByText('paused', { exact: true })).toBeVisible();
});

test('orbits the paused wave with a drag', async ({ page }) => {
  const canvas = page.locator('canvas');
  const area = await canvas.boundingBox();
  if (!area) throw new Error('The simulation canvas has no visible bounds');
  const x = area.x + area.width / 2;
  const y = area.y + area.height / 2;
  await page.mouse.move(x, y);
  const initial = await canvas.screenshot();
  await page.mouse.down();
  await page.mouse.move(x + 100, y + 40, { steps: 8 });
  await page.mouse.up();

  await expect.poll(async () => (await canvas.screenshot()).equals(initial)).toBe(false);
  await expect(button(page, 'run')).toBeEnabled();
});

test('can enter and leave focus view without losing the selected potential', async ({ page }) => {
  await button(page, 'box well').click();
  await button(page, 'focus view').click();
  await expect(button(page, 'exit focus view')).toBeVisible();
  await expect(button(page, 'box well')).toBeHidden();
  await page.keyboard.press('Escape');
  await expect(button(page, 'box well')).toHaveAttribute('aria-pressed', 'true');
});

test('opens and closes the guide', async ({ page }) => {
  const dialog = page.getByRole('dialog');
  await button(page, 'guide').click();
  await expect(dialog).toBeVisible();
  await dialog.getByRole('button', { name: 'close guide' }).click();
  await expect(dialog).toBeHidden();
});

test.describe('narrow screens', () => {
  test.use({ viewport: { width: 390, height: 844 } });

  test('keeps the simulation and transport in view without horizontal scrolling', async ({ page }) => {
    await expect(page.locator('canvas')).toBeInViewport();
    await expect(button(page, 'run')).toBeInViewport();
    await expect(button(page, 'add packet')).toBeInViewport();
    await button(page, 'step forward').click();
    await button(page, 'harmonic').click();
    await expect(button(page, 'harmonic')).toHaveAttribute('aria-pressed', 'true');
    await page.getByLabel('rendering mode').selectOption('slice');
    await button(page, 'face slice').click();
    await page.locator('canvas').click();
    await expect(page.getByLabel('slice reading')).toBeInViewport();
    await expect(button(page, 'run')).toBeInViewport();
    expect(await page.evaluate(() => document.documentElement.scrollWidth)).toBeLessThanOrEqual(390);
  });
});

test.describe('wide volume exports', () => {
  // a 1536 × 432 stage keeps both export widths and casts fewer rays on the cpu
  test.use({ viewport: { width: 1916, height: 594 } });
  test.describe.configure({ timeout: 120_000 });

  test('exports a still without clearing the paused view', async ({ page }) => {
    const canvas = page.locator('canvas');
    const initial = await canvas.screenshot();
    const [file] = await Promise.all([
      page.waitForEvent('download'),
      button(page, 'screenshot').click(),
    ]);
    expect(file.suggestedFilename()).toMatch(/\.png$/);
    expect(await file.failure()).toBeNull();
    const png = await readFile(await file.path());
    expect(png.subarray(0, 8).toString('hex')).toBe('89504e470d0a1a0a');
    expect(png.readUInt32BE(16)).toBe(3840);
    expect(png.readUInt32BE(20)).toBe(1080);
    await expect.poll(async () => (await canvas.screenshot()).equals(initial)).toBe(true);
  });

  test('records manual time steps from a paused scene', async ({ page }) => {
    await button(page, 'start recording').click();
    const stop = button(page, 'stop recording');
    await expect(stop).toBeVisible();
    await button(page, 'step forward').click();
    await button(page, 'add packet').click();
    const [file] = await Promise.all([page.waitForEvent('download'), stop.click()]);
    expect(file.suggestedFilename()).toMatch(/\.(webm|mp4)$/);
    expect(await file.failure()).toBeNull();
    expect((await stat(await file.path())).size).toBeGreaterThan(0);
    await expect(button(page, 'start recording')).toBeEnabled();
  });
});

test('isolates current and locates vortices without changing the wave', async ({ page }) => {
  const mode = page.getByLabel('rendering mode');
  await mode.selectOption('current');
  const current = await fieldImage(page);
  await mode.selectOption('vortices');
  const knot = await fieldImage(page);
  expect(knot.equals(current)).toBe(false);
  const note = page.getByText('no isolated vortex cores resolved');
  await expect(note).toBeHidden();
  await button(page, 'reset ψ').click();
  await page.getByLabel('load starting wave').selectOption('gaussian');
  await expect(note).toBeVisible();
  await page.getByLabel('load starting wave').selectOption('trefoil');
  await expect(note).toBeHidden();
  await expect.poll(async () => (await fieldImage(page)).equals(knot)).toBe(true);
});

test('orbits a paused field and restores the camera without advancing time', async ({ page }) => {
  const initial = await fieldImage(page);
  const orbit = button(page, 'auto orbit');
  await orbit.click();
  await expect(orbit).toHaveAttribute('aria-pressed', 'true');
  await expect.poll(async () => (await fieldImage(page)).equals(initial), { timeout: 10000 }).toBe(false);
  await button(page, 'reset camera').click();
  await expect(orbit).toHaveAttribute('aria-pressed', 'false');
  await expect(page.getByText('0.000', { exact: true })).toBeVisible();
  await expect.poll(async () => (await fieldImage(page)).equals(initial)).toBe(true);
});

test('prepares an oscillator state, measures energy and steps at fourth order', async ({ page }) => {
  await button(page, 'harmonic').click();
  await page.getByText('absorbing boundary', { exact: true }).click();
  const integrator = page.getByLabel('integrator');
  await expect(integrator).toBeDisabled();
  await page.getByLabel('absorb outgoing waves').uncheck();
  await integrator.selectOption('4');
  await page.getByLabel('mass m', { exact: true }).fill('1.25');
  await page.getByLabel('frequency ωx', { exact: true }).fill('1.5');
  await page.getByText('oscillator eigenstate', { exact: true }).click();
  await page.getByLabel('quantum number x').selectOption('2');
  await expect(page.getByText('E = 4.7500')).toBeVisible();
  await button(page, 'prepare state').click();
  await expect(page.getByRole('heading', { name: /\|2, 0, 0⟩/ })).toBeVisible();
  await page.getByText('observables', { exact: true }).click();
  await expect(page.getByText('4.75', { exact: true })).toBeVisible();
  await expect(page.getByText('ΔE since t = 0.0000')).toBeVisible();
  await button(page, 'step forward').click();
  await expect(page.getByText(/at t = 0.0078/)).toBeVisible();
  await expect(page.getByText('4.75', { exact: true })).toBeVisible();
  await page.getByLabel('absorb outgoing waves').check();
  await expect(integrator).toHaveValue('2');
  await expect(page.getByText(/ΔE since t/)).toHaveCount(0);
  await page.getByLabel('quantum number y').selectOption('1');
  await button(page, 'prepare state').click();
  await page.getByLabel('rendering mode').selectOption('current');
  await expect(page.getByText('no current resolved')).toBeVisible();
  await page.getByLabel('frequency ωz', { exact: true }).fill('0');
  await expect(button(page, 'prepare state')).toBeDisabled();
});

test('does not commit an invalid formula or a partial time step', async ({ page }) => {
  await page.getByLabel('potential model').selectOption('custom');
  const formula = page.getByLabel('potential formula');
  const apply = button(page, 'apply formula');
  await formula.fill('sqrt(-1)');
  await apply.click();
  await expect(page.getByRole('alert')).toContainText('invalid V');
  await formula.fill('sqrt(0.001-t)');
  await apply.click();
  await expect(page.getByRole('alert')).toHaveCount(0);
  const initial = await fieldImage(page);
  await button(page, 'run').click();
  await expect(page.getByRole('alert')).toContainText('invalid V');
  await expect(button(page, 'run')).toBeVisible();
  await expect(page.getByText('0.000', { exact: true })).toBeVisible();
  await button(page, 'dismiss error').click();
  expect((await fieldImage(page)).equals(initial)).toBe(true);
  await formula.fill('0.5*y^2');
  await apply.click();
  await button(page, 'profile along y').click();
  await expect(page.getByRole('img', { name: 'sampled potential along y' })).toBeVisible();
  await button(page, 'step forward').click();
  await expect(page.getByText('0.008', { exact: true })).toBeVisible();
});

test('remembers edits to individual potential models across switches', async ({ page }) => {
  const select = page.getByLabel('potential model');
  await expect(select.locator('option')).toHaveCount(18);
  await select.selectOption('doubleSlit');
  await page.getByLabel('axis', { exact: true }).selectOption('y');
  await expect(page.getByRole('img', { name: 'sampled potential along z' })).toBeVisible();
  await page.getByLabel('slit width', { exact: true }).fill('1.25');
  await button(page, 'step forward').click();
  await select.selectOption('step');
  await button(page, 'plane barrier').click();
  await expect(page.getByLabel('thickness', { exact: true })).toBeVisible();
  await select.selectOption('doubleSlit');
  await expect(page.getByLabel('slit width', { exact: true })).toHaveValue('1.25');
  await expect(page.getByText('0.008', { exact: true })).toBeVisible();
  await button(page, 'reset model').click();
  await expect(page.getByLabel('axis', { exact: true })).toHaveValue('x');
});

test('preserves the wave when two equal packets cancel', async ({ page }) => {
  await button(page, 'reset ψ').click();
  await page.getByText('phase & widths', { exact: true }).click();
  await page.getByLabel('independent widths').check();
  await page.getByLabel('width σy', { exact: true }).fill('1.15');
  await button(page, 'add packet').click();
  await page.getByLabel('initial phase', { exact: true }).fill('-180');
  await button(page, 'add packet').click();
  await expect(page.getByRole('alert')).toContainText('these waves cancel');
  await expect(page.getByText('1.0000', { exact: true })).toBeVisible();
});

test('plots all potentials and runs a reproducible double slit and closed-wall comparison', async ({ page }) => {
  test.setTimeout(120_000);
  await button(page, 'all 18 models').click();
  const gallery = page.getByRole('group', { name: 'potential gallery' });
  await expect(gallery.getByRole('button')).toHaveCount(18);
  await expect(gallery.locator('svg')).toHaveCount(18);
  await button(page, 'double slit').click();
  await expect(page.getByText(/the current wave already/)).toBeVisible();
  const launch = button(page, 'run double slit experiment');
  for (const [openings, fraction] of [['both', '37.15%'], ['closed', '0.016%']]) {
    await page.getByLabel('openings', { exact: true }).selectOption(openings);
    if (openings === 'closed') await expect(page.getByText(/the wall changed/)).toBeVisible();
    await launch.click();
    await expect(page.getByLabel('rendering mode')).toHaveValue('slice');
    await expect(page.getByLabel('grid n')).toHaveValue('64');
    await expect(page.getByLabel('k0x')).toHaveValue('4.00');
    await expect(page.getByRole('img', { name: 'screen density along y' })).toBeVisible();
    await expect(page.getByText('1.750', { exact: true })).toBeVisible({ timeout: 50_000 });
    await expect(button(page, 'run')).toBeEnabled();
    await expect(page.getByText(fraction, { exact: true })).toBeVisible();
    await expect(page.getByText(/the wall changed/)).toHaveCount(0);
    await expect(page.getByText('1.750', { exact: true })).toBeVisible();
  }
});
