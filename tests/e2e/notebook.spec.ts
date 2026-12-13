import { test, expect, type Page } from '@playwright/test';
import { readFile } from 'node:fs/promises';
import { decodeState } from '../../src/lab/state.js';

const button = (page: Page, name: string) => page.getByRole('button', { name, exact: true });
const lab = (page: Page) => page.getByRole('dialog', { name: 'qm3d lab' });

async function openNotebook(page: Page) {
  await button(page, 'open lab').click();
  await lab(page).locator('[data-panel="notebook"]').click();
}

async function save(page: Page) {
  await openNotebook(page);
  const download = page.waitForEvent('download');
  await button(page, 'save experiment').click();
  const saved = await download;
  await button(page, 'simulator').click();
  await expect(lab(page)).toBeHidden();
  return saved.path();
}

async function restore(page: Page, file: string) {
  await openNotebook(page);
  await lab(page).locator('input[type=file]').setInputFiles(file);
  await expect(lab(page)).toBeHidden();
  await expect(button(page, 'run')).toBeEnabled();
}

async function readWave(file: string) {
  const bytes = await readFile(file);
  return decodeState(bytes.buffer.slice(bytes.byteOffset, bytes.byteOffset + bytes.byteLength));
}

// Compare two captures in the same browser, excluding controls and focus rings.
async function fieldImage(page: Page) {
  const box = await page.locator('.viewport canvas').boundingBox();
  if (!box) throw new Error('simulation canvas unavailable');
  const size = Math.floor(0.65 * Math.min(box.width, box.height));
  const x = Math.floor(box.x + (box.width - size) / 2);
  const y = Math.floor(box.y + (box.height - size) / 2);
  return page.screenshot({ clip: { x, y, width: size, height: size } });
}

test.beforeEach(async ({ page }) => {
  page.setDefaultTimeout(12000);
  await page.goto('/');
  await expect(button(page, 'open lab')).toBeVisible({ timeout: 20000 });
});

test.afterEach(async ({ page }) => {
  expect(await page.pageErrors()).toEqual([]);
  expect((await page.consoleMessages()).filter(m => m.type() === 'error').map(m => m.text())).toEqual([]);
});

test('restoring a beam under a changed wall preserves the warning about its original preparation', async ({ page }) => {
  await page.getByLabel('potential model').selectOption('doubleSlit');
  await button(page, 'run double slit experiment').click();
  await button(page, 'pause').click();
  const openings = page.getByLabel('openings', { exact: true });
  const warning = page.getByText(/the wall changed/);
  await expect(openings).toHaveValue('both');
  await expect(warning).toHaveCount(0);
  await openings.selectOption('closed');
  await expect(warning).toBeVisible();
  const file = await save(page);
  await button(page, 'reset ψ').click();
  await expect(warning).toHaveCount(0);
  await restore(page, file);
  await expect(openings).toHaveValue('closed');
  await expect(warning).toBeVisible();
});

test('restoring a dispersed packet preserves the initial density scale in points view', async ({ page }) => {
  await page.getByLabel('load starting wave').selectOption('gaussian');
  await page.getByLabel('rendering mode').selectOption('points');
  const prepared = await fieldImage(page);
  for (let i = 0; i < 12; i++) await button(page, 'step forward').click();
  const telemetry = page.locator('.telemetry');
  await expect(telemetry).toContainText('t = 0.094');
  await expect(page.getByLabel('rendering mode')).toHaveValue('points');
  const before = await fieldImage(page);
  expect(before.equals(prepared)).toBe(false);
  const readings = await telemetry.innerText();
  const file = await save(page);
  await button(page, 'reset ψ').click();
  await expect(telemetry).toContainText('p = 0.0000');
  await restore(page, file);
  await expect(telemetry).toHaveText(readings, { useInnerText: true });
  await expect(page.getByLabel('rendering mode')).toHaveValue('points');
  await expect.poll(async () => (await fieldImage(page)).equals(before)).toBe(true);
});

for (const [wall,preset] of [['finite','run 3d preset'],['hard','run with hard wall']]) {
  test(`continuing an absorbing slit beam in compute gives the same wave and stop time as manual steps (${wall})`, async ({ page }) => {
    await button(page, 'open lab').click();
    await button(page, preset).click();
    await button(page, 'pause').click();
    const file = await save(page);
    const initial = await readWave(file);
    expect(initial.remaining).toBeGreaterThan(8);

    await button(page, 'open lab').click();
    await lab(page).locator('[data-panel="compute"]').click();
    const processor = lab(page).getByRole('combobox', { name: 'processor' });
    if (wall === 'finite') await processor.selectOption('cpu');
    else await expect(processor).toBeDisabled();
    await expect(processor).toHaveValue('cpu');
    await lab(page).getByLabel('compute steps').fill('8');
    await button(page, 'run in worker').click();
    await button(page, 'open result in simulator').click();
    const result = await readWave(await save(page));
    expect(result.remaining).toBe(initial.remaining - 8);
    expect(result.time + result.remaining * result.dt).toBe(1.75);
    expect(result.initialPeak).toBe(initial.initialPeak);
    expect(result.beamChanged).toBe(false);

    await restore(page, file);
    for (let i = 0; i < 8; i++) await button(page, 'step forward').click();
    const manual = await readWave(await save(page));
    for (const key of ['time', 'mass', 'dt', 'order', 'absorbing', 'absorbFrac', 'absorbStrength', 'model', 'remaining'])
      expect(result[key], key).toEqual(manual[key]);
    for (const key of ['real', 'imaginary'])
      expect(Buffer.from(result[key].buffer).equals(Buffer.from(manual[key].buffer)), key).toBe(true);
  });
}
