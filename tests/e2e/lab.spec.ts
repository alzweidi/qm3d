import { test, expect, type Page } from '@playwright/test';

const button = (page: Page, name: string) => page.getByRole('button', { name, exact: true });
const lab = (page: Page) => page.getByRole('dialog', { name: 'qm3d lab' });
const tab = (page: Page, id: string) => lab(page).locator('[data-panel="' + id + '"]').click();
async function open(page: Page) {
  await button(page, 'open lab').click();
  await expect(lab(page)).toBeVisible();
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

test('loads an experiment, restores the exact saved clock and field, and rejects a corrupt file', async ({ page }) => {
  await button(page, 'step forward').click();
  await open(page);
  await tab(page, 'notebook');
  const download = page.waitForEvent('download');
  await button(page, 'save experiment').click();
  const saved = await download;
  expect(saved.suggestedFilename()).toBe('wave.qm3d');
  await tab(page, 'experiments');
  await lab(page).getByRole('button', { name: /tunnelling/ }).click();
  await button(page, 'load in 3d').click();
  await expect(page.getByLabel('grid n')).toHaveValue('64');
  await expect(page.getByLabel('potential model')).toHaveValue('barrier');
  await expect(page.locator('.telemetry')).toContainText('t = 0.000');
  await open(page);
  await tab(page, 'notebook');
  const file = lab(page).locator('input[type=file]');
  await file.setInputFiles({ name: 'bad.qm3d', mimeType: 'application/octet-stream', buffer: Buffer.from('bad') });
  await expect(lab(page).getByRole('alert')).toContainText('file size');
  await file.setInputFiles(await saved.path());
  await expect(lab(page)).toBeHidden();
  await expect(page.getByLabel('grid n')).toHaveValue('32');
  await expect(page.getByLabel('potential model')).toHaveValue('free');
  await expect(page.locator('.telemetry')).toContainText('t = 0.008');
  await expect(page.getByLabel('rendering mode')).toHaveValue('volume');
});

test('steps paired simulations on one clock, inspects a surface and keeps the second state', async ({ page }) => {
  await open(page);
  await tab(page, 'compare');
  await expect(lab(page).locator('canvas')).toHaveCount(2);
  const view = lab(page).getByRole('combobox', { name: 'compare', exact: true });
  await view.selectOption('pair');
  await button(page, 'one step').click();
  await expect(lab(page).getByText('t = 0.0078125', { exact: true })).toBeVisible();
  await tab(page, 'notebook');
  await tab(page, 'compare');
  await expect(view).toHaveValue('pair');
  await expect(lab(page).getByText('t = 0.0078125', { exact: true })).toBeVisible();
  await view.selectOption('landscape');
  await expect(lab(page).getByText(/potential energy at z/)).toBeVisible();
  await button(page, 'use wave b').click();
  await expect(page.getByLabel('potential model')).toHaveValue('harmonic');
  await expect(page.locator('.telemetry')).toContainText('t = 0.008');
  await open(page);
  await tab(page, 'spectrum');
  await expect(button(page, 'prepare state 0')).toBeEnabled({ timeout: 25000 });
  await button(page, 'prepare state 0').click();
  await expect(page.getByLabel('absorb outgoing waves')).not.toBeChecked();
  await expect(page.locator('.wave-picker')).toContainText('eigenstate');
});

test('rewinds an absorbing run, plots history and clips the view without changing time', async ({ page }) => {
  await page.locator('summary').filter({ hasText: 'playback' }).click();
  await page.getByLabel('record timeline').check();
  await page.locator('summary').filter({ hasText: 'observables' }).click();
  for (let i = 0; i < 3; i++) await button(page, 'step forward').click();
  await expect(page.getByLabel('energy history')).toBeVisible();
  await button(page, 'rewind').click();
  await expect(page.locator('.telemetry')).toContainText('t = 0.016');
  await page.getByLabel('timeline', { exact: true }).press('Home');
  await expect(page.locator('.telemetry')).toContainText('t = 0.000');
  await page.locator('summary').filter({ hasText: 'display' }).click();
  await page.getByLabel('clip wave').selectOption('x');
  await page.getByLabel('keep positive side').check();
  await expect(page.locator('.telemetry')).toContainText('p = 1.0000');
  await button(page, 'step forward').click();
  await expect(page.getByLabel('timeline', { exact: true })).toHaveAttribute('max', '1');
});

test('sends an accuracy run to the simulator and resumes it with the cpu worker', async ({ page }) => {
  await open(page);
  await tab(page, 'numerics');
  await expect(lab(page).getByText('relative wave difference')).toBeVisible({ timeout: 20000 });
  await button(page, 'absorber').click();
  await button(page, 'run check').click();
  await expect(lab(page).getByText('normal incidence')).toBeVisible({ timeout: 10000 });
  await button(page, 'adaptive run').click();
  await button(page, 'run check').click();
  await button(page, 'use evolved wave').click();
  await expect(page.locator('.telemetry')).toContainText('t = 0.063');
  await open(page);
  await tab(page, 'compute');
  await lab(page).getByRole('combobox', { name: 'processor', exact: true }).selectOption('cpu');
  await button(page, 'run in worker').click();
  await button(page, 'open result in simulator').click();
  await expect(page.locator('.telemetry')).toContainText('t = 0.125');
  await expect(page.getByLabel('absorb outgoing waves')).toBeChecked();
});

test('carries slit settings to the detector and keeps earlier counts until the optics change', async ({ page }) => {
  await open(page);
  const dialog = lab(page);
  const spacing = dialog.getByLabel('slit spacing / width');
  const phase = dialog.getByLabel('relative phase');
  await spacing.fill('4.3');
  await phase.fill('0.31');
  await button(page, 'mark both paths').click();
  await button(page, 'open detector').click();
  await expect(dialog.getByLabel('centre spacing')).toHaveValue('4.3');
  await expect(dialog.getByLabel('right slit phase')).toHaveValue('55.8');
  await expect(dialog.getByLabel('which-path information')).toHaveValue('1');
  const visibility = dialog.locator('.det-contrast span');
  await expect(visibility).toHaveText('0%');
  await button(page, '+1,000').click();
  const totals = dialog.locator('.det-totals');
  await expect(totals.locator('strong').first()).toHaveText('1,000');
  const recorded = await totals.textContent();
  await tab(page, 'notebook');
  await tab(page, 'detector');
  await expect(totals).toHaveText(recorded!);
  await tab(page, 'experiments');
  await expect(phase).toHaveValue('0.31');
  await button(page, 'open detector').click();
  await expect(totals).toHaveText(recorded!);
  await tab(page, 'experiments');
  await button(page, 'indistinguishable').click();
  await button(page, 'open detector').click();
  await expect(visibility).toHaveText('100%');
  await expect(totals.locator('strong').first()).toHaveText('0');
});

test('warns about an undersampled drive and continues the same time-dependent field in compute', async ({ page }) => {
  await page.getByLabel('potential model').selectOption('custom');
  const drive = '16*cos(2*pi*x/10)*cos(2048*pi*t)';
  await page.getByLabel('potential formula').fill(drive);
  await button(page, 'apply formula').click();
  await open(page);
  await tab(page, 'numerics');
  await expect(lab(page).getByText('unreliable', { exact: true })).toBeVisible({ timeout: 30000 });
  await tab(page, 'compute');
  const cpu = lab(page).getByRole('combobox', { name: 'processor', exact: true });
  await expect(cpu).toBeEnabled();
  await expect(lab(page).getByText(/both half steps use the field at the midpoint/)).toBeVisible();
  await cpu.selectOption('cpu');
  await expect(lab(page).getByRole('combobox', { name: 'initial state' })).toHaveValue('live');
  await button(page, 'run in worker').click();
  await button(page, 'open result in simulator').click();
  await expect(page.getByLabel('potential formula')).toHaveValue(drive);
  await expect(page.locator('.telemetry')).toContainText('t = 0.063');
  await expect(page.getByLabel('absorb outgoing waves')).toBeChecked();
});

test('distinguishes a converged grid eigenstate from an unresolved harmonic trap', async ({ page }) => {
  await page.getByLabel('potential model').selectOption('harmonic');
  await page.getByLabel('domain l', { exact: true }).fill('16');
  await page.getByLabel('mass m', { exact: true }).fill('5');
  for (const a of 'xyz') await page.getByLabel('frequency ω' + a, { exact: true }).fill('3');
  await open(page);
  await tab(page, 'spectrum');
  await expect(lab(page).locator('.spectrum-caution')).toContainText('check spatial accuracy', { timeout: 20000 });
  await expect(lab(page).getByText('4.5', { exact: true })).toBeVisible();
  await expect(lab(page).getByText('26.13%', { exact: true })).toBeVisible();
  await button(page, 'simulator').click();
  await page.getByLabel('grid n').selectOption('64');
  await open(page);
  await tab(page, 'spectrum');
  await lab(page).getByRole('combobox', { name: 'states', exact: true }).selectOption('1');
  await button(page, 'solve spectrum').click();
  await expect(button(page, 'prepare state 0')).toBeEnabled({ timeout: 25000 });
  await expect(lab(page).locator('.spectrum-caution')).toHaveCount(0);
  await expect(lab(page).getByText(/^0\.018[45]\d?%$/)).toBeVisible();
});

test('samples individual hits, switches to the paused wave, and fits the mobile screen', async ({ page }) => {
  await page.setViewportSize({ width: 375, height: 780 });
  await open(page);
  await button(page, 'open detector').click();
  await button(page, 'fire one').click();
  await button(page, '+1,000').click();
  await expect(lab(page)).toContainText('1,001');
  await lab(page).getByRole('combobox', { name: 'source', exact: true }).selectOption('snapshot');
  await button(page, '+1,000').click();
  await expect(lab(page)).toContainText('1,000');
  await tab(page, 'spin');
  await button(page, 'spin pair').click();
  for (const id of ['spin', 'experiments', 'compare', 'notebook', 'numerics', 'compute', 'detector']) {
    await tab(page, id);
    await expect(lab(page).locator('.lab-panel > :first-child')).toBeVisible();
    await expect(lab(page).locator('.lab-panel')).not.toHaveText(/^loading/);
    expect(await lab(page).evaluate(el => el.scrollWidth - el.clientWidth), id).toBeLessThanOrEqual(1);
  }
  await page.keyboard.press('Escape');
  await expect(lab(page)).toBeHidden();
  await expect(button(page, 'run')).toBeEnabled();
});

test('launches the 3d slit wall from a free-space lab session', async ({ page }) => {
  await open(page);
  await button(page, 'run 3d preset').click();
  await expect(page.getByLabel('potential model')).toHaveValue('doubleSlit');
  await expect(page.getByLabel('openings', { exact: true })).toHaveValue('both');
  await expect(page.getByLabel('grid n')).toHaveValue('64');
  await expect(page.getByRole('img', { name: 'screen density along y' })).toBeVisible();
  await button(page, 'pause').click();
  await button(page, 'sample this screen').click();
  await expect(lab(page).getByRole('combobox', { name: 'source', exact: true })).toHaveValue('snapshot');
  await expect(lab(page).getByLabel('detector normal')).toHaveValue('x');
  await expect(lab(page).getByLabel('position along x')).toHaveValue('46');
  await expect(lab(page).getByLabel('position along x')).toHaveAttribute('aria-valuetext', '3.625');
  await tab(page, 'compare');
  await lab(page).getByRole('combobox', { name: 'compare', exact: true }).selectOption('pair');
  await lab(page).getByRole('combobox', { name: 'b · potential' }).selectOption('doubleSlit');
  await expect(lab(page).getByText('b · closed wall')).toBeVisible();
  await button(page, 'use wave b').click();
  await expect(page.getByLabel('openings', { exact: true })).toHaveValue('closed');
  await expect(page.getByText(/the wall changed/)).toBeVisible();
});
