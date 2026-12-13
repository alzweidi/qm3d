import { readFile } from 'node:fs/promises';
import { test, expect, type Page } from '@playwright/test';

const button = (p: Page, name: string) => p.getByRole('button', { name, exact: true });
const lab = (p: Page) => p.getByRole('dialog', { name: 'qm3d lab' });
const tab = (page: Page, id: string) => lab(page).locator('[data-panel="' + id + '"]').click();
const open = (page: Page) => button(page, 'open lab').click();

test.beforeEach(async ({ page }) => {
  page.setDefaultTimeout(20000);
  await page.goto('/');
  await expect(button(page, 'open lab')).toBeVisible({ timeout: 20000 });
});
test.afterEach(async ({ page }) => {
  expect(await page.pageErrors()).toEqual([]);
  expect((await page.consoleMessages()).filter(m => m.type() === 'error').map(m => m.text())).toEqual([]);
});

test('the impenetrable closed wall has no exit signal, even after a full flight', async ({ page }) => {
  test.setTimeout(100000);
  await button(page, 'double slit').click();
  await page.getByLabel('openings', { exact: true }).selectOption('closed');
  await button(page, 'run with hard wall').click();
  await expect(page.getByText('1.750', { exact: true })).toBeVisible({ timeout: 70000 });
  await expect(button(page, 'run')).toBeEnabled();
  await expect(page.locator('.slit-readout strong')).toHaveText(['0%', '0%']);
  await button(page, 'sample this screen').click();
  await button(page, '+1,000').click();
  await expect(lab(page).locator('.det-totals strong').nth(1)).toHaveText('0');
  await tab(page, 'numerics');
  await expect(button(page, 'step & grid')).toBeDisabled();
  await tab(page, 'compute');
  await expect(lab(page).getByRole('combobox', { name:'processor' })).toHaveValue('cpu');
  await button(page, 'simulator').click();
  await button(page, 'return to finite wall').click();
  await expect(page.getByLabel('height', { exact: true })).toBeVisible();
});

test('both hard slits agree with the sine-basis check and preserve probability across display modes', async ({page}) => {
  test.setTimeout(100000);
  await open(page);
  await button(page, 'run with hard wall').click();
  await expect(page.getByText('1.750', {exact:true})).toBeVisible({timeout:70000});
  await expect(page.locator('.slit-readout strong')).toHaveText(['29.57%', '0%']);
  for (const mode of ['current','volume','surface','slice']) {
    await page.getByLabel('rendering mode').selectOption(mode);
    await expect(page.locator('.telemetry')).toContainText('p = 0.9750');
  }
  await open(page);
  await tab(page, 'notebook');
  await expect(lab(page)).toContainText('0.974982');
  await expect(lab(page)).toContainText('8.18696');
});

test('the revival opens at the analytical instant and solves the cubic spectrum', async ({ page }) => {
  await open(page);
  await lab(page).getByRole('button', { name: /wave revival/ }).click();
  await button(page, 'half revival').click();
  await button(page, 'open this instant in 3d').click();
  await expect(page.locator('.telemetry')).toContainText('t = 40.744');
  await expect(page.getByText('infinite box', {exact:true}).first()).toBeVisible();
  await expect(page.getByLabel('absorb outgoing waves')).not.toBeChecked();
  await button(page,'step forward').click();
  await expect(page.locator('.telemetry')).toContainText('p = 1.0000');
  await open(page);
  await tab(page,'spectrum');
  await button(page,'solve spectrum').click();
  await expect(button(page,'prepare state 0')).toBeEnabled({timeout:30000});
  const level = lab(page).getByRole('button',{name:'state 0',exact:true}).locator('span').nth(1);
  expect(Number(await level.textContent())).toBeCloseTo(3*Math.PI**2/128, 6);
  await button(page,'prepare state 0').click();
  await page.getByText('observables', {exact:true}).click();
  await expect(page.locator('.energy-lines')).toContainText('0.23132');
  await button(page,'release into free space').click();
  await expect(page.getByLabel('integrator')).toBeEnabled();
});

test('spin phase transfer, pair selection and conditional orbital return share one session', async ({page}) => {
  await open(page);
  await tab(page,'spin');
  await button(page,'aharonov–bohm').click();
  await lab(page).getByLabel('flux f in units of h/q').fill('1.26');
  await lab(page).getByLabel('path phase offset δ').fill('91');
  await button(page,'send phase to detector').click();
  await expect(lab(page).getByLabel('right slit phase')).toHaveValue('-175.4');
  await tab(page,'spin');
  await button(page,'3d pulse').click();
  await expect(button(page,'use + wave')).toBeEnabled();
  await lab(page).getByRole('combobox',{name:'spin preparation'}).selectOption('plus');
  await expect(lab(page).getByRole('img',{name:/resolved by spin outcome/})).toBeVisible();
  await tab(page,'notebook');
  await tab(page,'spin');
  await button(page,'use + wave').click();
  await expect(page.locator('.wave-picker')).toContainText('spin +');
  await expect(page.locator('.telemetry')).toContainText('t = 0.125');
  await expect(page.locator('.telemetry')).toContainText('p = 1.0000');
});

test('releases complex site amplitudes and reports the lattice window', async ({ page }) => {
  for(const [name,wave] of [['double well','well release'],['bloch oscillations','lattice release']]){
    await open(page);
    await lab(page).getByRole('button',{name:new RegExp(name)}).click();
    if(name==='bloch oscillations') await expect(lab(page).locator('.xp-beam')).toContainText('outside window');
    await button(page,'release into 3d').click();
    await expect(page.locator('.wave-picker')).toContainText(wave);
    await expect(page.getByLabel('potential model')).toHaveValue('free');
    await expect(page.locator('.telemetry')).toContainText('p = 1.0000');
    await button(page,'step forward').click();
    await expect(page.locator('.telemetry')).toContainText('t = 0.006');
  }
});

test('reports a tight harmonic trap against independently sampled 32, 64 and 128 grids', async ({ page }) => {
  test.setTimeout(120000);
  await button(page,'harmonic').click();
  await page.getByText('absorbing boundary',{exact:true}).click();
  await page.getByLabel('absorb outgoing waves').uncheck();
  await page.getByLabel('domain l',{exact:true}).fill('16');
  await page.getByLabel('mass m',{exact:true}).fill('5');
  for (const a of 'xyz') await page.getByLabel('frequency ω'+a,{exact:true}).fill('3');
  await page.getByText('oscillator eigenstate',{exact:true}).click();
  await button(page,'prepare state').click();
  await open(page);
  await tab(page,'numerics');
  const refine = lab(page).getByRole('checkbox',{name:'include 128³ reference'});
  await expect(refine).toBeEnabled({timeout:30000});
  await refine.check();
  await lab(page).getByRole('combobox',{name:'duration'}).selectOption('1');
  await button(page,'run check').click();
  const save=button(page,'export report · json');
  await expect(save).toBeVisible({timeout:65000});
  const file=page.waitForEvent('download');
  await save.click();
  const report=JSON.parse(await readFile(await (await file).path(),'utf8'));
  expect(report.format).toBe('qm3d-accuracy');
  expect(report.input.waveFnv1a).toBeTruthy();
  const grids = report.result.grids;
  expect(grids.map(g=>g.size)).toEqual([32,64,128]);
  expect(grids[0].values.energy).toBeGreaterThan(5.6);
  expect(grids[1].values.energy).toBeCloseTo(4.5,2);
  expect(grids[2].values.energy).toBeCloseTo(4.5,8);
  expect(grids[2].values.stationaryGap).toBeLessThan(0.000003);
  await lab(page).getByText('grid values at Δt/4').click();
  await expect(lab(page).getByRole('columnheader',{name:'128³',exact:true})).toBeVisible();
});
