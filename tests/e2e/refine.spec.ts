import { readFile } from 'node:fs/promises';
import { test,expect } from '@playwright/test';

test('rust slit refinement compares the same physical screen, exports the result and preserves the paused wave',async ({page})=>{
  await page.goto('/');
  const button = (name:string)=>page.getByRole('button',{name,exact:true});
  await button('open lab').click();
  await page.locator('[data-panel="notebook"]').click();
  await expect(page.getByText('rust / wasm',{exact:true})).toBeVisible();
  await page.locator('[data-panel="experiments"]').click();
  await button('refine hard-slit preset').click();
  await button('run refinement').click();
  const results=page.getByRole('table',{name:'slit refinement results'});
  await expect(results).toContainText('28.56757%',{timeout:30000});
  await expect(results).toContainText('29.56998%');
  const [file]=await Promise.all([page.waitForEvent('download'), button('export slit report · json').click()]);
  const report=JSON.parse(await readFile(await file.path(),'utf8'));
  expect(report.rows[0].coarse.beyond).toBeCloseTo(0.2956827917548,12);
  expect(report.rows[1].screen).toHaveLength(128);
  expect(report.rows[1].steps*report.rows[1].dt).toBe(1.75);
  expect(report.sensitivity.timeSensitive).toBe(false);
  await page.setViewportSize({width:375,height:760});
  const panel=page.locator('.slit-study');
  await panel.getByLabel('openings').selectOption('closed');
  await expect(results).toHaveCount(0);
  await panel.getByLabel('repeat with half steps').uncheck();
  await button('run refinement').click();
  await expect(button('export slit report · json')).toBeEnabled({timeout:30000});
  await expect(results.getByRole('cell',{name:'0.00000%',exact:true})).toHaveCount(4);
  expect(await panel.evaluate(e=>e.scrollWidth-e.clientWidth)).toBeLessThanOrEqual(1);
  await button('simulator').click();
  await expect(page.locator('.telemetry')).toContainText('t = 0.000');
  await expect(page.locator('.telemetry')).toContainText('p = 1.0000');
  expect(await page.pageErrors()).toEqual([]);
});

test('a browser without wasm keeps the reference simulator and reports its backend', async ({page})=>{
  await page.route(/\.wasm(\?.*)?$/, route=>route.abort());
  await page.goto('/');
  const button=(name:string)=>page.getByRole('button',{name,exact:true});
  await button('step forward').click();
  await expect(page.locator('.telemetry')).not.toContainText('t = 0.000');
  await button('open lab').click();
  await page.locator('[data-panel="notebook"]').click();
  await expect(page.getByText('javascript',{exact:true})).toBeVisible();
  expect(await page.pageErrors()).toEqual([]);
});
