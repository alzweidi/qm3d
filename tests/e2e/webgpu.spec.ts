import { expect, test } from '@playwright/test';

// exercise the shader on a software adapter, even on machines with a gpu
test.use({ launchOptions: { args: ['--enable-unsafe-webgpu', '--use-angle=swiftshader'] } });

test('checks both complex components against the exact solution and the cpu worker', async ({ page }) => {
  await page.goto('/');
  const button = (name: string) => page.getByRole('button', { name, exact: true });
  await button('open lab').click();
  const lab = page.locator('dialog.lab');
  await lab.locator('[data-panel="compute"]').click();
  await expect(lab).toContainText('software webgpu detected');
  const select = (name: string) => lab.getByRole('combobox', { name, exact: true });
  await select('processor').selectOption('gpu');
  await select('initial state').selectOption('benchmark');
  await select('grid').selectOption('32');
  await lab.getByLabel('compute steps').fill('8');
  await lab.getByRole('checkbox', { name: /check every complex cell/ }).check();
  await button('run in worker').click();
  await expect(lab.locator('.compute-data')).toBeVisible({ timeout: 30_000 });
  await expect(lab.locator('.lab-column')).toContainText('webgpu · software');
  const value = async (label: string) =>
    Number(await lab.locator('.compute-data span').filter({ hasText: label }).locator('strong').innerText());
  const tolerance = await value('numerical tolerance');
  expect(tolerance).toBe(5e-6);
  expect(Math.abs(await value('relative ΔP'))).toBeLessThan(tolerance);
  expect(await value('complex l² error')).toBeLessThan(tolerance);
  expect(await value('relative l² vs cpu')).toBeLessThan(tolerance);
  expect(await page.pageErrors()).toEqual([]);
});
