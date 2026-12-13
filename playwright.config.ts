import { defineConfig } from '@playwright/test';

const ci = !!process.env.CI;
const baseURL = ci ? 'http://127.0.0.1:4173' : 'http://localhost:5173';

export default defineConfig({
  testDir: 'tests/e2e',
  // split by test so the cases in app.spec.ts can run on separate machines
  fullyParallel: true,
  workers: ci ? 1 : 2,
  forbidOnly: ci,
  retries: 0,
  globalTimeout: ci ? 8 * 60_000 : undefined,
  timeout: 60_000,
  reporter: ci ? [['list'], ['html', { open: 'never' }]] : 'list',
  expect: {
    timeout: ci ? 12_000 : 5_000,
    toHaveScreenshot: {
      pathTemplate: '{testDir}/{testFileDir}/{testFileName}-snapshots/{arg}{ext}',
    },
  },
  use: {
    baseURL,
    viewport: { width: 1280, height: 800 },
    // keep the layout and solver grid intact. visual comparisons use native resolution.
    deviceScaleFactor: ci ? 0.25 : 1,
    colorScheme: 'dark',
    screenshot: 'only-on-failure',
    trace: { mode: 'retain-on-failure', screenshots: false },
    channel: ci ? undefined : 'chromium',
  },
  webServer: {
    command: ci
      ? 'npm run preview -- --host 127.0.0.1 --port=4173 --strictPort'
      : 'npm run dev -- --port=5173 --strictPort',
    url: baseURL,
    reuseExistingServer: !ci,
    timeout: 60_000,
  },
});
