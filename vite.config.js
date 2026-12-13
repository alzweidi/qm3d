import './scripts/build-engine.mjs'
import { defineConfig } from 'vite'
import react from '@vitejs/plugin-react'
import tailwindcss from '@tailwindcss/vite'

export default defineConfig({
  plugins: [react(), tailwindcss()],
  build: {
    rolldownOptions: {
      output: {
        codeSplitting: {
          groups: [
            { name: 'react', test: /\/node_modules\/(react|react-dom|scheduler)\// },
            { name: 'three-core', test: /\/three\/build\/three\.core\.js$/, priority: 1 },
            { name: 'three-renderer', test: /\/node_modules\/three\// },
          ],
        },
      },
    },
  },
  test: {
    environment: 'node',
    setupFiles: ['tests/setup.js'],
    include: ['tests/**/*.test.{js,jsx}'],
    coverage: {
      provider: 'v8',
      reporter: ['text-summary', 'html', 'lcov', 'json-summary'],
      include: ['src/**/*.{js,jsx}'],
      reportOnFailure: true,
      thresholds: {
        lines: 80,
        functions: 76,
        branches: 75,
        statements: 81,
        'src/physics/**/*.js': { 100: true },
        'src/lab/**/*.worker.js': { lines: 100 }
      }
    }
  }
})
