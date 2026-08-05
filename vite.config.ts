/// <reference types="vitest/config" />
import { defineConfig } from 'vite';
import react from '@vitejs/plugin-react';

// GitHub Pages project page: served from <user>.github.io/vantage-com/, so
// every asset URL must be prefixed with this base path.
export default defineConfig({
  base: '/vantage-com/',
  plugins: [react()],
  test: {
    environment: 'jsdom',
    setupFiles: ['./src/test/setupTests.ts'],
    globals: true,
    css: true,
    // The golden fixtures under fixtures/ are read with node:fs from model
    // tests, so they must not be tracked as watched source modules.
    exclude: ['node_modules/**', 'dist/**'],
  },
});
