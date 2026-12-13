import { loadEngine } from './wasm.js';
import { installEngine } from './periodic.js';

// Choose the backend once per realm before any wave can advance.
let ready;
export function bootEngine() {
  ready ??= loadEngine().then(installEngine).catch(error => {
    console.warn('using the javascript solver', error);
  });
  return ready;
}
