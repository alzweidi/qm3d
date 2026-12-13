import { loadEngine } from './wasm.js';
import { installEngine } from './periodic.js';

// choose the backend once per worker or page, before the first step
let ready;
export function bootEngine() {
  ready ??= loadEngine().then(installEngine).catch(error => {
    console.warn('using the javascript solver', error);
  });
  return ready;
}
