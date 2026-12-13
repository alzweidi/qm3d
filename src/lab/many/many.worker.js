import { loadEngine } from '../../engine/wasm.js';
import { solveChain } from './chain.js';

self.onmessage = async ({data}) => {
  try {
    const result = solveChain(await loadEngine(),data);
    self.postMessage({ result });
  } catch (err) {
    self.postMessage({ error:err.message });
  }
};
