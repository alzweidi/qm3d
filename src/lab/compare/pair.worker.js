import { bootEngine } from '../../engine/boot.js';
import { makeComparison } from './analysis.js';

let pair;
self.onmessage = async ({ data }) => {
  try {
    await bootEngine();
    if (data.snapshot) {
      pair = makeComparison(data.snapshot, data.alternate);
      return;
    }
    if (data.take != null) {
      const state = pair.state(data.take);
      self.postMessage({ state }, [state.real.buffer, state.imaginary.buffer]);
      return;
    }
    if (data.steps) pair.step(data.steps);
    self.postMessage({ frame: pair.frame(data.options) });
  } catch (e) {
    pair = null;
    self.postMessage({ error: e.message });
  }
};
