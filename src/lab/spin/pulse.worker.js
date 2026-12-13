import { bootEngine } from '../../engine/boot.js';
import { pulse } from './pulse.js';

self.onmessage = async ({ data }) => {
  try {
    await bootEngine();
    const result = pulse(data.snapshot, data.settings, step => self.postMessage({ step }));
    const { up, down } = result;
    self.postMessage({ result }, [up.real.buffer, up.imaginary.buffer, down.real.buffer, down.imaginary.buffer]);
  } catch (error) {
    self.postMessage({ error: error.message });
  }
};
