import { bootEngine } from '../../engine/boot.js';
import { adaptive, convergence } from './accuracy.js';
import { longRun } from './longRun.js';
import { benchmark } from './absorber.js';

const methods = { adaptive, convergence, benchmark, longRun };
self.onmessage = async ({data}) => {
  try {
    await bootEngine();
    const result = methods[data.method](data.snapshot,data.settings,status => self.postMessage({status}));
    self.postMessage({result}, result.real ? [result.real.buffer,result.imaginary.buffer] : []);
  } catch (error) {
    self.postMessage({error:error.message});
  }
};
