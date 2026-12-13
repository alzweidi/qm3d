import { adaptive, convergence } from './accuracy.js';
import { benchmark } from './absorber.js';

const methods = { adaptive, convergence, benchmark };
self.onmessage = ({data}) => {
  try {
    const result = methods[data.method](data.snapshot,data.settings,status => self.postMessage({status}));
    self.postMessage({result}, result.real ? [result.real.buffer,result.imaginary.buffer] : []);
  } catch (error) {
    self.postMessage({error:error.message});
  }
};
