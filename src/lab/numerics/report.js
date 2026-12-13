import { waveChecksum } from '../detector/model.js';

// Reports pair with the exact field saved from Notebook. Leave both large
// output planes out of the JSON, but include their checksum for replay.
export function accuracyReport(snapshot,method,settings,result) {
  const { N, L, time, dt, wave, model, mass, absorbing, absorbFrac, absorbStrength, order } = snapshot;
  const { real, imaginary, ...data } = result;
  if (real && imaginary) data.waveFnv1a = waveChecksum(result);
  return {
    format:'qm3d-accuracy', version:1, method,
    settings:method === 'longRun' ? {runSteps:settings.runSteps ?? 128,unsplit:settings.unsplit ?? true} : settings,
    precision:'float64', units:'hbar=1',
    input:{
      N, L, time, dt, wave, model, mass, absorbing, absorbFrac, absorbStrength, order,
      waveFnv1a:waveChecksum(snapshot),
    },
    result:data,
  };
}

export function exportReport(snapshot,method,settings,result) {
  const report = JSON.stringify(accuracyReport(snapshot,method,settings,result),null,2);
  const url = URL.createObjectURL(new Blob([report],{type:'application/json'}));
  const link = document.createElement('a');
  link.href = url;
  link.download = 'qm3d-' + method + '.json';
  link.click();
  setTimeout(() => URL.revokeObjectURL(url),30000);
}
