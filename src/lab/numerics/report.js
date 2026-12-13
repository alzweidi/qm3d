import { waveChecksum } from '../detector/model.js';

// the notebook holds the input wave. keep a checksum of the output planes
// in the report so a replay can verify them without duplicating the data.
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
