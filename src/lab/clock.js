// the notebook must be able to save every time the solver can reach
export const MAX_TIME = 1e8;

export function checkedTime(t) {
  if (!Number.isFinite(t) || t < 0 || t > MAX_TIME) {
    throw new RangeError('time outside the notebook range (0 to 100000000)');
  }
  return t;
}
