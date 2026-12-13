// Each web worker owns its instance and heap. Never cache a typed array
// across a call that might grow that heap.
let pending;
export function loadEngine() {
  pending ??= (async () => {
    const response = await fetch(new URL('./qm3d.wasm', import.meta.url));
    if (!response.ok) throw new Error('could not load the rust engine');
    return instantiateEngine(await response.arrayBuffer());
  })().catch(error => {
    pending = null;
    throw error;
  });
  return pending;
}

export async function instantiateEngine(bytes) {
  const { instance } = await WebAssembly.instantiate(bytes, {});
  return instance.exports;
}
