// tests can switch engines without replacing the worker's module cache
export let engine;
export const activeEngine = () => engine;
export function setEngine(next) { engine = next; }
