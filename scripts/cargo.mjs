import { existsSync } from 'node:fs';
import { homedir } from 'node:os';
import { join } from 'node:path';

// desktop shells can launch npm without rustup's bin directory on PATH.
const exe = process.platform === 'win32' ? 'cargo.exe' : 'cargo';
const rustup = join(process.env.CARGO_HOME || join(homedir(), '.cargo'), 'bin', exe);
export const cargo = process.env.CARGO || (existsSync(rustup) ? rustup : exe);
