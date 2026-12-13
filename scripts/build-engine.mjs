import { execFileSync } from 'node:child_process';
import { copyFileSync, existsSync, readFileSync } from 'node:fs';
import { homedir } from 'node:os';
import { join } from 'node:path';

const exe = process.platform === 'win32' ? 'cargo.exe' : 'cargo';
const rustup = join(process.env.CARGO_HOME || join(homedir(), '.cargo'), 'bin', exe);
const cargo = process.env.CARGO || (existsSync(rustup) ? rustup : exe);
const target = 'wasm32-unknown-unknown';
const dir = process.env.CARGO_TARGET_DIR || 'engine/target';
const binary = join(dir, target, 'release', 'qm3d.wasm');
const dest = 'src/engine/qm3d.wasm';
if (process.argv.includes('--native-tests')) {
  execFileSync(cargo, ['test','--manifest-path','engine/Cargo.toml','--locked'],{stdio:'inherit'});
} else {
  execFileSync(cargo, ['build', '--manifest-path', 'engine/Cargo.toml', '--locked',
  '--release', '--target', target, '--target-dir', dir], { stdio:'inherit' });
  if (!existsSync(dest) || !readFileSync(binary).equals(readFileSync(dest))) {
    copyFileSync(binary, dest);
  }
}
