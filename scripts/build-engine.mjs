import { execFileSync } from 'node:child_process';
import { copyFileSync, existsSync, readFileSync } from 'node:fs';
import { join } from 'node:path';
import { cargo } from './cargo.mjs';

const target = 'wasm32-unknown-unknown';
const dir = process.env.CARGO_TARGET_DIR || 'engine/target';
const binary = join(dir, target, 'release', 'qm3d.wasm');
const dest = 'src/engine/qm3d.wasm';
if (process.argv.includes('--native-tests')) {
  execFileSync(cargo, ['test','--manifest-path','engine/Cargo.toml','--locked'],{stdio:'inherit'});
} else {
  execFileSync(cargo, ['build', '--manifest-path', 'engine/Cargo.toml', '--locked',
  '--lib', '--release', '--target', target, '--target-dir', dir], {
    stdio: 'inherit',
    env: { ...process.env, RUSTFLAGS: [process.env.RUSTFLAGS, '-Ctarget-feature=+simd128'].filter(Boolean).join(' ') },
  });
  if (!existsSync(dest) || !readFileSync(binary).equals(readFileSync(dest))) {
    copyFileSync(binary, dest);
  }
  if (process.argv.includes('--cli')) {
    execFileSync(cargo, ['build', '--manifest-path', 'engine/Cargo.toml', '--locked',
      '--bin', 'qm3d-cli', '--release', '--target-dir', dir], { stdio: 'inherit' });
  }
}
