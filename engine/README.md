# qm3d in rust

The native library and command line runner solve the three-dimensional, single-particle Schrödinger equation in units with ħ = 1. The runner needs a Rust toolchain to build. The resulting binary runs independently of Node, the browser and the web app.

From the repository root, build once and run the examples.

```sh
cargo build --release --locked --manifest-path engine/Cargo.toml --bin qm3d-cli
engine/target/release/qm3d-cli engine/examples/oscillator.json
engine/target/release/qm3d-cli engine/examples/slits.json
engine/target/release/qm3d-cli engine/examples/batch.json
```

[The oscillator](examples/oscillator.json) has continuum energy 2.875. Check its energy and probability after 100 steps. [The slit example](examples/slits.json) launches a tapered incident packet towards an impenetrable screen. [The batch](examples/batch.json) shows a driven field, polynomial propagation and box eigenstates.

## using the library

use `qm3d = { path = "../qm3d/engine" }` in a neighbouring crate. the [tested simulation example](src/simulation.rs) creates a field and two wave arrays, advances the clock and measures the result. `Simulation::measure` uses the active boundary for energy. `Simulation::reset` accepts a new wave and time without renormalising it. after a field sampling error the native simulation retains the last completed step. a browser batch publishes its output only on success.

[diagnostics and spin](diagnostics.md) describes the library functions beyond the cli. [scientific methods](src/methods.rs) includes hamiltonian actions, grid transfer, local time-step control and eigenmodes. use [the validation guide](../usage/validation.md#engine-benchmarks) to compare implementations.

## running a job

Pass a UTF-8 JSON object or an array of independent jobs via a file, stdin or `-`. Results go to stdout in input order. Errors go to stderr and set exit status 2. The runner checks the whole batch before writing results. Keep batches small when exporting dense waves.

```sh
echo '{"n":32,"length":12,"dt":0.003,"steps":100,"model":{"id":"harmonic"}}' | engine/target/release/qm3d-cli
```

| key | default | meaning |
| --- | --- | --- |
| `n`, `length` | 32, 12 | cells per side and side length. use a power of two from 2 to 128 |
| `mass`, `time` | 1, 0 | positive mass and initial absolute time |
| `dt`, `steps` | 0.003, 1 | step size and count. use zero steps with `split` to inspect the initial state |
| `method`, `order` | `split`, 2 | second-order splitting or fourth order for closed static periodic fields |
| `width`, `strength` | 0, 0 | absorbing layer width as a fraction of each side and strength. set both positive to enable. width must reach a cell centre and be at most 0.5 |
| `model` | `{"id":"free"}` | potential, centre and optional hard boundary |
| `initial` | `{"kind":"gaussian"}` | initial state, omitted when supplying a wave |
| `incident` | false | taper a freshly prepared state on the incident side of a double slit and renormalise |
| `includeWave` | false | return both components or the real eigenvectors in spectrum mode |
| `timing` | false | return setup, solver and measurement times in milliseconds, excluding JSON and file I/O |

Periodic evolution uses a Fourier kinetic step. A driven potential is evaluated at the midpoint of each step, with the output field evaluated at the final time. Negative `dt` is supported for closed fixed-step evolution. The absorbing layer damps the amplitude and therefore decreases total probability. The hard box uses an odd extension at the boundary faces. Hard slits use a compact finite-difference kinetic operator on contiguous accessible cells.

### other methods

- `"method":"adaptive"` advances by `steps * dt` using a positive initial step and local error control. Set `tolerance` (default 1e-7) and `maxAttempts` (10000). The result includes attempts, rejections, largest accepted estimate, minimum and maximum accepted steps and a `suspect` flag for potentially undersampled driving. Repeat the run with a smaller starting step when this flag is set.
- `"method":"chebyshev"` uses a polynomial expansion over the interval `steps * dt` for a static closed Hamiltonian.
- `"method":"spectrum"` finds low real eigenmodes of a static closed system. Use `n` from 4 to 64, `count` from 1 to 7 (default 3), `maxIterations` (150) and `tolerance` (1e-8). Omit the initial wave. Each mode reports energy, residual and convergence. Reaching the iteration limit can return unconverged modes. Check each residual before using a mode.

### potentials and states

Use the web app's case-sensitive model ids and parameter names. The [field definitions](src/fields.rs) list defaults and bounds. Numbers are in world units. `centre` defaults to `[0,0,0]`. The CLI accepts `axis` as `x`, `y` or `z`, `axes` as an ordered subset such as `xz`, and `openings` as `both`, `negative`, `positive` or `closed`.

```json
{
  "model": {
    "id": "doubleSlit",
    "centre": [0, 0, 0],
    "params": { "axis": "x", "openings": "both", "width": 1.5, "gap": 1.5, "slitWidth": 1.125 },
    "hardWall": true
  },
  "initial": { "kind": "packet", "centre": [-3, 0, 0], "widths": [0.65, 2, 1], "k": [3, 0, 0] },
  "incident": true
}
```

Only `free` and `doubleSlit` support `hardWall`. A hard screen removes blocked cells and ignores the finite barrier height. A finite screen permits tunnelling. Check that the grid resolves the openings and the strip. The hard wall requires zero wave amplitude on every excluded cell.

The built-ins are `free`, `step`, `barrier`, `box`, `sphere`, `harmonic`, `doubleWell`, `gaussian`, `coulomb`, `lattice`, `force`, `doubleSlit`, `morse`, `ring`, `yukawa`, `doubleBarrier` and `constant`. For custom fields, use a model such as `{"id":"custom","source":"0.5*r^2 + x*sin(t)"}`. The symbols `x y z r t pi` use global box coordinates. The grammar accepts arithmetic, right-associative powers, parentheses, `min max abs sqrt log exp step sin cos tan sinh cosh tanh`. The limits are 256 UTF-16 code units, 96 tokens and finite sampled values within ±10⁶.

Use `initial.kind` of `gaussian`, `orbital`, `collision`, `vortex`, `linked` or `trefoil` for the built-in examples. A `packet` takes three-vectors `centre`, `widths` and `k`, and an optional `phase` in radians. Widths are standard deviations of the untruncated probability density. An `oscillator` takes `numbers` from 0 to 6 on each axis and requires a harmonic field with positive frequencies.

## inspecting or resuming a run

The output includes `time` and `observables`. Energy, position, momentum and spreads are conditional on surviving probability. The momentum statistics and `highK` fraction use a periodic Fourier transform of the released state. Hard-wall energy uses the confined Hamiltonian. `highK` counts probability with any Fourier index at least 80% of the Nyquist magnitude.

With `includeWave`, copy the output's `wave` and `time` into the next job, keeping the grid and physical parameters. Remove `initial` and `incident`. Each of `wave.real` and `wave.imaginary` is a flat array of n³ doubles indexed by `x + n*(y + n*z)`. Cell j lies at `−length/2 + (j+0.5)*length/n`. The runner preserves the input norm, including any prior loss to absorption. This JSON format is separate from the web app's binary experiment files.

Use double precision throughout and retain the input JSON alongside its output. Repeat calculations at smaller `dt`, finer spacing and larger physical volume independently. Agreement between implementations checks the code, while convergence under refinement tests the physical resolution.

## checks and benchmarks

```sh
cargo test --locked --manifest-path engine/Cargo.toml
npm run engine:build
node scripts/bench-fields.mjs --native
node scripts/bench-engine.mjs
```

The benchmark scripts require the web project's dependencies and the release binary built above. The fields benchmark compares every grid value and wave component against the JavaScript reference. It measures model sampling, the initial states, packet injection and oscillator preparation on 32³ and 64³ grids. The native sweep adds ten steps on 16³ for each potential and both hard boundaries. Timings are medians after warm-up. The engine benchmark covers larger evolution runs.
