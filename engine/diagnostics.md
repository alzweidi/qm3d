# measurement and spin APIs

`qm3d::diagnostics` uses separate real and imaginary arrays in x-fastest cell order, `i = x + n*(y + n*z)`. The wave uses cell-centred samples and ħ = 1. Arrays have `n³` elements. Native grids support powers of two from 2 to 128. Browser buffers support up to 64³. All physical reductions and transforms use double precision.

## measurements

- `measure` returns total surviving probability and conditional expectations. An empty wave gives `Ok(None)`. The Fourier kinetic energy assumes periodic boundaries. For confined simulations use the confined Hamiltonian for energy. The Fourier momentum distribution then represents sudden release.
- `current` returns the three consecutive volumes of the probability current. The first derivative assigns zero momentum to the unresolved Nyquist sign, while kinetic energy retains its squared momentum. The streamline renderer passes unit mass since it only uses directions.
- `confined_current` integrates the discrete continuity equation separately within each accessible segment. It returns the mean of adjacent face fluxes for display, with zero flux at hard faces.
- `detector::slits` reports mass beyond the wall, mass inside the material and an instantaneous downstream line density when a screen fits. The probe integrates along the slits. It samples a single instant.
- `detector::position` divides by the full surviving wave weight. Selecting a slice allows misses elsewhere in the box. `detector::diffraction` integrates the finite rectangular apertures over each pixel using eight-point Gauss–Legendre quadrature. See [detector geometry](../src/lab/detector/README.md).
- `detector::fire` takes cumulative probabilities, the existing counts and horizontal histogram, a seed or previous batch state, quantum efficiency and the next shot count. It updates the two histograms and returns the new state, hits in this batch and the latest hit if present.

## spin

`spin_models` implements precession, a split Gaussian beam, static flux through a ring and a dephasing pair. `Pair::condition` prepares the second spin for a chosen outcome of the first. For the [gradient pulse](../src/lab/spin/README.md), allocate four consecutive volumes and copy the orbital into the first two. `spin::pulse` overwrites them with the up branch and puts the down branch in the remaining two. Apply the same scalar evolution to both branches, starting at the same physical time. `spin::layers` traces over x and y. `spin::analyse` then returns survival, the reduced spin state, overlap, entropy and the selected analyser profiles. Use `spin::coefficients` and `spin::project` for pure output orbitals. Check the outcome probability before projection.

## checks and timing

From the repository root, run the individual diagnostics checks with a Rust toolchain, Wasm target and installed npm dependencies.

```sh
cargo test --locked --manifest-path engine/Cargo.toml --lib diagnostics
npx vitest run tests/unit/diagnostics.test.js
node scripts/bench-diagnostics.mjs --native
```

The benchmark compares Node JavaScript and Rust/Wasm on identical data, including copies. It alternates execution order, discards four warm-ups and reports eleven-sample medians. Each maximum scaled error is the largest absolute difference divided elementwise by max(1, |reference|). Current timings use the renderer’s float32 destination buffers. The parity tests also compare the double-precision currents directly. The optional native sweep compiles a release example, times 16,384 scalar evaluations per model and compares checksums. Those times exclude process startup and cover the native library only.

The browser uses the faster JavaScript path for y- and z-facing slit probes and short detector batches. Timing rows exercise the Rust implementation explicitly in those cases. Analytical spin plots and scalar analyser controls remain in JavaScript. The Wasm pulse path handles the whole wave, including both kicks, spectral checks, drift, branch overlaps and orbital projection.
