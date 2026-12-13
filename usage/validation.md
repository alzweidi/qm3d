# validation and limits

checked 13 december 2026. the results below exercise particular preparations, domains and run times. for a new calculation, choose a quantity and an acceptable change in it before interpreting a plot.

## repeat a run

1. set up the wave. record the mass, box length, grid, time step, boundary and potential. in **lab → notebook**, save the paused wave as a `.qm3d` file.
2. in **accuracy**, choose a duration. on periodic grids, start with one step if using **include 128³ reference**. select **run check**, open the grid values and export the json report. the report identifies the starting arrays by checksum. keep the binary wave with it. hard-wall runs support adaptive time stepping and long runs on the original grid. for spatial refinement of the hard-slit preset use **lab → slit precision** and the [independent calculation](#independent-calculation) below.
3. compare your observable at the same physical time. check whether reducing the time step and refining the spatial grid still change it appreciably. the wave comparison also reports a difference after removing one overall phase. retain phase-sensitive comparisons for subsequent coherent combinations.
4. repeat with a larger box at similar cell size, and check the absorber separately. changing the domain resets the preparation. a finer interpolation of an already evolved wave cannot recover lost frequencies. the report records whether independent preparation was possible.
5. repeat on the cpu if using webgpu. the optional double-precision check compares every complex cell on grids up to 256³. large grids need a fresh preparation, suitable hardware and extra memory. agreement between processors says nothing about unresolved spatial features they share.

## numerical engines

[rust](../engine/README.md) owns the double-precision wave, clock, field and propagation operators for each batch. the browser reloads the caller’s wave at the start of each batch, including changes from the timeline, and only copies results back when the batch succeeds. periodic transforms work on pairs of lines. the last forward axis, kinetic phase and first inverse axis share the same line buffers. the hard-slit solver groups open intervals by length and reuses the tridiagonal factors.

the same library supports the standalone cli and webassembly. the browser also uses rust for state preparation, observables, probability currents, spin pulses, detector calculations, grid transfer, adaptive steps, off-grid probes, absorber trials, chebyshev evolution and the eigensolver. javascript still runs the interface, reports, scalar spin controls, smaller detector batches and y/z slit probes. the [javascript solver](../src/physics/) provides the independent comparison and the fallback for browsers without wasm simd. **notebook → live solver** shows the active propagator. the boson and slit refinement panels require wasm. webgpu uses separate single-precision shaders and a memory-bounded javascript reference at 128³ and 256³.

[backend tests](../tests/unit/wasm.test.js) compare every cell, including complex phase, after advancing identical inputs. the cases include time-dependent potentials, absorption, a fourth-order composition, three wall orientations and two sizes of infinite cube. the [continuation tests](../tests/e2e/notebook.spec.ts) check bitwise equality when moving a paused field to the cpu worker and back on the same browser. matching implementations can share errors. analytic cases, independent discretisations and refinement test different questions.

## engine benchmarks

these are local measurements on an apple m5 pro, 13 december 2026. each entry is median milliseconds per step on a 64³ grid. chromium 160 ran javascript and wasm in alternating order. each timed batch takes four steps from the same wave. the browser times include the wave copies. native times cover `Simulation::advance` and exclude cli startup, json, preparation and final measurements. the [benchmark](../scripts/bench-engine.mjs) warms each path and takes nine samples. timings vary with the machine, browser and other work on the system.

| 64³ case | javascript | wasm | native rust | wasm speedup |
| --- | ---: | ---: | ---: | ---: |
| free | 12.20 | 7.28 | 7.57 | 1.68× |
| harmonic | 12.28 | 7.05 | 8.68 | 1.74× |
| harmonic, fourth order | 36.85 | 21.45 | 23.39 | 1.72× |
| driven field | 26.70 | 12.48 | 11.02 | 2.14× |
| barrier with absorption | 12.20 | 7.20 | 7.95 | 1.69× |
| infinite cube | 54.68 | 16.75 | 18.61 | 3.26× |
| hard double slit | 12.70 | 6.48 | 6.11 | 1.96× |

the [32³ and 64³ results](./benchmarks/engine-chromium.json) and [128³ node results](./benchmarks/engine-128.json) cover seven cases each. the 128³ test uses five samples of two steps. across all three grids, the largest relative complex L² distance to javascript was below 2.7 × 10⁻¹⁴. this retains global phase and absorption. the benchmark checks exact clock agreement and requires both relative wave and probability differences below 10⁻¹². a shared discretisation error can pass all three checks.

a timing check also ran concurrently with the browser tests and the long javascript run. native harmonic evolution on 64³ took 21.37 ms per step against 19.17 ms in node in that run. both repeats with those jobs stopped passed all 14 timing comparisons. treat the medians as local measurements, especially when sharing a cpu.

the [scientific solver measurements](./benchmarks/methods.json) used three timed samples at 16³, 32³ and 64³. they cover the hamiltonian action, confined energy, grid transfer, adaptive runs, chebyshev propagation and spectra. for the eigenproblem, compare energies and residuals since degenerate modes allow multiple equivalent bases. see the [solver benchmarks](../src/lab/numerics/README.md#repeat-the-checks) and [diagnostics](../engine/diagnostics.md) for what each timing includes.

```sh
npm run engine:bench
node scripts/bench-engine.mjs --browser --strict
node scripts/bench-engine.mjs --large
npm run engine:bench:all
```

`--browser` requires playwright chromium. `--large` uses node and exports dense 128³ waves. `--strict` fails when either rust median exceeds javascript. use it on a quiet machine. ci checks numerical tolerances and archives the timings without a wall-clock threshold on shared runners.

## a trap that fooled a residual check

use the oscillator ground state with m = 5, all three frequencies 3, L = 16, absorption off and an initial 32³ grid. prepare the analytical wave in the simulator. choose one base step of 0.02 and enable the third grid. each grid samples the analytical wave independently. the values below use four substeps of 0.005.

| grid | mean energy | relative wave error against exact phase |
| --- | ---: | ---: |
| 32³ | 5.70180673 | 0.02664 |
| 64³ | 4.50084565 | 0.000276 |
| 128³ | 4.50000000003 | 0.00000223 |

the unbounded value is 4.5. solving the *discrete eigenproblem* on the same 32³ grid gives a different wave with energy 5.676002. it has a small residual yet differs from the analytical energy by 26.13%. [browser regressions](../tests/e2e/research.spec.ts) check the exported values. [spectrum tests](../tests/unit/spectrum.test.js) check the eigenproblem.

## the two walls

both experiments use L = 16, m = 1, 64³ cells, a quartic absorbing layer of width 0.24 L and strength 8, and 224 steps of 1/128. the quantity is the probability in x ≥ 0.5 at t = 1.75, relative to the original total. a snapshot does not count every crossing or measure the asymptotic transmission coefficient.

| preparation | both slits open | closed |
| --- | ---: | ---: |
| finite barrier of height 30 | 37.1473% | 0.01625% |
| impenetrable wall | 29.5683% | 0% |

the finite barrier allows evanescent penetration. its periodic domain permits re-entry if the absorber is insufficient. the [finite-wall tests](../tests/unit/slits.test.js) include the closed control. the hard-wall run has reflecting outer faces behind its absorber. the incident gaussian is multiplied by a half-cosine taper over the last 0.5 length units before the wall and is zero from the incident face onwards. it is normalised once, before propagation. changing both the wall and the preparation prevents interpreting a difference between these rows as a pure tunnelling probability.

### numerical method

the [hard-wall operator](../src/physics/walls.js) decomposes each coordinate line into connected segments. excluded cells have no degrees of freedom. an odd ghost value places the zero of ψ on each cell face, including at the outer boundary. the dimensionless negative second-difference matrix D has diagonal 2, off-diagonals −1, and an extra 1 at each end. a one-cell segment has diagonal 4.

for the apertures each directional kinetic operator is T = (I − D/12)⁻¹ D / (2m Δx²). a step h applies (I + ihT/2)⁻¹(I − ihT/2) through a tridiagonal solve. each factor is unitary without damping. the symmetric step uses a half normal step, full transverse step, half normal step and full step parallel to the slits. the parallel term commutes with the others. absorbers act in symmetric half steps. time accuracy is second order. fourth-order spatial consistency in the smooth interior does not imply that rate at slit corners.

energy uses the same discrete operator as the spectrum. the directional continuity equation gives the difference of face currents from the action of T on ψ. the normal flux at a hard boundary is zero. the points, density samples and expectation values remain tied to the original complex arrays. a momentum spectrum describes release into a periodic box.

### independent calculation

run `python3 scripts/check-walls.py` with numpy. the [script](../scripts/check-walls.py) uses odd extensions and sine modes in place of the tridiagonal solver. separation of the parallel coordinate is exact for this initial state, wall and additive absorber. the compact column uses the simulator’s discrete eigenvalues and time factors and reproduces the 64³ result within 10⁻¹¹ in absolute probability. the sine column uses the sine kinetic energies directly with exponential time factors. both columns show probability beyond the two open slits at t = 1.75.

| cells per axis | steps | compact | sine |
| ---: | ---: | ---: | ---: |
| 64 | 224 | 29.56828% | 29.50343% |
| 64 | 448 | 29.56998% | 29.50710% |
| 128 | 896 | 28.56709% | 28.53480% |
| 128 | 1792 | 28.56757% | 28.53631% |
| 256 | 3584 | 28.15895% | 28.14518% |

the 64³ simulator differs from the finest sine result by **1.42 percentage points**. the last two sine resolutions still differ by 0.39 points. this is a sensitivity study. it gives no rigorous continuum error bar. the closed control checks isolation, which is a different question.

### refined hard-slit preset

choose **lab → slit precision → both**, enable **repeat with half steps** and select the finest grid. **export slit report · json** preserves both step sizes and the raw screen profiles. the calculation always starts from the standard preparation. a custom or evolved wave in the main view is unaffected. for a native run, from the repository root with the rust toolchain on your path, use

```sh
cargo run --release --manifest-path engine/Cargo.toml --example refine -- 64 128 256 384 512
cargo run --release --manifest-path engine/Cargo.toml --example refine -- --half 64 128 256 384 512
```

the [rust calculation](../engine/src/aperture.rs) evolves an xy array and a z line. this gives the same discrete evolution as a full 3d array for this separable preparation, wall and absorber. the mask and the slit edges are aligned with cell faces on every grid. at 64³ every choice of openings was compared with the [full 3d kernel](../engine/src/confined.rs) after 224 steps. the largest absolute difference in probability beyond the wall was below 1.3 × 10⁻¹⁴. both use the same compact line solve. repeat the comparison with `npm run engine:build` followed by [`node scripts/check-slit-transfer.mjs`](../scripts/check-slit-transfer.mjs). the numpy calculation above checks it independently.

| cells per axis | steps with Δt = Δx²/8 | beyond at Δt | beyond at Δt/2 |
| ---: | ---: | ---: | ---: |
| 64 | 224 | 29.568279% | 29.569982% |
| 128 | 896 | 28.567091% | 28.567572% |
| 256 | 3584 | 28.158946% | 28.159126% |
| 384 | 8064 | 28.045892% | 28.045999% |
| 512 | 14336 | 27.995640% | 27.995714% |

the two finest half-step results differ by **0.05029 percentage points**. halving the time step alone changes the 512 result by **0.000074 points**. the default 64³ result is 1.57 points above the finest run. the smaller time-step change indicates that spatial resolution merits further attention. the table reports numerical sensitivity, with extra digits to make changes visible. it does not certify the last digits of a continuum prediction. these results also depend on the box and absorbing layer.

the screen always stays at x = 3.625. when it lies between cells, the solver interpolates the neighbouring densities linearly. each curve retains its native y positions. the integrated probability beyond the wall comes directly from the cells without interpolation.

### changing the outer boundary

these runs retain the compact operator, cell width 0.25, time step 1/128, aperture geometry and physical absorber width 3.84. each box samples and normalises the same incident profile on its own domain. zero strength leaves reflecting faces. the last column uses the initial probability as its denominator.

| box length | absorber strength | probability remaining | probability beyond wall |
| ---: | ---: | ---: | ---: |
| 16 | 0 | 100.0000% | 29.6662% |
| 16 | 4 | 98.4650% | 29.6117% |
| 16 | 8 | 97.4982% | 29.5683% |
| 16 | 16 | 96.1445% | 29.4956% |
| 24 | 8 | 99.9976% | 29.6640% |
| 32 | 8 | 100.0000% | 29.6641% |
| 32 | 0 | 100.0000% | 29.6641% |

doubling the box at strength 8 moves the observed probability by 0.096 percentage points. halving the time step on the original box moves it by 0.0017 points. spatial refinement changes the result more than either adjustment at this time. later observations require a new boundary check as the outgoing waves approach the layer.

## long times and interactions

**lab → accuracy → long run** compares complex waves, observables and phase at 16 checkpoints. the optional full-hamiltonian propagator avoids splitting time into kinetic and potential steps. it uses the same spatial operator, so the grid check is still necessary. for the unit oscillator ground state on 32³ with L = 14, t = 125.44 and 8192 steps, the second-order and fourth-order relative wave differences against this reference were 1.84 × 10⁻³ and 6.84 × 10⁻⁷. the reference differed from the analytical phase by 9.40 × 10⁻¹². the [full checkpoint report](./benchmarks/oscillator-8192.json) records both rust runs. see the [long-run benchmark and assumptions](../src/lab/numerics/README.md#long-run).

**lab → bosons** solves a closed single-band chain with a complete basis of up to 210 occupation states. a six-particle five-site test compared the full wave at 513 times with a separately constructed numpy calculation. the maximum L² difference was 1.77 × 10⁻¹³. see [interacting bosons](../src/lab/many/README.md) for preparations, degeneracy checks, correlations and reproduction from exported data. the calculation cannot establish the validity of a lattice approximation for a particular physical experiment. the 3d view continues to evolve one particle.

## further checks

- **infinite cube** uses exact sine-mode phases on the discrete cell-centred grid. the [wall tests](../tests/unit/walls.test.js) check seven levels, degenerate states, a nyquist mode, a complete revival, reversibility, current continuity and second-order splitting through apertures. the [infinite-well boundary condition](https://ocw.mit.edu/courses/3-021j-introduction-to-modeling-and-simulation-spring-2012/ca4dde5c97484ad3d12e30cb81548837_MIT3_021JS12_L1.pdf#page=41) fixes the sine basis.
- **custom fields** use extra times and off-grid samples. tests exercise drives that alias on all four regular time meshes and fields that vanish on all three spatial grids. a finite set of samples can still miss sharp features. see [error checks](../src/lab/numerics/README.md).
- **spin** uses an instantaneous gradient followed by scalar evolution of both branches. pair conditioning acts on the spin density matrix. the main simulator receives a pure orbital after selection. see [spin and measurement](../src/lab/spin/README.md).
- **hardware** runs with `node scripts/verify-gpu.mjs --allow-256` on a supported adapter. the [hardware report](../src/lab/compute/README.md#hardware-validation) separates full-wave, single-plane and observable checks. at 256³ the relative complex-wave differences against a double-precision cpu calculation were 1.185 × 10⁻⁶ for an eight-step gaussian potential and 5.386 × 10⁻⁷ for a three-step driven field. a different harmonic run over 128 steps lost 3.50 × 10⁻⁵ of its initial probability without an absorber. the slit reference above uses numpy independently of webgpu.

## repeat the ci checks

each push and pull request runs the native tests, lint, a production build, unit and component tests, browser tests and numerical comparisons. the coverage report includes every javascript and jsx file in `src`. [vitest](../vite.config.js) requires 100% of lines, branches, statements and functions in the physics modules and 100% of lines in the worker entry points. native coverage counts the tests in each source file and enforces 90% line coverage separately for the rust library and cli. neither report measures the accuracy of the solver.

```sh
rustup target add wasm32-unknown-unknown
rustup component add llvm-tools-preview
npm ci
bash scripts/check-native.sh  # requires jq
npm run lint
npm run test:unit
npm run build
npx playwright install chromium
CI=true npm run test:e2e -- --shard=1/4
```

repeat with 2/4, 3/4 and 4/4 for the other shards. the browser tests use the production build in ci. the three volume snapshots use one device pixel per css pixel. interaction tests draw at a quarter of that scale on each axis to reduce software rendering time. the physics grid stays the same. the webgpu test runs the shader on a software adapter and checks it against the exact free solution and a second cpu calculation. use the separate hardware check above to test a physical gpu.

with python 3.12 and numpy 2.5.2 on the path, run the numerical checks after building the engine.

```sh
cargo build --release --locked --manifest-path engine/Cargo.toml --bin qm3d-cli
node scripts/bench-engine.mjs --ci --json
QM3D_REPEATS=3 node scripts/bench-methods.mjs --native --json 16
node scripts/check-chain.mjs
python3 scripts/check-walls.py --ci
node scripts/check-slit-transfer.mjs
node scripts/check-long-run.mjs --ci --wasm
node scripts/check-long-run.mjs --ci
```

the short oscillator runs use 256 steps for each order on each backend. **actions → ci → run workflow** also runs both 8192-step calculations and extends the numpy wall calculation through 256³. omit `--ci` for those runs locally. the [slit references](../scripts/slit-reference.json) give the expected transmitted probabilities for each grid and time step.
