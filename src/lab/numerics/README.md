# accuracy checks

Propagation runs on copies of the paused complex field. Each copy retains the mass, potential, box, clock and active absorber. The effective splitting order is two for time-dependent fields, hard boundaries or active damping. The calculations run in a dedicated worker with double-precision arrays. Cancelling a job or closing the lab terminates the worker. Changing any calculation setting clears its previous results.

## step and grid

Every run ends at the same physical time. On the starting grid, the solver advances with h = Δt, h/2 and h/4. Write d(a,b) for the L² distance between the h/a and h/b waves, divided by the initial wave norm. Each distance retains global phase. The observed order is log₂[d(1,2)/d(2,4)]. The fit excludes differences below 10⁻¹². If the observed order agrees within 0.5 with the expected order p and the drive checks pass, the panel estimates the h/4 error as d(2,4)/(2ᵖ−1). This assumes the leading error C hᵖ dominates and applies to the sampled Hamiltonian on the starting grid only.

### time-dependent fields

Driven fields also run with h/3 and with a pair of unequal steps ah, (1−a)h in every original interval, where a = (1−1/√3)/2. For a second-order method the leading local error scales as h³. The two unequal intervals give a³ + (1−a)³ = 1/2, compared with 1/4 for two equal halves. Over a fixed duration the leading coefficients for the half, third, quarter and unequal runs are therefore proportional to 1/4, 1/9, 1/16 and 1/2. This predicts d(3,4) ≈ 7 d(2,4)/27 and an unequal-to-quarter gap of 7 d(2,4)/3. A gap above both four times its prediction and 10⁻¹¹ suppresses the fitted order and warns about possible undersampling.

For example, a drive with 24 cycles per h can appear constant on all four regular meshes. The unequal steps sample other phases. Any finite set of samples can still miss fast changes. Resolve the fastest physical variation independently and repeat with a smaller time step.

### spatial comparison

The layer keeps its physical width on every grid. A cell samples the absorber only when its centre lies inside the layer. For example, a width of 1% misses all 32³ centres but reaches the outermost cells at 64³. Check the warning when this occurs. The JSON report includes the active absorber flag and effective order on each grid. When any grid samples the layer, the check omits the closed-trap phase reference.

The default check evolves 32³ and 64³ grids at h/4. **include 128³ reference** adds a third grid and an h/2 run on each additional grid. This comparison can use several hundred MiB of memory. Start with one Δt. Compare the start and end gaps between adjacent grids, then inspect the time gaps in **grid values at Δt/4**. A warning appears if the spatial gap fails to shrink above the 10⁻¹² roundoff floor, or if the largest h/2 to h/4 gap on the two finest grids exceeds both their spatial gap and the floor.

At t = 0 the panel first tries to reproduce the starting wave on its native grid. For the six named examples, oscillator preparations, slit beam and individual Gaussian packets, it rebuilds the state independently on the other grids only if the relative complex difference on the native grid is below 10⁻¹³. For verified oscillator preparations without absorption it additionally compares each endpoint to the sampled initial wave multiplied by exp(−iEt), with E the unbounded harmonic energy. Box truncation, sampled initial conditions, discretisation of the Hamiltonian and time error can all affect this comparison.

For evolved or unmatched fields the panel transfers the actual paused wave by Fourier interpolation or restriction. Refinement cannot recover information lost before the pause. The phase of each Fourier coefficient is adjusted for half-cell offsets on all axes. Each coarse Nyquist coefficient maps to a pair with equal weights 1/√2 and the appropriate phases. This preserves integrated probability and keeps real fields real. Restriction is the adjoint projection. It discards unrepresentable modes without renormalising. For this projection, the square of the initial relative gap is the fraction of probability lost. The convention at Nyquist is ambiguous. See the [Fourier resampling discussion](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.resample.html) of paired bins.

Spatial comparisons always map the lower grid into the higher one. The results describe the specified physical box and time step. A shrinking gap alone cannot establish continuum accuracy. Sharp edges can move between samples as grids change, which invalidates a simple power-law extrapolation. Check a larger domain and the representation of each edge separately. See [NASA's discussion of spatial convergence and the asymptotic range](https://www.grc.nasa.gov/www/wind/valid/tutorial/spatconv.html).

### endpoint observables

The table includes the relative L² gap after removing one global phase. For waves A and B, rotate B by −arg⟨A|B⟩, sum the squared residual directly and divide the resulting norm by the starting norm. This preserves loss through an absorber. It helps distinguish a phase error, meaningful for coherent superpositions, from a change of orbital shape.

The remaining differences are absolute. Position and momentum use Euclidean norms of the differences between mean vectors. Probability and the double-slit weight beyond the wall use the whole initial ensemble. Energy and other expectations refer to the surviving wave. Expectations are omitted when surviving probability is below 10⁻¹⁸ of the starting probability. Near Nyquist counts surviving probability in the outer 20% of any momentum axis. If at least 1% is there, the panel flags possible spatial undersampling. Box-coordinate means are sensitive to crossings of a periodic edge.

## adaptive run

[Step doubling](https://user.it.uu.se/~perl/ODE_07/NumODEsbook.pdf#page=109) compares an interval of length h with two of h/2. For order p, the estimated local error of the two-half-step wave is their difference divided by (2ᵖ−1) and the starting wave norm. Only accepted two-half-step waves advance time. The controller uses exponent 1/(p+1), safety factor 0.9 and a ceiling of 4Δt. A failed run leaves the simulator untouched.

Driven trials add the three equal and two unequal steps described above. The difference between the two- and three-equal-step waves, divided by 1−(2/3)ᵖ and the starting norm, estimates the error of the two-half-step result. The unequal-step path has twice the leading error of the two-half-step wave, so their relative difference gives a third estimate. The controller uses the largest estimate. A discrepancy above four times the step-doubling estimate and 10⁻¹¹ prompts a warning even if retry succeeds. The estimate is local. As with [adaptive quadrature](https://cosmos.phy.tufts.edu/~danilo/AST16/Material/IntegrationOfFunctions.pdf#page=40), finite sampling cannot guarantee detection of every oscillation.

Hard-wall runs support adaptive and long-run checks on the original spatial grid. Periodic Fourier transfer could put probability inside a forbidden cell. The absorbing-layer benchmark also assumes periodic outer boundaries. Use **refine hard-slit preset** for a fresh spatial comparison of the standard aperture experiment.

## repeating a run

Use **export report · json** to save the inputs, method, calculation settings, full-precision numerical results and a 32-bit FNV-1a fingerprint over the real and imaginary input arrays. Adaptive runs include every trial and the output fingerprint. Long runs include all 16 checkpoints and the output fingerprint. The report omits the field arrays. Save the matching paused wave from **notebook** before applying a result. To repeat, restore the file, select the same method and settings and rerun. The fingerprint helps identify a field and can vary across platforms because of floating-point roundoff. It provides no security guarantee.

## absorber

The test launches a positive-momentum Gaussian along a single axis of an otherwise free box, using the production quartic edge profile, time step and kinetic dispersion. It excludes non-positive and Nyquist modes before normalisation. After one nominal box transit it reports removed probability and the surviving directional populations. Negative momentum measures surviving reflection. Forward population includes periodic wraparound and slow tails. Zero and Nyquist modes are counted separately. These populations describe the final state. Integrated scattering coefficients require a separate measurement.

The recommended width and strength minimise the surviving norm among tested settings within the chosen width limit. This is specific to the packet and incidence. Repeat with representative carrier modes and ensure the layer clears the region being studied. The [literature on absorbing potentials](https://arxiv.org/abs/quant-ph/0508084) discusses residual reflections on finite grids.

## spatial sampling of custom fields

a formula can vanish on every tested grid while varying strongly between cells. the [probe](./probe.js) samples one reproducible off-grid position in each cube of eight adjacent cell centres, using seed 1947. it evaluates the potential at t₀ + (√2 − 1)Δt and compares it with trilinear interpolation of the eight samples at that same time. the result is Δt times the absolute difference, in radians. the rms uses the initial density as its weight. the report flags invalid samples or an rms of at least 0.01 radian.

this checks a single time and skips the boundary half-cells. it gives no upper bound on propagation error. repeat with a finer grid, especially for large peaks or a changing drive. [numerical tests](../../../tests/unit/numerics.test.js) include an oscillatory field invisible on three related grids.

## long run

start with **accuracy → long run** and choose 32 to 8192 steps. this check uses independent copies of the paused wave on its original spatial grid. it tracks the original integrator at Δt and Δt/2 over 16 equally spaced checkpoints. each comparison includes all the complex cells. the step gap is the L² distance divided by the initial wave norm. the aligned column removes one overall phase. no path renormalises the wave. the chart displays differences down to 10⁻¹⁶. the report retains the computed values.

the browser worker uses rust through webassembly for adaptive trials, fourier grid transfers, off-grid potential probes, absorber trials and both the split and chebyshev propagators. the `splitBackend` entry identifies the backend of the split steps. javascript handles checkpoints, reports and the independent fallback implementations. if webassembly cannot load or an adaptive model cannot be encoded, the corresponding javascript solver remains available. both use double precision.

- **closed, static systems** compare the split solutions with a separate time propagator. free space and constant fields use a single elapsed-time fourier phase per mode. the empty infinite cube uses sine phases. the other static models can use the full-hamiltonian calculation below. the energy drift is the maximum absolute change in mean energy from the initial reading.
- **driven fields** can exchange energy. two unequal steps per interval sample other times. the expected leading ratio between the unequal-to-half gap and the full-to-half gap is (1/2 − 1/4)/(1 − 1/4) = 1/3. the check flags values above four times this prediction and 10⁻¹¹. custom fields also receive an off-grid probe in the first step of every checkpoint interval, weighted by the half-step path’s density. the report shows the first probe with invalid samples or the largest rms reading.
- **absorbers** can remove probability, so the check measures increases between consecutive readings relative to starting probability. energy refers to the surviving wave. reverse evolution is disabled. when probability falls below 10⁻¹⁸ of its initial value, expectations are omitted.
- **round trip** reverses the full-step path from its endpoint using negative steps and the original simulation clock. its reported error is the phase-sensitive relative distance from the starting wave. symmetry can reverse large time errors. check forward agreement too.

**use wave** transfers the highlighted result at the final time. it selects the unsplit reference when computed and the Δt/2 path otherwise. playback then uses the simulator’s original step. the panel blocks transfer after failed consistency checks, invalid probes, unresolved drive warnings or a vanishing output. the 10⁻⁸ consistency threshold applies to relative probability drift, a gain under absorption, and the round trip. it cannot establish forward accuracy. the exported time history includes position, probability, energy and, for a slit run, probability in the exit region at each reading. between-checkpoint excursions can escape detection. compare multiple durations and refine the spatial grid separately.

### unsplit reference for a static hamiltonian

the [rust chebyshev propagator](../../../engine/src/methods.rs) or its [javascript reference](./chebyshev.js) applies a polynomial in the full discrete hamiltonian H = T + V. for a periodic cube the kinetic action uses the fourier multiplier |k|²/(2m). hard slits use the same compact kinetic operator as the spectrum, with all solid cells excluded. this calculation shares the discretised hamiltonian with the main engine. agreement isolates errors in the **time evolution** at fixed spatial resolution.

the spectrum lies between min V and max V + K. each periodic component has |kᵢ| ≤ π/Δx, so K = 3π²/(2m Δx²). for compact slit boundaries every eigenvalue d of the dimensionless second difference lies in [0,4]. d/(1−d/12) ≤ 6, so K = 18/(2m Δx²) and V = 0 in the allowed region. these bounds hold for the sum even when the directional operators do not commute. using the interval centre c and radius r gives A = (H−cI)/r with spectrum in [−1,1].

split the time between checkpoints into equal pieces h such that α = rh ≤ 4. the [jacobi–anger expansion](https://dlmf.nist.gov/10.12#E1) with [Tₙ(cos θ) = cos(nθ)](https://dlmf.nist.gov/18.5#E1) gives

`exp(−iHh)ψ = exp(−ich) [J₀(α)ψ + 2 Σₙ≥₁ (−i)ⁿ Jₙ(α) Tₙ(A)ψ]`.

the recurrence Tₙ₊₁(A)ψ = 2A Tₙ(A)ψ − Tₙ₋₁(A)ψ uses three rotating complex buffers. for n ≥ 27 the [bessel power series](https://dlmf.nist.gov/10.2#E2) bounds |Jₙ(α)| by exp(4/28) 2ⁿ/n! because (n + j)! ≥ n! (n+1)ʲ. also |Tₙ(x)| ≤ 1 on this interval. the omitted operator tail after degree 26 is at most 2 exp(4/28) 2²⁷ / (27! (1−2/28)) < 4 × 10⁻²⁰ per piece in exact arithmetic. the implemented coefficients use the first 25 terms of the bessel series. floating-point error, repeated transforms and spatial discretisation can dominate this truncation bound. the worker caps a run at 131072 polynomial hamiltonian applications.

### repeat the checks

run `npm run engine:build` then `node scripts/bench-methods.mjs 16 32` for [cross-backend comparisons](../../../scripts/bench-methods.mjs). add `64` to include 64³, including transfer to 128³. add `--native` after `cargo build --locked --release --manifest-path engine/Cargo.toml --bin qm3d-cli` for the standalone adaptive, chebyshev and spectrum solvers. `--json` writes the raw medians in milliseconds. `QM3D_REPEATS` sets the repetition count, five by default.

the benchmark times javascript and webassembly in node, including solver setup, copies and returned measurements. it alternates their order after two warm-up runs. native times include setup and solving inside the cli, excluding process launch, json and post-run diagnostics. the javascript and webassembly spectrum reports include a high-frequency check and driven runs include the spatial probe, so wall-clock speedups also reflect that extra work. comparisons use complex L² distance with cell volume, absolute energy differences and a residual limit on every level. the benchmark aborts on a silent fallback in a tested solver or a failed comparison. repeated levels may have different orthonormal bases.

[unit tests](../../../tests/unit/longRun.test.js) compare all complex cells against a direct dense exponential on 4³, built from cosine sums with a mixed xy potential. separate tests cover 8192 steps at nyquist, exact revival, closed and open apertures, absorption and an aliased drive. a [browser test](../../../tests/e2e/long-run.spec.ts) checks the exported wave fingerprint against the next run’s input after returning to the simulator.

run `node scripts/check-long-run.mjs > long-run.json` from the project root. add `--quick` for 2048 steps or `--wasm` after building the rust engine to use rust for both propagators. the default runs both in javascript. the script prepares |0, 0, 0⟩ on 32³ with mass 1, unit trap frequencies, time step 0.08 Δx² and absorption off. it reruns the same preparation with both splitting orders. the unbounded oscillator energy is 1.5.

the 2048-step measurements from 13 december 2026 used the javascript chebyshev propagator for both backends. the 8192-step measurements use each backend’s own chebyshev propagator. these are final relative wave differences against the unsplit reference and the return error for the nominal step. the two box lengths describe different calculations.

| backend | L | steps | order | Δt error | Δt/2 error | round trip |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| javascript | 12 | 2048 | 2 | 1.83025 × 10⁻⁴ | 4.57558 × 10⁻⁵ | 6.63 × 10⁻¹⁴ |
| rust / wasm | 12 | 2048 | 2 | 1.83025 × 10⁻⁴ | 4.57558 × 10⁻⁵ | 2.01 × 10⁻¹³ |
| javascript | 12 | 2048 | 4 | 3.66222 × 10⁻⁸ | 2.28866 × 10⁻⁹ | 2.86 × 10⁻¹³ |
| rust / wasm | 12 | 2048 | 4 | 3.66224 × 10⁻⁸ | 2.28914 × 10⁻⁹ | 4.88 × 10⁻¹³ |
| javascript | 14 | 8192 | 2 | 1.83833 × 10⁻³ | 4.59574 × 10⁻⁴ | 4.45 × 10⁻¹⁴ |
| rust / wasm | 14 | 8192 | 2 | 1.83833 × 10⁻³ | 4.59574 × 10⁻⁴ | 9.41 × 10⁻¹⁴ |
| javascript | 14 | 8192 | 4 | 6.84249 × 10⁻⁷ | 4.27656 × 10⁻⁸ | 6.16 × 10⁻¹³ |
| rust / wasm | 14 | 8192 | 4 | 6.84249 × 10⁻⁷ | 4.27657 × 10⁻⁸ | 4.10 × 10⁻¹³ |

the [full rust report](../../../usage/benchmarks/oscillator-8192.json) includes all 16 checkpoints for both splitting orders. at L = 14 and t = 125.44 the chebyshev result differed from the sampled initial state times exp(−1.5it) by 9.40 × 10⁻¹². its largest recorded probability drift was 2.67 × 10⁻¹². the second-order round trip was smaller than the fourth-order one, even though its forward error was over 2600 times larger. these numbers apply to this preparation and domain.

as a separate check, the [hard-slit preparation](../../../usage/validation.md#the-two-walls) with both slits open, 64³ cells and **absorption switched off** gave 29.666224% beyond the wall in 224 steps at t = 1.75, consistent with the independent compact calculation. the half-step run gave 29.668388% and the unsplit reference gave 29.669113%. these compare the same compact spatial operator with three time evolutions. the remaining error from grid spacing requires a separate refinement.
