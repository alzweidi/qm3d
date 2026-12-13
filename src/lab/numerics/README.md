# accuracy checks

Propagation runs on copies of the paused complex field. Each copy retains the mass, potential, box, clock and active absorber. The effective splitting order is two for time-dependent fields, hard boundaries or active damping. The calculations run in a dedicated worker with double-precision arrays. Cancelling a job or closing the lab terminates the worker. Changing any calculation setting clears its previous results.

## step and grid

Every run ends at the same physical time. On the starting grid, the solver advances with h = Δt, h/2 and h/4. Write d(a,b) for the L² distance between the h/a and h/b waves, divided by the initial wave norm. Each distance retains global phase. The observed order is log₂[d(1,2)/d(2,4)]. The fit excludes differences below 10⁻¹². If the observed order agrees within 0.5 with the expected order p and the drive checks pass, the panel estimates the h/4 error as d(2,4)/(2ᵖ−1). This assumes the leading error C hᵖ dominates and applies to the sampled Hamiltonian on the starting grid only.

### time-dependent fields

Driven fields also run with h/3 and with a pair of unequal steps ah, (1−a)h in every original interval, where a = (1−1/√3)/2. For a second-order method the leading local error scales as h³. The two unequal intervals give a³ + (1−a)³ = 1/2, compared with 1/4 for two equal halves. Over a fixed duration the leading coefficients for the half, third, quarter and unequal runs are therefore proportional to 1/4, 1/9, 1/16 and 1/2. This predicts d(3,4) ≈ 7 d(2,4)/27 and an unequal-to-quarter gap of 7 d(2,4)/3. A gap above both four times its prediction and 10⁻¹¹ suppresses the fitted order and warns about possible undersampling.

For example, a drive with 24 cycles per h can appear constant on all four regular meshes. The unequal steps sample other phases. Any finite set of samples can still miss fast changes. Resolve the fastest physical variation independently and repeat with a smaller time step.

### spatial comparison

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

Hard-wall runs keep the original spatial grid and support adaptive stepping only. Periodic Fourier transfer could put probability inside a forbidden cell. The absorbing-layer benchmark also assumes periodic outer boundaries.

## repeating a run

Use **export report · json** to save the inputs, method, calculation settings, full-precision numerical results and a 32-bit FNV-1a fingerprint over the real and imaginary input arrays. Adaptive runs include every trial and the output fingerprint. The report omits the field arrays. Save the matching paused wave from **notebook** before applying a result. To repeat, restore the file, select the same method and settings and rerun. The fingerprint helps identify a field and can vary across platforms because of floating-point roundoff. It provides no security guarantee.

## absorber

The test launches a positive-momentum Gaussian along a single axis of an otherwise free box, using the production quartic edge profile, time step and kinetic dispersion. It excludes non-positive and Nyquist modes before normalisation. After one nominal box transit it reports removed probability and the surviving directional populations. Negative momentum measures surviving reflection. Forward population includes periodic wraparound and slow tails. Zero and Nyquist modes are counted separately. These populations describe the final state. Integrated scattering coefficients require a separate measurement.

The recommended width and strength minimise the surviving norm among tested settings within the chosen width limit. This is specific to the packet and incidence. Repeat with representative carrier modes and ensure the layer clears the region being studied. The [literature on absorbing potentials](https://arxiv.org/abs/quant-ph/0508084) discusses residual reflections on finite grids.

## spatial sampling of custom fields

a formula can vanish on every tested grid while varying strongly between cells. the [probe](./probe.js) samples one reproducible off-grid position in each cube of eight adjacent cell centres, using seed 1947. it evaluates the potential at t₀ + (√2 − 1)Δt and compares it with trilinear interpolation of the eight samples at that same time. the result is Δt times the absolute difference, in radians. the rms uses the initial density as its weight. the report flags invalid samples or an rms of at least 0.01 radian.

this checks a single time and skips the boundary half-cells. it gives no upper bound on propagation error. repeat with a finer grid, especially for large peaks or a changing drive. [numerical tests](../../../tests/unit/numerics.test.js) include an oscillatory field invisible on three related grids.
