# qm3d · physics reference

the main simulator evolves a single spinless, nonrelativistic particle in three dimensions. the [spin pulse](../src/lab/spin/README.md) and [interacting lattice](../src/lab/many/README.md) have their own states and assumptions. the wavefunction ψ is complex. all quantities use simulation units with ħ = 1. the [experiments](../usage.md) give settings you can try.

## the equation

```text
i ∂ψ/∂t = [−∇²/(2m) + V(x,y,z,t) − iW(x,y,z)] ψ
ρ = |ψ|²
j = Im(ψ* ∇ψ) / m
∂ρ/∂t + ∇·j = −2Wρ
```

m is a positive constant during each step. V is the real scalar field. W is an optional numerical absorber. when W vanishes the continuum equation conserves probability. changing the mass or potential preserves the current wave, so a sudden change can change its energy. this model omits spin, vector potentials, relativistic effects and interactions between particles. see [MIT quantum physics I](https://ocw.mit.edu/courses/8-04-quantum-physics-i-spring-2016/pages/lecture-notes/) for the underlying wave mechanics.

## the lattice

the box has side L, N cells per axis and spacing Δx = L/N. sample j lies at `−L/2 + (j + ½)Δx`. the solver stores both components of ψ in double precision. on the periodic grid every fourier component has wave vector `2π(n_x,n_y,n_z)/L`. the kinetic propagator multiplies it by `exp(−i |k|² Δt / (2m))`.

at the nyquist limit `π/Δx`, opposite signs yield indistinguishable samples up to a constant phase. we split the ambiguous component equally between the signs for interpolation and signed momentum. the sampled derivative gets zero from this mode. its contribution to the kinetic energy remains proportional to k². see [Steven Johnson’s notes on spectral differentiation](https://math.mit.edu/~stevenj/fft-deriv.pdf#page=5).

the default fourier solver imposes periodic boundaries. a force ramp or a step can jump where the faces meet. translating a potential moves its centre within the sampled box. features outside the box can be cut off. refining the grid gives narrow features more samples. increasing L at fixed N gives the wave more room but increases the spacing.

in an infinite cube the wave vanishes at the six faces. a sine expansion on each axis gives standing modes. a hard slit wall divides lines into connected intervals and imposes the same zero value at each solid face. the [numerical method and grid checks](./validation.md#numerical-method) describe how these faces enter the kinetic energy and current. the momentum plot describes a sudden release.

## time evolution

Δt equals the dt scale times Δx². steps per frame groups complete steps between draws. it does not change Δt. the periodic solver uses either of two symmetric splittings.

- **strang** applies a half step of the potential, a full kinetic step and another half step of the potential. both kicks use `exp(−iVΔt/2 − WΔt/2)`. for a time-dependent formula the engine samples V at the [midpoint](https://www.sciencedirect.com/science/article/pii/S0021999118306491). endpoint checks prevent a failed step from changing the wave.
- **yoshida** composes three strang steps of length `aΔt`, `(1−2a)Δt` and `aΔt`, with `a = 1/(2−∛2)`. this [fourth-order composition](https://publikationen.bibliothek.kit.edu/1000075070/4400052#page=22) has a backwards middle step. the app restricts it to static fields with absorption off.

each absorbing face contributes `strength × max(0, 1 − d/w)⁴` to W. d is the distance to that face and w is the selected fraction of L. contributions add near edges and corners. widths at or below half a cell reach no samples. a thin or abrupt layer may reflect waves. waves that pass through it wrap around on periodic grids and reflect at the outer faces of hard-wall runs. disabling absorption preserves any probability already lost.

## initial states

a gaussian packet has the form

```text
g(r) ∝ exp[−Σᵢ (rᵢ−cᵢ)² / (4σᵢ²)] exp[i k·(r−c)]
ψnew = normalise(ψ + A exp(iφ) g)
```

the engine normalises g on the grid before applying the amplitude A and the phase φ at the centre c. a single packet added to an empty box therefore has unit probability for any nonzero amplitude. two equal packets with opposite phase at the same centre cancel. the engine keeps the previous state if the sum cannot be normalised.

for an untruncated free gaussian, each mean moves as `cᵢ + kᵢ t/m` and each width evolves as `√(σᵢ² + (t/(2mσᵢ))²)`. the momentum spread is `1/(2σᵢ)`. a truncated or poorly sampled packet can deviate immediately.

the harmonic trap uses `V = m Σᵢ ωᵢ²(rᵢ−cᵢ)²/2`. its [separable eigenstates](https://ximera.osu.edu/firststeps24html/aFirstStepInXimera/basics/Orth_Poly) have continuum energies `Σᵢ ωᵢ(nᵢ+½)`. the engine samples these functions on the finite grid and normalises the result. soft coulomb and soft yukawa use a finite core. walls have finite height. see the [potential catalogue](../README.md#choose-a-potential) for all built-in fields and formula syntax.

## reading measurements

p is the sum of ρ times the cell volume. the averages use the wave remaining in the box. the position operator uses ordinary box coordinates, so a packet crossing a face may appear split. continuum uncertainty bounds need care on a finite periodic lattice. a periodic plane wave can have exactly one momentum despite a finite box width.

kinetic energy is ⟨|p̂|²⟩/(2m). potential energy is the average of the real V at the observation time. their sum can change under driving or absorption. for a fixed, conservative setup, ΔE reports the change since the first sample. small drift alone does not establish spatial or phase accuracy.

the six [rendering modes](../README.md#reading-the-wave) use the same state. current lines follow the instantaneous direction of j. density scale and phase hue affect the display only. the 32³ volume and the slices interpolate between samples. a smoother image cannot resolve dynamics missing from the original grid.

## checking a result

1. halve the time step and compare the same observable at the same simulation time. prepare the same wave in each run.
2. increase N at fixed L. doubling N quarters Δt at the same scale. choose the same sufficiently small Δt in both runs to isolate spatial error.
3. test whether moving the boundaries or changing absorption changes the conclusion. keep physical packet widths, centres and wave vectors fixed. some built-in examples scale with the box.
4. inspect **near nyquist** and the sampled potential. weight near the grid limit, stair-stepped walls and fast drives warrant additional checks. halving Δt can leave substantial spatial error unchanged.

the [analytic checks](../tests/unit/evolution.test.js) cover phase, dispersion, a ramped force, reversibility, absorption and convergence for a smooth oscillator. their error estimates apply to those cases.
