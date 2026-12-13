# energy levels

The solver uses the simulator’s cell-centred scalar Hamiltonian with ħ = 1. The potential is sampled by the live engine. On a periodic grid the kinetic term multiplies Fourier coefficients by k²/(2m), including the Nyquist bins. Time-dependent formulae are rejected. Preparing a state disables absorption.

The iteration follows [Knyazev’s locally optimal block preconditioned conjugate gradient method](https://epubs.siam.org/doi/10.1137/S1064827500366124). Its trial space combines the current modes, preconditioned residuals and previous search directions. Two orthogonalisation passes precede each small symmetric Rayleigh–Ritz solve. The preconditioner applies a shifted inverse kinetic operator between two positive diagonal weights. This changes the search direction and leaves the physical operator unchanged.

Each reported residual is the absolute norm of Hψ − Eψ, evaluated on the full grid. A small residual does not guarantee the lowest modes were all found, particularly for tight clusters. Compare more requested states, a finer grid and a larger domain. A degenerate subspace admits multiple equally valid bases. White contours show sign changes of bilinearly interpolated real amplitudes with faint gradients suppressed. They do not identify every zero of a complex superposition.

The spatial check measures the fraction of each mode’s probability at |k| ≥ 80% of the Nyquist wavenumber on any axis. For harmonic confinement along all three axes, the [unbounded oscillator](https://faculty.washington.edu/seattle/physics441/online/Phillips.pdf#page=139) has energies ∑ᵢ ωᵢ(nᵢ + ½). The reference lists them in ascending order, counting repeated energies. The displayed difference is |Egrid − Ereference|/Ereference for the same rank. Boundary effects, poor grid resolution or missed levels can contribute to this difference.

Amber flags indicate at least 1% of the probability near Nyquist or a relative energy difference of at least 1%. These are screening thresholds. A flagged mode can still be prepared to study the discrete system when it meets the residual target. For a centred trap with m = 5, all three frequencies 3 and L = 16, the ground energy is about 5.676 on 32³ and 4.50084 on 64³ against an unbounded reference of 4.5. Both discrete solutions can have residuals below 10⁻⁵.

Amplitudes and phases set complex coefficients a exp(iφ). The final wave has unit integrated probability. A solver eigenstate can still change shape under finite-step split propagation. Reduce the time step to check this effect.

The rotatable 3d view extracts the zero surface of the selected real mode with [marching tetrahedra](https://paulbourke.org/geometry/polygonise/). Each cube shares face diagonals with its neighbours. Intersections are linearly interpolated and normals point into positive ψ. Values at the box faces use both sides of the periodic seam. The view suppresses cells with variation below 10⁻⁴ of the peak amplitude, and falls back to the slice for meshes above 240,000 triangles. These display choices never modify the wave.

## solver backends

the worker loads the [rust eigensolver](../../../engine/src/methods/spectrum.rs) through webassembly. each iteration reports its energies and residuals. only the final modes transfer out of the solver, including approximate modes at the iteration limit. the [javascript implementation](./solver.js) runs if webassembly is unavailable. both apply the same physical cell-volume normalisation.

the native entry point is `Hamiltonian::spectrum(count, tolerance, iterations)`. check each returned residual before using a state. the [comparison script](../../../scripts/bench-methods.mjs) checks convergence and energies across engines. the [tests](../../../tests/unit/methods.test.js) also check overlaps and apply the independent confined operator to recompute residuals.

## hard walls

for the infinite cube the hamiltonian acts in the sine basis. for slits the solver removes solid cells and uses the directional kinetic operators (I − D/12)⁻¹D/(2m Δx²) of the [time evolution](../../../usage/validation.md#numerical-method). the residual and energy use that same confined operator. a fourier spectrum describes sudden release into the periodic box. sharp edges can themselves contribute high frequencies.
