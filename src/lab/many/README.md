# interacting bosons

**lab → bosons** solves the extended bose–hubbard model on a finite open chain. the chain has its own preparation and clock. the paused 3d field stays untouched. the solver describes indistinguishable spinless bosons in one orbital per site. its couplings are inputs. predicting an actual optical lattice requires calibrating those couplings and checking the single-band approximation.

## reproduce a measurement

1. choose **two sites**. each site starts with one boson. J = 1, U = 3 and both V and F are zero. the energy levels are −1, 3 and 4. the mean occupation of both sites stays at one, so their curves overlap. the probability of two bosons sharing a site oscillates as 0.64 sin²(2.5t). move **inspect time** and compare **on-site pairs** with the variance c(1, 1).
2. choose **quench**. this prepares the four-boson ground state at U₀ = 0 and suddenly changes U to 6. the return probability measures the squared overlap with the prepared state. the energy shown throughout uses the final hamiltonian.
3. choose a different initial configuration, interaction or tilt, then **solve chain**. **export chain · json** saves the full basis, sorted levels, per-level residuals, all sampled complex amplitudes, number moments and diagnostics. each row in the basis lists occupations from left to right. the real and imaginary arrays follow that order. the initial index is zero-based. 210 denotes a ground-state preparation.
4. run `python3 src/lab/many/check.py path/to/qm3d-bose-hubbard.json` with numpy to [check the export](./check.py). this builds the hopping matrix using separate annihilation operators between neighbouring number sectors and diagonalises with numpy. for a quench it aligns the initial sign of the ground vector only. it checks the complex amplitudes, including their subsequent phase, at every recorded time. large differences merit inspection of the initial spectral gap and numerical precision.

## hamiltonian and observables

with ℏ = 1, site index i starting at 0 and M sites, the hamiltonian is

`H = −J Σᵢ (b†ᵢ₊₁ bᵢ + b†ᵢ bᵢ₊₁) + (U/2) Σᵢ nᵢ(nᵢ−1) + V Σᵢ nᵢ nᵢ₊₁ + F Σᵢ (i−(M−1)/2) nᵢ`.

links stop at the ends. a hop from i to j has matrix element −J√[nᵢ(nⱼ+1)]. positive U penalises pairs sharing a site and positive V penalises pairs on adjacent sites. the [fixed-number basis](https://arxiv.org/abs/1102.4006) contains every configuration of N bosons across M sites, giving (N+M−1)!/[N!(M−1)!] states. the app supports 1–8 bosons on 2–8 sites with at most 210 configurations. it rejects larger sectors without truncating occupations.

the plotted site counts are ⟨nᵢ⟩. the covariance matrix is c(i,j) = ⟨nᵢnⱼ⟩ − ⟨nᵢ⟩⟨nⱼ⟩. each row sums to zero because the particle number is fixed. on-site pairs measures Σᵢ⟨nᵢ(nᵢ−1)⟩/2. it can exceed one for more than two bosons. expectations divide by the instantaneous norm squared. the exported amplitudes are never renormalised during evolution.

## numerical checks

the [rust solver](../../../engine/src/many.rs) diagonalises the entire real symmetric matrix with cyclic jacobi rotations. it checks orthogonality and recomputes each residual rⱼ = ‖Hvⱼ−Eⱼvⱼ‖₂ against the original sparse operator. the run fails if the largest gram matrix error exceeds 10⁻¹¹ or any residual exceeds 10⁻¹¹ ‖H‖∞. preparation also rejects ground states with gap ≤ 10⁻¹⁰ ‖H₀‖∞ or ground residual above 10⁻⁷ times the gap. a quench changes U only.

for zero tilt the unique ground state is even under reflection. all off-diagonal elements are nonpositive, so replacing each amplitude by its absolute value cannot raise the energy. reflecting this nonnegative ground state must reproduce it by uniqueness. a small gap can amplify rounding and mix in an odd state. after checking the full gap, the solver averages mirror amplitudes in the initial ground vector, normalises it once and checks its residual again. this leaves tilted preparations and individual occupation states untouched. the numpy check solves the even block directly for untilted ground states.

for normalised initial vector u, the computed expansion is ψ(t) = Σⱼ wⱼ exp(−iEⱼt)vⱼ with wⱼ = vⱼᵀu. each sample uses this expression directly. the display uses 96 to 512 intervals, aiming for at least four samples per period of the largest possible energy difference. a warning flags runs where rapid oscillations could be missed.

the defect i∂ₜψ − Hψ has norm at most Σⱼ |wⱼ|rⱼ by the triangle inequality. unitarity of the exact finite hamiltonian then bounds the state error at time T by ‖ψ(0)−u‖₂ + T Σⱼ |wⱼ|rⱼ in exact arithmetic. **state error estimate** evaluates this expression in float64. the estimate excludes errors in rounding, initial preparation, band selection and physical parameters. it is not a certified error bound on a physical experiment. a small energy drift alone does not guarantee phase accuracy.

the [native checks](../../../engine/src/many.rs) include binomial transfer of up to eight free bosons with complex phases, both signs of U, a nearest-neighbour interaction, a stationary ground state, a quench and conservation at the dimension limit. the [wasm checks](../../../tests/unit/many.test.js) reconstruct all ten amplitudes for three bosons on three sites from an independently exponentiated 27-state labelled-particle hamiltonian.

## independent results

on 13 december 2026, the production webassembly engine and numpy gave the following maximum differences across all saved times. each 210-state run used T = 24 and 513 samples. sampled observables include energy, norm squared, occupation, covariance, pairs and return probability.

| preparation | max level difference | max ‖ψ − ψref‖₂ | max observable difference |
| --- | ---: | ---: | ---: |
| default three bosons on four sites | 2.66 × 10⁻¹⁵ | 1.82 × 10⁻¹⁴ | 4.56 × 10⁻¹⁴ |
| eight bosons on two sites, J = 1.1, U₀ = −4 → U = 2, V = F = 0, T = 6 | 2.13 × 10⁻¹⁴ | 1.18 × 10⁻¹³ | 7.11 × 10⁻¹⁴ |
| six bosons on five sites, J = 1, U₀ = 0 → U = 2.3, V = 0, F = 1.25 | 2.84 × 10⁻¹⁴ | 1.77 × 10⁻¹³ | 2.33 × 10⁻¹³ |
| four bosons initially at site 1 of seven, J = 4, U = 8, V = −2.5, F = −4 | 7.11 × 10⁻¹⁴ | 1.33 × 10⁻¹² | 3.61 × 10⁻¹³ |

agreement here checks the finite chain and its time evolution. there is no continuum many-particle solver, dissipation, interband dynamics or thermodynamic-limit extrapolation.
