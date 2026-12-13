# validation and limits

checked 13 december 2026. the results below exercise particular preparations, domains and run times. for a new calculation, choose a quantity and an acceptable change in it before interpreting a plot.

## repeat a run

1. set up the wave. record the mass, box length, grid, time step, boundary and potential. in **lab → notebook**, save the paused wave as a `.qm3d` file.
2. in **accuracy**, choose a duration. on periodic grids, start with one step if using **include 128³ reference**. select **run check**, open the grid values and export the json report. the report identifies the starting arrays by checksum. keep the binary wave with it. hard-wall runs support adaptive time stepping on the original grid. for spatial refinement of the hard-slit preset use the [independent calculation](#independent-calculation) below.
3. compare your observable at the same physical time. check whether reducing the time step and refining the spatial grid still change it appreciably. the wave comparison also reports a difference after removing one overall phase. retain phase-sensitive comparisons for subsequent coherent combinations.
4. repeat with a larger box at similar cell size, and check the absorber separately. changing the domain resets the preparation. a finer interpolation of an already evolved wave cannot recover lost frequencies. the report records whether independent preparation was possible.
5. repeat on the cpu if using webgpu. the optional double-precision check compares the actual complex wave on 32³ or 64³. agreement between processors says nothing about unresolved spatial features they share.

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

## further checks

- **infinite cube** uses exact sine-mode phases on the discrete cell-centred grid. the [wall tests](../tests/unit/walls.test.js) check seven levels, degenerate states, a nyquist mode, a complete revival, reversibility, current continuity and second-order splitting through apertures. the [infinite-well boundary condition](https://ocw.mit.edu/courses/3-021j-introduction-to-modeling-and-simulation-spring-2012/ca4dde5c97484ad3d12e30cb81548837_MIT3_021JS12_L1.pdf#page=41) fixes the sine basis.
- **custom fields** use extra times and off-grid samples. tests exercise drives that alias on all four regular time meshes and fields that vanish on all three spatial grids. a finite set of samples can still miss sharp features. see [error checks](../src/lab/numerics/README.md).
- **spin** uses an instantaneous gradient followed by scalar evolution of both branches. pair conditioning acts on the spin density matrix. the main simulator receives a pure orbital after selection. see [spin and measurement](../src/lab/spin/README.md).
- **hardware** runs with `node scripts/verify-gpu.mjs --allow-256` on a supported adapter. the [hardware report](../src/lab/compute/README.md#hardware-validation) separates free-wave, barrier, high-frequency and single-plane checks. 256³ is limited to free propagation. the slit reference above uses numpy independently of webgpu.

run `npm run test:unit`, `npm run test:e2e`, `npm run lint` and `npm run build` for the main checks. the coverage thresholds apply to the physics source files. coverage measures code execution and cannot establish physical accuracy.
