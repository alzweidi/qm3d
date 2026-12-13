# compute

Each run owns a dedicated worker. The worker uses the simulator's double-precision CPU evolution or the WebGPU single-precision implementation. Both support the symmetric split step

    exp(−i V Δt/2) · F⁻¹ · exp(−i |k|² Δt/(2m)) · F · exp(−i V Δt/2)

on the same cell-centred periodic grid in units with ħ = 1. This is the [second-order split-operator FFT method](https://www.utupub.fi/server/api/core/bitstreams/32ea6287-cca8-4449-bd76-9616d54185a7/content#page=40).

The paused wave keeps its grid, potential, mass, step size, clock, effective splitting order and boundary settings. Both processors support second-order propagation in all periodic real scalar fields, including spatially varying and time-dependent expressions. The CPU also supports static, non-absorbing fourth-order runs with the simulator's symmetric composition. Both paths multiply each potential half-step by exp(−W Δt/2) for the local absorption rate W. Neither renormalises after evolution.

Both half steps use V(x,y,z,t + Δt/2). For each drive, the worker validates the initial grid, every midpoint and every endpoint. A value outside ±10⁶ or any non-finite sample aborts the run. Sampling at those times can miss a fast drive. The CPU and GPU use the same sampling times, so agreement alone cannot rule out temporal aliasing.

With hard walls, the CPU worker uses the same Dirichlet propagator as the simulator. Only a live wave can keep a hard wall because it already has zero support in excluded cells. New free packets and the benchmark use the periodic domain.

For free flight without absorption, WebGPU applies the kinetic phase once over the whole requested duration. In Fourier space, multiplying by exp(−iE Δt) m times gives exp(−iE mΔt). Using one Fourier round trip avoids the rounding cost of m−1 additional transform pairs. The clock still advances by m increments, as it does in the simulator. A nonzero potential or active absorber retains all individual splitting steps.

## precision checks

The reported relative probability change is (P₁ − P₀)/P₀, where P = ∫ |ψ|² d³x. An active absorber can reduce P, so this check tests only growth in that case.

Select WebGPU and enable **check every complex cell** to run a second calculation in double precision from the same input. The relative L² difference is ‖ψgpu − ψcpu‖₂ / ‖ψcpu‖₂ at the end time. It includes phase differences and any difference in survival. For identical grids the cell volume cancels. The benchmark separately reports absolute L² error against an analytical solution.

On 32³ and 64³ this uses the simulator's CPU solver. On 128³ and 256³ a [memory-bounded implementation](./reference.js) stores a single complex FP64 wave and computes each kinetic phase from the sum of the squared integer wave indices. A table of 3(N/2)²+1 complex phases covers all such sums. It evaluates the field on demand and uses the JavaScript CPU FFT. The comparison streams all complex GPU amplitudes into the error sum before discarding each slab. These implementations share the preparation and potential formulae. Compare to an analytical case as well when possible.

For a spatial comparison at the same end time, start with a fresh packet at the simulator resolution. On larger grids enable **use the simulator spacing for Δt across refinements** and retain the same step scale and count. This sets Δt = scale × (L/N₀)² where N₀ is the simulator grid. Sampling of ψ and V and the kinetic wave numbers still use N. To check time error separately, halve the scale and double the step count. Each run accepts up to 256 steps. A driven 256³ calculation with the CPU check can take many minutes. Stop terminates the worker.

The CPU regression limit is 10⁻⁹. The GPU limit is max(5 × 10⁻⁶, M × 10⁻⁶) for M Fourier round trips. These engineering thresholds flag unusually large changes in probability or discrepancy from a reference. They place no bound on time discretisation, spatial sampling or boundary effects. Both backends can agree on a poorly resolved wave. Check resolution separately with **accuracy**.

Fresh packets and the free benchmark start at t = 0 with second-order splitting and periodic boundaries. The packet retains the selected field, including time dependence, and returns its preparation parameters to the simulator. Its phase kₓx equals kₓ(x − x₀) + 120° modulo 2π for x₀ = −L/6 and kₓ = 8π/L.

Each [WebGPU](https://www.w3.org/TR/webgpu/) transform dispatch owns one axis. Each workgroup loads a line in bit-reversed order. Uniform [WGSL barriers](https://www.w3.org/TR/WGSL/#sync-builtin-functions) separate radix-two stages. Inverse transforms divide by N on each axis. Twiddles, kinetic factors and static potential kicks are evaluated in double precision and rounded for GPU storage. The benchmark combines a uniform state with Fourier mode (3, −2, 1) at equal amplitude. Its exact kinetic energy difference is 7(2π/L)²/m. The reported error is the volume-weighted L² norm of the complex difference, retaining the global phase. This tests phase evolution and the FFT. Spatially varying potentials also introduce splitting error.

The reported timings span worker-side preparation, propagation, readback and diagnostics, including the optional CPU comparison. Adapter selection and worker startup are excluded. Automatic selection prefers the CPU over a known software graphics adapter and retries a failed GPU run on a supported CPU grid. A failed precision check also triggers CPU fallback when available in automatic mode. Explicit GPU mode shows the error and blocks transfer of a failed result.

- 32³ and 64³ keep the full final wave and can return it to the simulator.
- 128³ and 256³ stream GPU uploads and readback in slabs of at most 8 MiB each and return one slice plus scalar diagnostics. CPU runs at 128³ require reported memory and processor headroom.
- 256³ requires explicit opt-in, a non-fallback adapter, at least 8 GiB of reported device memory, eight logical processors and sufficient buffer, binding, dispatch and workgroup limits. The GPU wave uses 128 MiB. With an applied field a second 128 MiB buffer stores the two-component phase multiplier, reused across all static steps or replaced at each midpoint for a drive. The optional FP64 comparison adds 256 MiB of CPU wave storage on 256³ or 32 MiB on 128³, plus scratch arrays. The potential buffer is destroyed before the reference is allocated. The browser cannot guarantee available graphics memory. A rejected 256³ allocation ends the run without CPU fallback.

The common slice brightness scale uses the larger amplitude maximum from the two displayed planes. The slice contains the first positive z cell at z = Δx/2.

## hardware validation

From the repository root, run `node scripts/verify-gpu.mjs` with the project's Playwright Chromium installed. The [script](../../../scripts/verify-gpu.mjs) starts a temporary local server and a fresh Chromium profile, requires a non-fallback WebGPU adapter and checks the app's actual compute controls. Add `--allow-256` to include the large GPU buffers and FP64 comparison. This exercises the same opt-in control and device checks as a manual run. The command exits with an error on missing hardware support or a failed check.

Measured on Apple Metal 3 in Chromium 160.0.8195.19 with `--allow-256` on 13 December 2026. The free runs use L = 10, m = 1 and Δt = 0.08 Δx², so the end times differ across resolutions. Each row compares at the same end time as its own reference.

| case | steps | comparison | error |
| --- | ---: | --- | ---: |
| 32³ free | 8 | absolute L² against the exact wave | 1.116 × 10⁻⁷ |
| 64³ free | 8 | absolute L² against the exact wave | 1.443 × 10⁻⁷ |
| 128³ free | 8 | absolute L² against the exact wave | 1.633 × 10⁻⁷ |
| 256³ free | 8 | absolute L² against the exact wave | 1.799 × 10⁻⁷ |
| 64³ barrier with absorber | 24 | relative L² against CPU over all complex cells | 3.475 × 10⁻⁶ |
| 64³ mode (−27, 16, −5) in V = −3.75 | 27 | absolute L² against the exact wave | 2.128 × 10⁻⁶ |
| 128³ displaced barrier | 8 | relative L² of central slice density against CPU | 1.970 × 10⁻⁶ |
| 64³ mode in V = −3.75 + 127t | 27 | absolute L² against the exact wave | 2.229 × 10⁻⁶ |
| 64³ driven field with absorber | 8 | relative L² against CPU over all complex cells | 8.095 × 10⁻⁷ |
| 128³ Gaussian potential | 8 | relative L² against CPU over all complex cells | 1.204 × 10⁻⁶ |
| 256³ Gaussian potential | 8 | relative L² against CPU over all complex cells | 1.185 × 10⁻⁶ |
| 256³ spatially varying drive | 3 | relative L² against CPU over all complex cells | 5.386 × 10⁻⁷ |

The Gaussian tests use V = 5 exp(−r²/2), m = 1, L = 10 and a common end time of 0.015625. The large driven test uses V = (xy + z²) cos(128t) + 7xz, m = 1.3, L = 11.5 and Δt = 0.137 (11.5/64)². The linear drive starts at t = 0.32 and has a known integral, so it checks the clock and phase directly. These measurements test the stated hardware and browser combination. The displaced-barrier comparison covers one plane.

### motion at a common physical time

Use the Gaussian packet in a centred harmonic trap with all frequencies, mass and ħ equal to one, L = 10. The [Ehrenfest equations](https://jmc.edu/econtent/pg/5549_Quantum%20Mechanics.pdf#page=36) give d⟨x⟩/dt = ⟨pₓ⟩ and d⟨pₓ⟩/dt = −⟨x⟩ in the unbounded trap. At t = 0.5 this predicts −(10/6) cos(0.5) + (8π/10) sin(0.5) = −0.257709803. The periodic simulation initially truncates the packet 4⅔ standard deviations from its centre on the left. The table compares the measured centre to that unbounded prediction. Both step counts use the 32³ spacing for Δt, with scales 0.08 and 0.04 respectively.

| grid | steps | ⟨x⟩ at t = 0.5 | absolute difference | relative ΔP |
| --- | ---: | ---: | ---: | ---: |
| 128³ | 64 | −0.257688229 | 2.16 × 10⁻⁵ | −1.89 × 10⁻⁵ |
| 128³ | 128 | −0.257697666 | 1.21 × 10⁻⁵ | −3.74 × 10⁻⁵ |
| 256³ | 64 | −0.257688034 | 2.18 × 10⁻⁵ | −1.75 × 10⁻⁵ |
| 256³ | 128 | −0.257697745 | 1.21 × 10⁻⁵ | −3.50 × 10⁻⁵ |

Halving Δt improves this position estimate. The extra single-precision transforms roughly double the probability drift. No absorber is active here. Treat that loss as numerical error. For longer runs, compare with the FP64 reference and specify how much drift the calculation can tolerate.
