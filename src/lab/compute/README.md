# compute

Each run owns a dedicated worker. The worker uses the simulator's double-precision CPU evolution or the WebGPU single-precision implementation. Both support the symmetric split step

    exp(−i V Δt/2) · F⁻¹ · exp(−i |k|² Δt/(2m)) · F · exp(−i V Δt/2)

on the same cell-centred periodic grid in units with ħ = 1. This is the [second-order split-operator FFT method](https://www.utupub.fi/server/api/core/bitstreams/32ea6287-cca8-4449-bd76-9616d54185a7/content#page=40).

The paused wave keeps its grid, potential, mass, step size, clock, effective splitting order and boundary settings. The CPU handles time-dependent fields with midpoint sampling and static, non-absorbing fourth-order runs with the simulator's symmetric composition. The simulator uses second order whenever a drive or absorber is active. WebGPU supports static second order, including the same quartic absorber. Both paths multiply each potential half-step by exp(−W Δt/2) for the local absorption rate W. Neither renormalises after evolution.

With hard walls, the CPU worker uses the same Dirichlet propagator as the simulator. Only a live wave can keep a hard wall because it already has zero support in excluded cells. New free packets and the benchmark use the periodic domain.

For free flight without absorption, WebGPU applies the kinetic phase once over the whole requested duration. In Fourier space, multiplying by exp(−iE Δt) m times gives exp(−iE mΔt). Using one Fourier round trip avoids the rounding cost of m−1 additional transform pairs. The clock still advances by m increments, as it does in the simulator. A nonzero potential or active absorber retains all individual splitting steps.

## precision checks

The reported relative probability change is (P₁ − P₀)/P₀, where P = ∫ |ψ|² d³x. An active absorber can reduce P, so this check tests only growth in that case.

On 32³ and 64³, select WebGPU and enable **check every complex cell** to run a second calculation in double precision from the same input. The relative L² difference is ‖ψgpu − ψcpu‖₂ / ‖ψcpu‖₂ at the end time. It includes phase differences and any difference in survival. For identical grids the cell volume cancels. The benchmark separately reports absolute L² error against an analytical solution.

The CPU regression limit is 10⁻⁹. The GPU limit is max(5 × 10⁻⁶, M × 10⁻⁶) for M Fourier round trips. These engineering thresholds flag unusually large changes in probability or discrepancy from a reference. They place no bound on time discretisation, spatial sampling or boundary effects. Both backends can agree on a poorly resolved wave. Check resolution separately with **accuracy**.

Fresh packets and the free benchmark start at t = 0 with second-order splitting and periodic boundaries. The packet retains the selected field, including time dependence, and returns its preparation parameters to the simulator. Its phase kₓx equals kₓ(x − x₀) + 120° modulo 2π for x₀ = −L/6 and kₓ = 8π/L.

Each [WebGPU](https://www.w3.org/TR/webgpu/) transform dispatch owns one axis. Each workgroup loads a line in bit-reversed order. Uniform [WGSL barriers](https://www.w3.org/TR/WGSL/#sync-builtin-functions) separate radix-two stages. Inverse transforms divide by N on each axis. Twiddles, kinetic factors and static potential kicks are evaluated in double precision and rounded for GPU storage. The benchmark combines a uniform state with Fourier mode (3, −2, 1) at equal amplitude. Its exact kinetic energy difference is 7(2π/L)²/m. The reported error is the volume-weighted L² norm of the complex difference, retaining the global phase. This tests phase evolution and the FFT. Spatially varying potentials also introduce splitting error.

The reported timings span worker-side preparation, propagation, readback and diagnostics, including the optional CPU comparison. Adapter selection and worker startup are excluded. Automatic selection prefers the CPU over a known software graphics adapter and retries a failed GPU run on a supported CPU grid. A failed precision check also triggers CPU fallback when available in automatic mode. Explicit GPU mode shows the error and blocks transfer of a failed result.

- 32³ and 64³ keep the full final wave and can return it to the simulator.
- 128³ and 256³ stream GPU uploads and readback in slabs of at most 8 MiB each and return one slice plus scalar diagnostics. CPU runs at 128³ require reported memory and processor headroom.
- 256³ requires explicit opt-in, a non-fallback adapter, a free field, at least 8 GiB of reported device memory, eight logical processors and sufficient buffer, binding, dispatch and workgroup limits. Its complex GPU buffer is 128 MiB. The browser cannot guarantee available graphics memory. A rejected allocation ends the run.

The common slice brightness scale uses the larger amplitude maximum from the two displayed planes. The slice contains the first positive z cell at z = Δx/2.

## hardware validation

From the repository root, run `node scripts/verify-gpu.mjs` with the project's Playwright Chromium installed. The [script](../../../scripts/verify-gpu.mjs) starts a temporary local server and a fresh Chromium profile, requires a non-fallback WebGPU adapter and checks the app's actual compute controls. Add `--allow-256` to include the 128 MiB buffer test. This exercises the same opt-in control and device checks as a manual run. The command exits with an error on missing hardware support or a failed check.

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

These measurements test this hardware and browser combination. The large-grid barrier comparison covers one plane. The free-wave tests compare every complex cell, including on 256³.
