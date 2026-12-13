# qm3d · interactive 3d quantum wave engine

follow a quantum wave through a pair of slits, trap it in a ring or write your own potential. qm3d solves the time-dependent schrödinger equation in the browser and renders the evolving wave in 3d.

> colour follows the phase arg(ψ). rotate the wave, cut a slice through it or follow a surface of equal probability density.

---

## demo

[open qm3d](https://qm3d.netlify.app/)

---

## what this is

the 3d simulator evolves one nonrelativistic particle in a cubic box with a real scalar potential and an optional absorbing layer. the [lab](./usage/lab.md) adds experiments, measurements, a two-component spin pulse, interacting bosons on finite lattices and reduced models of magnetic fields and entangled spins. see [validation and limits](./usage/validation.md) for reproducible calculations.

- load six starting waves or build a superposition of gaussian packets
- try 17 potential models or enter a formula that varies in space and time
- inspect energy, position, momentum and uncertainty alongside six views of the same wave
- open **lab** to count individual detections, solve for eigenstates, compare two runs or check convergence
- use **playback** to slow down and rewind. **notebook** saves a full-precision 3d state and exports numerical data

---

## why i built this

summer boredom + wanting to relearn some physics. i saw a few open‑source 2d tdse toys, built my own 2d version in another repo (more art than classroom), then went hunting for a good open‑source 3d one. didn’t find one, so i made one and i’m pushing it towards “proper” while keeping it tiny.

---

## install & run

use node.js 24 (see `.nvmrc`), stable [rust with rustup](https://rustup.rs/) and a browser with webgl 2 enabled. the browser needs webassembly for the boson solver and slit refinement. webgpu is optional.

```bash
rustup target add wasm32-unknown-unknown
npm ci
npm run dev
```

open the printed localhost url. vite builds the [rust library](./engine/) for the browser on startup, builds and tests. the wasm target uses only the rust standard library. after editing rust, run `npm run engine:build` or restart vite. run `npm run engine:test` to test the native kernels. [validation and limits](./usage/validation.md) includes the longer checks.

### run without the browser

the [standalone engine](./engine/README.md) runs from a rust project or the command line. the cli accepts one json job or a batch, and can return the full complex wave for a later run.

```sh
cargo build --release --locked --manifest-path engine/Cargo.toml --bin qm3d-cli
engine/target/release/qm3d-cli engine/examples/oscillator.json
```

the oscillator example should return energy close to 2.875 and probability close to one. see [speed and accuracy checks](./usage/validation.md#engine-benchmarks) to compare against javascript.

try the [guided experiments](./usage.md) or read the [physics reference](./usage/concepts.md) for equations and numerical limitations.

---

## reading the wave

click the wave name to load or restart an example. the potential stays in place. auto orbit moves the camera independently of the simulation clock. use the crosshair to stop the orbit and restore the view.

- **trefoil** starts with a knotted zero of ψ. switch between volume and vortices to see how the surrounding probability flows around the knot.
- **linked rings** starts with two circular vortices in perpendicular planes. each threads the other once. try vortices, then face a slice along y to see the winding around the two crossings.
- **vortex pair** combines gaussian beams with opposite winding numbers ±2 about z and opposite longitudinal momenta. the shared axis has double winding, so the single-winding detector can be empty.
- **orbital** mixes the ℓ = 4 oscillator states with magnetic quantum numbers ±2 in a 3 to 1 amplitude ratio. try the centred harmonic trap with mass and all three frequencies set to 1. turn off absorption. the ideal density stays fixed while the phase evolves. the finite box, grid and time step introduce small deviations.
- **collision** sends two packets towards one another along x.
- **gaussian** starts with a single broad packet.

### viewing the same state

- **volume** integrates |ψ|² along the viewing ray. the lit contour marks `densityScale × |ψ|² = 0.0025`. switch off density contours and probability current under display for a plain projection.
- **current** traces the direction of the probability current `j = Im(ψ* ∇ψ) / m` at one instant. the bright end points downstream. line length is a drawing choice. the curves do not represent particle paths.
- **vortices** locates isolated zeros where the phase winds once around a cell face. the solver grid sets the limit on what can be distinguished. weak signals, multiple windings, ambiguous cells and zeros exactly on grid edges may leave gaps.
- **surface** follows a chosen percentage of the current peak density. at 20%, every point on the surface has one fifth of the peak density. the second reading estimates the fraction of the remaining probability above that density by summing |ψ|² at display lattice samples. small or sharply curved regions can be sensitive to the grid spacing.
- **slice** cuts perpendicular to x, y or z. the frame icon faces the plane. contours trace 5%, 25%, 50% and 75% of that slice’s peak density. hover to read (x, y, z), |ψ|² and phase in radians. tap to pin the reading, then try stepping time or moving the plane. tap the marker again to release it. near a zero of ψ, a dash indicates that the phase is unresolved.
- **points** draws one sample per grid cell. larger points indicate a larger amplitude.

p is the total probability in the box, computed as `Σ |ψ|² Δx³` from the solver arrays. the absorbing boundary reduces it. preparing a state or adding a packet normalises the wave. hue, brightness and highlights are visual aids. changing them leaves ψ untouched.

---

## build a wave

pause with space. use the circular arrow to clear the state and reset time. set the centre and wave vector under **wave packet**, then press **add packet**. step forward once or press space to run.

- **width σ** sets the standard deviation of the untruncated probability density. open **phase & widths** to set each axis independently. narrower packets spread faster in free space.
- **wave vector** sets the carrier momentum in units with ħ = 1. a free packet travels at `k / m`. leave room for its momentum spread `1 / (2σ)` below the grid limit `π / Δx`.
- **amplitude and initial phase** set the complex coefficient of the new, unit-normalised packet. phase is in degrees at its centre. each addition normalises the sum. exact cancellation leaves the previous state intact.

in free space, add two identical packets at opposite x positions with wave vectors pointing towards each other. set both amplitudes to 1 and the phases to 0° and 180°. watch the dark central fringe in a z slice.

---

## choose a potential

open **potential → all 18 models** for the gallery. the wireframes show potential energy on a slice of the current grid. they use each model’s own scale and settings. the dashed frame marks zero energy. switching models keeps the wave and clock. the profile shows one line of actual grid samples, so a thin wall can shift or disappear as you move it between cells.

| try | models | what to watch |
| --- | --- | --- |
| propagation | free space, constant, uniform force | a constant offset rotates the global phase. a uniform force accelerates the packet until it reaches the jump at the periodic edge. |
| scattering | potential step, plane barrier, double barrier, double slit | the step shifts a whole half-space. a barrier has finite thickness. resolve both the wall and the openings with several grid cells. |
| confinement | box well, spherical well, harmonic, double well, ring trap | the box and sphere have finite depth. set a harmonic frequency to zero to release that axis. |
| radial forces | gaussian, soft coulomb, soft yukawa, morse | a positive gaussian makes a hill. the two softened models have a finite core radius. zero screening reduces soft yukawa to soft coulomb. |
| periodic structure | optical lattice | choose the active axes and fit a whole number of periods across the box. |

### double slit

choose **run with hard wall** to exclude solid cells and impose zero wave amplitude on their faces. try the closed control, then open both slits. at t = 1.75 the 64³ preset gives 0% and 29.57% respectively beyond the wall. **lab → slit precision** repeats the same preparation on progressively finer grids. at 512 cells per axis it gives 27.996% with the smaller time step. [compare the two spatial methods and the time steps](./usage/validation.md#independent-calculation) before interpreting the difference.

**lab → experiments → double slit** shows the far-field prediction. **open detector** carries the slit spacing, phase and path information into a counting experiment. the 3d preset uses a separate coherent wave, a fixed slit geometry and a screen close to the wall. use **sample this screen** to measure that simulated wave at the selected instant.

select **double slit → run double slit experiment** to replace the current wave with a beam approaching from the left. the preset loads a centred wall on 64³, keeps the chosen openings and pauses at t = 1.75. the silver bars correspond to the cells occupied by the finite potential. the dashed line marks the sampling plane. the graph shows instantaneous probability density integrated along the slits.

repeat with one opening or the wall closed to distinguish interference from background transmission. see the [experiment settings and reference results](./usage.md#compare-two-slits-one-slit-and-a-closed-wall).

### oscillator eigenstate

choose **harmonic** with three positive frequencies. open **oscillator eigenstate**, set each quantum number from 0 to 6 and press **prepare state**. this replaces the wave with a product of [oscillator eigenfunctions](https://ximera.osu.edu/firststeps24html/aFirstStepInXimera/basics/Orth_Poly) and resets time. turn off absorption and compare the grid energy under **observables** with the unbounded trap value `E = Σᵢ ωᵢ(nᵢ + ½)`. a state that reaches the box edges or has closely spaced nodes can differ appreciably from the ideal solution.

### custom formula

enter `0.5*r^2 + 0.4*x*cos(2*t)` for a driven trap or `4*step(0.5-abs(x))` for a slab. press **apply formula**. coordinates `x`, `y`, `z` are relative to the box centre, `r` is their radial distance and `t` is simulation time.

use `pi` or `π`, parentheses, `+ - * / ^` and explicit multiplication. supported functions are `exp log sqrt abs sin cos tan sinh cosh tanh step` and two-argument `min max`. `step(u)` is 1 for `u ≥ 0` and 0 otherwise. expressions can use up to 256 characters and 96 tokens. every sampled value must be finite and within ±10⁶. if a later sample fails, playback stops at the last completed step.

---

## simulation

the solver uses dimensionless units with ħ = 1 and adjustable mass `m`. it evolves

`i ∂ψ/∂t = [−∇²/(2m) + V(x,y,z,t) − iW(x,y,z)] ψ`

- **grid size and domain length** set the spacing `Δx = L / N` on a cell-centred 32³ or 64³ grid. changing either restarts the last example and discards added packets. the defaults are `N = 32`, `L = 10` and `m = 1`.
- **dt scale** sets `Δt = scale × Δx²`, with a default scale of 0.08. doubling N at fixed L and scale quarters the step. **steps per frame** changes how many steps run between renders.
- **hard walls** use reflecting outer faces, with optional absorption inside them. the infinite cube uses sine-mode evolution. hard slits use a second-order split of directional implicit solves. [method and refinement study](./usage/validation.md#numerical-method).
- **strang** is the default second-order method on periodic grids. it applies a potential half-step, multiplies each fourier mode by `exp(−i |k|² Δt / (2m))`, then repeats the potential half-step. time-dependent formulas use the [midpoint method](https://www.sciencedirect.com/science/article/pii/S0021999118306491) with both halves evaluated at `t + Δt/2`.
- the fourth-order [yoshida composition](https://publikationen.bibliothek.kit.edu/1000075070/4400052#page=22) combines three strang steps. choose a static potential and turn off absorption to enable it. the middle step runs backwards and would amplify the absorbing layer.
- **absorbing boundary** adds a quartic ramp to W at each face. the default layer spans 15% of L per face with strength 3. contributions add at edges and corners. the fft grid stays periodic, so any wave that gets through reappears on the opposite side. turn off absorption to study probability conservation.

---

## check the result

**lab → accuracy → long run** compares the full complex wave at 16 checkpoints over as many as 8192 steps. choose a closed static system to check against an unsplit evolution. **lab → bosons** solves a separate finite chain with on-site and nearest-neighbour interactions and [exports the complete complex state](./src/lab/many/README.md).

**lab → accuracy** compares waves at the same physical time with different grids and time steps. export the report and save the initial wave in **notebook** to repeat the comparison. [validation and limits](./usage/validation.md) shows why a small energy residual can coexist with a 26% error.

open **observables** for kinetic, potential and total energy, plus each axis’s mean position, mean momentum, standard deviations and uncertainty product. averages use the probability still in the box. energy uses the real potential at the displayed time. it can change under driving or absorption. position uses fixed box coordinates, so a packet crossing a face can appear to have a large spread.

for a static field with absorption off, **ΔE** tracks energy drift since the first reading. reopening observables, preparing a state, adding a packet or changing the solver starts a new comparison. readings update roughly every 0.3 seconds during playback and on every manual step. pause to read the current state.

**near nyquist** measures the fraction of spectral weight with any wave number component at or above 80% of `π / Δx` in magnitude. a large value warns of poor resolution. compare the same initial state at the same simulated time after halving the time step, then refine the grid. check that your observable settles, especially for sharp barriers or fast drives.

at exactly the grid limit, opposite travelling waves can have identical samples. the [symmetric fourier convention](https://math.mit.edu/~stevenj/fft-deriv.pdf#page=5) assigns this mode zero signed momentum and retains its full squared momentum for kinetic energy. the display interpolates it as a standing wave. total probability always comes from the original grid.

the [evolution tests](./tests/unit/evolution.test.js) compare plane-wave phase, free packet motion and spreading, and the oscillator ground state against analytic solutions. for a 32³ oscillator with `L = 14`, `m = 1.25`, `ω = 0.8` and no absorption, halving Δt gives the following relative L² errors in the complex wave at `t = 1`.

| integrator | Δt = 0.125 | Δt = 0.0625 | error reduction |
| --- | ---: | ---: | ---: |
| strang | 1.209 × 10⁻³ | 3.018 × 10⁻⁴ | 4.01× |
| yoshida | 8.634 × 10⁻⁶ | 5.386 × 10⁻⁷ | 16.03× |

these results describe one smooth test case. the test sets Δt directly, beyond the slider range, to make the time step error easier to measure. run `npm test -- tests/unit/evolution.test.js` to repeat the checks.

---

## performance notes

- the volume views share a half-float 3d texture. points use additive sprites. volume and points keep their exposure fixed during evolution.
- point size scales with distance and dpr and respects the gpu’s point size limit.
- stills use up to 3840 pixels on the long edge. recordings target 1920 pixels on the long edge in webm or mp4, depending on browser support. both export the scene without the interface or probe readout.
- 64³ has eight times as many cells as 32³. try 32³ for smoother playback.

---

## troubleshooting

- **ringing at a wall** can signal an unresolved edge. refine the grid and compare with a smoother potential.
- **waves reappearing across the box** can mean the absorber is too narrow or weak. widen it first. abrupt damping can cause reflections.
- **a tiny wave** may occupy very few cells. zoom in to inspect it and check the grid spacing before reducing L.
- **a stationary density** can still have evolving phase. enable **phase hue** to see it.

---

## roadmap (rough)

- i'll keep going and see where it leads.

---

## dev notes

- react + three.js + vite + tailwind.
- on 32³ and 64³ the live simulator uses [rust compiled to webassembly](./engine/src/) for preparation, field sampling, periodic and hard-wall propagation, measurements and the larger lab calculations. the [javascript implementation](./src/physics/) supplies a fallback and independent checks. **lab → notebook** identifies the active backend. the cpu uses double precision. webgpu has its own single-precision shader kernels.
- the periodic solver uses a radix-2 fft with round-trip tests. each axis uses `k = 2πj / L` with `j = 0, …, N/2 − 1, −N/2, …, −1`. the propagator caches kinetic and static potential factors. a time-dependent potential is sampled again for each step.
- the periodic 32³ grid is reconstructed on a 64³ display lattice using its periodic fourier modes. this improves sampling between grid points without introducing new physical frequencies. the 64³ solver grid is drawn at native resolution.
- hard-wall slices and volumes interpolate density separately from phase on the native grid. projections treat excluded cells as solid. the current follows the discrete continuity equation with zero normal flux through solid faces.
- for periodic runs, current uses the same fourier modes as the solver. for each axis, multiply the transformed line by its signed wave number (zero at nyquist), transform back and take the real part of the product with the conjugate of ψ. the constant factor 1/m cancels when normalising the direction. a deterministic set of seeds follows the probability distribution. each streamline integrates the direction of the interpolated current in both directions with a midpoint step, stopping near nodes and stagnation points.
- for periodic runs, the slice projects the complex field onto a chosen plane by fourier interpolation. zero-padding the two remaining axes gives a 256² image. the probe evaluates the native projected field at the pointer coordinates independently of texture resolution, brightness or colour. the extra display samples do not add physical resolution.
- the trefoil uses a stereographic map to the unit 3-sphere, with its zero set given by `2u³/(3√3) − v² = 0`. the displayed core is extracted from the evolving field by phase winding and bilinear root finding.
- the texture carries density and the real and imaginary parts separately. a fourth channel stores integrated density towards the light for self-shadowing. the shader interpolates density directly and recovers phase from the complex pair, avoiding a false seam at ±π.
- the volume samples at intervals of at most half a display cell. with contours off, each segment contributes opacity `1 − exp(−28 × densityScale × |ψ|² × ds)` for distance `ds` inside the box. the surface view refines the first density crossing and samples four rays per pixel to smooth the silhouette.

---

## acknowledgements

shout‑out to all the fft giants we stand on. any bugs are mine.

---

## references

- feit, fleck & steiger (1982), [solution of the schrödinger equation by a spectral method](https://doi.org/10.1016/0021-9991(82)90091-2)
- leforestier et al. (1991), [a comparison of different propagation schemes for the time dependent schrödinger equation](https://www.sciencedirect.com/science/article/pii/002199919190137A)
- for more on the fft, see frigo & johnson (fftw) and press et al. *numerical recipes*.

---

## want to cite?

> “abedalaziz alzweidi, qm3d: a tiny 3d quantum wave engine in the browser (2025), [https://github.com/alzweidi/qm3d](https://github.com/alzweidi/qm3d).”

---

## licence

educational use licence (eul) — non‑commercial educational and research use only. see [`LICENSE`](./LICENSE) for the full terms and contact info.

---

## notes for reviewers

start with [the propagator](./src/physics/evolution.js), [grid and absorber](./src/physics/quantum.js), [potential definitions](./src/physics/potentials.js) and [observables](./src/physics/observables.js).

---

## and don't forget to star if you like it
