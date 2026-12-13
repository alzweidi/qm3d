# qm3d lab

open **lab** to pause the simulator. the lab takes one copy of the complex field. each tool starts from that copy. close with **simulator** or escape. applying a result replaces the live wave and resets its timeline. within this lab session you can switch panels and keep your settings, detector counts, paired waves and results. continuous measurements and comparisons pause when hidden. a submitted calculation can finish in another panel. closing the lab or applying a wave ends the session. export any lab data you want to keep first.

## three checks to try

1. **make a fringe pattern one hit at a time.** open detector with both slits. fire one trial, then add a thousand. compare the histogram with its expectation. move the which-path control to 100% and repeat with the same seed. the envelope remains as the fringes fade. from **experiments → double slit**, **open detector** carries over spacing, phase and path information. changing the optics starts a new exposure. **run 3d preset** launches a separate coherent beam with a fixed wall. the 3d scalar solver has no path markers. for the packet in the simulator choose live wave. after a 3d slit run choose **sample this screen** by the wall controls to select the exact dashed layer in the detector.
2. **test a stationary state.** choose harmonic in the simulator and open spectrum. at unit mass and frequencies, compare the lowest levels with 1.5 and 2.5. compare the grid energy with the unbounded trap value. a small residual shows how closely the state solves the equation on this particular grid. a narrow trap can still have a large energy error. prepare state 0 and open observables. check how energy and width change over several steps. use accuracy to compare a smaller time step and a different spatial grid.
3. **watch a packet spread.** load gaussian and turn off absorption in free space. open compare and play. the position density spreads while the momentum distribution stays fixed. switch to two simulations to see the harmonic alternative at the same instant. switch to potential landscapes to sample both energy fields.

## tools and their limits

| panel | scope |
| --- | --- |
| [experiments](../src/lab/experiments/README.md) | ten reduced models with adjustable parameters, graphs and shareable setups. revival opens in an infinite cube at the selected time. the double well and lattice release their coherent amplitudes into free flight at t = 0. read the note under the plot for the differences between the analytical prediction and a finite 3d simulation. |
| [detector](../src/lab/detector/README.md) | seeded repetitions of a preparation. the live source measures a projected position distribution or a chosen cell layer of the paused state. this is an instantaneous measurement, separate from the time-dependent flux through a screen. |
| [spectrum](../src/lab/spectrum/README.md) | low-lying real eigenvectors of the sampled static hamiltonian with periodic or dirichlet boundaries. energy, residuals, nodal structure and coherent superpositions. |
| compare | two evolutions at the same Δt. b uses the settings last chosen for a different potential in the simulator. choosing the same potential compares against its defaults. for a finite double slit, b switches between both openings and a closed wall. hard slits compare with a finite wall with the same openings. the infinite cube compares with periodic free space. a change made after launch affects only the subsequent evolution. position and momentum use the same wave a. |
| [spin & pairs](../src/lab/spin/README.md) | spinor precession, magnetic beam splitting, flux and an entangled pair with dephasing. **3d pulse** gives opposite kicks to two spin components of the paused orbital. evolve both components and select an outcome to return a pure orbital. the flux model can set the relative phase in the detector. |
| [bosons](../src/lab/many/README.md) | an open chain with hopping, tilt, on-site and nearest-neighbour interactions. choose 1–8 particles and 2–8 sites with at most 210 occupation states. export the complex amplitudes, site occupations, correlations and diagnostics. the chain is separate from the 3d field. |
| [compute](../src/lab/compute/README.md) | the paused wave keeps its clock, potential, absorber and effective integrator. hard walls and fourth-order runs use the cpu. webgpu evolves static and driven real scalar fields in single precision on periodic grids. check each complex cell against a double-precision cpu run. 32³ and 64³ results can return to the simulator. larger grids use fresh preparations and return a slice and diagnostics. 256³ requires explicit consent and suitable hardware. |
| [slit precision](./validation.md#independent-calculation) | rebuild the hard-slit beam from its formula. choose the openings and compare the same screen and probability at t = 1.75 on grids up to 512 cells per axis. turn on **repeat with half steps** to separate time sensitivity. export the curves and values as json. |
| [accuracy](../src/lab/numerics/README.md) | step and grid comparisons, error-controlled evolution and a normal-incidence test of the absorbing layer. add a 128³ reference for periodic runs. **long run** checks up to 8192 steps on the starting grid and offers an unsplit reference for closed static runs. export the run as json. extra time samples and off-grid probes check custom potentials for variation missed by regular grids. see [validation and limits](./validation.md). still choose Δt small enough to resolve the fastest drive. an error estimate over one interval cannot guarantee accuracy throughout a long run. |
| notebook | save the paused simulator wave, restore it, export all cells to csv or interpret the state in physical units. to save an evolved lab result, apply it first and reopen the notebook. |

## reading a comparison

the position map sums density along the perpendicular axis with weight Δx. the horizontal profile integrates over the vertical direction too. with the unnormalised forward fft, the probability of a momentum bin is `|FFT(ψ)|² Δx³ / N³`. divide by the appropriate power of Δp = 2π/L to obtain a density. the first bin contains the ambiguous nyquist sample. the spectrum and position cuts both integrate to the remaining probability. the two maps in position and momentum have separate colour scales. two position maps share a brightness scale.

landscapes sample V at the cell centres of one plane at the displayed time. height uses one range for both potentials, including zero. lines connect adjacent samples. for a narrow barrier or slit inspect the profile and its actual discretisation. a potential that varies only perpendicular to a plane looks constant there. change the plane to reveal that variation.

## time and replay

**playback** can target a number of simulation time units per real second. it accumulates fractions of a step, never increases Δt and caps work at six steps per frame. slow devices can lag behind the target. the original steps-per-frame mode remains available.

enable **record timeline** before playing. it stores recent real and imaginary arrays, time and any remaining preset flight. a 48 MiB limit holds up to 96 frames at 32³ or 12 at 64³. manual steps record every state. continuous playback samples at intervals of at least 140 ms, plus a frame when pausing. dragging the timeline pauses playback. advancing from a previous frame replaces its future. changing the solver, wave or grid starts a new history.

open **observables** to plot energy, Δx and Δpₓ for recent readings. the plot uses the actual sample times and labels each vertical range. finite domains and absorption affect expectations. **clip wave** under display cuts the volume or isosurface in the renderer. it leaves solver samples and measurements intact.

## files and units

a `.qm3d` file holds the active potential, complex field, clock, packet settings, solver settings, camera, initial point brightness scale and any change-of-wall warning for a slit beam. the binary wave uses little-endian float64. import checks the format, size, parameter bounds, checksum and probability before replacing the current simulation. the file omits prior timeline frames, lab calculations and inactive potential settings. a setup link recreates a named starting wave at t = 0. a custom or evolved wave needs the file for exact reproduction. links use the current site address. a localhost link needs a copy of the app running at that address.

hard-wall files use version 2 so that older readers reject them. keep the file for these runs. setup links are limited to periodic starting waves.

csv exports t, x, y, z, real and imaginary parts, density and scalar potential in simulation units. hard-wall runs replace the potential column with `excluded_cell` (1 for solid, 0 for open). for length unit ℓ and reference mass mₑ, multiply t by mₑℓ²/ℏ, E by ℏ²/(mₑℓ²) and momentum by ℏ/ℓ. the mass control is in multiples of mₑ. conversion uses the [NIST fundamental constants](https://physics.nist.gov/cuu/Constants/Table/allascii.txt). changing units never modifies the numerical field.
