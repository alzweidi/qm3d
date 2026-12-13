# qm3d · experiments

see the [potential catalogue](./README.md#choose-a-potential) and the [physics reference](./usage/concepts.md) for the equations, numerical conventions and limits.

## run locally

use node.js 24.15 or newer in the 24.x series, npm and a browser with webgl 2 enabled. the [package manifest](./package.json) lists the other supported node versions.

```sh
git clone https://github.com/alzweidi/qm3d.git
cd qm3d
npm ci
npm run dev
```

if the project is already installed, run `npm run dev` in its directory. open the local address printed by vite. use `npm run dev -- --port 3000` if port 5173 is busy. press ctrl+c in the terminal to stop the server.

## getting around

open **lab** in the header for the [experiment library, detector, spectrum, comparison, spin, compute, accuracy and notebook tools](./usage/lab.md).

- click the wave name to load or restart an example. the selected potential stays in place.
- drag to orbit, scroll to zoom and right-drag to pan. on a touchscreen, use one finger to orbit and two to zoom or pan.
- press play or space to advance. pause and use step forward for one Δt at a time. the circular arrow in the playback bar clears ψ and resets the clock.
- open **observables** for energy, position, momentum and uncertainties. pause to inspect the current step. a zero wave has no expectation values.
- select **slice**, choose an axis and face the plane. click the plane to pin a density and phase reading.

## check a stationary state

1. under **absorbing boundary**, switch off **absorb outgoing waves**. set **mass m** to 1.
2. choose **harmonic** and **reset model**. open **oscillator eigenstate**, choose (0, 0, 0) and press **prepare state**.
3. open **observables**. the continuum target is 1.5 for total energy, 0.75 each for kinetic and potential, and 0.5 for each uncertainty product.
4. try (2, 1, 0). the target energy rises to 4.5. the real initial wave has no probability current. in the ideal trap its density stays fixed while the phase turns.
5. compare **strang** and **yoshida** at the same simulated time. prepare the state again before each run. small boxes and coarse grids can shift the measured energy even before the first step.

## compare two slits, one slit and a closed wall

1. select **double slit**. selecting a potential keeps the wave you already have. if you started with the trefoil, almost half its probability is already past the wall.
2. choose **both** under **openings** and press **run double slit experiment**. this resets the geometry, simulation and view for a repeatable run. it keeps the opening choice.
3. follow the packet moving from left to right. the silver bars show the actual sampled wall. the reflected wave stays on the left during the initial scattering. on the right, the outgoing waves overlap and form [interference fringes](https://www.feynmanlectures.caltech.edu/III_03.html).
4. at t = 1.75 the simulation pauses. the dashed line at x = 3.625 marks the screen. its plot shows the instantaneous density at each y summed along z with the cell spacing as weight. it neither absorbs the wave nor counts particle arrivals.
5. choose **negative y**, **positive y** or **closed** and press the experiment button again. each run starts with the same packet. pressing the ordinary play button continues the current wave.

the 64³ reference run uses L = 16, m = 1, Δt = 1/128 and 224 steps. the initial packet has centre (−3.5, 0, 0), standard deviations (0.85, 2, 1.2) and wave vector (4, 0, 0). the wall has height 30 and thickness 1. each slit is 1 wide, separated from the other by a solid strip of width 2. the absorber covers 24% per face with strength 8.

for an impenetrable barrier choose **run with hard wall**. switching the openings relaunches the beam. closed gives zero probability on the far side, and both open gives about 29.57% at t = 1.75. the outer faces also reflect, with an absorber inside them. see [validation and limits](./usage/validation.md#the-two-walls) for a finer grid comparison.

for the finite wall, in the [full-grid comparison](./tests/unit/slits.test.js), about 37.15% of the initial probability lies beyond the wall at the pause with both slits open. the closed-wall result is about 0.016%. these numbers describe the entire region x ≥ 0.5 at this time. a [finite barrier](https://qonticlab.rice.edu/notebooks/tunneling/) can transmit some probability. finite-grid error and periodic re-entry can also contribute. the closed run alone cannot isolate tunnelling.

## scatter a packet

to start with a beam mostly below a barrier, choose **lab → experiments → tunnelling**. the default incident energy is 1.5 and the barrier height is 5. about 0.050% of the initial probability moves forward with enough energy along x to reach or exceed that height. the graph shows transmission for one incident energy. **load in 3d** prepares a packet with a spread of energies at t = 0.

to build your own scattering run, follow these steps.

1. choose a 64³ grid and domain length 12. changing either reloads the last example, so do this before preparing the wave.
2. clear ψ. choose **plane barrier** with axis x, height 4 and thickness 1. leave the barrier centred at the origin. use mass 1.
3. set packet centre to (−3, 0, 0), wave vector to (2, 0, 0), width σ to 0.7 and amplitude to 1. add the packet.
4. choose a z slice and play. inspect the density on both sides of the barrier. compare a thinner barrier and the **potential step** by restarting the packet for each run.
5. for a custom double slit, change the model, clear the wave and add your own packet. edit the wall and use ordinary play to keep your settings. the y profile across an x-facing wall shows which cells are open. increase the slit width if an opening spans too few cells.

the packet contains a range of energies. density beyond a wall by itself cannot tell you what fraction tunnelled. inspect the wave before it reaches a periodic edge, and check that changing the box or absorber does not dominate the result.

## drive a trap

choose **custom formula** and apply `0.5*((x-sin(t))^2+y^2+z^2)`. at unit mass this moves a unit-frequency trap back and forth along x. select the x profile, play, and compare the minimum of the potential with the mean position. the drive can do work on the particle, so the total energy can change. use **lab → accuracy** to compare time steps. an oscillation can look constant if every sample lands at the same point in its cycle. resolve the shortest drive period before interpreting the result.

## troubleshooting

- if the canvas is blank, check webgl 2 support and the browser console. verify the node version and run `npm ci` for a fresh dependency install.
- for smoother playback, try 32³, one step per frame and a closed observables panel. changing dt changes the physical time per step.
- if the wave disappears, check p. absorption removes probability. clear ψ and add a packet, or load a starting wave.
- for numerical checks, run `npm run test:unit`. use `npm run lint`, `npm run build` and `npm run test:e2e` to check the app and its browser interactions.
