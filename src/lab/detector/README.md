# detector

## far-field source

Opening the detector from the double-slit experiment carries over the centre spacing in slit widths, the relative phase and the path distinguishability. The phase slider reads degrees, so 0.01π in the experiment becomes 1.8° here. The detector integrates each pixel over its finite area. At fewer than two horizontal pixels per fringe the display warns that bands can be missed.

Each trial starts with a monochromatic particle transmitted by one or both rectangular openings. The wavelength is 0.05 nm, the aperture width a is 40 nm and its height b is 60 nm. The 1.5 × 0.75 mm screen sits at z = 0.50 m. The model assumes normal incidence and uniform illumination. It uses the paraxial Fraunhofer approximation for rectangular apertures in [TU Delft, *Optics*, chapter 6](https://pure.tudelft.nl/ws/portalfiles/portal/181698165/BSc_Optics_2nd_edition_color.pdf#page=155).

In coordinates u = aX/(λz), v = bY/(λz), the predicted probability per du dv is

    sinc²(u) sinc²(v) [1 + V cos(2π s u − φ)]

Here sinc(t) = sin(πt)/(πt), s is the centre separation in slit widths and φ is the phase applied to the right aperture. With one slit, V = 0. With both slits open, the amplitudes have equal magnitude. The cross term integrates to zero on the full plane because the apertures do not overlap. Finite pixel probabilities use eight-point Gauss–Legendre integration along each axis. Out-of-frame probability counts as misses.

For pure path tags with real non-negative overlap, distinguishability D is the optimal guessing advantage for equally likely paths. The ideal visibility before pixel averaging is V = √(1 − D²) (1 − f). This saturates [Englert’s duality bound](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.77.2154) at f = 0. The independent dephasing channel replaces the relative phase with a uniform random phase for a fraction f of trials. Its average interference term vanishes. The visibility readout reports the model parameter, which can exceed contrast estimated from finite pixels or noisy counts.

## live source

For a screen normal to a double-slit wall, the detector plots the coordinate across the openings horizontally. The histogram therefore sums along the slits even for a y-facing wall, where the fringe axis is z. The live 3d packet and the analytical far-field source are separate preparations.

Each trial uses a fresh copy of the surviving wave at the paused instant. The [position measurement rule](https://linqs.stanford.edu/EducationalModules/2026_QuantumHardware/m1.html) gives the mass of each pixel by summing |ψ|² Δx³ over its cells and dividing by the surviving norm squared. Full depth integrates through the box. A selected layer accepts only that one cell of depth. This leaves the simulation unchanged and gives no arrival-time or current measurement.

## counts

Uniform quantum efficiency multiplies every pixel probability. An inverse cumulative draw accounts for both misses and hits. Seeded trials use Mulberry32 and resolve probabilities to about 1 part in 2³². Clearing restarts the sequence. The CSV stores every pixel centre, count and per-trial probability with setup parameters. Both the histogram and the exported expectations include missed trials.

## replay

Changing lab tabs pauses a stream and preserves its counts. Changing the physical unit conversion leaves the same samples in place. Version 2 links encode centres in twentieths of a slit width and phases in fifths of a degree so that both experiment settings and legacy links can be represented exactly. Version 1 links remain readable.

A versioned detector link stores the analytical controls, seed and exposure length. Links replay up to 1,000,000 trials. Longer runs share the setup with zero trials. The parser rejects unknown versions, unsupported controls and excessive counts before allocating trial data. For live runs, keep a notebook file with the CSV. The CSV identifies the paused wave with a 32-bit FNV-1a checksum over the real array bytes followed by the imaginary array bytes in host byte order. This checksum helps match files and does not authenticate them.
