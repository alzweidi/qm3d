"""independent 3d slit benchmark. run python3 scripts/check-walls.py [--ci].

the incident wave, absorber and wall separate into xy and z. diagonalising
each segment in its sine basis gives a separate check on the line solver.
"""
import json
from pathlib import Path
import sys
import numpy as np


def line(length, dx, dt, compact):
    k = np.pi * np.arange(2 * length) / length
    if compact:
        d = 4 * np.sin(k/2)**2
        a = dt * d / (4 * dx**2 * (1 - d/12))
        phase = (1 - 1j*a) / (1 + 1j*a)
    else:
        phase = np.exp(-0.5j * dt * np.minimum(k, 2*np.pi-k)**2 / dx**2)

    def drift(u):
        pair = np.concatenate((u, -u[..., ::-1]), axis=-1)
        return np.fft.ifft(np.fft.fft(pair) * phase)[..., :length]
    return drift


def run(n, steps, compact, closed=False, *, length=16, strength=8):
    dt, dx = 1.75/steps, length/n
    if n % 2 or not np.isclose(round(0.5/dx)*dx, 0.5):
        raise ValueError("put the wall and slit boundaries on cell faces")
    x = (np.arange(n)+0.5-n/2)*dx
    outside = np.abs(x) >= 0.5
    open_rows = (np.abs(x) >= 1) & (np.abs(x) < 2) & (not closed)
    left, right = x <= -0.5, x >= 0.5
    taper = np.sin(np.pi*np.clip(-0.5-x, 0, 0.5))**2
    xy = np.exp(-0.25*(x[:,None]/2)**2 - 0.25*((x+3.5)/0.85)**2 + 4j*(x+3.5))*taper
    z = np.exp(-0.25*(x/1.2)**2)
    xy /= np.sqrt(np.sum(abs(xy)**2))
    z /= np.sqrt(np.sum(z*z))
    # moving the box faces leaves the absorber 3.84 units thick
    edge = np.exp(-0.5*strength*dt*np.maximum(0, 1-(length/2-abs(x))/3.84)**4)
    cap = edge[:,None]*edge
    half = line(n, dx, dt/2, compact)
    whole = line(n, dx, dt, compact)
    part = line(left.sum(), dx, dt/2, compact)
    hole = line(round(1/dx), dx, dt, compact)
    through = np.ix_(open_rows, np.ones(n, dtype=bool))
    blind = [np.ix_(~open_rows, side) for side in (left, right)]
    slits = [np.ix_(open_rows & side, ~outside) for side in (x < 0, x > 0)]

    def along_x():
        if not closed:
            xy[through] = half(xy[through])
        for sector in blind:
            xy[sector] = part(xy[sector])

    for _ in range(steps):
        z = edge*whole(edge*z)
        xy *= cap
        along_x()
        xy[:, outside] = whole(xy[:, outside].T).T
        if not closed:
            for slit in slits:
                xy[slit] = hole(xy[slit].T).T
        along_x()
        xy *= cap
    density = abs(xy)**2*np.sum(abs(z)**2)
    beyond = density[:, right].sum()
    if not (0 <= beyond <= density.sum() <= 1 + 1e-10):
        raise ArithmeticError("invalid probability balance")
    if strength == 0 and abs(density.sum() - 1) > 1e-10:
        raise ArithmeticError("loss without absorption")
    print(f"{n:3}³ L={length} W={strength} {steps:4} steps {'compact' if compact else 'sine':7} "
          f"{'closed' if closed else 'both':6} p = {density.sum():.10f}  beyond = {beyond:.10f}", flush=True)
    return beyond


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--ci']):
        sys.exit('usage: python3 scripts/check-walls.py [--ci]')
    np.testing.assert_equal(run(64, 224, True, True), 0)
    # vary the absorber and box independently at fixed Δx and Δt
    for length, strength in [(16, 0), (16, 4), (16, 16), (24, 8), (32, 8), (32, 0)]:
        run(4*length, 224, True, length=length, strength=strength)
    # transmitted probabilities for the two discretisations in usage/validation.md
    cases = json.loads(Path(__file__).with_name('slit-reference.json').read_text())
    for case in cases:
        grid, intervals = case['n'], case['steps']
        if '--ci' in sys.argv and grid > 128:
            continue
        np.testing.assert_allclose(run(grid, intervals, True), case['compact'],
                                   atol=1e-11 if grid <= 128 else 1e-10, rtol=0)
        np.testing.assert_allclose(run(grid, intervals, False), case['sine'], atol=1e-10, rtol=0)
