"""Compare an exported chain with a separate NumPy eigensystem.

Usage: python3 src/lab/many/check.py qm3d-bose-hubbard.json
"""

from itertools import combinations_with_replacement
import json
from pathlib import Path
import sys
import numpy as np


def verify(record):
    if record['format'] != 'qm3d-bose-hubbard' or record['version'] != 1:
        raise ValueError("expected a qm3d chain export in version 1")
    s = record['settings']
    m, n = s['sites'], s['particles']
    if not (2 <= m <= 8 and 1 <= n <= 8 and len(record['basis']) <= 210):
        raise ValueError("unsupported sector")

    # Generate labelled positions in sorted order, instead of recursion in
    # the occupation numbers. Removing a particle maps N to N-1 particles.
    def sector(k):
        return list(combinations_with_replacement(range(m), k))

    positions = sector(n)
    reduced = {row: i for i, row in enumerate(sector(n-1))}
    occ = np.array([[row.count(i) for i in range(m)] for row in positions])
    np.testing.assert_array_equal(occ, record['basis'])
    a = np.zeros((m, len(reduced), len(positions)))
    for j, row in enumerate(positions):
        for site in set(row):
            remaining = list(row)
            remaining.remove(site)
            a[site, reduced[tuple(remaining)], j] = np.sqrt(row.count(site))
    links = sum(left.T @ right for left, right in zip(a[:-1], a[1:]))
    hopping = -s['hopping'] * (links + links.T)
    pairs = np.sum(occ*(occ-1), axis=1)/2
    neighbours = np.sum(occ[:, 1:]*occ[:, :-1], axis=1)
    shift = occ @ np.linspace(-(m-1)/2, (m-1)/2, m)

    def hamiltonian(u):
        return hopping + np.diag(u*pairs + s['adjacent']*neighbours + s['tilt']*shift)

    h = hamiltonian(s['interaction'])
    energy, eigenvectors = np.linalg.eigh(h)
    def difference(expected, actual):
        values = np.array(actual)
        if values.shape != expected.shape or not np.isfinite(values).all():
            raise ValueError("missing or invalid samples in chain export")
        return np.max(abs(expected-values))

    levels = difference(energy, record['energies'])
    frames = record['frames']
    if not 97 <= len(frames) <= 513 or len(frames) != record['stats']['intervals'] + 1:
        raise ValueError("incomplete time series")
    if s['initial'] == 210:
        h0 = hamiltonian(s['initialU'])
        if s['tilt'] == 0:
            # Solve the reflection-even block directly. This avoids numerical
            # mixing with a closely spaced odd state in the full eigensystem.
            index = {row: i for i, row in enumerate(positions)}
            columns = []
            for i, row in enumerate(positions):
                j = index[tuple(m-1-site for site in reversed(row))]
                if j < i:
                    continue
                column = np.zeros(len(positions))
                column[i] = column[j] = 1 if i == j else 1/np.sqrt(2)
                columns.append(column)
            even = np.array(columns).T
            _, vectors = np.linalg.eigh(even.T @ h0 @ even)
            start = even @ vectors[:, 0]
        else:
            _, vectors = np.linalg.eigh(h0)
            start = vectors[:, 0]
        # Fix only the arbitrary real ground-vector sign at the initial time.
        if start @ frames[0]['real'] < 0:
            start = -start
    else:
        start = np.eye(len(occ))[s['initial']]
    t = np.linspace(0, s['duration'], len(frames))
    np.testing.assert_allclose([f['time'] for f in frames], t, atol=1e-13, rtol=0)
    phases = np.exp(-1j*t[:, None]*energy)
    expected = ((start @ eigenvectors)*phases) @ eigenvectors.T
    real = np.array([f['real'] for f in frames])
    imaginary = np.array([f['imaginary'] for f in frames])
    if real.shape != expected.shape or imaginary.shape != expected.shape:
        raise ValueError("incomplete complex amplitudes")
    actual = real + 1j*imaginary
    state_error = np.max(np.linalg.norm(expected-actual, axis=1))

    prob = abs(expected)**2
    mean = prob @ occ
    cov = np.einsum('tk,ki,kj->tij', prob, occ, occ) - mean[:, :, None]*mean[:, None, :]
    checks = dict(norm=prob.sum(axis=1), energy=np.full(len(t), start @ h @ start),
                  fidelity=abs(expected @ start)**2, pairs=prob @ pairs, mean=mean, covariance=cov)
    obs_error = max(difference(reference, [f[key] for f in frames])
                    for key, reference in checks.items())
    print(f"{len(energy)} levels, {len(t)} samples. max deviations in energy levels {levels:.3g}, "
          f"norm of state difference {state_error:.3g}, observables {obs_error:.3g}")
    if not (levels <= 1e-10 and state_error <= 1e-9 and obs_error <= 1e-9):
        raise ArithmeticError("comparison exceeds tolerance, inspect gaps and floating-point sensitivity")


if __name__ == '__main__':
    for file in sys.argv[1:] or ['qm3d-bose-hubbard.json']:
        verify(json.loads(Path(file).read_text()))
