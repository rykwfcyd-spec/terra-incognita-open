"""Fourteen causes at a cut, but at least 2n + 8 hidden states. Needs numpy.

The exact numbers behind the proofs: rank, the three-phase mixture, the rotation, the moments used by the test, and the ten-state comparison.
"""
import numpy as np

import detection
import memory


def ten_states():
    """The comparison process without a phase shift: three phases, of which two can be merged in every layer."""
    n = 3
    Q, _, _ = memory.model(n)
    weights = Q * memory_mass(n)[:, None]
    np.fill_diagonal(weights, 0)
    a0, a1, b0, b1 = np.arange(12).reshape(4, 3)
    shifted = np.roll(a0, -1)
    weights[b1, shifted] = weights[shifted, b1] = 0
    weights[b1, a0] = weights[a0, b1] = 1
    rates = np.r_[np.repeat([1, 2, 1, 2], n), 3, 4]
    mass = weights.sum(1) / rates
    assert np.allclose(mass, memory_mass(n))
    P = weights / mass[:, None] - np.diag(rates)
    groups = [[layer[0]] for layer in (a0, a1, b0, b1)] + [list(layer[1:]) for layer in (a0, a1, b0, b1)] + [[12], [13]]
    total = np.column_stack([P[:, g].sum(1) for g in groups])
    assert all(np.allclose(total[g], total[g[0]]) for g in groups)
    return len(groups)


def memory_mass(n):
    return np.r_[np.full(n, 2.), np.full(n, 2.), np.full(n, 2.), np.full(n, 1.), n / 3, n / 4]


def moments():
    """Moments of the net movement W between visits to P, from its characteristic function 4 / (5 - cos t)."""
    t = 2 * np.pi * np.arange(400) / 400
    law = np.array([(4 / (5 - np.cos(t)) * np.cos(w * t)).mean() for w in range(60)])
    w = np.arange(60)
    return law[0] + 2 * law[1:].sum(), 2 * (law * w**2).sum(), 2 * (law * w**4).sum()


if __name__ == "__main__":
    for n in (6, 12, 60, 300):
        memory.check(n)
        detection.check(n)
    print("comparison without a phase shift:", ten_states(), "states after merging")
    one, second, fourth = moments()
    assert np.allclose((one, second, fourth), (1, 1 / 4, 5 / 8))
    print(f"net movement: E W^2 = {second:.4f}, E W^4 = {fourth:.4f}")
    print("OK")
