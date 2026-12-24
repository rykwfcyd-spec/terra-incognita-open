"""Construct the bounded record functions and check their population moments."""
from math import log

import numpy as np

from binary_memory import model


LAYERS = {"a": ("A", 1), "x": ("A", 2), "b": ("B", 1),
          "y": ("B", 2), "+": ("B", 3), "-": ("B", 4)}
H = 32 * log(2)
survival = 2.0 ** -np.arange(1, 5)
bins = (1 - survival[:, None]) * survival[:, None] ** np.arange(4)
weights = np.linalg.inv(bins)


def paths():
    """Words of dwell types and their coefficients, in vector order."""
    for start, prefix, chance in (("a", "abx", 1/4), ("x", "x", 1),
                                  ("b", "bx", 1/2), ("y", "yx", 1/2)):
        yield [(start, 1)]
        for loop, p in [("", 1), ("yabx", 1/32)]:
            scale = 4 / (chance * p)
            yield [(prefix + loop + "+", scale), (prefix + loop + "-", -scale)]
    yield [("+", 1)]
    yield [("-", 1)]


def features(label, durations):
    """Input complete outward dwell durations in a half-window, starting at its cut."""
    def value(word):
        if len(durations) < len(word):
            return 0
        result = 1
        current = label
        for symbol, t in zip(word, durations):
            expected, rate = LAYERS[symbol]
            if current != expected or t >= 4 * log(2):
                return 0
            result *= weights[int(t / log(2)), rate - 1]
            current = "B" if current == "A" else "A"
        return result
    return np.array([sum(k * value(word) for word, k in terms) for terms in paths()])


def check(n):
    Q, pi, _ = model(n)
    rates = -np.diag(Q).astype(float)
    jump = Q / rates[:, None] + np.eye(len(Q))
    is_a = np.arange(len(Q)) < 2 * n
    law = np.rint(rates).astype(int)
    assert np.allclose(law, rates) and np.allclose(bins @ weights, np.eye(4))
    assert max(len(w) for terms in paths() for w, _ in terms) == 8

    def conditional(word):
        v = np.ones(len(Q))
        for symbol in reversed(word):
            label, k = LAYERS[symbol]
            v = ((is_a == (label == "A")) & (law == k)) * (jump @ v)
        return v

    V = np.column_stack([sum(k * conditional(w) for w, k in terms) for terms in paths()])
    G = V.T @ (pi[:, None] * V)
    c = np.cos(2 * np.pi / n)
    smallest = np.linalg.eigvalsh(G)[0]
    assert np.isclose(smallest, 6 * (1 - c) / 91, atol=1e-13)
    B = (~is_a).astype(float)
    obs = (pi * B) @ np.linalg.solve(np.eye(len(Q)) - Q, B)
    formula = (69468399 - 655192*c) / (91 * (2620125 - 24712*c))
    assert abs(obs - formula) < 1e-13
    print(f"n={n}, least singular value={smallest:.10g}, p={obs:.15g}, "
          f"necessary T vs zero shift={191.1/(1-c)**2:.8g}")


if __name__ == "__main__":
    for n in (6, 12, 60, 300):
        check(n)
