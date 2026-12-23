"""A refuted prediction: does the sign of the window's frequency response decide the reversal? Needs numpy."""
import numpy as np


def valid(w1, w2, b, i, j):
    """Is the period-two-wave orbit with runs i, j, h-i, h-j exact for a trapezoid of flat length w1+1-b and edge b?"""
    p = w1 + w2 + 2
    h = p // 2
    u = np.repeat([1, -1, 1, -1], [i, j, h - i, h - j])
    v = -np.roll(u, (w2 + 1) // 2)
    k = np.convolve(np.ones(w1 + 1 - b), np.ones(b))
    x = sum(k[a] * np.roll(v, a + 1) for a in range(w1))
    return bool((np.sign(x) == u).all())


if __name__ == "__main__":
    w1, w2 = 111, 41
    h, lo = (w1 + w2 + 2) // 2, (w2 + 3) // 2
    count = {}
    for b in (1, 10, *range(20, 41)):
        count[b] = sum(valid(w1, w2, b, i, j) for i in range(lo, h - lo + 1) for j in range(lo, h - lo + 1))
        response = np.sinc(2 * (w1 + 1 - b) / (2 * h)) * np.sinc(2 * b / (2 * h))
        print(f"edge {b:2d}  response {response:+.3f}  exact orbits {count[b]}", flush=True)
    assert count[23] > 0 and all(count[b] == 0 for b in count if b >= 24)
    print("The rule predicted survival up to edge 34. Refuted: none found from 24 on.")
    print("OK")
