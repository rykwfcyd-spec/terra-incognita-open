"""Is the task solvable through the device, and is it hidden without marks? Needs numpy."""
from itertools import combinations

import numpy as np

from device import BOXES, Device


def links(device, b, marks):
    """Which marked items are linked, from pairs of distinct marks: linked items disagree in 1/4 of the rounds, others in 3/8."""
    c = device.handle("/observe", {"box": b, "rounds": 2 * 10**6})["counts"]
    tot, dis = {}, {}
    for key, x in c.items():
        (a, s), (d, t) = (y.split(":") for y in key.split(","))
        k = tuple(sorted((int(a), int(d))))
        tot[k] = tot.get(k, 0) + x
        dis[k] = dis.get(k, 0) + x * (s != t)
    return {k for k in combinations(sorted(marks), 2) if k in tot and dis[k] / tot[k] < .3125}


def naming(device):
    """Level A: give every item its own mark, read off all links and compare the spectra."""
    n, kinds = device.boxes[0].n, []
    for b in range(BOXES):
        for k in range(1, n):
            device.handle("/mark", {"box": b, "from": 0, "to": k})
        a = np.zeros((n, n))
        for x, y in links(device, b, range(n)):
            a[x, y] = a[y, x] = 1
        kinds.append(tuple(np.round(np.linalg.eigvalsh(a), 6) + 0.0))
    return [int(k != kinds[0]) for k in kinds]


if __name__ == "__main__":
    right = 0
    for seed in range(20):
        d = Device("A", seed=seed)
        g = naming(d)
        right += g in (d.kinds, [1 - k for k in d.kinds])
    print(f"level A, one mark per item: {right} of 20 sorted correctly")
    assert right == 20
    for level in "AB":
        d = Device(level, seed=1)
        p = [np.array([d.boxes[d.kinds.index(k)].p[:, j].sum() for j in range(4)]) for k in (0, 1)]
        assert np.allclose(*p)
    print("without marks both kinds give the same probabilities")
    print("OK")
