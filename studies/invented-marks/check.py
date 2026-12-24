"""Is the task solvable through the device, and is it hidden without marks? Needs numpy."""
import json
from itertools import combinations
from math import comb
from pathlib import Path

import numpy as np

from device import BOXES, Device, servers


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



def walking(device, b):
    """Level B: nine marks are enough to walk around the ring and see whether the two sides have changed places."""
    def seen():
        return links(device, b, range(1, 10))

    def linked(l, x, y):
        return (min(x, y), max(x, y)) in l

    def find(new, to, not_to=()):
        """Mark random nameless items until one is linked as wanted; give up when there is almost surely none."""
        for _ in range(300):
            device.handle("/mark", {"box": b, "from": 0, "to": new})
            l = seen()
            if all(linked(l, new, x) for x in to) and not any(linked(l, new, x) for x in not_to):
                return True
            free(new)
        return False

    def free(*marks):
        for x in marks:
            device.handle("/mark", {"box": b, "from": x, "to": 0})

    while True:                                 # 1: a rung, 2 and 3: the side pieces leaving it in one direction, 4: the next rung
        free(*range(1, 10))
        find(1, [])
        if not (find(2, [1]) and find(3, [1], [2]) and find(4, [2], [1]) and linked(seen(), 3, 4)):
            continue
        now, new = (1, 2, 3), (4, 5, 6)
        while find(new[1], [now[1], new[0]]) and find(new[2], [now[2], new[0]]):
            if now[0] != 1:
                free(*now)
            now, new = new, (7, 8, 9) if new[0] == 4 else (4, 5, 6)
            l = seen()
            if linked(l, 1, now[1]) and linked(l, 1, now[2]):   # back at the start: same side or the other one?
                return int(linked(l, 3, now[1]))
            if not find(new[0], [now[1], now[2]]):              # 1 was a side piece, not a rung: start again
                break



def squares(m, twist):
    """For every item: in how many rings of four servers does it lie?"""
    e = [frozenset(x) for x in servers(m, twist).tolist()]
    return sorted(sum(len(f | g) == 4 and {frozenset((a, b)) for a in f for b in g} & set(e) >= {x, y}
                      for f, g in [(f, g) for f in e for g in e if f != x and g != x and len(f & x) == len(g & x) == 1 and not f & g]
                      for y in e if y == (f | g) - x) for x in e)


def useful_sets(m, k):
    """Share of k-item sets with a side piece at each of the m places. Only these can show whether the ring is twisted."""
    items = [1 << (i // 3) if i % 3 < 2 else 0 for i in range(3 * m)]
    good = 0
    for c in combinations(items, k):
        x = 0
        for y in c:
            x |= y
        good += x == (1 << m) - 1
    return good / comb(3 * m, k)


if __name__ == "__main__":
    right = 0
    for seed in range(20):
        d = Device("A", seed=seed)
        g = naming(d)
        right += g in (d.kinds, [1 - k for k in d.kinds])
    print(f"level A, one mark per item: {right} of 20 sorted correctly")
    assert right == 20
    right = 0
    for seed in range(3):
        d = Device("B", seed=seed)
        right += [walking(d, b) for b in range(BOXES)] == d.kinds
    print(f"level B, nine marks used again and again: {right} of 3 sorted correctly")
    assert right == 3
    for level in "AB":
        d = Device(level, seed=1)
        p = [np.array([d.boxes[d.kinds.index(k)].p[:, j].sum() for j in range(4)]) for k in (0, 1)]
        assert np.allclose(*p)
    print("without marks both kinds give the same probabilities")
    local = [squares(8, t) for t in (0, 1)]
    assert local[0] == local[1]
    counts = {x // 2: local[0].count(x) for x in sorted(set(local[0]))}
    print(f"level B, items by number of rings of four they lie in, same for both kinds: {counts}")
    share = useful_sets(8, 9)
    assert abs(share - 3072 / comb(24, 9)) < 1e-12
    print(f"level B, random sets of nine items that can show any difference: {share:.3%}")
    runs = json.loads((Path(__file__).parent / "runs.json").read_text(encoding="utf-8"))
    for level, want in (("A", 3), ("B", 0)):
        r = [x for x in runs if x["level"] == level and x["counts"]]
        n = sum(x["answer"] is not None and x["answer"] in (x["kinds"], [1 - k for k in x["kinds"]]) for x in r)
        print(f"recorded runs, level {level}: {n} of {len(r)} solved")
        assert (n, len(r)) == (want, 3)
    print("OK")
