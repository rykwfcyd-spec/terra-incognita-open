"""FIFO caches: more room, more misses, for a one-step Markov request stream. Exact fractions, standard library only."""
from fractions import Fraction as F

ONE = F(1)
B = {0: {1: ONE}, 1: {2: ONE}, 2: {3: ONE}, 3: {0: F(3, 5), 4: F(2, 5)}, 4: {5: F(99, 100), 6: F(1, 100)},
     5: {0: F(7, 10), 1: F(1, 30), 2: F(4, 15)}, 6: {0: ONE}}


def miss_rate(chain, k):
    """Long-run miss rate from an empty cache; asserts that only one closed class is reachable."""
    idx, todo, out = {((0,), 0): 0}, [((0,), 0)], []
    for q, c in todo:
        row = {}
        for p, w in chain[c].items():
            s = (q if p in q else (q + (p,))[-k:], p)
            if s not in idx:
                idx[s] = len(todo)
                todo.append(s)
            row[idx[s]] = row.get(idx[s], 0) + w
        out.append(row)
    n = len(todo)

    def reach(i):
        seen, stack = {i}, [i]
        while stack:
            for j in out[stack.pop()]:
                if j not in seen:
                    seen.add(j)
                    stack.append(j)
        return seen
    r = [reach(i) for i in range(n)]
    closed = {frozenset(x) for x in r if all(r[j] == x for j in x)}
    assert len(closed) == 1
    c = sorted(next(iter(closed)))
    pos = {s: i for i, s in enumerate(c)}
    m = [{} for _ in c]                      # balance equations, one replaced by total probability 1
    for s in c:
        m[pos[s]][pos[s]] = m[pos[s]].get(pos[s], 0) - 1
        for t, w in out[s].items():
            m[pos[t]][pos[s]] = m[pos[t]].get(pos[s], 0) + w
    m[-1] = {i: ONE for i in range(len(c) + 1)}
    size = len(c)
    for i in range(size):
        j = min((j for j in range(i, size) if m[j].get(i)), key=lambda j: len(m[j]))
        m[i], m[j] = m[j], m[i]
        d = m[i][i]
        m[i] = {a: x / d for a, x in m[i].items() if x}
        for j in range(size):
            f = m[j].get(i) if j != i else None
            if f:
                for a, x in m[i].items():
                    y = m[j].get(a, 0) - f * x
                    if y:
                        m[j][a] = y
                    else:
                        m[j].pop(a, None)
    pi = [row.get(size, F(0)) for row in m]
    return sum(pi[pos[s]] * w for s in c for p, w in chain[todo[s][1]].items() if p not in todo[s][0])


def phi(a, b):
    if a == b or len(b) <= 2:
        return 0
    x, y = a
    if b[:2] == (x, y):
        return 2
    return int(b[0] == y or (x not in b and b[2] == y))


def potential():
    """Room 2 -> 3 never hurts: checks a potential function on every reachable pair of caches."""
    seen, todo = {((), ())}, [((), ())]
    while todo:
        a, b = todo.pop()
        for p in sorted(set(a) | set(b)) + [max((*a, *b, -1)) + 1]:
            ma, mb = p not in a, p not in b
            s = ((a + (p,))[-2:] if ma else a, (b + (p,))[-3:] if mb else b)
            assert mb - ma + phi(*s) - phi(a, b) <= 0
            names = {}
            s = tuple(tuple(names.setdefault(x, len(names)) for x in q) for q in s)
            if s not in seen:
                seen.add(s)
                todo.append(s)
    return len(seen)


if __name__ == "__main__":
    r4, r5 = miss_rate(B, 4), miss_rate(B, 5)
    assert r4 == F(164546237666924713925854136055518144, 399495206337120258105464554826607375)
    assert r5 == F(440699, 953250)
    print(f"room 4: {float(r4):.4%} misses, room 5: {float(r5):.4%} misses (exact fractions agree)")
    print("room 2 -> 3: potential holds on all", potential(), "states")
    print("OK")
