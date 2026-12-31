"""Time bands are closed, ordered by both endpoints. Use (t, t) for a time."""

from math import inf


def stops(entries, exits, lo, hi, minimum=0, maximum=inf):
    """Return the sharp count interval, or None for incompatible data."""
    if not (0 < lo <= hi < inf and 0 <= minimum <= maximum
            and minimum < inf and maximum > 0):
        raise ValueError("invalid travel or stop duration")
    x, y = list(entries), list(exits)
    for bands in (x, y):
        if any(a > b for a, b in bands) or any(
                a > c or b > d for (a, b), (c, d) in zip(bands, bands[1:])):
            raise ValueError("unordered time bounds")
    if len(x) != len(y):
        return None
    n = len(x)
    # Vertex 0 is the origin. A[i], B[j] name cumulative stop counts.
    a = [0] + list(range(1, n + 1))
    b = [0] + list(range(n + 1, 2*n + 1))
    size = 2*n + 1
    edges = [(a[n], b[n], 0), (b[n], a[n], 0)]
    for side in (a, b):
        for u, v in zip(side, side[1:]):
            edges.extend(((u, v, 1), (v, u, 0)))

    for i, (al, ar) in enumerate(x, 1):
        for park in (True, False):
            allowed = []
            for j, (bl, br) in enumerate(y, 1):
                if park:
                    if al > 0 or br < 0:
                        continue
                    short = max(bl, 0) - min(ar, 0)
                    fits = (short <= hi + maximum and br - al >= lo + minimum
                            and br - al > lo)
                else:
                    fits = bl - ar <= hi and br - al >= lo
                if fits:
                    allowed.append(j)
            if not allowed:
                if park:
                    edges.append((a[i-1], a[i], 0))
                else:
                    edges.append((a[i], a[i-1], -1))
                continue
            p, q = allowed[0] - 1, allowed[-1]
            if park:
                edges.extend(((a[i-1], b[p], 0), (b[q], a[i], 0)))
            else:
                edges.extend(((b[p], a[i-1], i-1-p), (a[i], b[q], q-i)))

    def distances(start):
        d = [inf] * size
        d[start] = 0
        for _ in range(size):
            changed = False
            for u, v, bound in edges:
                if d[v] > d[u] + bound:
                    d[v] = d[u] + bound
                    changed = True
            if not changed:
                return d
        return None

    upper = distances(0)
    if upper is not None:
        return -distances(a[n])[0], upper[a[n]]
    return None


if __name__ == "__main__":
    x = [(-5, -5), (-3, -3)]
    y = [(1, 1), (3, 3)]
    delay = sum(v for v, _ in y) - sum(u for u, _ in x) - 4 * len(x)
    print("Common travel time", stops(x, y, 4, 4), "total delay", delay)
    x = [(-3, -3), (-2, -2)]
    y = [(1, 1), (2, 2)]
    print("Moving for 3 to 4 min", stops(x, y, 3, 4))
    print("Moving for 3 to 3.5 min", stops(x, y, 3, 3.5))
    print("Times within half a minute", stops([(-3.5, -2.5), (-2.5, -1.5)],
                                              [(0.5, 1.5), (1.5, 2.5)], 3, 3.5))
