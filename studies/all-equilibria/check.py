"""Exact calculations for the examples in PROOF.md. Standard library only."""

from fractions import Fraction as F
from itertools import product


def require(condition, claim):
    if not condition:
        raise ArithmeticError(claim)


def dot(u, v):
    return sum((x * y for x, y in zip(u, v, strict=True)), F(0))


def mv(matrix, v):
    return tuple(dot(row, v) for row in matrix)


def solve(columns, target):
    """Coefficients of target in independent columns, or None."""
    rows = [list(map(F, r)) + [F(t)] for r, t in zip(zip(*columns), target, strict=True)]
    n, at = len(columns), 0
    for c in range(n):
        p = next((i for i in range(at, len(rows)) if rows[i][c]), None)
        require(p is not None, "dependent columns")
        rows[at], rows[p] = rows[p], rows[at]
        rows[at] = [x / rows[at][c] for x in rows[at]]
        for i in range(len(rows)):
            if i != at and rows[i][c]:
                rows[i] = [x - rows[i][c] * y for x, y in zip(rows[i], rows[at])]
        at += 1
    if any(r[n] for r in rows[at:]):
        return None
    return tuple(rows[i][n] for i in range(n))


def chain(masses, flows):
    """Generator with symmetric stationary flows, keyed by unordered pairs."""
    n = len(masses)
    require(min(masses) > 0 and sum(masses) == 1, "stationary masses")
    require(all(f >= 0 for f in flows.values()), "negative flow")
    q = [[F(0)] * n for _ in range(n)]
    for (i, j), f in flows.items():
        q[i][j] += F(f) / masses[i]
        q[j][i] += F(f) / masses[j]
    for i in range(n):
        q[i][i] = -sum(q[i])
    return tuple(map(tuple, q))


def connected(q):
    seen, new = {0}, {0}
    while new:
        new = {j for i in new for j in range(len(q)) if q[i][j] and j not in seen}
        seen |= new
    return len(seen) == len(q)


def word_span(q, colors):
    """Dimension of the span of the color masks and generator applied to one."""
    n = len(q)
    basis, reduced = [], []

    def add(v):
        w = list(v)
        for p, r in reduced:
            if w[p]:
                w = [x - w[p] * y for x, y in zip(w, r)]
        p = next((i for i, x in enumerate(w) if x), None)
        if p is not None:
            reduced.append((p, [x / w[p] for x in w]))
            basis.append(tuple(v))

    add((F(1),) * n)
    for v in basis:
        for c in sorted(set(colors)):
            add(tuple(x if colors[i] == c else F(0) for i, x in enumerate(v)))
        add(mv(q, v))
    return len(basis)


def same_law(target, other):
    """Each machine is (generator, masses, colors, functions).

    The target functions form a basis. Equality of all inner products, masks and
    generator actions gives an isometry intertwining the whole color law.
    """
    (q, p, a, f), (r, m, b, g) = target, other
    require(len(f) == len(q) == len(g), "basis size")
    ip = lambda w, u, v: sum((x * y * z for x, y, z in zip(w, u, v, strict=True)), F(0))
    for i, j in product(range(len(f)), repeat=2):
        require(ip(p, f[i], f[j]) == ip(m, g[i], g[j]), "inner products")
    one = solve(f, (F(1),) * len(q))
    require(all(dot(one, col) == 1 for col in zip(*g)), "constant function")
    for i in range(len(f)):
        for image, copy in [(mv(q, f[i]), mv(r, g[i]))] + [
                (tuple(x * (c == k) for x, c in zip(f[i], a)),
                 tuple(x * (c == k) for x, c in zip(g[i], b))) for k in set(a)]:
            coefficients = solve(f, image)
            require(tuple(dot(coefficients, col) for col in zip(*g)) == copy, "intertwining")


def lamp(atoms, masses, inner):
    """Red states with the given rates into one blue state, plus red flows."""
    n, blue = len(atoms), 1 - sum(masses)
    flows = {(i, n): m * s for i, (m, s) in enumerate(zip(masses, atoms, strict=True)) if s}
    flows.update(inner)
    p = tuple(map(F, masses)) + (blue,)
    functions = ((F(1),) * n + (F(0),), (F(0),) * n + (F(1),), tuple(map(F, atoms)) + (F(0),))
    return chain(p, flows), p, (0,) * n + (1,), functions


def split(s1, s2, m1, m2, k, atoms):
    """The masses and flows in Section 6 for three red atoms."""
    s1, s2, m1, m2, k = map(F, (s1, s2, m1, m2, k))
    gap = s2 - s1
    d1, d2 = k * gap / m1, -k * gap / m2
    beta = (d2 - d1) / gap - s1 - s2
    alpha = d1 - s1 * s1 - beta * s1
    drift = lambda s: s * s + beta * s + alpha
    masses = solve(tuple((F(1), F(t), F(t) ** 2) for t in atoms),
                   (m1 + m2, m1 * s1 + m2 * s2, m1 * s1**2 + m2 * s2**2))
    running, inner = F(0), {}
    for i in range(2):
        running += masses[i] * drift(atoms[i])
        inner[i, i + 1] = running / (atoms[i + 1] - atoms[i])
    require(running + masses[2] * drift(atoms[2]) == 0, "balance of the drift")
    return masses, inner


def three_states():
    """No three-state lamp with two different red rates forces its chain."""
    p = F(1, 3)
    target = lamp((F(2), F(4)), (p, p), {(0, 1): 1})
    require(target[0] == ((-5, 3, 2), (3, -7, 4), (2, 4, -6)), "reference lamp")
    masses, inner = split(2, 4, p, p, 1, (F(1), F(3), F(5)))
    other = lamp((F(1), F(3), F(5)), masses, inner)
    same_law(target, other)
    print("Four-state copy: red rates 1, 3, 5, red masses", *masses)
    print("Flows between neighboring red states", *inner.values())
    count = 0
    grid = product((F(0), F(1, 2), F(3)), (F(1, 3), F(2)), (F(1, 5), F(1, 2)), (F(1, 7), F(2, 5)), (F(0), F(1, 9), F(2)))
    for s1, gap, m1, m2, k in grid:
        if s1 == 0 and k == 0:
            continue
        s2 = s1 + gap
        target = lamp((s1, s2), (m1, m2), {(0, 1): k})
        require(connected(target[0]), "irreducible target")
        e = F(1, 10)
        while True:
            atoms = (s1 + e * e, s2 - e, s2 + e) if k else (s1 - e, s1 + e, s2)
            if atoms[0] >= 0 and atoms[0] < atoms[1] < atoms[2]:
                masses, inner = split(s1, s2, m1, m2, k, atoms)
                if min(masses) > 0 and min(inner.values()) >= 0:
                    break
            e /= 2
            require(e > F(1, 10**9), "small splitting")
        same_law(target, lamp(atoms, masses, inner))
        count += 1
    print("Three-state lamps replaced by a four-state machine:", count)


def polynomial(*c):
    return tuple(map(F, c))


def times(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return tuple(out)


def diffusing_lamp():
    """Red rate 3+x with semicircle density and energy density a(x)."""
    square = polynomial(4, 0, -1)
    a = times(square, polynomial(2, F(-1, 4)))
    derivative = tuple(i * c for i, c in enumerate(a))[1:]
    correction = times(polynomial(0, 1), polynomial(2, F(-1, 4)))
    drift = tuple(x - y for x, y in zip(derivative, correction, strict=True))
    # d(s)=s^2-12s+26 at s=3+x.
    require(drift == (-1, -6, 1), "drift of the diffusing red rate")
    # Integrating ((4-x^2)^(3/2) h)' gives E[(4-x^2)h'(x)-3x h(x)] = 0.
    mean = F(0) / 3                 # h = 1
    second = F(4) / (1 + 3)         # h = x
    p = F(1, 3)
    red = 2 * p
    require((red * (3 + mean), red * (9 + 6 * mean + second)) == (p * (2 + 4), p * (4 + 16)),
            "first two rate moments")
    require(min(2 - F(x) / 4 for x in (-2, 2)) > 0, "positive energy")
    print("Diffusing copy: rate 3+x, a(x)=(4-x^2)(8-x)/4, drift x^2-6x-1")


def path_room():
    """Seven sites on a line. The three unmarked sites are forced."""
    n, p = 7, (F(1, 7),) * 7
    q = chain(p, {(i, i + 1): F(1, 7) for i in range(n - 1)})
    colors = ("a", "room", "b", "room", "c", "room", "d")
    require(connected(q) and word_span(q, colors) == n, "seven independent predictions")
    room = (1, 3, 5)
    exits = {k: tuple(q[i][colors.index(k)] for i in room) for k in "abcd"}
    require(exits == {"a": (1, 0, 0), "b": (1, 1, 0), "c": (0, 1, 1), "d": (0, 0, 1)}, "exits")
    for left, right in ("ac", "ad", "bd"):
        require(dot(exits[left], exits[right]) == 0, "zero past-future probability")
    require(all(exits["a"][i] + exits["c"][i] == 1 == exits["b"][i] + exits["d"][i]
                for i in range(3)), "linear relations")
    kinds = [(a, b, 1 - a, 1 - b) for a, b in product((1, 0), repeat=2) if not a * (1 - b)]
    require(sorted(kinds) == sorted(zip(*(exits[k] for k in "abcd"))), "three kinds")
    # A nonnegative combination positive at the middle site uses b or c.
    require(all(not exits[k][1] or exits[k][0] or exits[k][2] for k in "abcd"),
            "middle indicator is outside the cone")
    print("Seven-site line: prediction dimension", n, "and room kinds", len(kinds))


def turned_room():
    """One turn gives another equilibrium machine. The opposite turn does not."""
    rates = ((-1, 1, 0), (1, -3, 2), (0, 2, -2))
    p = (F(1, 5),) * 5
    door = (F(3, 2), F(1), F(1))

    def machine(inner, out):
        flows = {(i, j): F(inner[i][j]) / 5 for i in range(3) for j in range(i + 1, 3)}
        flows.update({(i, 3): out[i] / 5 for i in range(3)})
        flows.update({(i, 4): (2 - out[i]) / 5 for i in range(3)})
        return chain(p, flows)

    colors = ("room",) * 3 + ("a", "b")
    q = machine(rates, door)
    require(connected(q) and word_span(q, colors) == 5, "five independent predictions")
    identity = tuple(tuple(F(i == j) for j in range(5)) for i in range(5))
    results = []
    for a, b, c in ((6, -2, 3), (6, 3, -2)):
        turn = tuple(tuple(F(x, 7) for x in row) for row in ((a, b, c), (c, a, b), (b, c, a)))
        require(all(dot(turn[i], turn[j]) == (i == j) for i in range(3) for j in range(3)), "orthogonal")
        require(all(sum(row) == 1 for row in turn), "constants")
        inner = tuple(tuple(dot(turn[i], mv(rates, turn[j])) for j in range(3)) for i in range(3))
        out = mv(turn, door)
        # Every word function on the room has max/min at most 3.
        require(min(out) > 0 and max(out) < 2, "exit rates")
        require(all(sum(x for x in row if x > 0) + 3 * sum(x for x in row if x < 0) >= 0
                    for row in turn), "nonnegative predictions")
        results.append((inner[0][1], inner[0][2], inner[1][2]))
        if min(results[-1]) >= 0:
            functions = tuple(mv(turn, f[:3]) + f[3:] for f in identity)
            same_law((q, p, colors, identity), (machine(inner, out), p, colors, functions))
    require(min(results[0]) > 0 > min(results[1]), "one turn is excluded")
    require(sorted(results[0]) != sorted((1, 0, 2)), "different room")
    print("Room rates after one turn", *results[0])
    print("Room rates after the opposite turn", *results[1])


if __name__ == "__main__":
    three_states()
    diffusing_lamp()
    path_room()
    turned_room()
