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

    The target functions are a basis of an invariant space containing one.
    Matching inner products, masks and generator actions then intertwines
    every word prediction, including when the basis has fewer functions than states.
    """
    (q, p, a, f), (r, m, b, g) = target, other
    require(len(f) == len(g) <= len(q) and set(a) == set(b), "basis size and letters")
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


def lamp_bounds():
    """Sections 6.1 and 7.1. All masses below are stationary."""
    p = F(1, 3)
    target = lamp((F(2), F(4)), (p, p), {(0, 1): 1})
    low = lamp((F(0), F(10, 3)), (F(1, 15), F(3, 5)), {(0, 1): F(13, 25)})
    same_law(target, low)
    q, masses, colors, basis = low
    require((q[0][1], q[1][0], q[2][1]) == (F(39, 5), F(13, 15), 6), "lower endpoint rates")
    r = basis[-1]
    red = sum(masses[:-1])
    m, second, lower = (dot(masses, tuple(x**k for x in r)) / red for k in (1, 2, 3))
    require((m, second, lower) == (3, 10, F(100, 3)), "lower endpoint moments")
    require(lower * m == second**2, "sharp Cauchy bound")
    # At the two roots of t^2 - 12t + 26 the drift is zero. The unique
    # weights of mean m are positive because the polynomial is negative at m.
    aa, bb = F(12), F(26)
    require(aa**2 / 4 - bb == 10 and m*m - aa*m + bb < 0, "roots straddle the mean")
    require(aa*m - bb == second, "upper endpoint second moment")
    upper = aa*second - bb*m
    require(upper == 42, "upper endpoint third moment")
    print("Stationary red moments", m, second, "third moment range", lower, upper)
    print("Zero-rate endpoint: conditional masses", *(w / red for w in masses[:-1]),
          "generator", q)

    rates = tuple(map(F, (1, 3, 5)))
    weights = (F(1, 12), F(1, 2), F(1, 12))
    activity = []
    for numerators in ((5, 3, 0), (3, 1, 1)):
        flow = {edge: F(n, 8) for edge, n in zip(((0, 1), (1, 2), (0, 2)), numerators)}
        copy = lamp(rates, weights, flow)
        same_law(target, copy)
        q, mass = copy[:2]
        activity.append(-sum(w * q[i][i] for i, w in enumerate(mass)))
        print("Red flows", *flow.values(), "mean activity", activity[-1])
    require(activity == [6, F(21, 4)], "same predictions but different activity")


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
    # At the second set of five orthogonal atoms, w = (1, -32, 0, 0, 0).
    q12, q13, q23 = results[1]
    q11, q22 = -2-q12-q13, -2-q12-q23
    hit = q11 - 32*q12
    certificate = hit * (F(33, 32)**193 - 1) - (q12 - 32*q22)
    require((q11, q22, hit) == (F(-157, 49), F(-180, 49), F(5, 7)), "hinge field")
    require(certificate > 0 and q12 - 32*q22 == F(5754, 49), "polynomial field")
    print("Separating field", hit, "polynomial of degree 193 positive", certificate > 0)


def corner_machine(speed, split_corner=False):
    """The four private probes come first. Each corner shows the same letter."""
    corners = list(product((1, -1), repeat=2))
    if split_corner:
        corners.append((1, 1))
    mass = tuple(F(1, 16) if split_corner and i in (4, 8) else F(1, 8)
                 for i in range(4 + len(corners)))
    flows = {}
    for i, (u, v) in enumerate(corners, 4):
        flows[0 if u > 0 else 1, i] = mass[i]
        flows[2 if v > 0 else 3, i] = mass[i]
    for i in range(4, len(mass)):
        for j in range(i + 1, len(mass)):
            hamming = sum(a != b for a, b in zip(corners[i - 4], corners[j - 4]))
            if not hamming:
                continue
            if not split_corner:
                flows[i, j] = mass[i] * speed * (hamming == 1)
            elif i == 4 or j == 8:
                rate = F(3, 4) if (i == 4) == (hamming == 1) else F(1, 4)
                flows[i, j] = F(1, 16) * rate
            else:
                flows[i, j] = F(1, 16)
    colors = tuple(range(4)) + (4,) * len(corners)
    indicators = tuple(tuple(F(c == i) for c in colors) for i in range(5))
    signs = tuple((F(0),)*4 + tuple(F(v[k]) for v in corners) for k in (0, 1))
    q = chain(mass, flows)
    require(connected(q) and word_span(q, colors) == 7, "rank and connectivity of the room model")
    return q, mass, colors, indicators + signs


def eight_points():
    """Independence is unchanged by writing the points in any word-span basis."""
    static = corner_machine(0)
    q, p, colors, basis = static
    points = list(zip(*basis))
    require(len(set(points)) == 8 and len(set(colors)) == 5, "eight points and five letters")
    require(2*(len(basis) - len(set(colors))) + 3 == 7, "grid length")
    for i, row in enumerate(q):
        directions = [tuple(y-x for x, y in zip(points[i], points[j]))
                      for j, value in enumerate(row) if value > 0]
        require(len(directions) == 2, "two forced neighbors")
        require(solve(directions, (0,)*7) == (0, 0), "independence")
    u, v = basis[-2:]
    require(dot(p, u) == dot(p, v) == dot(p, tuple(a*b for a, b in zip(u, v))) == 0,
            "sign means and mixed moment")
    moving = corner_machine(1)
    split_machine = corner_machine(1, True)
    same_law(moving, split_machine)
    r, weights, _, funcs = split_machine
    require(tuple(row[4] for row in funcs) == tuple(row[8] for row in funcs),
            "copies have the same prediction coordinates")
    require(weights[4] + weights[8] == p[4], "same combined mass")
    require(all(points[4][i] + points[7][i] == points[5][i] + points[6][i]
                for i in range(7)), "dependent displacements")
    require(r[4][5:8] == (F(3, 4), F(3, 4), F(1, 4)) and
            r[8][5:8] == (F(1, 4), F(1, 4), F(3, 4)), "unequal exit rows")
    print("Room corners: rank", len(basis), "points", len(points), "states after split", len(r))
    print("Split rates", *r[4][5:8], "and", *r[8][5:8])


def switching_sensor():
    """Example in Section 7.3. Order each color by its partner across a flip."""
    def make(rates, first):
        other = tuple(F(4)/x for x in rates)
        second = tuple(w*x*x/4 for w, x in zip(first, rates))
        p = tuple(w/2 for w in first + second)
        cross = rates + other
        flows = {(i, i+2): p[i]*rates[i] for i in (0, 1)}
        for i in (0, 2):
            x, y = cross[i:i+2]
            flows[i, i+1] = p[i]*(x*x-10*x+12)/(y-x)
        q = chain(p, flows)
        colors = (0, 0, 1, 1)
        basis = tuple(tuple(F(c == k)*x**j for c, x in zip(colors, cross))
                      for k in (0, 1) for j in (0, 1))
        require(connected(q) and word_span(q, colors) == 4, "sensor rank")
        for i in range(4):
            j = (i+2) % 4
            require(q[i][j] == cross[i] and q[i][j]*q[j][i] == 4, "switching product")
            require(dot(q[i], basis[2*colors[i]+1]) == 12-10*cross[i], "within-color action")
        return q, p, colors, basis

    original = make((F(1), F(4)), (F(4, 5), F(1, 5)))
    require(original[0][0][:2] == (-2, 1) and original[0][1][:2] == (4, -8),
            "aligned and misaligned rates")
    rates = (F(4, 5), F(17, 5))
    first = (F(9, 13), F(4, 13))
    other = make(rates, first)
    same_law(original, other)
    require(dot(first, rates) == F(8, 5) and dot(first, tuple(x*x for x in rates)) == 4,
            "rate moments")
    require(tuple(2*w for w in other[1][2:]) == (F(36, 325), F(289, 325)), "partner masses")
    print("Sensor: rates", *rates, "and", *other[3][-1][2:], "conditional masses",
          *(2*w for w in other[1]), "mean", dot(first, rates), "switching product", 4)


def three_readings():
    """Section 7.4. Exact flow ratios and alternating bounds, no sampled data."""
    # An interior point of (24) with nonzero cost. Each state is (color, sign).
    u, delta = F(1, 3), F(1, 6)
    v = u*u - delta*delta
    states = tuple(product((-1, 1), repeat=2))
    flow = {}
    for (color, sign), (other, hidden) in product(states, repeat=2):
        flip = u + sign*delta
        flow[color, sign, other, hidden] = (F(0) if hidden == sign else
                                          (flip if color != other else 1-flip) / 4)
    for x, h in states:
        row = sum(flow[x, h, y, k] for y, k in states)
        col = sum(flow[y, k, x, h] for y, k in states)
        require(row == col == F(1, 4), "stationary alternating sign")
        forward, backward = flow[x, h, -x, -h]/row, flow[-x, -h, x, h]/col
        require((forward, backward) == (u+h*delta, u-h*delta), "conditional flips")
        require(forward*backward == v, "two consecutive flips")
    for w, flip in ((u, True), (1-u, False)):
        edges = [(mass, flow[y, k, x, h]) for (x, h, y, k), mass in flow.items()
                 if mass and (x != y) == flip]
        require(sum(a for a, b in edges) == w, "class mass")
        require(all(max(a, b)/min(a, b) == (w+delta)/(w-delta) for a, b in edges),
                "common absolute log ratio in one class")
        require(sum(abs(a-b) for a, b in edges)/2 == delta, "coefficient of log ratio")
    print("Alternating sign: states", len(states), "change", u, "two changes", v, "delta", delta)

    # Sum the first ten and eleven terms of exp(-x) and cos(x).
    def bounds(x, cosine):
        term = total = F(1)
        for j in range(1, 11):
            term *= -x*x / ((2*j-1)*(2*j)) if cosine else -x / j
            total += term
        require(0 < x < 2 and 0 < total-term < total, "positive alternating bounds")
        return total-term, total

    a, b, c, d = 19, 1, 1, 19
    tau = F(1, 25)
    m = F(a*d + b*c + 2*c*d, a+b+c+d)
    require(m == 10 and c*d == 19 and a+c == b+d == 20 and a-c == d-b == 18,
            "sensor mean, product and generator on signs")
    def correlation(t):
        return tuple(x*y for x, y in zip(bounds((a+c)*t, False), bounds((a-c)*t, True),
                                        strict=True))

    c1, c2 = correlation(tau), correlation(2*tau)
    require(c1[0] > F(1, 3) and 0 < c2[0] < c2[1] < F(1, 36), "two positive correlations")
    scores = [(2-6*x)*(2-6*y) for x, y in product((0, 1), repeat=2)]
    width = max(scores) - min(scores)
    require(scores == [4, -8, -8, 16] and width == 24, "score range")
    gap, size = F(3, 4), 8192
    require(1-6*c1[0]+9*c2[1] < -gap, "negative score expectation")
    require(gap/width == F(1, 32) and 2*gap/(9*tau) == F(25, 6), "TV and rate lower bounds")
    exponent = 2*size*(gap/2)**2/width**2
    require(exponent == 4, "one-sided Hoeffding exponent")
    # e^4 exceeds its positive partial sum through order five.
    term = total = F(1)
    for j in range(1, 6):
        term *= exponent/j
        total += term
    require(2/total < F(1, 20), "sum of tail bounds")
    print("Sensor a,b,c,d", a, b, c, d, "m", m, "s squared", c*d, "spacing", tau)
    print("Correlations C(tau) > 1/3 and 0 < C(2 tau) < 1/36, scores", *scores,
          "mean below", -gap, "TV above", gap/width, "dissipation above", 2*gap/(9*tau))
    print("Independent triples", size, "threshold", -gap/2, "tail exponent", exponent,
          "sum of errors below 1/20")


if __name__ == "__main__":
    three_states()
    lamp_bounds()
    diffusing_lamp()
    path_room()
    turned_room()
    eight_points()
    switching_sensor()
    three_readings()
