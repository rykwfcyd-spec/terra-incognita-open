"""Exact calculations for the binary law in PROOF.md.

Python 3.10 or later supplies zip(..., strict=True) for the vector dimensions.
Only the standard library is needed.
"""

from fractions import Fraction as F
from itertools import product
from math import prod


def require(condition, claim):
    if not condition:
        raise ArithmeticError(claim)


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def mv(matrix, v):
    return tuple(dot(row, v) for row in matrix)


def mm(left, right):
    cols = tuple(zip(*right, strict=True))
    return tuple(tuple(dot(row, col) for col in cols) for row in left)


def generator(x, y, m=3):
    """Rates before imposing xy=1 and m=3 in the converse."""
    x, y, m = map(F, (x, y, m))
    u, v = m + (x - y) / 2, m - (x - y) / 2
    return ((x - 3 - u, u, 3 - x),
            (v, -3 - x - v, 3 + x),
            (3 - y, 3 + y, F(-6)))


ONE = (1, 1, 1)
BLUE = (0, 0, 1)
UNIFORM = (F(1, 3),) * 3
REFERENCE = generator(1, 1)
CYCLE = ((0, 1), (1, 2), (2, 0))


def stationary(q, pi, positive=True):
    require(min(pi) > 0 and sum(pi) == 1, "stationary mass")
    require(mv(q, ONE) == (0, 0, 0), "row sums")
    require(mv(zip(*q), pi) == (0, 0, 0), "stationarity")
    rates = [q[i][j] for i in range(3) for j in range(3) if i != j]
    require(min(rates) >= 0, "negative rate")
    require((min(rates) > 0) == positive, "boundary rates")


def transform(z1, z2):
    """Fix the two color indicators and send (1,-1,0) to (z1,z2,0)."""
    return tuple(((1 + F(z)) / 2, (1 - F(z)) / 2, 0) for z in (z1, z2)) + (BLUE,)


def equivalence(q, pi, change):
    require(change[0][0] != change[1][0], "singular change of coordinates")
    require(mv(change, ONE) == ONE, "constant vector")
    require(mv(zip(*change), pi) == UNIFORM, "mean")
    for i, j in product(range(3), repeat=2):
        require((BLUE[i] - BLUE[j]) * change[i][j] == 0, "color projection")
    require(mm(q, change) == mm(change, REFERENCE), "generator intertwining")
    canonical_form(q, pi)


def canonical_form(q, pi):
    """Larget's conditions C6 and C7 in the red block, and Theorem 2."""
    row = tuple(sum(pi[i]*q[i][j] for i in (0, 1)) for j in (0, 1))
    col = tuple(sum(q[i][:2]) for i in (0, 1))
    require(pi[0]*row[1] != pi[1]*row[0] and pi[2] > 0, "row test C6")
    require(col[0] != col[1], "column test C7")
    basis = ((1, col[0], 0), (1, col[1], 0), BLUE)
    h = ((0, -26, 0), (1, -12, -1), (6, -20, -6))
    require(mm(q, basis) == mm(basis, h), "canonical matrix")
    require(mv(zip(*basis), pi) == (F(2, 3), -2, F(1, 3)), "initial row")
    require(mv(basis, (1, 0, 1)) == ONE, "terminal column")
    if q == REFERENCE:
        print("Canonical matrix, second column", *(r[1] for r in h))


def derivatives(q, order=3):
    v = BLUE
    result = [v[2]]
    for _ in range(order):
        v = mv(q, v)
        result.append(v[2])
    return tuple(result)


def minimum():
    values = tuple(F(v, 3) for v in derivatives(REFERENCE))
    require(values == (F(1, 3), -2, F(56, 3), -180), "reference derivatives")
    p, first, second, _ = values
    leave = -first / p
    enter = leave * p / (1 - p)
    two = p * leave * (leave + enter)
    require((leave, enter, two) == (6, 3, 18) and two != second, "two states")
    det = p * (1 - p) * second - first**2
    require(det == F(4, 27), "past-future determinant")
    # On centered functions Q+9I exchanges h and z up to scale.
    h, z = (1, 1, -2), (1, -1, 0)
    for v, target in ((h, (3, -3, 0)), (z, h)):
        shifted = tuple(qv + 9*x for qv, x in zip(mv(REFERENCE, v), v, strict=True))
        require(shifted == target, "fixed-spacing formula")
    coefficient = (p * (1 - p))**2
    require(3 * coefficient == det, "short-gap limit")
    trace = sum(row[i] for i, row in enumerate(REFERENCE))
    require(trace == -18, "determinant factor for disjoint blocks")
    # In this law V(t) = C(2t) - C(t)^2/p.  Use the coefficients of
    # t in U and t^2 in V to get the conditional covariance directly.
    u, v = -first, second - first**2/p
    cov = (v*(1-p) - u*u)/(1-p)**2
    require((u, v, cov) == (2, F(20, 3), 1), "observable short-gap coefficients")
    require(p*(1-p)**2*cov == det, "determinant from conditional covariance")
    print("C and derivatives at zero", *values)
    print("Two states: exit, entry, second derivative", leave, enter, two)
    print("Past-future determinant", det, "minimum states", len(REFERENCE))
    print("Fixed-spacing determinant coefficient", coefficient)
    print("Disjoint blocks multiply the determinant by exp(trace*t), trace", trace)
    print("Short-gap coefficients, U, V, conditional covariance", u, v, cov)


def reparametrization(q):
    """Siekmann, equations (41)-(44) and (52)-(55), with red = closed."""
    u, v = q[0][2], q[1][2]
    tc = q[0][0] + q[1][1]
    dc = q[0][0]*q[1][1] - q[0][1]*q[1][0]
    s = u*q[2][0] + v*q[2][1]
    to = q[2][2]
    require((tc, dc, s, to) == (-12, 26, 20, -6), "block invariants")
    require(u != v, "equal red exit rates")
    q21 = (v*v + tc*v + dc) / (u - v)
    q12 = -(u*u + tc*u + dc) / (u - v)
    q31 = (s + to*v) / (u - v)
    q32 = -to - q31
    require((q21, q12, q31, q32) == (q[1][0], q[0][1], q[2][0], q[2][1]),
            "recovered rates")
    three_state_test(q, tc, dc, s, to)
    return tc, dc, s, to


def three_state_test(q, tc, dc, s, to):
    """Use blue first. The older T and M have an extra factor of four."""
    leave = q[2][0] + q[2][1]
    total = q[0][2] + q[0][1] + q[1][2] + q[1][0]
    t = q[0][2]*q[1][2] + q[0][2]*q[1][0] + q[0][1]*q[1][2]
    m = (q[2][0]*(q[0][1]+q[1][2]+q[1][0])
         + q[2][1]*(q[0][2]+q[0][1]+q[1][0]))
    require((leave, total, t, m) == (-to, -tc, dc, leave*total-s), "statistic conversion")
    require((leave, total, 4*t, 4*m) == (6, 12, 104, 208), "three-state statistics")
    sh, th, mh = total/leave, 4*t/leave**2, 4*m/leave**2
    threshold = mh*sh - mh**2/4
    require((th, threshold) == (F(26, 9), F(260, 81)) and 0 < th < threshold,
            "Amann, Schmiedl and Seifert, equation (14)")
    require((t*leave*leave, leave*total*m-m*m) == (936, 1040), "Wu and Jia, equation (14)")
    if q == REFERENCE:
        print("Three-state comparisons, two normalizations",
              th, threshold, t*leave*leave, leave*total*m-m*m)


def uniform_family():
    # x times the intertwining identity has degree at most three.
    nodes = (F(1, 3), F(1), F(2), F(3))
    for x in nodes:
        q = generator(x, 1 / x)
        stationary(q, UNIFORM, positive=(F(1, 3) < x < 3))
        change = transform(x, -x)
        equivalence(q, UNIFORM, change)
        difference = tuple(b - a for a, b in zip(change[0], change[1], strict=True))
        require(difference == (-x, x, 0), "red prediction difference")
        require(tuple(zip(*q, strict=True)) == generator(1 / x, x), "stationary time reversal")
        reparametrization(q)
        if x in (F(1, 3), 3):
            require(sum(v == 0 for row in q for v in row) == 1, "one-way edge")
    boundary = generator(3, F(1, 3))
    limiting_flow = UNIFORM[2]*boundary[2][0]
    require(boundary[0][2] == 0 and limiting_flow == F(8, 9), "logarithmic divergence")
    print("Uniform family, polynomial nodes", *nodes)
    print("Difference in blue predictions from the two red states scales by x")
    print("Flow on the surviving direction at x=3", limiting_flow)
    grid = (-1, 0, 1, 2)
    for x, y, m in product(grid, repeat=3):
        q = generator(x, y, m)
        expect = (1, -6, 54 + 2*x*y, -2*(243 + (21 + 2*m)*x*y))
        require(derivatives(q) == expect, "polynomial converse")
    _, _, d2, d3 = derivatives(REFERENCE)
    xy = F(d2 - 54, 2)
    m = ((-F(d3, 2) - 243) / xy - 21) / 2
    require((xy, m) == (1, 3), "converse")
    print("Algebraic evaluations", len(grid)**3, "forced xy and m", xy, m)


def visit_density():
    """Fredkin and Rice, Section 3. Compare entry and stationary sampling."""
    red = tuple(row[:2] for row in REFERENCE[:2])
    entry = tuple(rate / -REFERENCE[2][2] for rate in REFERENCE[2][:2])
    typical = tuple(p / sum(UNIFORM[:2]) for p in UNIFORM[:2])
    require(entry == (F(1, 3), F(2, 3)) and typical == (F(1, 2),)*2, "red weights")
    r = tuple(row[2] for row in REFERENCE[:2])
    f0, f1 = dot(entry, r), dot(entry, mv(red, r))
    require((f0, f1, dot(typical, r)) == (F(10, 3), -14, 3), "red visit density")
    trace = red[0][0] + red[1][1]
    determinant = red[0][0]*red[1][1] - red[0][1]*red[1][0]
    blue = REFERENCE[2][2]
    center = trace / 2
    gap2 = center**2 - determinant
    plus_minus = (f1 - center*f0) / 2
    require((center, gap2, plus_minus, blue) == (-6, 10, 3, -6), "exponents")
    require((f0 / 2)**2 * gap2 > plus_minus**2, "both red weights positive")
    # Integrate the density and its first moment.  For exponents -a +/- s
    # the coefficients are c +/- b/s.  Pair the conjugates before dividing.
    a, c, b = -center, f0 / 2, plus_minus
    mass = (2*a*c + 2*b) / determinant
    mean = (2*c*(a*a+gap2) + 4*a*b) / determinant**2
    require((mass, mean) == (1, F(1, 3)), "mixture at red entry")
    require(2*mean + F(1, 3) == 1, "uncoupled stationary weights")
    print("Red component weights sum to", mass, "and mean duration is", mean)
    print("Red visit density at entry and derivative", f0, f1)
    print("Red exit rate at a typical red instant", dot(typical, r))
    print("Red and blue exponents centered at", center, "red squared offset", gap2)


def red_survival(q, pi, cross):
    """A red interval and its red endpoint have different curvatures."""
    conditional = tuple(p / (pi[0] + pi[1]) for p in pi[:2])
    stopped = tuple(row[:2] for row in q[:2])
    red = (1, 1, 0)
    local = mv(stopped, red[:2])
    full = mv(q, red)
    slope = dot(conditional, local)
    require(local == full[:2] and slope == -3, "red derivatives")
    stay = dot(conditional, mv(stopped, local))
    end = dot(conditional, mv(q, full)[:2])
    require(stay == cross == 10 and end == 28, "persistence versus endpoints")
    print("Red common first derivative", slope, "survival and endpoint second derivatives", stay, end)


def flow_and_moments(q, pi, expected):
    outgoing = tuple(q[i][j] for i, j in CYCLE)
    back = tuple(q[j][i] for i, j in CYCLE)
    currents = tuple(pi[i]*q[i][j] - pi[j]*q[j][i] for i, j in CYCLE)
    require(len(set(currents)) == 1, "cycle current")
    ratio = prod(outgoing) / prod(back)
    red = pi[0] + pi[1]
    mean = sum(pi[i]*q[i][2] for i in (0, 1)) / red
    second = sum(pi[i]*q[i][2]**2 for i in (0, 1)) / red
    cross = sum(pi[2]*q[2][i]*q[i][2] for i in (0, 1)) / red
    variance = second - mean**2
    require((currents[0], ratio, mean, variance, cross) == expected, "flow or moment")
    red_survival(q, pi, cross)
    print("Cycle rates", *outgoing, "reverse", *back)
    print("Current, log argument, red mean, variance, past-future product",
          currents[0], ratio, mean, variance, cross)


def pairs_only():
    """Two minimal equilibrium models agree on every pair and differ on triples."""
    pi = (F(6, 9), F(1, 9), F(2, 9))
    b, z = (0, 1, 1), (0, 2, -1)
    h = tuple(1-3*v for v in b)
    q = ((-3, F(4, 3), F(5, 3)),
         (8, F(-28, 3), F(4, 3)),
         (5, F(2, 3), F(-17, 3)))
    p = dot(pi, b)
    require(sum(pi) == 1 and p == F(1, 3), "blue marginal")
    for i, row in enumerate(q):
        require(sum(row) == 0, "one-red-state diagonal")
        for j, x in enumerate(row):
            if i != j:
                require(pi[i]*x == pi[j]*q[j][i] > 0, "one-red-state balance")
    require(dot(pi, z) == dot(pi[1:], z[1:]) == 0, "within-color means")
    require(mv(q, b) == tuple(3*u-v for u, v in zip(h, z)), "blue evolution")
    require(mv(q, z) == tuple(u-9*v for u, v in zip(h, z)), "contrast evolution")
    rates = mv(q, b)
    require(rates[0] == 3, "single red state exits at rate three")
    brb = pi[0]*rates[0]**2
    gap = F(20, 3)-brb
    require(brb == 6 and gap == 1-p == F(4, 27)/(p*(1-p)),
            "small-gap triple difference")
    print("Pairs only, single red state has rate", rates[0],
          "and variance 0, short-gap triple difference coefficient", gap)


def uniform_copies(q, pi):
    """A 15-state equilibrium realization without a factor onto REFERENCE."""
    counts = (8, 2, 5)
    group = tuple(i for i, n in enumerate(counts) for _ in range(n))
    size = len(group)
    lift = tuple(tuple(int(i == j) for j in range(3)) for i in group)
    require(mv(zip(*lift), (F(1, size),)*size) == pi, "masses after grouping")
    matrix = []
    for k, i in enumerate(group):
        row = [q[i][j]/counts[j] if i != j else F(0) for j in group]
        row[k] = -sum(row)
        matrix.append(tuple(row))
    matrix = tuple(matrix)
    require(matrix == tuple(zip(*matrix, strict=True)), "symmetric copied rates")
    require(mm(matrix, lift) == mm(lift, q), "generator of the three groups")
    blue = mv(lift, BLUE)
    rates = [r for r, b in zip(mv(matrix, blue), blue, strict=True) if not b]
    require(len(rates) == 10 and set(rates) == {F(5, 2), 5}, "copied red states")
    require(set(rates).isdisjoint(mv(REFERENCE, BLUE)[:2]), "no factor onto reference")
    mean = sum(rates)/len(rates)
    variance = sum((r-mean)**2 for r in rates)/len(rates)
    require((mean, variance) == (3, 1), "moments after copying")
    print("Uniform copies", *counts, "red rates", *sorted(set(rates)), "variance", variance)


def exchanged_copies():
    """Link Q_2 and Q_{1/2} at their blue states. Exchange reverses time."""
    q = [[F(0)]*6 for _ in range(6)]
    lift = []
    for k, x in enumerate((F(2), F(1, 2))):
        for i, row in enumerate(generator(x, 1/x)):
            q[3*k+i][3*k:3*k+3] = row
        lift += transform(x, -x)
    for i, j in ((2, 5), (5, 2)):
        q[i][j] += 1
        q[i][i] -= 1
    require(mm(q, lift) == mm(lift, REFERENCE), "linked generator intertwining")
    require(mv(lift, ONE) == (1,)*6, "linked constant vector")
    require(mv(zip(*lift), (F(1, 6),)*6) == UNIFORM, "linked mean")
    require(all((BLUE[i % 3] - BLUE[j])*lift[i][j] == 0
                for i in range(6) for j in range(3)), "linked color projection")
    swap = (3, 4, 5, 0, 1, 2)
    pairs = list(product(range(6), repeat=2))
    require(all(q[j][i] == q[swap[i]][swap[j]] for i, j in pairs), "exchange reversal")
    require(any(q[i][j] != q[j][i] for i, j in pairs), "ordinary reversal")
    require(all((q[i][j] > 0) == (q[j][i] > 0) for i, j in pairs), "one-way edge")
    reached = {0}
    for _ in range(6):
        reached |= {j for i in reached for j in range(6) if q[i][j] > 0}
    require(len(reached) == 6, "linked chain is irreducible")
    rates = [q[i][2] + q[i][5] for i in (0, 1, 3, 4)]
    mean = sum(rates)/4
    variance = sum(r*r for r in rates)/4 - mean**2
    require((mean, variance) == (3, F(17, 8)), "linked rate moments")
    print("Linked copies, rates into blue", *rates, "mean", mean, "variance", variance)


def examples():
    print("Stationary masses", *UNIFORM)
    flow_and_moments(REFERENCE, UNIFORM, (0, 1, 3, 1, 10))
    circulating = generator(2, F(1, 2))
    flow_and_moments(circulating, UNIFORM, (F(1, 2), F(125, 21), 3, 4, 10))
    observed = REFERENCE[0][2], circulating[0][2]
    require(observed == (2, 1), "resolved state 1 to blue")
    print("Rate from resolved state 1 into blue", *observed)
    q = ((F(-17, 5), F(9, 10), F(5, 2)),
         (F(18, 5), F(-43, 5), F(5)),
         (F(4), F(2), F(-6)))
    pi = (F(8, 15), F(2, 15), F(1, 3))
    stationary(q, pi)
    change = transform(F(1, 2), -2)
    equivalence(q, pi, change)
    # Multiply the change in square-root stationary coordinates by sqrt(10).
    scales = (4, 2)
    require(all(a*a*UNIFORM[i] == 10*pi[i] for i, a in enumerate(scales)),
            "stationary scaling factors")
    rotation = tuple(tuple(a*v for v in change[i][:2]) for i, a in enumerate(scales))
    require(rotation == ((3, 1), (-1, 3)), "red rotation numerator")
    require(mm(rotation, tuple(zip(*rotation, strict=True))) == ((10, 0), (0, 10)),
            "isometry in stationary coordinates")
    (a, b), (c, d) = rotation
    require(a*d-b*c == 10, "orientation")
    print("Nonuniform equilibrium masses", *pi)
    print("Red rotation rows times sqrt(10)", *rotation[0], "and", *rotation[1])
    print("Block invariants in the five rational examples", *reparametrization(q))
    uniform_copies(q, pi)
    flow_and_moments(q, pi, (0, 1, 3, 1, 10))


if __name__ == "__main__":
    minimum()
    pairs_only()
    uniform_family()
    visit_density()
    exchanged_copies()
    examples()
