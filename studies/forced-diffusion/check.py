"""Exact finite calculations for PROOF.md. Run with python check.py.

One reference law, one explicit finite realization and the finite identities
of the family in Appendix A, the return walks in Appendix B and the
mixed predictions in Appendix C. A rotation is a formal variable
q = exp(i alpha). Complex modes are just a change of basis over C.
All comparisons, including the bounds on the irrational rotation, are exact.
"""

from fractions import Fraction as F
from itertools import product
from math import prod


def require(condition, label):
    if not condition:
        raise AssertionError(label)


class Poly:
    """Rational Laurent polynomial. Conjugation on the unit circle inverts q."""

    def __init__(self, terms):
        require(all(isinstance(x, (int, F)) for x in terms.values()), "exact input")
        self.terms = {k: F(x) for k, x in terms.items() if x}

    @staticmethod
    def of(x):
        return x if isinstance(x, Poly) else Poly({0: x})

    def __bool__(self):
        return bool(self.terms)

    def __eq__(self, other):
        return self.terms == Poly.of(other).terms

    def __neg__(self):
        return Poly({k: -x for k, x in self.terms.items()})

    def __add__(self, other):
        out = self.terms.copy()
        for k, x in Poly.of(other).terms.items():
            out[k] = out.get(k, 0) + x
        return Poly(out)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        out = {}
        right = Poly.of(other).terms
        for i, x in self.terms.items():
            for j, y in right.items():
                out[i+j] = out.get(i+j, 0) + x*y
        return Poly(out)

    __rmul__ = __mul__

    def __truediv__(self, scalar):
        return self * (1 / F(scalar))

    def conjugate(self):
        return Poly({-k: x for k, x in self.terms.items()})


def q(k):
    return Poly({k: 1})


# Vectors are sparse maps from basis indices to Poly. Matrices store columns.
def add(v, i, value):
    value = v.get(i, 0) + value
    if value:
        v[i] = Poly.of(value)
    else:
        v.pop(i, None)


def combine(*terms):
    out = {}
    for weight, vector in terms:
        for i, value in vector.items():
            add(out, i, weight * value)
    return out


def apply(matrix, vector):
    return combine(*((x, matrix[i]) for i, x in vector.items()))


def unit(i):
    return {i: q(0)}


def select(vector, v, room=0):
    return {i: x for i, x in vector.items() if i[:2] == (v, room)}


CENTERS, PLACES = range(4), range(7)
MODES = (0, 1, -1, 2, -2)
R = (3, 2, 2, 2, 1, 1, 1)
d = [4**(i+1) for i in PLACES]
lam = [F(t, 2) for t in d]
a = [lam[i]/R[i] for i in PLACES]


def modes(v):
    return MODES if v in CENTERS else (0,)


def color(index):
    v, room = index[:2]
    return int(v not in (0, 2)) ^ room


V = [(v, room, k) for v in PLACES for room in (0, 1) for k in modes(v)]
one = {i: q(0) for i in V if i[-1] == 0}

# Here the Laurent variable represents exp(i x), the angle within a circle.
b1 = 1 - (q(1)+q(-1))/2
b2 = b1*b1
leaf = {4: b1, 5: b2, 6: 6-b1-b2}
means = {v: b.terms[0] for v, b in leaf.items()}


def moment(v, k):
    return leaf[v].terms.get(-k, 0) / means[v]


def reference():
    """Sections 2 and 3. Generator action, color blocks and stationary form."""
    require(list(means.values()) == [1, F(3, 2), F(7, 2)], "leaf masses")
    require(sum(leaf.values()) == 6, "constant total exit to leaves")
    p = [F(1, 5) if i in CENTERS else means[i]/30 for i in PLACES]
    norm = sum(p[i]*(1/a[i]+R[i]) for i in PLACES)
    pi = {(i, 0): p[i]/a[i]/norm for i in PLACES}
    pi.update({(i, 1): p[i]*R[i]/norm for i in PLACES})
    require(sum(pi.values()) == 1 and min(pi.values()) > 0, "probability")

    Q = {i: {} for i in V}
    for v, room, k in V:
        row = (v, room, k)
        if room:
            add(Q[row], row, -1)
            add(Q[v, 0, k], row, 1)
            continue
        add(Q[row], row, -d[v]-a[v]*k*k)
        add(Q[v, 1, k], row, lam[v])
        if v in CENTERS:
            for w in ((v-1) % 4, (v+1) % 4):
                direction = {(0, 1): 1, (1, 0): -1}.get((v, w), 0)
                add(Q[w, 0, k], row, a[v]*q(direction*k))
            if v == 0:
                for w, b in leaf.items():
                    add(Q[w, 0, 0], row, a[0]*b.terms.get(k, 0)/6)
        else:
            for j in MODES:
                add(Q[0, 0, j], row, a[v]*moment(v, j))

    require(not apply(Q, one), "reference conservation")
    cross = {j: {} for j in V}
    for j, column in Q.items():
        for i, x in column.items():
            reverse = Q[i].get(j, Poly.of(0))
            require(pi[i[:2]]*x == pi[j[:2]]*reverse.conjugate(), ("symmetry", i, j))
            if color(i) != color(j):
                cross[j][i] = x
            else:
                v, room, k = i
                rate = 1 if room else d[v]+a[v]*k*k
                require(i == j and x == -rate, ("killed block", i, j))
        require(j in column, ("diagonal", j))
    require(tuple(a[:4]) == (F(2, 3), 4, 16, 64), "angular diffusion coefficients")
    print(f"Reference: {len({color(i) for i in one})} colors, {len(CENTERS)} centers, "
          f"{len(leaf)} leaves, {len(PLACES)} waiting copies.")
    print("Diffusion coefficients:", ", ".join(str(a[i]) for i in CENTERS))
    return Q, cross, pi


def span(cross):
    """Check all operations used to generate the 46 complexified directions."""
    def pf(v):
        return {i: x for i, x in apply(cross, v).items() if i[1]}

    require(min(d) > 1 and len(set(d)) == len(d), "different main exit rates")
    back = {lam[v]/d[v] for v in PLACES}
    require(back == {F(1, 2)}, "same return probability at all hosts")
    print(f"Next jump returns to the waiting copy with probability {next(iter(back))}.")
    reached = set()
    for v in PLACES:
        o, h = unit((v, 0, 0)), unit((v, 1, 0))
        require(cross[v, 1, 0] == combine((lam[v], o)), ("Fh", v))
        require(pf(o) == h, ("PFo", v))
        require(2*lam[v] == d[v], ("peak of M_t", v))
        reached.update(o)
        reached.update(h)
        if v in CENTERS:
            require(d[v]+4*a[v] < d[v+1], ("mode support", v))
    for i in V:
        expected = {} if i[1] else {i: lam[i[0]]}
        require(apply(cross, pf(unit(i))) == expected, ("FPF", i))

    def at_zero(v):
        return combine((6/a[0], select(cross[v, 0, 0], 0)))

    base = unit((0, 0, 0))
    cosine = combine((1, base), (-1, at_zero(4)))
    double = combine((2, at_zero(5)), (-3, base), (4, cosine))

    def pull(src, vector):
        return combine((1/a[src], select(apply(cross, vector), src)))

    lo, hi = F(2, 5), F(5, 12)
    require((1+lo)**2 < 2 < (1+hi)**2, "sqrt(2) - 1 turns")
    for k, vector in [(1, cosine), (2, double)]:
        plus, minus = (0, 0, k), (0, 0, -k)
        require(vector == {plus: F(1, 2), minus: F(1, 2)}, ("cosine", k))
        rotated = vector
        for src in (3, 2, 1, 0):
            rotated = pull(src, rotated)
        require(rotated == {plus: q(k)/2, minus: q(-k)/2}, ("twist", k))
        det = vector[plus]*rotated[minus]-vector[minus]*rotated[plus]
        require(det == (q(-k)-q(k))/4 and k-1 < 2*k*lo < 2*k*hi < k,
                ("twist determinant nonzero at the given angle", k))
        for j in (k, -k):
            value = unit((0, 0, j))
            for v in (0, 3, 2, 1):
                if v:
                    value = pull(v, value)
                require(value == unit((v, 0, j)), ("propagation", v, j))
                copy = pf(value)
                require(copy == unit((v, 1, j)), ("copy propagation", v, j))
                reached.update(value)
                reached.update(copy)
    require(reached == set(V), "all directions reached")
    rank, colors = len(reached), len({color(i) for i in one})
    steps = rank-colors
    times = 2*steps+2+1
    require((rank, steps, times) == (46, 44, 91), "word bound")
    print(f"Twist: sqrt(2) - 1 turns. Dimension {rank}, {steps} steps per side, "
          f"{times} consecutive times suffice.")


def conditional_ranks(cross):
    """Section 12. Conditional word ranks and Chen's incoming ranks."""
    ranks = []
    for c in (0, 1):
        rows = [i for i in V if color(i) == c]
        cols = [(v, 1-room, k) for v, room, k in rows]
        require(set(cols) == {i for i in V if color(i) != c}, "opposite label")
        for j, i in zip(cols, rows):
            v, room, k = i
            if not room:
                # A copy column sends only to its main row, with weight lambda.
                require(cross[j] == {i: lam[v]}, ("copy column", i))
            else:
                # A main column sends to its own copy and possibly other mains.
                require({t: y for t, y in cross[j].items() if t[1]} == {i: 1},
                        ("copy row", i))
        # At the five angles of Section 12.1 the zero Fourier coefficient
        # of each product is exact, even though the twist is not a grid shift.
        circles = sum(i[2] == 0 and i[0] in CENTERS for i in rows)
        singles = sum(i[0] not in CENTERS for i in rows)
        require((circles, singles) == (4, 3) and 5*circles+singles == len(rows),
                ("static coordinates", c))
        for k, l in product(MODES, repeat=2):
            require(((k-l) % 5 == 0) == (k == l), ("five-point inner product", k, l))
        ranks.append(len(rows))
    require(ranks == [23, 23], "label dimensions and triangular ranks")
    require(2 == 5*F(2, 5) < 5*F(5, 12) < 3 and (1+F(2, 5))**2 < 2 < (1+F(5, 12))**2,
            "the twist lies strictly between the second and third grid shifts")
    print(f"Conditional word ranks {ranks}, incoming ranks {ranks}.")
    print(f"Five-point grid: {circles} circles and {singles} singletons per color, "
          f"{ranks[0]} coordinates. The twist is not a grid shift.")


def harmonics(Q, pi):
    """Sections 6, 7 and 11. Identities, including the jump perturbation."""
    # Section 5.3. The five functions have the same Gram matrix even for
    # two independent uniform fourth roots, which violate the second leaf test.
    roots = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    pairs = [(1, *z, *w) for z, w in product(roots, repeat=2)]
    for i, j in product(range(5), repeat=2):
        value = F(sum(p[i]*p[j] for p in pairs), len(pairs))
        target = (1 if i == 0 else F(1, 2)) if i == j else 0
        require(value == target, ("independent pair Gram", i, j))
    for p in pairs:
        for i, decay in enumerate((0, 1, 1, 4, 4)):
            refresh_z = F(sum(t[i] for t in pairs if t[3:] == p[3:]), len(roots))
            refresh_w = F(sum(t[i] for t in pairs if t[1:3] == p[1:3]), len(roots))
            action = refresh_z-p[i]+4*(refresh_w-p[i])
            require(action == -decay*p[i], ("refresh generator", p, i))
    bad = (1, 1, 0, -1, 0)
    require(bad in pairs and F(3, 2)-2*bad[1]+F(bad[3], 2) == -1,
            "second leaf rejects independent coordinates")
    print("Independent coordinates: Gram and decay agree, second leaf value -1.")

    square = (q(1)-1)*(q(-1)-1)
    fourth = square*square
    require(fourth == 6-4*(q(1)+q(-1))+q(2)+q(-2), "fourth moment")
    require(4*square-(q(2)-1)*(q(-2)-1) == fourth, "energy cancellation")

    # y = exp(-a*t) is in [0, 1]. Its fourth-moment factor is at most 12.
    y = q(1)
    factor = 2*(y*y+2*y+3)
    require(6-8*y+2*q(4) == (1-y)*(1-y)*factor
            and min(factor.terms.values()) > 0 and sum(factor.terms.values()) == 12,
            "uniform fourth-moment estimate")

    # Now use the formal variable for b, the second decay relative to the first.
    b = q(1)
    slope = {0: 0, 1: -1, 2: -b}

    def derivative(poly):
        return sum(x*slope[abs(j)] for j, x in poly.terms.items())

    # Section 11. Endpoints in one center, with arbitrary intervening moves.
    # In the orthogonal Fourier basis, (d/ds) I_k(0) is the diagonal times pi.
    for i in CENTERS:
        mass = pi[i, 0]
        directed = []
        for k in (0, 1, 2):
            col = (i, 0, k)
            directed.append(mass*Q[col][col])
        base, first, second = directed
        require(2*base-2*first == 2*mass*a[i], ("positive endpoint slope", i))
        require(6*base-8*first+2*second == 0, ("zero fourth slope", i))
    print("All four centers: positive second and zero fourth endpoint slopes.")

    require(derivative(square) == 2, "second moment slope")
    require(derivative(fourth) == 2*(4-b), "fourth moment slope")
    require(derivative((q(1)-1)*(q(1)-1)) == 2-b, "complex second moment")
    c = b/2-1
    require(2*(1-c) == 4-b and 2*(1-(2*c*c-1)) == b*(4-b), "jump rates")
    # The original diagonal contains no twists. The change on V comes
    # entirely from the internal symmetric jumps of Section 7.
    trace = sum(Q[j][j] for j in V)
    block_trace = -sum(d[i]*len(modes(i)) for i in PLACES)
    block_trace -= 10*sum(a[i] for i in CENTERS) + len(V)//2
    require(trace == block_trace == F(-72221, 3), "reference trace")
    print(f"Reference trace: {block_trace}.")
    trace_change = Poly.of(0)
    for j in V:
        v, room, k = j
        if room:
            new_diagonal = -1
        elif k == 0:
            new_diagonal = -d[v]
        else:
            new_diagonal = -d[v]+a[v]*slope[abs(k)]
        if not k:
            require(Q[j][j] == new_diagonal, ("unchanged color exit", j))
        trace_change += new_diagonal-Q[j][j]
    coefficient = 2*sum(a[i] for i in CENTERS)
    require(trace_change == coefficient*(4-b) and coefficient > 0, "trace separation")
    print(f"Jump perturbation: trace difference ({coefficient})(4-b).")
    n = q(1)
    require(-n-2*(n*(n-1)/2) == -n*n, "all harmonic slopes")
    print("Harmonics: relative rates 1 and 4. Fourth-moment slope 2(4-b) "
          "in units of the fundamental rate.")


# Sections 8-11. A finite matrix acting on affine functions of the two
# independent polygon coordinates (including their conjugates).
nverts = 128
radii = (F(17, 25), F(9, 50))
x_min, m, tau, beta = F(1, 4), F(1, 2), F(1, 1024), F(1, 4)
gamma = (128, 512)
direction = (1, -1)


def flags(v):
    if v < 2:
        return (x_min-1, 1)
    if v < 4:
        return (F(-1, 2), 3)
    return (0,)


def T(j):
    return (1-tau)*q(j)+tau


def B(v, k):
    return 1-a[v]*k*k/(gamma[v % 2]-d[v])


W = [(v, r, u, k) for v, r, k in V for u in flags(v)]
# A single formal scalar clears every inverse T in the row formulas.
powers = MODES[1:]
den = prod(T(j) for j in powers)
omit = {j: prod(T(l) for l in powers if l != j) for j in powers}


def joint(pair, low, high, mean):
    """Unnormalized coefficients at the two values given mass and moment."""
    mass, weighted = pair
    at_high = (weighted-low*mass) / (high-low)
    at_low = (high*mass-weighted) / (high-low)
    require(at_low+at_high == mass and low*at_low+high*at_high == weighted,
            ("two-point split", mean))
    return at_low, at_high


def row_action():
    """Columns of den * G on W. Each row stands for one source coefficient."""
    matrix = {j: {} for j in W}

    for row in W:
        i, room, u, k = row
        x = 1+u

        def send(target, weight):
            add(matrix[target], row, weight)

        def split(v, r, mode, weight, average, mass=den, weighted=None):
            # Mean of u' for an H destination, mean of x' for an L one.
            # At nonzero mode, mass and weighted encode the joint moments
            # of the destination coordinate and the two-point variable.
            low, high = flags(v)
            if v < 2:
                low, high = low+1, high+1
            require(low < average < high, ("flag", row, v))
            if weighted is None:
                weighted = average * mass
            if not mode:
                require(mass == den and weighted == average*den, ("mass", row, v))
            weights = joint((mass, weighted), low, high, average)
            for flag, coefficient in zip(flags(v), weights):
                send((v, r, flag, mode), weight*coefficient)

        def inside_low(v, mode, weight, value):
            # Formula (7) and leaf returns. The mean of x' is 1.
            j = direction[v]*mode
            weighted = value*q(j)*omit[j] if mode else den
            split(v, 0, mode, weight, 1, value*den, weighted)

        rate = 1 if room else lam[i]
        if 2 <= i < 4:
            split(i, 1-room, k, rate, beta*u)
        else:
            send((i, 1-room, u, k), rate*den)
        if room:
            send(row, -den)
            continue
        if i not in CENTERS:
            send(row, -d[i]*den)
            for j in MODES:
                inside_low(0, j, a[i], moment(i, j))
            continue

        p, opp = i % 2, 1-i % 2
        rate = gamma[p]-d[i]
        send(row, -gamma[p]*den)
        if i < 2:
            inside_low(i, k, rate, B(i, k))
        else:
            split(i, 0, k, rate, 0, B(i, k)*den)
        if i == 0:
            for v, b in leaf.items():
                send((v, 0, 0, 0), den*a[0]*b.terms.get(k, 0)/6)

        c = a[opp]/a[opp+2]
        if i < 2:
            j = direction[p]*k
            weighted = (m+tau*(q(-j)-1))*omit[-j] if j else m*den
            split(opp, 0, k, a[i]*x, m, T(j)*den, weighted)
            split(opp+2, 0, k, a[i], c*x*(1-m))
        else:
            split(opp, 0, k, a[i]*x, 1/(1-tau))
            split(opp+2, 0, k, a[i], -c*x*tau/(1-tau))
    return matrix


def cycle_ratio(G, H):
    """Section 11. Read four individual rates for each orientation of a cycle.

    The two locations 2 and 1 preserve the vertex pair on every mutual edge.
    Their zero-mode flag coefficients are the rates at any fixed vertex pair.
    """
    cycle = [(2, 0, F(-1, 2), 0), (1, 0, x_min-1, 0),
             (2, 0, 3, 0), (1, 0, 1, 0)]

    def rate(i, j):
        entry = G[j][i]
        value = entry.terms[0]/den.terms[0]
        require(entry == value*den and value > 0, ("cycle edge", i, j))
        return value*H[j].terms[0]/H[i].terms[0]

    edges = list(zip(cycle, cycle[1:]+cycle[:1]))
    quotient = prod(rate(i, j)/rate(j, i) for i, j in edges)
    require(quotient == F(6887, 7475) != 1, "cycle imbalance")
    print(f"Four-state cycle: forward / reverse product = {quotient}.")


def direct_sum(J, N):
    """Section 8.2. A left inverse recovers all 46 + 20 coordinates."""
    zero = Poly.of(0)
    for family, columns in (("J", J), ("N", N)):
        for index, column in columns.items():
            invisible = {}
            for p, room, k in N:
                high = p+2
                u0, u1 = flags(high)
                diff = (column.get((high, room, u1, k), zero)
                        - column.get((high, room, u0, k), zero))
                scale = a[high]*(u1-u0)*(beta if room else 1)
                add(invisible, (p, room, k), diff/scale)
            residual = combine((1, column), (-1, apply(N, invisible)))
            visible = {}
            for (v, room, u, k), x in residual.items():
                if u == flags(v)[0]:
                    add(visible, (v, room, k), x)
            require(apply(J, visible) == residual, ("flag independence", index))
            target = (unit(index), {}) if family == "J" else ({}, unit(index))
            require((visible, invisible) == target, ("direct sum", family, index))
    print(f"Direct sum dimension: {len(J)+len(N)}.")


def finite_action(Q):
    """Identities (6) and (10), preservation of colors, and normalization."""
    require(den == den.conjugate() and all(omit[j]*T(j) == den for j in powers),
            "denominator clearing")
    G = row_action()
    J = {i: {} for i in V}
    N = {(p, room, k): {} for p, room, k in product(range(2), range(2), MODES)}
    for index in W:
        i, room, u, k = index
        add(J[i, room, k], index, 1)
        if i in CENTERS:
            p = i % 2
            j = direction[p]*k
            value = (1+u)*T(j)-q(j) if i < 2 else u*(beta if room else 1)
            add(N[p, room, k], index, a[i]*value)
    require((len(W), len(J), len(N)) == (86, 46, 20), "dimensions")
    direct_sum(J, N)
    for i, col in J.items():
        v, room, k = i
        require(all(color(j) == color(i) for j in col), ("color J", i))
        extra = N[1-v, 0, k] if v < 2 and not room else {}
        target = combine((den, apply(J, Q[i])), (den, extra))
        require(apply(G, col) == target, ("quotient action", i))

    H = apply(J, one)
    for i, col in N.items():
        p, room, k = i
        require(all(color(j) == color(i) for j in col), ("color N", i))
        if room:
            target = combine((den*lam[p], N[p, 0, k]), (-den, col))
        else:
            target = combine((-den*gamma[p], col), (den, N[p, 1, k]))
        require(apply(G, col) == target, ("invariant subspace", i))
        determinant = gamma[p]-lam[p]
        require(determinant > 0 and lam[p+2]*beta**2 == lam[p], ("block", p))
        if k == 0:
            H = combine((1, H), (1/determinant, col))
    require(not apply(G, H), "G H = 0")
    require(set(H) == {j for j in W if j[-1] == 0}, "H independent of angles")
    require(all(set(x.terms) == {0} and x.terms[0] > 0 for x in H.values()), "H > 0")
    # Section 11. The waiting room 6' is one state where every N vanishes.
    room = (6, 1, 0, 0)
    require([j for j in W if j[:2] == room[:2]] == [room] and H[room] == 1
            and J[6, 1, 0] == unit(room) and all(room not in n for n in N.values()),
            "link state")
    return_flags(G, H)
    cycle_ratio(G, H)
    print(f"Finite action: {len(J)} lifted and {len(N)} discarded columns "
          f"in {len(W)} affine coordinates. G H = 0, min H = "
          f"{min(x.terms[0] for x in H.values())}.")


def feasibility():
    """All row types. Prove sufficient rational polygon and flag margins."""
    require(0 < tau < F(1, 2) and 0 < beta < 1, "nonzero denominators")
    for i in CENTERS:
        p, opp = i % 2, 1-i % 2
        require(gamma[p] > d[i] and a[i] > 0, ("center weights", i))
        require(flags(i)[0] < 0 < flags(i)[1], ("mean zero", i))
        c = a[opp]/a[opp+2]
        require(0 < c <= F(1, 16), ("relative rates", i))
        for u in flags(i):
            x = 1+u
            low = m if i < 2 else 1/(1-tau)
            high = c*x*(1-m) if i < 2 else -c*x*tau/(1-tau)
            require(0 < x <= 4 and x_min < low < 2 and F(-1, 2) < high < 3,
                    ("opposite flag", i, u))
            if i >= 2:
                require(F(-1, 2) < beta*u < 3, ("waiting flag", i, u))

    r1, r2 = radii
    floors = [b.terms[0]-sum(abs(x)*radii[abs(k)-1] for k, x in b.terms.items() if k)
              for b in leaf.values()]
    require(floors == [1-r1, F(3, 2)-2*r1-r2/2, F(7, 2)-3*r1-r2/2]
            and min(floors) > 0, "positive leaf weights")
    returns = [(moment(v, 1), moment(v, 2)) for v in leaf]
    require(returns == [(F(-1, 2), 0), (F(-2, 3), F(1, 6)), (F(3, 7), F(-1, 14))],
            "return moments")
    y_max = max(abs(y)/r for pair in returns for y, r in zip(pair, radii))
    b_max = max(abs(B(i, k)) for i in CENTERS for k in (1, 2))
    require(y_max == F(50, 51) and b_max == F(185, 186), "relative maxima")
    cn = 1-F(5, nverts**2)
    amplification = max(1/(1-x_min), F(1))
    bound = max(y_max, b_max)*(1+amplification*2*tau/(1-2*tau))
    require(amplification == F(4, 3) and bound < cn, "inside and leaf means")

    # One component s of S or S^{-1}. The two positive frequencies have
    # 1/6 < k*(sqrt(2)-1) < 5/6, so 1-cos(theta) >= 1/2.
    for k in (1, 2):
        require(F(1, 6) < k*F(2, 5) < k*F(5, 12) <= F(5, 6), ("cosine", k))
    s, inv = q(1), q(-1)
    D = 1+tau*(s-1)
    gap, iy = 1-(s+inv)/2, (s-inv)/2
    require(iy*iy == -gap*(2-gap), "sine squared")
    require(inv*D == T(-1), "inverse rotation")
    scaled_t = inv*D*T(1)
    scaled_u = m+tau*(inv-1)
    require(scaled_t == D*D.conjugate() == 1-2*tau*(1-tau)*gap, "denominator")
    for mult, A, C in [((scaled_u-x_min*scaled_t)/(m-x_min), 2+2*tau, -4),
                       ((2*scaled_t-scaled_u)/(2-m), 2-8*tau/3, F(2, 3))]:
        require(mult == 1-A*tau*gap+C*tau*iy, "conditional multiplier")
        # For 0 <= gap <= 2, A^2 gap + C^2 (2-gap) <= 2 max(A^2,C^2).
        require(2*A-2*tau*max(A*A, C*C) >= 4-32*tau, "numerator bound")
    upper = 1-(1-16*tau)*tau
    require(0 < (2-32*tau)*tau and upper < cn*cn, "cross-pair means")
    circles = sum(len(modes(v)) > 1 for v in PLACES)*2
    singles = len(PLACES)*2 - circles
    require(all(len(flags(v)) == 2 for v in CENTERS), "two flags at every circle")
    size = circles*2*nverts**2 + singles
    require((circles, singles, size) == (8, 6, 262150), "state count")
    print(f"Strict rational margins: (11) {cn-bound}, (12) {cn*cn-upper}.")
    print(f"Finite chain: {circles} x 2 x {nverts}^2 + {singles} = {size} states.")


def flag_multipliers():
    """Appendix A.4. The parameters vary, with x_min = m/2.

    After clearing denominators the identities have degree <= 1 in m and
    <= 2 in tau. Interpolation at the six pairs below checks all coefficients.
    These pairs need not be admissible probabilities. q(1) stands for s.
    """
    s, inv = q(1), q(-1)
    A, B = inv-1, s-1
    pairs = list(product((F(0), F(1)), (F(-1), F(0), F(1))))
    for avg, t in pairs:
        bottom = avg/2
        R = 1+t*B
        reverse = (1-t)*inv+t
        shifted = inv*((1-t)*s+t)
        scaled_u = avg+t*A
        require(R == reverse*s and shifted == 1+t*A, "rotation factorization")
        # Section 9.2 at H and L. Both harmonic excesses equal those on flags.
        require(reverse-(1-t)*inv == t, "flag cancellation at H")
        require(scaled_u-shifted == avg-1, "flag cancellation at L")
        # Exact numerators for the two conditional means minus the rotation.
        high = scaled_u-bottom*R*shifted-(avg-bottom)*R
        low = 2*R*shifted-scaled_u-(2-avg)*R
        require(high == t*((1-bottom)*A-avg*B-bottom*t*B*A), "A.4 high value")
        require(low == t*(A+avg*B+2*t*B*A), "A.4 low value")
    print(f"Flag multipliers: exact identities by interpolation at {len(pairs)} pairs.")


def small_dissipation():
    """Appendix A. Layer rates, flag locations and the leaf moment correction."""
    # Use one Laurent variable for exp(i Delta).
    step = 2-q(1)-q(-1)
    require(step*(4-step) == 2-q(2)-q(-2), "second angular eigenvalue")

    # Now use a formal variable for epsilon. Clear the denominator in q.
    eps = q(1)
    f, r, delta = 1-eps, 3-eps, eps*eps
    num = delta*f
    div = r-3*f+num
    require(r-3*f == 2*eps and div-num == 2*eps, "clearance and layer rates")
    require((4-delta)*(div-num)*f+num*(f+r) == 4*div*f, "layer 1 decay")
    require((3*r-f)+(r+f) == 4*r, "layer 2 decay")

    # A grid end (a, b) represents a*n + b. The shift is a permutation,
    # so checking its preimage of the flagged low grid handles all interiors.
    first, last = (0, 0), (1, -1)
    flagged = [{last}, {first}, {first, last}, {first, last}]

    def shift(end, sign):
        if sign == 1 and end == last:
            return first
        if sign == -1 and end == first:
            return last
        return end[0], end[1]+sign

    for low in range(2):
        opp = 1-low
        require({shift(k, direction[low]) for k in flagged[low]} == flagged[opp],
                "twisted edge maps flagged grids onto one another")
        require(flagged[low] <= flagged[opp+2], "both arrivals from flagged low")
        require(flagged[opp] <= flagged[opp+2], "both arrivals when low is flagged")
    flagged_sites = sum(len(grids) for grids in flagged)
    size = q(1)  # symbolic n
    count = 2*(len(CENTERS)*size+flagged_sites)*2*size + 2*len(leaf)
    require(count == 16*size*size+24*size+6, "layered state count")

    # Laurent variable exp(i phi). The two sine entries have an extra i.
    # Conjugation in the Gram matrix removes these factors on the sine block.
    # Mixed sine-cosine entries vanish since chi is even.
    chi = prod(leaf.values())
    modes_real = [q(0)]
    for k in (1, 2):
        modes_real.extend([(q(k)+q(-k))/2, (q(k)-q(-k))/2])
    # A.6. First take the constant Fourier coefficients, leaving rationals.
    base = [[(u.conjugate()*v).terms.get(0, F(0)) for v in modes_real]
            for u in modes_real]
    for i, j in product(range(5), repeat=2):
        require(base[i][j] == ((1 if i == 0 else F(1, 2)) if i == j else 0),
                ("grid inner products", i, j))

    # In the following moment calculation Poly is again in epsilon.
    # The numerator and denominator of eta are num and div+num.
    total = div+num
    first_loss = total-div*f*f
    second_loss = first_loss-num*r*r
    require(min(total.terms) == 1 and min(first_loss.terms) >= 2
            and min(second_loss.terms) >= 2, "both moment errors are O(epsilon)")
    corrections = []
    for v, b in leaf.items():
        c1, c2 = 2*b.terms.get(1, F(0)), 2*b.terms.get(2, F(0))
        require(b == means[v]+c1*modes_real[1]+c2*modes_real[3], ("leaf expansion", v))
        coefficients = (means[v], c1, 0, c2, 0)

        def moments(s1, s2):
            scales = (1, s1, s1, s2, s2)
            return [scales[i]*sum(base[i][j]*scales[j]*coefficients[j]
                                  for j in range(5)) for i in range(5)]

        error = [total*h-div*l1-num*l2 for h, l1, l2 in
                 zip(moments(1, 1), moments(f, f), moments(0, -r))]
        require(error == [0, c1*first_loss/2, 0, c2*second_loss/2, 0],
                ("unflagged leaf errors", v))
        corrections.append(error)
    require(all(sum(col) == 0 for col in zip(*corrections)), "zero total correction")

    gram = []
    degree = 0
    for u in modes_real:
        row = []
        for v in modes_real:
            integrand = chi*u.conjugate()*v
            degree = max(degree, max(abs(j) for j in integrand.terms))
            row.append(integrand.terms.get(0, F(0)))
        gram.append(row)
    require(degree == 9, "degree of correction integrands")
    require(gram == [list(col) for col in zip(*gram)], "symmetric correction Gram")
    det = F(1)
    for i, row in enumerate(gram):
        pivot = row[i]
        require(pivot > 0, ("positive correction pivot", i))
        det *= pivot
        for j in range(i+1, len(gram)):
            scalar = gram[j][i]/pivot
            gram[j] = [v-scalar*u for v, u in zip(gram[j], row)]
    require(det == F(28209375, 67108864), "limiting correction determinant")
    print("Exact family: 16 n^2 + 24 n + 6 states. "
          f"Correction degree {degree}, limiting Gram determinant {det}.")


def mesh_approximation(pi):
    """Section 7. Angular grid, interpolation error and activity coefficients."""
    # Every stationary inner product and leaf return moment uses frequencies
    # of absolute value at most max_degree. No nonzero one is 0 modulo n >= 5.
    products = [i-j for i, j in product(MODES, repeat=2)]
    products += [i+j for b in leaf.values() for i, j in product(MODES, b.terms)]
    max_degree = max(abs(k) for k in products)
    count = q(1)  # symbolic n
    states = 2*sum(count if i in CENTERS else 1 for i in PLACES)
    require(max_degree == 4 and states == 8*count+6, "reversible mesh size")
    # theta is the weight of the upper endpoint of a mesh interval.
    theta = q(1)
    require((1-theta)*(-theta)+theta*(1-theta) == 0, "linear shift error")
    second = (1-theta)*theta*theta+theta*(1-theta)*(1-theta)
    require(second == F(1, 4)-(theta-F(1, 2))*(theta-F(1, 2)), "shift variance")
    # cos Taylor remainder divided by mesh^2, and squared cross-color bound.
    same = max(a[i]*k**4/12 for i in CENTERS for k in MODES)
    scale = max(F(k*k, 8) for k in MODES)
    cross_squared = a[0]*a[1]*scale**2
    require(pi[0, 0]*a[0] == pi[1, 0]*a[1], "adjoint edge scaling")
    require(same == F(256, 3) and cross_squared == F(2, 3) < 1,
            "mesh generator bounds")
    require(same + 1 == F(259, 3) and max(d) >= 1, "path coefficient")
    switches = sum(pi[i, 0]*d[i]+pi[i, 1] for i in PLACES)
    excess = 2*sum(pi[i, 0]*a[i] for i in CENTERS)
    require(switches == 3*sum(pi[i, 1] for i in PLACES) > 0,
            "same switching intensity")
    require(excess == 8*pi[0, 0]*a[0] > 0, "mesh jump-rate coefficient")
    print(f"Equilibrium mesh: n >= {max_degree+1}, 8 n + 6 states, path error O(n^-2) "
          "at fixed duration.")
    print(f"Switch rate {switches}, additional jump rate ({excess}) / Delta^2.")


def return_flags(G, H):
    """Section 11 and Appendix B.3. Separate the two parts of a flag function."""
    for i in CENTERS:
        low = i % 2
        retain = F(1) if i < 2 else beta
        main, room = [{(i, w, u, 0): Poly.of(u) for u in flags(i)} for w in (0, 1)]
        indicator = {j: q(0) for j in main}
        killed = {j: x for j, x in apply(G, indicator).items() if color(j) == color((i, 0))}
        require(killed == combine((-d[i]*den, indicator)), ("main constant decay", i))
        acted = apply(G, main)
        same = {j: x for j, x in acted.items() if color(j) == color((i, 0))}
        copies = {j: x for j, x in acted.items() if j[1]}
        require(same == combine((-gamma[low]*den, main)), ("main flag decay", i))
        require(copies == combine((retain*den, room)), ("back from copy", i))
        require(apply(G, room) == combine((-den, room), (lam[i]*retain*den, main)),
                ("into copy", i))
        require(lam[i]*retain**2 == lam[low] and gamma[low] > d[low+2],
                ("return eigenvalue", i))
        require((d[i] < d[low+1]) == (i == low), ("return component", i))
    # Section 11. Use a fresh formal variable y = exp(-64 t). Splitting H
    # into its constant and flag parts now gives two no-switch probabilities.
    require(d[2] == 64 and 2*d[2] == gamma[0] == d[2]+4*a[2] == 128,
            "visible and flag exponents at center 2")
    y = q(1)
    difference = {}
    for u in flags(2):
        value = H[2, 0, u, 0].terms[0]
        require(value == 1+F(8, 63)*u, ("normalizer at center 2", u))
        probability = (y+(value-1)*y*y)/value
        difference[u] = probability-y
    require(difference == {F(-1, 2): F(4, 59)*y*(1-y), 3: -F(8, 29)*y*(1-y)},
            "two no-switch probabilities")
    print("Center 2: flag corrections to y = exp(-64 t) are "
          "(4/59)y(1-y) and -(8/29)y(1-y).")
    for i in (0, 1):
        print(f"Copies {i} and {i+2}: shared return multiplier "
              f"{lam[i]} exp(-{gamma[i]} t).")


def return_walks(cross):
    """Appendix B. The waiting blocks and every four-step restricted walk."""
    waiting = [i for i in V if i[1]]

    def room_part(col):
        return {i: x for i, x in col.items() if i[1]}

    # M_0 = P F^2 P and T = P F^3 P, evaluated from the reference.
    Tmat = {}
    for j in waiting:
        second = apply(cross, cross[j])
        require(room_part(second) == {j: lam[j[0]]}, ("waiting multiplier", j))
        Tmat[j] = room_part(apply(cross, second))
    edges = {}
    for i, j in product(PLACES, repeat=2):
        value = Tmat[j, 1, 0].get((i, 1, 0))
        if value:
            require(set(value.terms) == {0} and value.terms[0] > 0, "room edge")
            edges[i, j] = value.terms[0]
    group = [j for j in PLACES if color((j, 1, 0)) == color((2, 1, 0))]
    require(group == [0, 2] and lam[0] < lam[2], "isolate room 2")
    require({j for i, j in edges if i == 2} == {1, 3}
            and {i for i, j in edges if j == 2} == {1, 3}
            and lam[1] < lam[3], "isolate directed 2-3 edges")

    patterns = [(0, None, 2, 3, 0), (1, 2, 3, None, 1),
                (2, 3, None, None, 2), (3, 2, None, None, 3)]
    for j, pattern in enumerate(patterns):
        counts = [0, 0]
        weights = [F(0), F(0)]
        sign = -1 if j == 3 else 1
        for internal in product(PLACES, repeat=3):
            walk = (j, *internal, j)
            if any(v is not None and u != v for u, v in zip(walk, pattern)):
                continue
            steps = list(zip(walk, walk[1:]))
            if not all(step in edges for step in steps):
                continue
            require(all(v in CENTERS for v in walk), "walk avoids leaves")
            turns = steps.count((0, 1)) - steps.count((1, 0))
            require(turns in (0, sign), ("orientation", walk))
            counts[abs(turns)] += 1
            weights[abs(turns)] += prod(edges[step] for step in steps)
        require(counts[0] > 0 and counts[1] == 1, ("one lap", j))
        p = weights[1]/sum(weights)
        require(0 < p < 1, ("positive mixture", j))
        # Independent comparison with the product on every harmonic column.
        for k in MODES:
            col = unit((j, 1, k))
            for v in reversed(pattern[:-1]):
                col = apply(Tmat, col)
                if v is not None:
                    col = select(col, v, 1)
            expected = weights[0] + weights[1]*q(k*sign)
            require(col == {(j, 1, k): expected}, ("four-step action", j, k))
        print(f"Room {j}: {counts[0]} zero-turn walks, one signed lap {sign:+d}, "
              f"lap weight fraction {p}.")
    # 0 < 3 - 2 sqrt(2) < 1/5. The second harmonic violates the sector for 5.
    require(((3-F(1, 5))/2)**2 < 2 < F(3, 2)**2, "second harmonic angle")
    dimension = sum(len(modes(i)) + (i in CENTERS) for i in PLACES) + 1
    require(dimension == 28 and 2*dimension == 56, "all-time state bound")
    print(f"All times, reciprocal edges: at least 2 x {dimension} = {2*dimension} states.")


def directed_action(Q, cross):
    """Appendix C. Evaluate the square transports and exits of the two mixtures."""
    shares = []
    for i in range(2):
        j, other = i+2, 1-i
        gap = d[j]-d[i]
        share = a[i]/(a[i]+a[j])
        back = a[other]/(a[other]+a[other+2])
        shares.append(share)
        require(0 < share < 1 and gap > 0 and lam[j] > lam[i], ("low and high", i))
        require(color((i, 0)) == color((j, 0)), ("common color", i))
        for k in MODES:
            # Matrix entries of the two destination functionals, before averaging.
            rotation = q(direction[i]*k)
            for source, phase in ((i, rotation), (j, q(0))):
                row = (source, 0, k)
                require(cross[other, 0, k][row] == a[source]*phase
                        and cross[other+2, 0, k][row] == a[source],
                        ("square", source, k))
            inv = rotation.conjugate()
            require(back*inv*rotation+1-back == 1, ("return to original point", i, k))
            # C.3. Test the two columns of M_+ M over the Laurent ring.
            for z, w in ((1, 0), (0, 1)):
                first = share*rotation*z+(1-share)*w
                second = share*z+(1-share)*w
                image = (back*inv*first+(1-back)*second, back*first+(1-back)*second)
                target = (share*z+(1-share)*(back*inv+1-back)*w,
                          share*(back*rotation+1-back)*z+(1-share)*w)
                require(image == target, ("two square steps", i, k, z, w))
            # C.4. After doubling both halves, compare the coefficients of
            # the Euler step s. On k=0 the extra low mass has no angle.
            theta = q(1) if k else q(0)  # now a formal variable for theta
            low = -d[j]-a[i]*k*k+gap*(1-theta)+gap*theta
            high = -d[j]-a[j]*k*k
            for v, coefficient, copied in ((i, low, lam[i]), (j, high, lam[i]+F(gap, 2))):
                row = (v, 0, k)
                require(Q[row][row] == coefficient, ("same color", i, v, k))
                require(cross[v, 1, k][row] == copied, ("waiting split", i, v, k))
    print("One-way construction: low-center shares", ", ".join(str(x) for x in shares))


def main():
    Q, cross, pi = reference()
    span(cross)
    conditional_ranks(cross)
    harmonics(Q, pi)
    mesh_approximation(pi)
    return_walks(cross)
    feasibility()
    finite_action(Q)
    flag_multipliers()
    small_dissipation()
    directed_action(Q, cross)


if __name__ == "__main__":
    main()
