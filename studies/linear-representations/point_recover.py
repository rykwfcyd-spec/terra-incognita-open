"""Point-list recognition and complete maximal-field recovery, POINTS.md.

Use Python 3.10+ without -O. A point is any nonzero coordinate tuple.
recognize(K, r, points) takes the ambient field K, q=p**r and the point list.
Returns None for a non-linear list, or (D, bases, counts) where
E=GF(q**D), each entry of bases is one E-basis up to simultaneous K scaling,
and counts gives the number of GF(q) scalar classes at every feasible rank.
"""
from collections import deque
from math import gcd

from intrinsic_recover import recover
from point_field import Field, LinearMap, add_scaled, first_relation, relative_basis
from point_jets import Jets, rayleigh_sides
from support_max import divisors, orbits


def first_factor(H, e, slopes, s):
    """Find a multiaffine relation without a generator. Q=p**e."""
    Q = H.p**e
    if Q == 2:
        if len(slopes) % 2 == 0:
            return None
        # Assertions in the earlier binary interpolation reject failed necessary
        # conditions on unpromised inputs. Never drop checks on a true input.
        try:
            _, _, poly = recover(H, slopes)
        except AssertionError:
            return None
        if len(poly) > 2 << s:
            return None
        return {i: x for i, x in enumerate(poly) if x}
    pi = {0: 1}
    for z in slopes:
        pi = add_scaled(H, {i+1: a for i, a in pi.items()}, H.neg(z), pi)
    powers = [0]
    for i in range(s+1):
        powers.extend([j+Q**i for j in powers])

    def columns():
        for j in powers:
            yield {i+j-1: H.mul(x, (j-i) % H.p)
                   for i, x in pi.items() if (j-i) % H.p}

    # Every solution is J times a polynomial on disjoint variables. The
    # first dependence in increasing mask order is therefore already J.
    return first_relation(H, columns())


def at_point(H, e, coefficients, s, point):
    """Change each Z_i to Z_i + point**(Q**i)."""
    c = coefficients.copy()
    for i in range(s+1):
        bit = 1 << i
        v = H.frob(point, e*i)
        add_scaled(H, c, v, {j ^ bit: x for j, x in c.items() if j & bit})
    return c


def conjugates(J, e, coefficients):
    s, H = J.n, J.F
    last = 1 << s
    if 0 in coefficients or last not in coefficients:
        return None
    values = [{x: 1} for x in J.x]
    # z_s is needed also when s+1 is the full extension degree.
    for shift in range(H.n//e-s):
        mon = J.monomials(values[shift:shift+s])
        a, b = {}, {}
        for mask, c in coefficients.items():
            target = b if mask & last else a
            add_scaled(H, target, H.frob(c, e*shift), mon[mask % last])
        if not b.get(0):
            return None
        values.append(J.div(J.scale(a, H.neg(1)), b))
    return values


def index_set(J, z):
    """Enlarge the basis along a shortest path to create one circuit."""
    s = J.n
    edges = [[] for _ in z]
    for i in range(s, len(z)):
        for j in range(s):
            if any(J.exponent(k, j) % J.F.p for k in z[i]):
                edges[i].append(j)
                edges[j].append(i)
    todo = deque([0])
    seen = {0: None}
    while todo:
        i = todo.popleft()
        for j in edges[i]:
            if j not in seen:
                todo.append(j)
                seen[j] = i
    if 1 not in seen:
        return None
    active = set(range(s))
    k = 1
    while k != 0:
        if k >= s:
            active.add(k)
        elif k != 1:
            active.remove(k)
        k = seen[k]
    return sorted(active)


def equation(J, z, coefficients):
    """Return circuit indices and the relation, with indices 0,1 first."""
    # The original circuit is enough when it contains 1.
    if any(m & 2 for m in coefficients):
        active = list(range(J.n+1))
        rel = coefficients
    else:
        active = index_set(J, z)
        if active is None:
            return None
        rel = first_relation(J.F, J.monomials([z[i] for i in active]))
        if not rel:
            return None
    used = [j for j in range(len(active)) if any(m & (1 << j) for m in rel)]
    if used[:2] != [0, 1]:
        return None
    packed = {sum(((m >> j) & 1) << i for i, j in enumerate(used)): a
              for m, a in rel.items()}
    return [active[j] for j in used], packed


def linear_part(J, num, den):
    """For a quotient regular and nonzero at zero, normalize the constant to 1."""
    if not den or not num:
        return None
    F = J.F
    b = min(den)//J.unit
    if b > J.n or min(num)//J.unit != b:
        return None
    lead = min(den)
    if lead not in num:
        return None
    scaled = J.scale(num, F.div(den[lead], num[lead]))
    residual = J.diff(scaled, den)
    if residual and min(residual)//J.unit <= b:
        return None
    top = {k: a for k, a in den.items() if k//J.unit == b}
    remainder = {k: a for k, a in residual.items() if k//J.unit == b+1}
    ell = {}
    while remainder:
        j = min(remainder)
        x = j-lead
        if x not in J.x or x in ell:
            return None
        ell[x] = F.div(remainder[j], den[lead])
        add_scaled(F, remainder, F.neg(ell[x]), {k+x: a for k, a in top.items()})
    return b, [ell.get(j, 0) for j in J.x]


def lifts(H, e, coeff, s, scalars, events):
    """Normalized E-bases with (1,0) light. No point weights are inputs."""
    J = Jets(H, s, s+1)
    z = conjugates(J, e, coeff)
    if not z:
        return
    linear = [z[s].get(x, 0) for x in J.x]

    def dot(coefficients, x):
        t = 0
        for j, c in enumerate(coefficients):
            if c:
                t = H.add(t, H.mul(c, H.frob(x, e*j)))
        return t

    T = LinearMap(H, lambda x: H.sub(H.frob(x, e*s), dot(linear, x)))
    if len(T.kernel) != e*s:
        return
    basis = relative_basis(H, scalars, T.kernel)
    if len(basis) != s:
        return
    found = equation(J, z, coeff)
    if not found:
        return
    indices, rel = found
    mon = J.monomials([z[j] for j in indices])
    den = J.multilinear({m ^ 1: a for m, a in rel.items() if m & 1}, mon)
    if not den:
        return
    difference = LinearMap(H, lambda x: H.sub(H.frob(x, e), x))
    for side in rayleigh_sides(H, len(indices), rel):
        num = J.multilinear({m << 2: a for m, a in side.items()}, mon)
        r = linear_part(J, num, den)
        if r is None:
            continue
        order, ell = r
        values = [difference.lift(dot(ell, x)) for x in basis]
        if None in values:
            continue
        if events is not None:
            events.append((tuple(j for j in range(s+1) if any(m & (1 << j) for m in coeff)),
                           tuple(indices), order))
        yield [(1, 0), *zip(values, basis)]

def direction(F, x):
    a = next((t for t in x if t), None)
    if a is None:
        raise ValueError("a projective point must be nonzero")
    return tuple(F.div(t, a) for t in x)


def space(K, scalars, basis):
    """Expand only a recovered space, including the zero vector."""
    rows = [(0,)*len(basis[0])]
    for v in basis:
        for a in scalars:
            w = tuple(K.mul(t, a) for t in v)
            rows = [tuple(K.add(y, K.mul(j, x)) for x, y in zip(w, r))
                    for j in range(K.p) for r in rows]
    return frozenset(rows)


def project(K, points):
    """Return the ambient field, point -> (first coordinate, slope), and pullback."""
    h = len(points[0])
    if h == 2:
        if all(x for x, y in points):
            return K, {p: (p[0], K.div(p[1], p[0])) for p in points}, lambda x, y: (x, y)
        occupied = {K.div(y, x) for x, y in points if x}
        t = next(t for t in range(len(points)) if t not in occupied)
        arr = {}
        for x, y in points:
            a = K.sub(y, K.mul(t, x))
            arr[x, y] = (a, K.div(x, a))
        return K, arr, lambda x, y: (y, K.add(x, K.mul(t, y)))
    H = K.tower(h)
    image = {}
    for point in points:
        x = sum(a*K.size**i for i, a in enumerate(point))
        image[point] = (x, H.div(H.frob(x, K.n), x))

    def back(x, y):
        if x >= K.size**h or H.frob(x, K.n) != y:
            return None
        return tuple((x//K.size**i) % K.size for i in range(h))

    return H, image, back


def recognize(K, r, points, events=None):
    if not __debug__:
        raise RuntimeError("run the binary interpolation with assertions enabled")
    if r < 1 or K.n % r:
        raise ValueError("the subfield degree must divide the absolute degree")
    L = frozenset(direction(K, p) for p in points)
    m = len(L)
    if m < 2 or len({len(v) for v in L}) != 1:
        raise ValueError("supply at least two different directions of equal dimension")
    q, n = K.p**r, K.n//r
    if m <= q or m % q != 1:
        return None
    s0 = 0
    while q**(s0+1) <= m:
        s0 += 1

    def answer(D, candidates):
        counts = {k: len(candidates)*orbits(q, s0, D, k)
                  for k in range(s0+1, s0+D+1)}
        return D, list(candidates), counts

    if len(next(iter(L))) == 2 and m == K.size+1:
        return answer(n, [((1, 0), (0, 1))])
    H, image, back = project(K, sorted(L))
    slopes = [v for _, v in image.values()]
    for D in reversed(divisors(gcd(n, s0))):
        s, e, Q = s0//D, r*D, q**D
        if m % Q != 1 or not Q**s < m <= (Q**(s+1)-1)//(Q-1):
            continue
        if s >= H.n//e:
            continue
        coeff = first_factor(H, e, slopes, s)
        if not coeff or not any(mask & 1 for mask in coeff):
            continue
        scalars = K.scalar_basis(e)
        for point, (tau, z) in image.items():
            shifted = at_point(H, e, coeff, s, z)
            bases = {}
            for W in lifts(H, e, shifted, s, scalars, events):
                B = tuple(back(H.mul(tau, a), H.mul(tau, H.add(b, H.mul(z, a))))
                          for a, b in W)
                if None in B:
                    continue
                U = space(K, scalars, B)
                if len(U) != Q**(s+1):
                    continue
                if {direction(K, v) for v in U if any(v)} != L:
                    continue
                # All candidates at this point have the identical E-line E*point.
                # Equivalent ones are therefore equal. By TANGENT.md a single
                # successful point is light in every maximal-field presentation.
                bases[U] = B
            if bases:
                return answer(D, bases.values())
    return None


if __name__ == "__main__":
    K = Field(2).ext([1, 1, 0, 0, 1])
    for points in [[(1, t) for t in range(1, 16)],
                   [(1, t) for t in (0, 1, 2, 3, 4)],
                   [(1, t) for t in (0, 1, 6, 7)] + [(0, 1)]]:
        print(recognize(K, 1, points))
