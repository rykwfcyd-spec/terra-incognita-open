"""Construct the triple counterexample and evaluate prediction error bounds."""

from fractions import Fraction as F
from itertools import product
from math import lcm

import numpy as np

from model import LEAVES, RATES, START, T, TAU, generator, rotation

SUPPORT = ((F(-3, 4), F(2, 3)), (F(-1, 3), F(3, 2)))
MU = ({SUPPORT[0][0]: F(8, 17), SUPPORT[0][1]: F(9, 17)},
      {SUPPORT[1][0]: F(9, 11), SUPPORT[1][1]: F(2, 11)})
PLACES = (F(1, 5),)*4 + tuple(F(b[0], 60) for b in LEAVES)
SPEED = tuple(F(4**(v+1), 2*r) for v, r in enumerate(RATES))


def exits(x):
    return tuple((b[0]+b[1]*x[0]+b[2]*x[1])/2 for b in LEAVES)


def integers(a):
    """Return numerator array and positive common denominator."""
    d = lcm(*(x.denominator for x in a.flat))
    return np.array([x.numerator*(d//x.denominator) for x in a.flat],
                    dtype=object).reshape(a.shape), d


def triple_chain(t):
    """Evaluate at one rational half-angle tangent using only rationals."""
    c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    rho = c, c*c-s*s
    sig = s, 2*c*s
    q, mask, one = generator(c, s)

    def cond(i, x, y):
        return rho[i]*int(x == y) + (1-rho[i])*MU[i][y]

    pairs = [{(x, y): MU[i][x]*cond(i, x, y) for x, y in product(b, b)}
             for i, b in enumerate(SUPPORT)]
    assert all(min(p.values()) > 0 and sum(p.values()) == 1 for p in pairs)
    xmass = {x: MU[0][x[0]]*MU[1][x[1]] for x in product(*SUPPORT)}
    full = {v: pairs[0][v[0], v[2]]*pairs[1][v[1], v[3]]
            for v in product(*SUPPORT, *SUPPORT)}
    laws = [xmass, full, full, full] + [{(): F(1)}]*3
    states = [(i, u) for i, law in enumerate(laws) for u in law]
    index = {z: j for j, z in enumerate(states)}
    n = len(states)
    rates = np.zeros((2*n, 2*n), dtype=object)
    mass = np.empty(2*n, dtype=object)
    colors = np.empty(2*n, dtype=object)
    lift = np.zeros((2*n, 46), dtype=object)
    target_mass = np.zeros(46, dtype=object)
    for j, (i, u) in enumerate(states):
        a = SPEED[i]
        d = 4**(i+1)
        for off, col, wt in ((0, 0, PLACES[i]/a), (n, 23, PLACES[i]*RATES[i])):
            row = j+off
            p = START[i]+col
            mass[row] = wt*laws[i][u]
            colors[row] = mask[p]
            lift[row, p] = 1
            target_mass[p] = wt
            if i < 4:
                for k in range(2):
                    lift[row, p+1+2*k] = u[k]
                    target_mass[p+1+2*k] = wt/2
                    if i != 0:
                        lift[row, p+2+2*k] = (rho[k]*u[k]-u[k+2])/sig[k]
                        target_mass[p+2+2*k] = wt/2

        def send(v, z, rate):
            rates[j, index[v, z]] += rate

        rates[j, j+n] = d//2
        rates[j+n, j] = 1
        if i == 0:
            for k in range(2):
                for y, p in MU[k].items():
                    send(i, u[:k]+(y,)+u[k+1:], a*(k+1)**2*p)
            for z, p in full.items():
                if z[:2] == u:
                    send(1, z, a*p/xmass[u])
                if z[2:] == u:
                    send(3, z, a*p/xmass[u])
            for k, b in enumerate(exits(u)):
                send(k+4, (), a*b/6)
        elif i < 4:
            for k in range(2):
                for (x, y), p in pairs[k].items():
                    z = list(u)
                    z[k], z[k+2] = x, y
                    send(i, tuple(z), a*(k+1)**2*p)
            for v in ((i+1) % 4, i-1):
                z = u if v else (u[:2] if i == 1 else u[2:])
                send(v, z, a)
        else:
            k = i-4
            for z, p in xmass.items():
                send(0, z, a*p*exits(z)[k]/F(LEAVES[k][0], 2))

    r, dr = integers(rates)
    assert r.min() >= 0 and 2*n == 110
    r -= np.diag(r.sum(axis=1))
    p, dp = integers(mass)
    assert min(p) > 0 and not r.sum(axis=1).any()
    assert np.array_equal(p[:, None]*r, r.T*p)
    j, dj = integers(lift)
    target, dt = integers(target_mass)
    assert np.array_equal(j @ one, np.full(2*n, dj, dtype=object))
    assert np.array_equal(colors[:, None]*j, j*mask)
    assert np.array_equal(dt*(j.T @ (p[:, None]*j)), dp*dj*dj*np.diag(target))
    g, dg = integers(q)
    use = np.flatnonzero(target)
    assert len(use) == 42
    assert np.array_equal(dg*(r @ j[:, use]), dr*(j @ g[:, use]))
    return r, dr, p, colors


def certify_triples():
    for p in MU:
        assert sum(p.values()) == 1 and sum(x*v for x, v in p.items()) == 0
        assert sum(x*x*v for x, v in p.items()) == F(1, 2)
    b = [exits(x) for x in product(*SUPPORT)]
    assert all(sum(row) == 6 for row in b)
    assert tuple(map(min, zip(*b))) == (F(1, 3), 0, F(1, 2))
    c, s = rotation()
    assert c - F(1 << 17, T) > F(-8, 9) and c + F(1 << 17, T) < 0
    assert 0 < c*c - s*s - F(1 << 21, T) < c*c - s*s + F(1 << 21, T) < 1
    nodes = [F(350+j, 100) for j in range(15)]
    assert len(set(nodes)) > 14
    assert all(triple_chain(t)[0].shape == (110, 110) for t in nodes)
    print("Triples: 110 states, 15 rational substitutions, degree at most 14."
          " Balance, weights, colors and generator identities verified.", flush=True)


def rational_chain():
    """Exact integer arrays for a rational approximation of the 110-state chain.

    The generator is r/dr. Normalize p by its sum. Each entry of colors is 1
    for A and 0 for B. The state order is the order used in triple_chain.
    """
    c, s = rotation()
    t = F(((1-c)*(1 << 256)) // s, 1 << 256)
    u = (1-t*t)/(1+t*t)
    delta = abs(u-c)+F(1 << 17, T)
    delta += abs(2*u*u-1-(c*c-s*s))+F(1 << 21, T)
    assert 73*delta < F(1, 1 << 240)
    return triple_chain(t)


def direct_four():
    """Uniformization for the probability of A at 0, 6, 12 and 18."""
    from math import factorial
    r, dr, p, colors = rational_chain()
    rate = 1 << 14
    den = rate*dr
    matrix = r + np.eye(len(p), dtype=object)*den
    assert matrix.min() >= 0 and np.all(matrix.sum(axis=1) == den)
    assert rate*6*TAU == 24 and 1 + rate*18*TAU == 73
    steps = 200
    common = factorial(steps)
    weights = [24**i * (common//factorial(i)) for i in range(steps)]
    weight_total = sum(weights)
    scale = 1 << 256
    tail = F(2*24**steps, common)
    assert F(24, steps+1) < F(1, 2)
    assert 3*(tail+F(steps, scale)) < F(1, 1 << 240)
    v = colors*scale
    for _ in range(3):
        total = v*weights[0]
        for weight in weights[1:]:
            v = (matrix @ v)//den
            total += v*weight
        v = colors*(total//weight_total)
    return F(int(p @ v), int(sum(p)*scale))


def certify_four():
    """Cyclic, color-split, and evolved ranks for the longer schedule."""
    from model import BITS, S, norm
    from systems import left_inverse

    q, mask, one = generator(*rotation())
    f = mask * one
    # A single red state in the inverse spectral construction cannot match
    # small-gap triples when these two derivatives differ.
    derivative = q @ f
    assert [derivative[START[i]] for i in (0, 2)] == [-4, -64]
    q = np.array([[int((x*(S >> 16)) // 1) for x in row] for row in q],
                 dtype=object)
    assert norm(q) <= 3*S//4
    # Each multiplication propagates at most the previous error plus 48/S.
    assert (29+4)*48 < 1 << 12
    orbit = [f*S]
    for _ in range(29):
        orbit.append(q @ orbit[-1] >> BITS)
    colored = np.stack([mask*x for x in orbit[:19]]
                       + [(1-mask)*x for x in orbit[1:20]])
    evolved = [colored]
    for _ in range(4):
        evolved.append(evolved[-1] @ q.T >> BITS)
    ranks = []
    for a in (np.stack(orbit).T, colored.T, np.vstack(evolved)):
        left_inverse(a, 1 << 12, 430 if not ranks else 350)
        ranks.append(a.shape[1])
    assert ranks == [30, 38, 46]
    # The nonconstant modes supply distinct nodes for pair interpolation.
    assert ranks[0]-1 == 29 > 18
    print("Pairs: 29 nonconstant modes, exceeding polynomial degree 18.",
          "Red-circle derivatives -4 and -64 differ.")
    # The two sides of the Gram test need 28+4 steps and a central gap of 0,1,2.
    length = ranks[0] - 2 + (ranks[-1]-ranks[1])//2
    assert length == 32 and 2*length+3 == 67
    print("Longer schedule: ranks 30, 38, 46."
          " All subsets of up to 4 readings on 67 consecutive sites suffice.",
          flush=True)


def precision_bound():
    """Outward rational bounds for every word on the full original time span."""
    assert max(SPEED[:4]) == 64 and SPEED[0]*SPEED[3] < 7**2
    diffusion = max(SPEED[:4])*F(2**4, 12)
    rotation_error = 7*F(2**2, 8)
    assert diffusion + rotation_error < 89
    assert F(22, 7)**2 < 10
    assert 89*40*18*TAU < 16
    n = 4096
    assert F(16, n*n) == F(1, 1 << 20)
    print("Finite precision: n >= 5, 8n+6 states. Generator error < 89*(2*pi/n)^2.",
          "Per assignment over 18 grid steps: < 16/n^2.",
          "For n =", n, "this gives", 8*n + 6, "states and error < 2^-20.",
          flush=True)


def _all_red_at(sites, finite):
    """Integrate the given words against the stationary law."""
    from model import S, word

    # Unnormalized stationary weights. Only constants survive integration.
    mass = np.zeros(46, dtype=object)
    for v, j in enumerate(START):
        mass[j] = PLACES[v]/SPEED[v]
        mass[j+23] = PLACES[v]*RATES[v]
    p, _ = integers(mass)
    den = S*sum(p)
    return {t: F(int(p @ word(t, finite)), den) for t in sites}


def all_red_probabilities(*, finite=False):
    """Return the 705 site tuples and their rational probability approximations.

    Set finite=True for the 110-state chain. The default is the diffusion target.
    Each probability has absolute error below 2^-456 as proved in PROOF.md.
    """
    from score import load_data

    return _all_red_at((tuple(t) for t, _ in load_data()["weights"] if t), finite)


def certify_pair_substitutes():
    """Certify a change at gap 11 while keeping every other gap through 18."""
    from model import S
    from systems import left_inverse

    if not __debug__:
        raise SystemExit("Use Python without -O or -OO for the moment check.")
    # Auxiliary moments through 36 are calculated from the known target only.
    pairs = [(0, j) for j in range(1, 37)]
    data = _all_red_at([(0,)] + pairs, False)
    p = data[(0,)]
    values = [p] + [data[t] for t in pairs]
    assert 36*4**35*47 + sum(4**j for j in range(36)) + 1 < 1 << 82
    c = np.array([[int((values[i+j]-p*p)*S//1) for j in range(19)]
                  for i in range(19)], dtype=object)
    assert np.array_equal(c, c.T)
    left_inverse(c, 1 << 82, 309)
    delta = F(1, 1 << 310)
    assert (1 << 309)*delta == F(1, 2)
    assert F("0.5521479454") < values[11]-delta-F(1 << 82, S)
    assert values[11]+delta+F(1 << 82, S) < F("0.5521479455")
    print("Pair substitutes: the 19 by 19 moment inverse has row norm < 2^309.",
          "Two 30-state equilibrium chains change the gap 11 pair by +/- 2^-310",
          "and preserve all other gaps through 18.")


def gap11_interval(lower, value, error):
    """Enclose the two-red probability at gap 11 in the sampled class.

    lower supplies the entries of orders 1 through 7 in score.json. value
    is the exact sum with dyadic weights on the full report, including order 8. The same
    absolute error per input must cover the report used in both arguments.
    """
    from score import interval, load_data

    error = F(error)
    _, high = interval(value, error)
    if high < 0:
        raise ValueError("A negative upper score contradicts the assumptions.")
    times = [tuple(t) for t, _ in load_data()["weights"] if 1 <= len(t) <= 7]
    pair = (0, 11)
    reference = _all_red_at(times+[pair], False)
    rounding = F(1, 1 << 456)
    xi = max(abs(F(lower[t])-reference[t]) for t in times) + error + rounding
    radius = 320*high+6100*xi+rounding
    return max(F(0), reference[pair]-radius), min(F(1), reference[pair]+radius)


def consistent_reports(times, target_score, finite_score, score_error):
    """Check the mixture giving the same score with coherent equilibrium reports."""
    from math import prod
    from score import evaluate

    # At Poisson times resample the state with red probability 1/4.
    # The probability of no reset in a grid interval is 1/16.
    p = F(1, 4)
    reset = {t: p*prod(p+(1-p)*F(1, 16**(v-u)) for u, v in zip(t, t[1:]))
             for t in times}
    assert len(reset) == 705
    other = evaluate(reset)
    assert 4 < other-score_error < other+score_error < 5
    # The same intervals cover the exact probabilities under either the
    # published weights or the exact statistic. Weight choices are held fixed
    # within each comparison and can give slightly different mixture masses.
    low, high = target_score-score_error, target_score+score_error
    f_lo, f_hi = finite_score-score_error, finite_score+score_error
    assert low < 0 < high < f_lo < f_hi < other-score_error
    a = (f_lo-high)/(other+score_error-low)
    b = (f_hi-low)/(other-score_error-high)
    assert F("2.975e-41") < a < b < F("2.976e-41") < F("1e-40")
    print("For coherent equilibrium reports a two-state reset chain has score",
          "between 4 and 5. Mixture mass between 2.975e-41 and 2.976e-41",
          "matches the finite model score at input tolerance 1e-40.")


def precision_of_triple_model(weights):
    """Exact intervals for the finite chain's discrepancies on the actual design."""
    from model import NINE, S, SEVEN, canonical, word
    from score import WEIGHT_BITS, evaluate

    target = all_red_probabilities()
    finite = all_red_probabilities(finite=True)
    assert set(target) == set(finite) and len(target) == 705
    times = {canonical((), t): t for t in target}
    assert set(times) == (SEVEN | NINE) - {(-1,)}
    assert max(t[-1] for t in times.values()) == 18
    delta = {g: finite[t] - target[t] for g, t in times.items()}
    den = lcm(*(x.denominator for x in delta.values()))
    diff = {g: x.numerator*(den//x.denominator) for g, x in delta.items()}
    diff[(-1,)] = 0
    tv = {}
    for g, t in times.items():
        # Inclusion-exclusion recovers the signed difference on each color string.
        vals = [diff[canonical((), tuple(x for j, x in enumerate(t) if i >> j & 1))]
                for i in range(1 << len(t))]
        for j in range(len(t)):
            for i in range(len(vals)):
                if not (i >> j & 1):
                    vals[i] -= vals[i + (1 << j)]
        assert sum(vals) == 0
        tv[g] = sum(abs(x) for x in vals)

    assert 18*4**17*47 + sum(4**j for j in range(18)) < 1 << 44
    error = F(1, 1 << 360)
    assert F(3**8, S)*(1 << 44) < error

    def peak(values, denom, points, lo, hi):
        g = canonical((), points)
        val = F(abs(values[g]), denom)
        second = F(max(abs(x) for key, x in values.items() if key != g), denom)
        assert second + error < val - error
        assert F(lo) < val-error and val+error < F(hi)
        print("   ", lo, "< maximum <", hi, "at", *points, flush=True)

    def score(values):
        value = evaluate(values)
        terms = sum(weights[g]*values[t] for g, t in times.items())
        assert value == (terms+weights[(-1,)]) / (1 << WEIGHT_BITS)
        return value

    input_error = F(1 << (44+15), S)
    score_error = F(1, 1 << 185) + input_error
    target_score = score(target)
    assert score_error < F(1, 1 << 184)
    assert -score_error < target_score < -input_error
    finite_score = score(finite)
    assert F("1.30836e-40") < finite_score-score_error
    assert finite_score+score_error < F("1.30837e-40")
    print("Certified exact score on the 110-state chain between 1.30836e-40"
          " and 1.30837e-40. The rounded target score is negative within the bound.")

    # Compare the two fixed laws under independent bounded errors on the entries.
    # Use the actual published score here. It needs no exact-weight correction.
    radius = F(1 << 44, S)
    # A pair that is absent even after translation and reflection.
    pair = (0, 11)
    assert canonical((), pair) not in times
    prediction = _all_red_at([pair], False)[pair]
    assert F("0.5521479454") < prediction-radius and prediction+radius < F("0.5521479455")
    print("Predicted probability of two A readings 11 steps apart",
          "between 0.5521479454 and 0.5521479455.")
    certify_pair_substitutes()
    scale = F(sum(abs(weights[g]) for g in times), 1 << WEIGHT_BITS)
    assert 20870 < scale < 20871
    for model in (target, finite):
        assert F(1, 2) < min(model.values())-radius
        assert max(model.values())+radius < F(3, 4)
    vector_limit = max(abs(z) for z in delta.values())/2
    score_limit = abs(finite_score-target_score)/(2*scale)
    assert F("9.7058e-32") < vector_limit-radius and vector_limit+radius < F("9.7059e-32")
    assert F("3.1345e-45") < score_limit-radius and score_limit+radius < F("3.1346e-45")
    assert score_limit+radius < F("1e-40") < vector_limit-radius
    # Two explicit rational reports with exactly the same published score.
    # Owing to the maximum at order six, the lower-order vectors still separate.
    change = {t: (score_limit if weights[g] > 0 else -score_limit) for g, t in times.items()}
    left = {t: target[t]+change[t] for t in target}
    right = {t: finite[t]-change[t] for t in finite}
    assert score(left) == score(right) == (finite_score+target_score)/2
    for report, ref in ((left, target), (right, finite)):
        assert 0 < min(report.values()) <= max(report.values()) < 1
        assert max(abs(report[t]-ref[t]) for t in ref)+radius < F("1e-40")
    low = [abs(value) for g, value in delta.items() if g in SEVEN]
    assert len(low) == 696 and max(low)/2 == vector_limit
    print("At input error 1e-40 two rational reports give exactly the same score.")
    print("The 696 lower orders alone separate this pair as well as all 705 entries.")
    print("Pairwise input error at first overlap of reported data:")
    print("   Full all-A vector between 9.7058e-32 and 9.7059e-32.")
    print("   Rounded score alone between 3.1345e-45 and 3.1346e-45."
          " Nonconstant weight norm between 20870 and 20871.")

    consistent_reports(times.values(), target_score, finite_score, score_error)

    # Treat the rational approximation for the finite model as a report.
    # Only its lower orders and one exact sum are passed to the predictor.
    from score import interval

    eta = F("1e-40")
    assert radius == F(1, 1 << 456) < eta
    assert interval(finite_score, radius)[0] > 0
    lo, hi = interval(finite_score, eta)
    assert lo < 0 < hi
    lower = {t: p for t, p in finite.items() if len(t) <= 7}
    assert len(lower) == 696 and max(abs(p-target[t]) for t, p in lower.items()) > eta+radius
    a, b = gap11_interval(lower, finite_score, eta)
    bound = 320*hi+6100*(max(low)+eta+radius)+radius
    assert (a, b) == (prediction-bound, prediction+bound)
    assert bound + radius < F("1.2e-27")
    assert a < prediction-radius < prediction+radius < b
    print("Finite model report at error 1e-40: the score interval contains zero,")
    print("the lower orders exclude the target, and the gap 11 interval",
          "has radius below 1.2e-27.")

    equal = (0, 6, 12, 18)
    v = F(diff[canonical((), equal)], den)
    assert F("2.9654e-32") < v-error and v+error < F("2.9655e-32")
    # Use the whole finite state space for a separate evaluation of the example.
    direct = direct_four()
    tolerance = F(1, 1 << 239)+radius
    assert abs(direct-finite[equal]) < tolerance
    assert F("2.9654e-32") < direct-target[equal]-tolerance
    assert direct-target[equal]+tolerance < F("2.9655e-32")
    print("Four equally spaced readings", *equal,
          "give 2.9654e-32 < finite minus target < 2.9655e-32.")
    print("The 110-state uniformization with 200 terms verifies the same gap.",
          "Absolute probability error below 2^-239.")
    print("705 nonempty patterns, maximum absolute all-A error")
    peak(diff, den, (0, 2, 4, 14, 16, 18), "1.9411e-31", "1.9412e-31")
    print("Maximum total variation for a single pattern")
    peak(tv, 2*den, (0, 4, 6, 8, 10, 12, 14, 18), "2.5675e-30", "2.5676e-30")
    word.cache_clear()


# Five offsets per pair of circles, including pairs with the same endpoints.
# Pairs are ordered lexicographically with i <= j. These are proposed nodes.
# Only the interval tests below decide if the proposed rule works.
KNOTS = (
    (0, 1, 2, 509, 511), (0, 4, 20, 472, 508), (9, 291, 298, 309, 501),
    (270, 293, 297, 309, 324), (0, 1, 3, 510, 511), (0, 1, 20, 472, 508),
    (9, 291, 298, 309, 501), (270, 293, 297, 306, 324), (2, 3, 11, 504, 510),
    (2, 11, 504, 506, 510), (9, 291, 323, 501, 509), (0, 1, 20, 472, 508),
    (0, 1, 4, 508, 509), (2, 3, 11, 504, 510), (3, 7, 290, 324, 508),
    (2, 9, 501, 504, 509), (9, 20, 472, 495, 508), (11, 196, 212, 223, 504),
    (2, 3, 11, 504, 510), (2, 4, 9, 501, 509), (4, 7, 20, 472, 506),
    (9, 20, 472, 495, 508), (194, 207, 210, 216, 228), (4, 20, 186, 225, 508),
    (4, 7, 20, 472, 506), (7, 20, 472, 495, 508), (0, 1, 3, 510, 511),
    (0, 2, 323, 458, 511), (4, 292, 301, 304, 508), (270, 290, 297, 306, 324),
    (0, 1, 4, 509, 510), (2, 3, 11, 504, 510), (3, 7, 290, 324, 508),
    (2, 3, 11, 504, 510), (4, 20, 472, 495, 506), (4, 20, 472, 495, 506),
)
GRID = 512
CIRCLES = (0, 5, 10, 15, 23, 28, 33, 38)
POINTS = (20, 21, 22, 43, 44, 45)


def record_count():
    """Independent eleven-reading records needed to tell the two models apart."""
    from model import S, SITES

    n = len(SITES)
    subsets = [tuple(x for j, x in enumerate(SITES) if i >> j & 1) for i in range(1 << n)]
    subsets = [tuple(x-t[0] for x in t) for t in subsets]
    laws = []
    for finite in (False, True):
        red = _all_red_at(sorted(set(subsets[1:])), finite)
        red[()] = F(1)
        den = lcm(*{x.denominator for x in red.values()})
        vals = [red[t].numerator*(den//red[t].denominator) for t in subsets]
        for j in range(n):
            for i in range(1 << n):
                if not i >> j & 1:
                    vals[i] -= vals[i + (1 << j)]
        assert sum(vals) == den and min(vals) > 0
        laws.append((vals, den))
    (p, dp), (r, dr) = laws
    den = dp*dr
    pairs = [(x*dr, y*dp) for x, y in zip(p, r)]
    # Each word sums at most 2^11 entries with the common error bound.
    word_error = F(1 << (44+n), S)
    shortfall = word_error*(1 << n)
    assert shortfall < F(1, 1 << 432)
    tv = F(sum(abs(x-y) for x, y in pairs), 2*den)
    assert F("3.6087e-30") < tv-shortfall and tv+shortfall < F("3.6088e-30")
    # Bounds for the squared Hellinger distance, in units of 2^-600.
    unit = 1 << 600
    low = sum((x-y)**2*unit//(2*(x+y)*den) for x, y in pairs)
    high = sum((x-y)**2*unit//((x+y+2*min(x, y))*den)+1 for x, y in pairs)
    # Replacing both laws moves its square root by at most 2*sqrt(shortfall).
    move = F(1, 1 << 213)
    h_low, h_high = (F(low, unit)-move)/2, (F(high, unit)+move)/2
    assert F("5.936e-48") < h_low < h_high < F("5.938e-48")

    def exp_partial(x):
        term = total = F(1)
        for k in range(1, 40):
            term *= x/k
            total += term
        return total, term

    below, last = exp_partial(F("1.66"))
    assert below+last < F(100, 19)
    assert exp_partial(F("2.303"))[0] > 10
    few, enough = 139*10**45, 4*10**47
    assert 2*few*h_high/(1-h_high) < F("1.66") and enough*h_low > F("2.303")
    print("All eleven readings: total variation between 3.6087e-30 and 3.6088e-30.")
    print("Error sum at most 1/10 needs more than 1.39e47 independent records;"
          " 4e47 suffice.")


def grid_factors():
    """Certify the angular rules and return the three parts of the half step."""
    from itertools import combinations_with_replacement
    from math import isqrt
    from model import BITS, S, exponential
    from systems import left_inverse

    if not __debug__:
        raise SystemExit("Use Python without -O or -OO to check the grid.")
    q, _, _ = generator(*rotation())
    keep = [u+j for u in CIRCLES for j in range(5)]
    # State 45 adds the scalar generator -1 for the no-exit mass.
    a = q[np.ix_(keep+[45], keep+[45])]
    assert a[40, 40] == -1 and not a[:40, 40].any() and not a[40, :40].any()
    h = exponential(a, 8)
    hit = exponential(q, 8)
    hit[np.ix_(keep, keep)] -= h[:40, :40]

    c = 0
    for _ in range(7):
        c = isqrt((S+c)*S//2)
    s = isqrt(S*S-c*c)
    x, y = S, 0
    phase = []
    for _ in range(GRID):
        phase.append((x, y))
        x, y = (c*x-s*y) >> BITS, (s*x+c*y) >> BITS
    phi = np.array([(S, *phase[k], *phase[2*k % GRID]) for k in range(GRID)],
                   dtype=object)
    assert GRID == 512 and GRID*((1 << 10)+2) < 1 << 20
    mass = [PLACES[v]/SPEED[v] for v in range(4)]
    mass += [PLACES[v]*RATES[v] for v in range(4)]
    assert max(mass)/min(mass) < 1 << 22
    shifts = [[] for _ in CIRCLES]
    pairs = combinations_with_replacement(range(8), 2)
    for (i, j), offsets in zip(pairs, KNOTS, strict=True):
        assert len(set(offsets)) == 5 and 0 <= min(offsets) <= max(offsets) < GRID
        atom = h[40, 40] if i == j and i >= 4 else 0
        b = np.array([h[5*i+u, 5*j+v] - (atom if u == v else 0)
                      for u, v in ((0, 0), (1, 1), (1, 2), (3, 3), (3, 4))],
                     dtype=object)
        f = phi[list(offsets)].T
        inv = left_inverse(f, 1 << 20, 40)
        z = inv @ b >> BITS
        assert max(abs(f @ z-b*S)) < S << 100
        assert (1 << 40)*((1 << 100)+5*(1 << 20)+128) < S >> 350
        assert S >> 100 < min(z) <= max(z) < S
        for k, v in zip(offsets, z, strict=True):
            if i == j:
                shifts[i].append((i, k, v//2))
                shifts[i].append((i, -k, v//2))
            else:
                shifts[i].append((j, k, v))
                shifts[j].append((i, -k, (v*mass[i]/mass[j])//1))
        if atom:
            shifts[i].append((i, 0, atom))
    return phi, hit, shifts


def grid_half_row(index, factors=None):
    """Return row index of L as integers in units 2^-500, error < 2^-320.

    States 0 through 4095 run by circle then angle, original circles first.
    Then come leaves 4, 5, 6 and their copies. The baseline sampled step
    is L squared plus the projection correction specified in PROOF.md.
    """
    from model import S

    if not 0 <= index < 8*GRID+6:
        raise IndexError(index)
    phi, hit, shifts = grid_factors() if factors is None else factors
    row = np.empty(8*GRID+6, dtype=object)
    i, angle = divmod(index, GRID)
    if i < 8:
        u = CIRCLES[i]
        coeff = phi[angle] @ hit[u:u+5]
    else:
        coeff = S*hit[POINTS[angle]]
    # Multiplication by the destination mass cancels its place weight.
    for j, v in enumerate(CIRCLES):
        a = coeff[v:v+5]*[1, 2, 2, 2, 2]
        row[j*GRID:(j+1)*GRID] = (phi @ a)//(GRID*S*S)
    row[8*GRID:] = coeff[list(POINTS)]//S
    if i < 8:
        for j, k, value in shifts[i]:
            row[j*GRID+(angle+k) % GRID] += value
    return row


def certify_grid():
    """Check the half-step weights and inspect one row from each place."""
    from model import S

    factors = grid_factors()
    assert 10*(1 << 22)*(S >> 350) + (1 << 36) < S >> 320
    for index in [i*GRID for i in range(8)] + list(range(8*GRID, 8*GRID+6)):
        row = grid_half_row(index, factors)
        assert len(row) == 4102 and abs(sum(row)-S) < 4102*(S >> 320)
        assert min(row) >= -(S >> 320) and row[4098] > S >> 86
    print("Grid: 36 positive angular rules on 512 nodes. Checked one half-step",
          "row per place. The exact sampled target uses 4102 states.", flush=True)
