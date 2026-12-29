"""Replay dyadic witnesses. Proof bounds and the data format are in PROOF.md."""

import json
from fractions import Fraction
from pathlib import Path

import numpy as np

from model import (
    BASIS, BITS, EIGHT, EZ, G, NINE, ODD, S, SEVEN, SITES, canonical, norm, shift,
)
from score import FORM_BITS, WEIGHT_BITS, load_data
from systems import coefficients, common, relations, split, upper


def data(name):
    import lzma

    with lzma.open(Path(__file__).with_name(name + ".json.xz"), "rt", encoding="ascii") as f:
        return json.load(f)


def positive(a):
    """Sylvester's criterion by fraction-free elimination, checking divisions."""
    assert np.array_equal(a, a.T)
    prev = 1
    for _ in range(len(a)):
        h = int(a[0, 0])
        assert h > 0
        b = h*a[1:, 1:] - a[1:, :1]*a[:1, 1:]
        assert not np.any(b % prev)
        a, prev = b // prev, h


def independent(lin, rank, witness):
    sel = witness["rows"]
    assert len(set(sel)) == len(sel) == rank
    assert min(sel) >= 0 and max(sel) < len(lin)
    a = lin[sel]
    # Row scaling is for proposing a left inverse. Its acceptance is exact.
    m = (a/S).astype(float)
    scale = abs(m).max(axis=1)
    q, r = np.linalg.qr((m/scale[:, None]).T, mode="reduced")
    guess = np.linalg.solve(r, q.T)/scale[:, None]
    w = np.array([round(x*2**100) for x in guess.flat],
                 dtype=object).reshape(a.shape)
    diff = sparse(a, w.T).T - np.eye(rank, dtype=object)*(S << 100)
    assert 2*(norm(diff) + norm(w)*rank*(1 << 190)) < S << 100
    assert 2*norm(w) < 1 << 125
    return a


def sparse(a, b):
    """Exact product, skipping unused coefficients."""
    out = np.empty((len(a), b.shape[1]), dtype=object)
    for row, dst in zip(a, out):
        j = np.flatnonzero(row)
        dst[:] = row[j] @ b[j]
    return out


def matrix_map(system, witness, output_bits):
    """Validate a family of corrected kernel directions and apply congruence."""
    lin, b, labels, rank = system
    a = independent(lin, rank, witness)
    n, _, p = b.shape
    assert p == a.shape[1] <= 472 and n <= 42
    m = p-rank
    k = witness["precision"]
    u = np.array(witness["basis"], dtype=object)
    r = np.array(witness["R"], dtype=object)
    assert u.shape == (p, m) and r.shape == (n, n) and k >= 170
    assert abs(u).max() < 1 << (k+60) and norm(r) < 1 << 118
    assert abs(sparse(a, u)).max() < 1 << (BITS+k-168)
    i, j = np.triu_indices(n)
    assert np.array_equal(b, b.transpose(1, 0, 2))
    assert norm(b[i, j]) < S << 47
    image = sparse(b[i, j], u) >> (BITS + k - 112)
    raw = np.empty((m, n, n), dtype=object)
    raw[:, i, j] = raw[:, j, i] = image.T
    reduced = (r @ raw @ r.T) >> (220 + 112 - output_bits)
    keys = sorted(EIGHT & set(labels))
    values = u[[labels.index(x) for x in keys]].copy()
    for row in values:
        power = max(0, int(max(abs(row))).bit_length()-k,
                    int(sum(abs(row))).bit_length()-k-5)
        row[:] = row >> (k+power-96)
    return reduced, keys, values


def certify_upper():
    w = data("upper")
    system = upper()
    orders = [1+len(gaps) for gaps in system[2]]
    counts = [orders.count(i) for i in range(2, 11)]
    assert counts == [4, 16, 64, 92, 97, 56, 97, 20, 1] and sum(counts) == 447
    print("Unmeasured variables at orders 2 through 10:", *counts)
    b, _, _ = matrix_map(system, w, 100)
    assert b.shape == (321, 36, 36)
    x = b.reshape(321, -1)
    assert abs(x).max() <= 1 << 100
    y = (x >> 78).astype(np.int64)
    diff = y @ y.T - (np.eye(len(y), dtype=np.int64) << 44)
    assert norm(diff) < 1 << 41
    # This extra bound gives an explicit margin after pulling back a separator.
    r = np.array(w["R"], dtype=object)
    positive(r @ r.T - (np.eye(36, dtype=object) << 198))
    dual = np.array(w["dual"], dtype=object)
    assert dual.shape == (36, 36) and abs(dual).max() < 3 << 100
    assert abs(x @ dual.ravel()).max() < 1 << 120
    positive(dual - (np.eye(36, dtype=object) << 60))
    print("Upper bound: 447 unknowns, 126 independent rows, 321 directions,"
          " strict separation in dimension 36.", flush=True)
    print("Exact projection gives a separator above 2^-63 times the identity.")


def residual_rows():
    """Rows giving V0 = (Z0, H_tau), H and T on the concatenation of G and W."""
    known, rest, rows = relations(())
    assert known == G and (len(G), len(rest)) == (52, 38)
    words = known + rest
    t = np.zeros((6, len(words)), dtype=object)
    t[:, :52] = rows[:6]
    # An identity minor stays nonsingular under the certified correction.
    assert np.array_equal(t[:, [6, 33, 48, 7, 27, 10]], np.eye(6, dtype=object)*S)
    z = np.zeros((38, len(words)), dtype=object)
    z[:, :52] = rows[6:]
    z[:, 52:] = np.eye(38, dtype=object)*S
    h = np.zeros(len(words), dtype=object)
    d = h.copy()
    for word, a in zip(BASIS, coefficients(), strict=True):
        h[words.index(word)] += a
        d[words.index(shift(word))] += a
    h[words.index(EZ)] -= S
    d[words.index(ODD)] -= S
    use = [j for j, word in enumerate(rest) if word not in ((), (0,), ODD)]
    v = np.vstack([z[use], d])
    assert v.shape == (36, 90)
    assert max(norm(v), norm(t), sum(abs(h))) < S << 25
    return words, v, h, t


def unmeasured_map(words, v, h, t):
    """Coefficients outside orders through seven. Put the nine extras last."""
    indices = {}
    a = np.zeros((456, 6, 36), dtype=object)
    b = np.zeros((456, 36, 36), dtype=object)
    for i, x in enumerate(words):
        for j, y in enumerate(words):
            key = canonical(x, y)
            if key in SEVEN or x == y == ODD:
                continue
            k = indices.setdefault(key, len(indices))
            if i < 52:
                a[k] += t[:, i, None]*v[:, j][None, :]
            b[k] += v[:, i, None]*v[:, j][None, :]
            b[k, -1, -1] += (h[i]-v[-1, i])*v[-1, j]
    assert len(indices) == 456 and indices[(11,)] == 0
    order = [k for g, k in indices.items() if g not in NINE]
    assert len(order) == 447 and order[0] == 0
    order += [indices[g] for g in sorted(NINE)]
    assert np.array_equal(b, b.transpose(0, 2, 1))
    i, j = np.triu_indices(36)
    # Upper triangle of F. Off-diagonal coefficients occur twice.
    columns = b[:, i, j]*(1+(i != j).astype(int))
    return np.hstack((columns, -a.reshape(456, -1)))[order] >> BITS


def inverse_bound(m):
    """Construct a dyadic proposal and certify a right inverse norm below 2^45."""
    assert m.shape == (456, 882)
    f = (m/S).astype(float)
    scale = abs(f).max(axis=0)
    scale[scale == 0] = 1
    q, r = np.linalg.qr((f/scale).T, mode="reduced")
    guess = np.linalg.solve(r, q.T).T/scale[:, None]
    w = np.array([round(x*2**160) for x in guess.flat],
                 dtype=object).reshape(guess.shape)
    diff = (np.eye(456, dtype=object) << (160+BITS)) - sparse(m, w)
    # The proposal w(I + diff) has residual diff^2 at real scale.
    magnitude = abs(diff)
    rows = magnitude.sum(axis=1)
    # Bound the rows of the corrected proposal directly. The uncorrected
    # residual may vary across implementations of QR and need not be small.
    assert max(abs(w) @ (rows + (1 << (160+BITS)))) < 1 << (320+BITS+44)
    assert max(magnitude @ rows) < 1 << (2*(160+BITS)-2)
    assert 882*(1 << 44) < 1 << (310-2)
    print("Prediction: 456 independent equations including the nine extras.",
          "A right inverse has row norm below 2^45.", flush=True)


def symmetric_form(x, norm_weight):
    """Return F, J and twice the 42 by 42 form at scale 2^FORM_BITS."""
    assert x.shape == (882,) and all(type(z) is int for z in x)
    i, j = np.triu_indices(36)
    f = np.zeros((36, 36), dtype=object)
    f[i, j] = f[j, i] = x[:666]
    y = x[666:].reshape(6, 36)
    twice = np.block([[2*f, -y.T],
                      [-y, np.eye(6, dtype=object)*(norm_weight << (FORM_BITS+1))]])
    return f, y, twice


def coefficients_by_pattern(words, v, h, t, f, y, norm_weight):
    gram = v.T @ f @ v + f[-1, -1]*(h-v[-1])[:, None]*v[-1][None, :]
    gram -= t.T @ y @ v
    gram += (t.T @ t)*(norm_weight << FORM_BITS)
    assert gram[-1, -1] == 0
    by_pattern = {}
    for i, u in enumerate(words):
        for j, w in enumerate(words):
            k = canonical(u, w)
            by_pattern[k] = by_pattern.get(k, 0) + gram[i, j]
    return {k: by_pattern[k] >> (2*BITS+FORM_BITS-WEIGHT_BITS) for k in SEVEN | NINE}


def certify_gap(rows, m, twice, nums):
    """Use two positive forms to bound the unmeasured pair at gap 11."""
    doc = json.loads(Path(__file__).with_name("gap11.json").read_text(encoding="ascii"))
    assert doc["form_bits"] == 256
    x = np.array(doc["form"], dtype=object) << (FORM_BITS-256)
    f, y, block = symmetric_form(x, 0)
    assert max(abs(x)) < 1 << (FORM_BITS+10)
    residual = m @ x
    residual[0] -= 1 << (BITS+FORM_BITS)  # (11,) is the first unmeasured label.
    assert max(abs(residual)) < 1 << (BITS+FORM_BITS-180)
    for sign in (-1, 1):
        positive(320*twice + sign*block - (np.eye(42, dtype=object) << (FORM_BITS-64)))
    gamma = coefficients_by_pattern(*rows, f, y, 0)
    assert sum(abs(gamma[g]) for g in SEVEN) < 6099 << WEIGHT_BITS
    assert sum(abs(n) for g, n in nums.items() if g != (-1,)) < 20999 << WEIGHT_BITS
    assert (882 << 10) < 1 << (310-180)
    assert 84*(Fraction(320, 1 << 248)+Fraction(1, 1 << 129)) < Fraction(1, 1 << 64)
    assert (882*Fraction(1 << 51, 1 << 129)
            + 882*Fraction(1 << 10, 1 << 310) + Fraction(706, 1 << WEIGHT_BITS)) < 1
    factor = 7000000
    assert 320*21000 + 6100 < factor
    print("Gap 11: all-A error at most 320 times the exact score plus",
          "6100 times the maximum error on the 696 lower-order inputs.")
    assert factor*Fraction("1e-12") == Fraction("7e-6")
    print("Gap 11: the all-A error is at most", factor, "times the maximum",
          "all-A error on the 705 inputs. Error at most 1e-12 gives at most 7e-6.",
          flush=True)


def certify_score():
    """Check one coefficient file against the same words used in the proof."""
    assert BITS >= 500
    doc = load_data()
    rows = residual_rows()
    m = unmeasured_map(*rows)
    inverse_bound(m)
    x = np.array(doc["form"], dtype=object)
    f, y, twice = symmetric_form(x, 64)
    assert max(abs(x)) < 2 << FORM_BITS
    assert max(abs(m[:447] @ x)) < 1 << (BITS+FORM_BITS-300)
    positive(twice - (np.eye(42, dtype=object) << (FORM_BITS-64)))
    nums = coefficients_by_pattern(*rows, f, y, 64)
    supplied = {}
    for sites, n in doc["weights"]:
        assert type(n) is int and all(type(i) is int for i in sites)
        assert sites == sorted(set(sites)) and set(sites) <= set(SITES)
        key = canonical((), sites)
        assert key not in supplied
        supplied[key] = n
    assert len(nums) == 706 and supplied == nums
    assert sum(abs(n) for n in nums.values()) < 1 << (WEIGHT_BITS+15)
    assert min(abs(n) for n in nums.values()) > 1 << (WEIGHT_BITS-50)
    from model import H
    symmetric = {canonical(h, h) for h in H}
    assert {g for g in NINE if g == g[::-1]} == symmetric
    assert {g for g in NINE if nums[g] > 0} == symmetric and len(symmetric) == 5
    print("With the other eight fixed, a changed all-A probability must rise",
          "on the five symmetric patterns and fall on the other four.")

    # Bounds from correcting the unmeasured coefficients by orthogonal projection.
    assert (1 << 10) + 2*882 < 1 << 12
    assert 882 < 32**2
    assert 42*(1 << 65) < 1 << 248
    error = (882*Fraction(1 << 51, 1 << 248)
             + Fraction(882*2+6*64, 1 << 310) + Fraction(706, 1 << WEIGHT_BITS))
    assert error < Fraction(1, 1 << 185)
    print("Score: 705 weights plus a constant at denominator 2^208."
          " Sum of absolute errors < 2^-185, weight norm < 2^15.", flush=True)
    certify_gap(rows, m, twice, nums)
    return nums


def direct(system, witness):
    """A dyadic vector on all free coordinates, with small kernel residual."""
    a, b, labels, rank = system
    n, _, p = b.shape
    assert p <= 472 and n <= 42
    c = independent(a, rank, witness)
    v = np.array(witness["u"], dtype=object)
    assert v.shape == (p,) and abs(v).max() <= 1 << 280
    assert abs(c @ v).max() < 1 << (BITS + 280 - 232)
    assert norm(b.reshape(-1, p)) < S << 47
    y = (b @ v) >> (BITS + 280 - 185)
    positive(y - (np.eye(n, dtype=object) << 70))


def certify_faces():
    w = data("faces")["cases"]
    assert len(w) == 4
    for i, case in enumerate(w, 1):
        direct(common((i,)), case)
    print("Four faces with 189 independent equalities each.", flush=True)


def scaled(a, b):
    """floor(a @ b / 2^57) by three signed-high base-2^19 integer limbs."""
    assert a.dtype == b.dtype == np.int64
    mask = (1 << 19) - 1

    def digits(x):
        return [x >> 38, (x >> 19) & mask, x & mask]

    x, y = digits(a), digits(b)
    v = x[2] @ y[2]
    v = (v >> 19) + x[1] @ y[2] + x[2] @ y[1]
    v = (v >> 19) + x[0] @ y[2] + x[1] @ y[1] + x[2] @ y[0]
    v = (v >> 19) + x[0] @ y[1] + x[1] @ y[0]
    return v + ((x[0] @ y[0]) << 19)


def operators(system, witness):
    b, keys, c = matrix_map(system, witness, 57)
    m, n, _ = b.shape
    i, j = np.triu_indices(n)
    J = b[:, i, j].T
    assert m <= 350 and len(c) == len(keys)
    assert norm(c) < 1 << 101 and norm(J) < 1 << 62
    assert abs(J).max() <= 1 << 57
    return n, keys, J.astype(np.int64), c


def positive_batch(n, jmap, values):
    """Positive definiteness via rational residuals of dyadic triangular factors."""
    assert values.min() >= -(1 << 54) and values.max() <= 1 << 54
    i, j = np.triu_indices(n)
    for h in range(0, len(values), 128):
        a = values[h:h+128]
        m = np.zeros((len(a), n, n), dtype=np.int64)
        m[:, i, j] = m[:, j, i] = scaled(a, jmap.T)
        assert np.max(abs(m)) < 1 << 60
        v = m - (np.eye(n, dtype=np.int64) << 15)
        # Guessing a triangular factor is the only inexact step.
        f = np.linalg.cholesky(v.astype(float) / 2.0**57) * 2.0**57
        assert np.max(abs(f)) < 2.0**59
        L = np.rint(f).astype(np.int64)
        assert -(1 << 59) < L.min() and L.max() < 1 << 59
        assert np.max(np.sum((L >> 38)**2, axis=2)) < 5 << 38
        diff = v - scaled(L, L.transpose(0, 2, 1))
        assert np.max(abs(diff)) < 512


def det3(a, b, c):
    return (a[1]*(b[2]*c[3] - b[3]*c[2])
            + a[2]*(b[3]*c[1] - b[1]*c[3])
            + a[3]*(b[1]*c[2] - b[2]*c[1]))


def cofactors(a, b, c, d):
    return det3(b, c, d), -det3(a, c, d), det3(a, b, d), -det3(a, b, c)


def det4(rows):
    return sum(x*y[0] for x, y in zip(cofactors(*rows), rows))


def side(rows, sign):
    w = cofactors(*rows)
    z = sign * sum(x*y[0] for x, y in zip(w, rows))
    if min(w) > 1 << 213:
        return z > 1 << 309
    return max(w) < -(1 << 213) and z < -(1 << 309)


def contains(rows):
    if len(rows) == 8:
        return side(rows[:4], -1) and side(rows[4:], 1)
    assert len(rows) == 5
    w = [(-1)**i * det4(rows[:i] + rows[i+1:]) for i in range(5)]
    return min(w) > 1 << 309 or max(w) < -(1 << 309)


def eight_from_nine(keys):
    """Index the choices retaining the four indispensable and four other patterns."""
    from model import BASE, C, H

    optional = [canonical(H[0], H[0])]
    optional += [canonical(H[i], C[j]) for i, j in ((1, 1), (1, 7), (2, 8), (3, 6))]
    assert len(optional) == 5 and set(optional) == NINE-BASE
    return {tuple(sorted(keys.index(x) for x in optional if x != omit)): j
            for j, omit in enumerate(optional)}


def certify_hulls():
    from itertools import combinations
    from model import C, H, ORDINARY, canonical

    n, keys, jmap, c = operators(common(), data("section"))
    assert keys == ORDINARY and len(keys) == 61 and n == 35
    groups = [{keys.index(canonical(h, t)) for t in C} for h in H[1:]]
    w = data("hulls")
    a = np.array(w.pop("a"), dtype=np.int64)
    assert a.shape[1] == len(jmap.T)
    positive_batch(n, jmap, a)
    points = ((a.astype(object) @ c.T) >> 57).tolist()
    assert all(abs(x) <= 4 << 96 for pt in points for x in pt)
    print("Positive common matrices:", len(points), flush=True)
    faces = passed = 0
    hard = []
    selected = eight_from_nine(keys)
    records = {}
    for index, (h, ids) in enumerate(zip(combinations(range(61), 4), w["sets"], strict=True)):
        if h in selected:
            records[selected[h]] = (index, len(ids))
        if ids:
            assert min(ids) >= 0 and max(ids) < len(points)
            rows = [[points[i][j] for j in h] for i in ids]
            assert contains(rows)
            passed += 1
        elif any(g.issuperset(h) for g in groups):
            faces += 1
        else:
            hard.append(h)
    assert (faces, passed, len(hard)) == (840, 519996, 1019)
    assert records == {0: (504266, 0), 1: (355723, 0), 2: (355720, 8),
                       3: (355741, 5), 4: (358631, 8)}
    print("Omit one of the five additional choices, in proof order.")
    print("  Records (hull index, number of points):", *(records[j] for j in range(5)))
    print("61 choose 4: 840 on faces, 519996 by convexity, 1019 checked separately.",
          flush=True)
    return hard


def exceptions(hard):
    from collections import Counter
    from itertools import combinations
    from math import comb
    from model import BASE, EXTRA, ORDINARY

    # A verified ordinary four-set also covers all its subsets plus any
    # members of EXTRA. Count subsets whose every extension still needs a proof.
    counts = Counter(sub for h in hard for k in range(5)
                     for sub in combinations(h, k))
    keys = sorted(EIGHT - BASE)
    final = set()
    for sub, count in counts.items():
        if count == comb(61-len(sub), 4-len(sub)):
            for others in combinations(sorted(EXTRA), 4-len(sub)):
                pats = [ORDINARY[j] for j in sub] + list(others)
                final.add(tuple(sorted(keys.index(p) for p in pats)))
    assert len(final) == 1163 and len(keys) == 77
    assert sum(count == 58 for sub, count in counts.items() if len(sub) == 3) == 9
    assert all(count < comb(61-len(sub), 4-len(sub))
               for sub, count in counts.items() if len(sub) < 3)
    return final


def right_inverse(c):
    """Certify a small-norm right inverse for four coordinate constraints."""
    f = (c/2**96).astype(float)
    z = np.linalg.pinv(f)
    h = np.array([round(x*2**96) for x in z.flat], dtype=object).reshape(z.shape)
    assert norm(h) < 1 << 121
    assert norm((np.eye(4, dtype=object) << 192) - c @ h) < 1 << 186


def certify_waiting():
    """Dual coordinates for the four one-direction laws on the grid."""
    from model import H, START, sample
    from systems import left_inverse, vectors

    if not __debug__:
        raise SystemExit("Use Python without -O or -OO for the sign checks.")
    t = vectors(BASIS)
    cols = [BASIS.index(tuple(x-1 for x in h)) for h in H[1:]]
    assert cols == [27, 28, 29, 45]
    y = left_inverse(t, 1 << 30, 100)[:, cols]
    ids = np.eye(46, dtype=object)
    assert norm(y) < S << 90
    assert norm(t @ y - ids[:, cols]*S*S) < 1 << (2*BITS-380)
    assert (1 << 100)*((1 << (BITS-380))+46*(1 << 120)) < 1 << (BITS-270)

    # Evaluate the resolvent on all r >= 0 by bounding its series in 1/(1+r).
    r = (S*ids-sample()[0]).T
    assert norm(r) + (1 << 12) < 63*S//64
    z = y
    later = np.zeros_like(y)
    for k in range(1, 65):
        z = (r @ z) >> BITS
        assert norm(z) < S << 90
        if k < 64:
            later += abs(z)
    assert norm(z) < S
    assert (1 << (BITS-270)) + 64*((1 << 102)+4) < 1 << (BITS-260)
    for j, (pair, sign) in enumerate([((4, 6), 1), ((5, 6), -1),
                                       ((5, 6), 1), ((5, 6), 1)]):
        for v in pair:
            row = 23+START[v]
            assert sign*y[row, j] - later[row, j] > S << 16
    assert (1 << 16)-128-1 > 1

    # Rational margins in the long-time test in PROOF.md.
    def unit(k):
        return Fraction(1, 1 << k)

    lam, inv, dual = unit(2000), 1 << 32, 1 << 120
    assert lam**2*inv*dual**2 < unit(2)
    assert (1 << 12)*4*dual**2*inv == 1 << 286
    leading = (1 << 1000)*lam**2
    assert leading == unit(3000) and (leading*(1 << 286))**2/2 < unit(5400)
    n = 1 << 14
    assert Fraction(2, 3)**n < unit(8000)
    assert 2*(1 << 32)*unit(12000) < unit(11960)
    assert 2*n*unit(11960) < unit(11940)
    radius = unit(300)
    assert radius*dual*inv < unit(1)
    assert 2*(1 << 12)*radius*dual*inv == unit(135)
    # exp(x)-1 < 2*x for the small positive exponents used here.
    assert 2*4096*unit(135) == unit(122)
    assert 5*unit(122)*(1 << 34)*8 + unit(11960) < unit(70)
    assert n*unit(70) < unit(1)
    r2 = (lam/radius)**2
    assert 2*r2/(1-r2) < unit(3397)
    assert unit(8000) + unit(11940) + unit(3397) < unit(3300)
    assert 3*unit(3300) + unit(5400) < leading
    print("Waiting indicators: equal strict resolvent signs on pairs",
          "(4,6), (5,6), (5,6), (5,6) for the four omission examples.", flush=True)


def example_scales():
    """Check the step construction and perturbation using exact margins."""
    from examples import GRID, PLACES, SPEED, certify_grid
    from model import RATES, TAU

    def unit(k):
        return Fraction(1, 1 << k)

    certify_grid()
    # Every state can visit leaf 6 at the midpoint.
    masses = [p/a for p, a in zip(PLACES, SPEED)]
    masses += [p*r for p, r in zip(PLACES, RATES)]
    least = min(masses)/sum(masses)
    assert least > unit(22)
    h = TAU/2
    assert min(SPEED) > Fraction(1, 2) and (1 << 14)*h/2 == 1
    assert (h/4)**3/(4*6) > unit(50)
    assert SPEED[0] == Fraction(2, 3) and SPEED[0]*h/4 < 1
    assert SPEED[0]**2*h/16 == h/36 > unit(19)
    assert (h/4)*unit(19)/4 == unit(36)
    assert (unit(50)*unit(36))**2 == unit(172)
    zeta = unit(240)
    c = unit(173)
    assert unit(172)-5*zeta/least > c

    # Numerical budgets for every class of witnesses. The full run checks
    # their matrix and coordinate hypotheses in the separate certificates.
    assert unit(115)-42*unit(137) > unit(120)
    assert unit(42)-42*(unit(50)+unit(51)+513*unit(57)) > unit(46)
    assert 42*(1 << 16) < 1 << 22
    assert 350*((1 << 60)+1) < 8*(1 << 66)

    # Right inverse for the four extra zeros, then continuation in delta.
    assert 4*6*5**3*(1 << 76) < 1 << 88
    assert (1 << 34)+(1 << 156)*(1+(1 << 34)) < 1 << 200
    delta = unit(600)
    assert (1 << 273)*delta < unit(1)
    assert (1 << (201+73+66))*delta == unit(260)
    assert unit(120)-35*(1 << 48)*unit(260) > unit(121)

    # Gram correction and the gap of the auxiliary operator.
    assert 42*(1 << (48+70)) < 1 << 130
    assert 46*(1 << (23+2*150)) < 1 << (2*170)
    lam = unit(2000)
    assert 42*(1 << 392) < 1 << 400 and unit(121)-(1 << 400)*lam**2 > unit(122)
    assert 35*(1 << (2*(366+61))) < 1 << (2*430)
    a = unit(122)/(1 << 184)
    assert a > unit(320) and TAU**2/3 > unit(26)
    assert min(a, TAU**2/6)/(1+(1 << 160))**2 > unit(642) > unit(700)
    assert delta > unit(700)

    # Step extension, positivity, and the number of auxiliary signs.
    assert 46*(1 << 23)*(1 << 200) < 1 << 240
    ordinary = (1 << 170)*lam**2 + (1 << 67)*lam
    last = (1 << 195)*lam + (1 << 430)*lam**2
    variation = (1 << 205)*lam
    assert 46*ordinary**2 + last**2 < variation**2 and variation < unit(121)
    basis = 1 << 16
    assert (5+GRID)/least < basis**2
    assert 3*2*variation*(1 << 121) < (1 << 330)*lam < min(unit(700), c/(2*basis**2))
    assert c/(2*basis**2) == unit(206)
    assert 8*GRID+6 == 4102 and GRID >= 20
    assert [4102+j for j in (1, 34, 35, 40)] == [4103, 4136, 4137, 4142]
    assert lam**2*unit(33) == unit(4033) and lam**2*unit(32) == unit(4032)
    assert unit(65)-42*unit(248) > unit(66)
    assert lam**2*unit(122)*unit(66)/(1 << 15) == unit(4203)
    print("With lambda = 2^-2000 the increase is between 2^-4033 and 2^-4032.")
    print("The finite counterexamples use 4103, 4136, 4137 or 4142 states.",
          "The worked example uses 4142.")


def certify_example(separate=None):
    """Verify the explicit eight-pattern counterexample and its changed word."""
    from model import BASE, C, H, canonical

    if not __debug__:
        raise SystemExit("Run Python without -O or -OO to verify this witness.")
    if separate is None:
        separate = data("split")["separate"]
    assert len(separate) == 1
    indices, rows, vec = separate[0]
    assert indices == [3, 39, 57, 76]
    keys = sorted(EIGHT - BASE)
    selected = {keys[i] for i in indices}
    pairs = [(2, 0), (4, 6), (3, 9), (1, 7)]
    omitted = [(4, 16, 18), (8, 10, 18), (6, 10, 12), (2, 10, 16)]
    for i, (h, c), triple in zip(indices, pairs, omitted, strict=True):
        sites = tuple(t for t in SITES if t not in triple)
        assert keys[i] == canonical((), sites) == canonical(H[h], C[c])
    system = split(BASE | selected)
    direct(system, {"rows": rows, "u": vec})
    points = tuple(range(2, 17, 2))
    key = canonical((), points)
    assert key == canonical(H[0], H[0]) and key in NINE - BASE - selected
    k = system[2].index(key)
    assert k == 250 and len(vec) == 468
    # The correction to the exact kernel is below 2^-185 at scale one.
    assert (1 << 247) + (1 << 95) < vec[k] < (1 << 248) - (1 << 95)
    print("Example: the four indispensable patterns plus optional indices", *indices)
    for triple in omitted:
        print("  omit", *triple)
    print("At", *points, "the all-A probability rises by lambda^2 times",
          "a coefficient between 2^-33 and 2^-32.", flush=True)
    example_scales()
    return tuple(indices)


def certify_split(hard):
    from math import comb
    from model import BASE

    todo = exceptions(hard)
    w = data("split")
    n, keys, jmap, c = operators(split(), w)
    assert n == 42 and keys == sorted(EIGHT - BASE)
    vals = []
    selected = eight_from_nine(keys)
    records = {}
    for index, (indices, x) in enumerate(w["cases"]):
        retained = tuple(sorted(indices))
        todo.remove(retained)
        if retained in selected:
            records[selected[retained]] = index
        x = np.array(x, dtype=object)
        assert len(x) == len(c.T) and abs(x).max() < 1 << 93
        right_inverse(c[indices])
        assert abs(c[indices] @ x).max() < 1 << 107
        vals.append(x >> 39)
    positive_batch(n, jmap, np.array(vals, dtype=np.int64))
    todo.remove(certify_example(w["separate"]))
    assert not todo and len(vals) == 1162
    assert records == {0: 762, 1: 1065}
    print("  Split records for the two empty hull entries:", records[0], records[1])
    print("Two color blocks: 1162 corrections and 1 separate direction."
          " Covered all", comb(77, 4), "choices containing the four required patterns.",
          flush=True)
    print("For the witnesses in PROOF.md with lambda = 2^-2000, at least one",
          "of the nine probabilities changes by more than 2^-4203.", flush=True)

