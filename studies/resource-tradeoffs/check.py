"""Finite examples in PROOF.md. Run with standard Python 3, offline."""

import cmath
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import ceil, cos, exp, factorial, floor, fsum, isclose, isqrt, log, pi, sin, sqrt


def require(condition, description):
    if not condition:
        raise AssertionError(description)


def close(left, right, description, tol=2e-13):
    require(isclose(left, right, abs_tol=tol, rel_tol=tol),
            f"{description}: {left} versus {right}")


def activity_certificate():
    """Use rational coordinates x/sqrt(2) to check all points and ordered edges."""
    vertices = ((1, 0), (0, 1))
    generator = ((-1, 1), (1, -1))
    mu = (F(1, 2), F(1, 2))
    w = ((F(0), mu[0]), (mu[1], F(0)))
    edges, values = [], []
    for i, x in enumerate(vertices):
        for j, y in enumerate(vertices):
            require(w[i][j] == w[j][i], "flow symmetry")
            second = sum(2 * mu[k] * z[i] * z[j] for k, z in enumerate(vertices))
            require(second == int(i == j), "second moment")
            edges.append(F(sum((a - b) ** 2 for a, b in zip(x, y)), 2))
        for j in range(2):
            drift = sum(w[i][k] * (y[j] - x[j]) for k, y in enumerate(vertices))
            require(drift == mu[i] * generator[j][i], "vector measure constraint")
        values.append(-generator[i][i])
    cost = sum(map(sum, w))
    require(max(edges) == 1 and min(values) == cost == 1, "primal and dual agree")
    print(f"Activity certificate: {len(vertices)} points, {len(edges)} ordered edges,"
          f" primal = dual = {cost}, grid length = {2 * 0 + 3}")


def grid_sharpness():
    """Two return laws for a=2, then one directed cycle invisible at unit gaps."""
    weights = (1, 4, 6, 4, 1)
    p = F(1, 2)

    def law(length, parity):
        atoms = {F(j+1, 6): (1-p)*F(weights[j], 8)
                 for j in range(5) if j % 2 == parity}
        atoms[1] = p
        require(sum(atoms.values()) == 1, "return measure mass")
        moments = [sum(mass*x**k for x, mass in atoms.items()) for k in range(length)]
        # Start with probabilities of all specified bits being one, then invert
        # the subset sums, one position at a time, to get exact word masses.
        values = []
        for mask in range(1 << length):
            ones = [i for i in range(length) if mask & (1 << i)]
            value = p if ones else F(1)
            for i, j in zip(ones, ones[1:]):
                value *= moments[j-i]
            values.append(value)
        for i in range(length):
            bit = 1 << i
            for mask in range(1 << length):
                if not mask & bit:
                    values[mask] -= values[mask | bit]
        require(min(values) >= 0 and sum(values) == 1, "word probabilities")
        return values

    for n in (4, 5):
        odd, even = [law(n, parity) for parity in (1, 0)]
        gap = sum(y-x for mask, (x, y) in enumerate(zip(odd, even))
                  if (mask & 1) and (mask >> (n-1)))
        tv = sum(abs(y-x) for x, y in zip(odd, even))/2
        require(tv == {4: 0, 5: F(1, 864)}[n], "the fifth reading separates the laws")
        require(gap == {4: 0, 5: F(1, 1728)}[n], "both endpoints marked")
        print(f"Return moments: {n} readings, {len(odd)} words per law, "
              f"TV={tv}, endpoint gap={gap}.")

    backward, forward = 1, 1+4*pi/sqrt(3)
    root = cmath.exp(2j*pi/3)
    eigenvalue = forward*(root-1) + backward*(root.conjugate()-1)
    decay = 1.5*(forward+backward)
    close(abs(eigenvalue-(-decay+2j*pi)), 0, "cycle generator eigenvalue")
    close(abs(cmath.exp(eigenvalue)-exp(-decay)), 0, "cycle sampled at unit spacing")
    gap = 2*(exp(-decay/2)-cmath.exp(eigenvalue/2).real)/9
    close(gap, 4*exp(-decay/2)/9, "half-step marked endpoint gap")
    entropy = (forward-backward)*log(forward/backward)
    require(gap > 0 and entropy > 0, "cycle gap and cost")
    print(f"Cycle at unit spacing: half-step gap={gap:.9f}, "
          f"dissipation={entropy:.9f} per unit of cycle weight.")


def two_state_step(p, rate_sum, t, x, y):
    stationary = (1 - p, p)[y]
    return stationary + (int(x == y) - stationary) * exp(-rate_sum * t)


def exponential_interval(x):
    """Enclose exp(-x) by alternating sums at x/16, then take the 16th power."""
    require(0 <= x <= 16, "range for alternating sum")
    y = F(x)/16
    term = total = F(1)
    for j in range(1, 18):
        term *= -y/j
        total += term
    return total**16, (total-term*y/18)**16


def fast_returns():
    """Enumerate the eight observable words by summing all hidden paths."""
    states = tuple(product(range(2), repeat=2))
    n, horizon = 3, 1
    dt = horizon / (n - 1)
    words = tuple(product(range(2), repeat=n))
    target = {}
    for a, b, c in words:
        target[a, b, c] = (0.5 * two_state_step(0.5, 2, dt, a, b)
                           * two_state_step(0.5, 2, dt, b, c))
    close(sum(target.values()), 1, "target mass")
    previous_tv = 1.0
    for denominator in (10, 100, 1000):
        p = F(1, denominator)
        pi = tuple((1 - p, p)[z] / 2 for _, z in states)

        def rate(x, y):
            if x[0] != y[0] and x[1] == y[1]:
                return F(1)
            if x[0] == y[0] and x[1] != y[1]:
                return (F(1), (1 - p) / p)[x[1]]
            return F(0)

        exits = [sum(rate(x, y) for y in states) for x in states]
        for i, x in enumerate(states):
            for j, y in enumerate(states):
                require(pi[i] * rate(x, y) == pi[j] * rate(y, x), "detailed balance")
                if rate(x, y):
                    require((x[0] ^ x[1]) != (y[0] ^ y[1]), "every jump is visible")
        activity = sum(a * b for a, b in zip(pi, exits))
        require(activity == 3 - 2 * p and activity < 3, "mean activity")
        entropy = -fsum(mass * log(mass) for mass in pi)
        close(entropy, log(2) - p * log(p) - (1 - p) * log(1 - p), "entropy")
        transition = [[two_state_step(0.5, 2, dt, a, c)
                       * two_state_step(float(p), 1 / p, dt, b, d)
                       for c, d in states] for a, b in states]
        for row in transition:
            close(sum(row), 1, "transition mass")
            require(min(row) >= 0, "nonnegative probabilities")
        law = dict.fromkeys(words, 0.0)
        for i, j, k in product(range(4), repeat=n):
            out = tuple(states[l][0] ^ states[l][1] for l in (i, j, k))
            law[out] += pi[i] * transition[i][j] * transition[j][k]
        close(sum(law.values()), 1, "observed word mass")
        tv = fsum(abs(law[w] - target[w]) for w in words) / 2
        require(0 < tv < previous_tv and tv <= n * p, "snapshot coupling bound")
        previous_tv = tv
        no_switch = fsum(mass * exp(-horizon * q) for mass, q in zip(pi, exits))
        y_stays = exp(-horizon)
        direct = y_stays * ((1 - p) * y_stays + p * exp(-horizon * (1 - p) / p))
        close(no_switch, direct, "no-switch formula")
        gap = y_stays - no_switch
        require(gap >= y_stays - y_stays**2, "path lower bound")
        print(f"p={float(p):.3f}, m={len(states)}, A={float(activity):.3f}, "
              f"H={entropy:.9f}, sigma=0, U={horizon}, words={len(words)}, "
              f"grid TV={tv:.9f} <= {float(n*p):.3f}, no-switch gap={gap:.9f}")
    print(f"Limiting no-switch gap at U=1: {exp(-1)-exp(-2):.9f}")
    # A return within w units of the entry gives two nearby switches.
    p = F(1, 1000)
    w = 10*p
    target_pair_mean = w-w**2/2
    off = exponential_interval(1-w)[1]
    on = exponential_interval((1-p)*w/p)[1]
    a, b = exponential_interval(1)
    lower = (1-p)*(1-off)*(1-on)-target_pair_mean
    upper = 1-(1-p)*a
    require(gap < lower < 1-b <= 1-a < upper, "different path events")
    lo, hi = floor(lower*10**6), -floor(-upper*10**6)
    require(F(lo, 10**6) <= lower < upper <= F(hi, 10**6), "outward endpoints")
    limit = round((1-a)*10**9)
    require(limit == round((1-b)*10**9), "rounding of limiting path TV")
    print(f"p={float(p):.3f}, w={float(w):.3f}, path TV in [{lo/10**6:.6f}, "
          f"{hi/10**6:.6f}], limiting path TV={limit/10**9:.9f}.")


def fast_hidden_motion():
    """Compare direct four-state Poisson sums with (B6) for increasing hidden rate."""
    states = list(product((-1, 1), repeat=2))
    b = 1/2

    def evolution(t, kill):
        # Multiply rows of the identity by the transition, possibly killed
        # at the first y switch. The row deficits then represent killing.
        clock = max(-row[i] for i, row in enumerate(q))
        step = [[(int(i == j)+x/clock if not kill or states[i][0] == states[j][0] else 0)
                 for j, x in enumerate(row)] for i, row in enumerate(q)]
        require(min(map(min, step)) >= 0, "nonnegative clock probabilities")
        power = [[int(i == j) for j in range(4)] for i in range(4)]
        kernel = [[0.0]*4 for _ in range(4)]
        mean = clock*t
        weight = exp(-mean)
        n = 0
        while True:
            for i, j in product(range(4), repeat=2):
                kernel[i][j] += weight*power[i][j]
            n += 1
            weight *= mean/n
            if n+1 > mean and weight/(1-mean/(n+1)) < 1e-17:
                break
            power = [[fsum(row[l]*step[l][j] for l in range(4)) for j in range(4)]
                     for row in power]
        if not kill:
            for row in kernel:
                close(fsum(row), 1, "four-state stochastic kernel")
        return kernel

    for r in (16, 32, 64):
        def rho(c):
            return 2*c*c/(sqrt(r*r+4*c*c)+r)

        def spectral(c, t):
            w = rho(c)/(r+2*rho(c))
            return 1-w+w*exp(-(r+2*rho(c))*t)

        a = rho(2*b)/2
        q = []
        for y, z in states:
            flip = 1+a+b*z
            require(0 < flip <= 2, "visible rate bound")
            row = [0.0]*4
            row[states.index((y, -z))] = r/2
            row[states.index((-y, z))] = flip
            row[states.index((y, z))] = -(r/2+flip)
            q.append(row)
        require(q == [list(col) for col in zip(*q)], "uniform detailed balance")
        step, killed = evolution(1/2, False), evolution(1, True)
        h = fsum(map(fsum, killed))/4
        close(h, exp(-1-a+rho(b))*spectral(b, 1), "killed spectral formula")
        require(h < exp(-1-a+rho(b)) < exp(-1), "strict no-switch gap")
        law = dict.fromkeys(product((-1, 1), repeat=3), 0.0)
        for i, j, k in product(range(4), repeat=3):
            word = (states[i][0], states[j][0], states[k][0])
            law[word] += step[i][j]*step[j][k]/4
        c, d = exp(-1)*spectral(2*b, 1/2), exp(-2)*spectral(2*b, 1)
        tv = 0.0
        for (x, y, z), probability in law.items():
            close(probability, (1+(x*y+y*z)*c+x*z*d)/8, "three-reading formula")
            target = (1+(x*y+y*z)*exp(-1)+x*z*exp(-2))/8
            tv += abs(probability-target)/2
        require(0 < tv < exp(-1)-h, "path event versus fixed grid")
        print(f"Hidden R={r}, b=1/2, U=1: three-reading TV={tv:.9f}, "
              f"no-switch gap={exp(-1)-h:.9f}.")


def row_rank(rows):
    """Exact Gaussian elimination on small rational coefficient matrices."""
    pivots = {}
    for row in rows:
        v = list(map(F, row))
        for j in range(len(v)):
            if not v[j]:
                continue
            if j in pivots:
                v = [a-v[j]*b for a, b in zip(v, pivots[j])]
            else:
                pivots[j] = [a/v[j] for a in v]
                break
    return len(pivots)


def short_grid_rank(labels, waits):
    """Rank of limiting vectors in each initial letter of the short-grid proof."""
    blocks = {}
    for key, name in labels.items():
        blocks.setdefault(name, []).append(key)
    total = 0
    for sites in blocks.values():
        v, copy = sites[0]
        if v % 13 == 0:
            require(len(sites) == 1, "centre has its own letter")
            # Conditional next-letter minimum-order coefficients, separated
            # by destination letter. A waiting centre first returns at rate 1.
            rows = {}
            speed = F(2+v, 6) if waits else F(1)
            scale = speed / (32 if copy else 16)
            for j, (g, sign) in enumerate(LEAVES, 1):
                key = labels[v+j, 0]
                b = [*g, F(sign*(g[0] == 1), 2), F(sign*(g[0] == 3), 2)]
                row = rows.setdefault(key, [0]*5)
                rows[key] = [x+scale*y for x, y in zip(row, b)]
            rank = row_rank([[1, 1, 1, 0, 0], *rows.values()])
            require(rank == 5, "all centre coordinates spanned by short words")
        else:
            require(all(bool(i % 13) and w == copy for i, w in sites),
                    "only leaves in the same layer are paired")
            rows = [[1]*len(sites)]
            if len(sites) == 2:
                require(waits, "paired leaves belong to the doubled model")
                # Stay in the same letter. On copies, subtract the common
                # constant and linear terms, retaining the quadratic term.
                rows.append([F(1+F(i+2, 2), 2) if copy else -(i+2) for i, _ in sites])
            rank = row_rank(rows)
            require(rank == len(sites), "the two leaves can be separated")
        total += rank
    return total


def color(v, waiting):
    return ((v // 13) + int(v % 13 != 0) + waiting) % 2


def partitions():
    leaf = {(g, a): k for k, (g, a) in enumerate(LEAVES, 1)}
    for flip02, flip13 in product((0, 1), repeat=2):
        omega = [(i + 2 * (flip02, flip13)[i % 2]) % 4 for i in range(4)]
        labels = {k: k for k in product(range(52), range(2))}
        for i, a, j, copy in product(range(4), (-1, 1), (1, 3), (0, 1)):
            k = 4-j
            u = (13*i+leaf[(j, 0, k), a], copy)
            v = (13*omega[i]+leaf[(j, k, 0), a], copy)
            require(color(*u) == color(*v), "a merged pair determines its color")
            labels[v] = u
        yield omega, labels


def site_weights():
    """Exact fractions for time change, waiting copies and all labelings."""
    centers = {13 * i for i in range(4)}
    old = {v: F(1, 8 if v in centers else 96) for v in range(52)}
    require(sum(old.values()) == 1, "52-site mass")
    weights = {}
    for v, mass in old.items():
        r = 3 if v in centers else 1
        speed = F(2 + v, 2 * r)
        weights[v, 0], weights[v, 1] = mass / speed, mass * r
        require(weights[v, 0] * F(2 + v, 2) == weights[v, 1], "copy balance")
    z = sum(weights.values())
    center_mass = sum(w for (v, _), w in weights.items() if v in centers) / z
    c0 = sum((F(6, d) + 3) / 8 for d in (2, 15, 28, 41))
    l0 = sum((F(2, d) + 1) / 96 for d in range(2, 54) if d - 2 not in centers)
    require(center_mass == c0 / (c0 + l0), "site weight formula")
    plain = {(v, 0): (v, 0) for v in old}
    plain_rank = short_grid_rank(plain, False)
    full_rank = short_grid_rank({key: key for key in weights}, True)
    require(plain_rank == 68 and full_rank == 2*plain_rank == 136, "site ranks")
    # The diagonal exit multiplier separates originals and the common copy block.
    require(len({1, *(2+v for v in old)}) == 53, "distinct interpolation nodes")
    for _, labels in partitions():
        sizes = Counter(labels.values())
        require(Counter(sizes.values()) == {1: 40, 2: 32}, "72-letter sizes")
        require(len(sizes) == 72, "72 letters")
        require(short_grid_rank(labels, True) == full_rank, "rank for every pairing rule")
    print("Readings: 52 sites, 104 with copies, 2 colors, "
          "4 partitions of 72 (32 pairs and 40 singles).")
    print(f"Short-grid leading ranks: {plain_rank} on 52 letters, {full_rank} on 104 "
          f"and all four 72-letter partitions. "
          f"Grid lengths: {2*1+3}, {2*(full_rank-2)+3} (binary dimension from proof).")
    print(f"Center mass B without copies = 1/2, B/12 = 1/24. "
          f"With copies B = {float(center_mass):.10f}, "
          f"B/12 = {float(center_mass/12):.11f} ({float(100*center_mass/12):.6f}%).")
    return old, {key: w / z for key, w in weights.items()}, z


ALPHA = sqrt(2) - 1
LEAVES = tuple(product(permutations((0, 1, 3)), (-1, 1)))


def leaf_value(state, g, sign):
    kind, _, phase, _ = state
    axis = {0: 0, 1: 1, 3: 1j}[g[0]]
    return g[kind - 1] + sign * (complex(axis).conjugate() * phase).real / 2


def internal_states(n):
    # (type, sign, complex coordinate, conditional mass)
    return ([(1, 1, 2 * cmath.exp(2j*pi*k/n), 1/(12*n)) for k in range(n)]
            + [(1, 1, 0j, 1/12), (1, -1, 0j, 1/6),
               (2, 1, 0j, 1/6), (2, -1, 0j, 1/6), (3, 0, 0j, 1/3)])


def shift_weights(n, turns, delta):
    w = [0.0] * n
    v = n * turns
    k, r = floor(v), v - floor(v)
    a, b = 2*pi*r/n, 2*pi*(1-r)/n
    u = sin(a) / (sin(a) + sin(b))
    rho = cos(pi/n) / cos((1 - 2*r)*pi/n)
    shrink = 1 / ((1 + 3*delta)*rho)
    require(0 < shrink <= 1, "polygon contains required multiplier")
    w = [(1-shrink)/n] * n
    w[k % n] += (1-u) * shrink
    w[(k+1) % n] += u * shrink
    close(fsum(w), 1, "shift probabilities")
    require(min(w) >= 0, "no negative weights")
    mean = sum(p * cmath.exp(2j*pi*k/n) for k, p in enumerate(w))
    close(abs(mean - cmath.exp(2j*pi*turns)/(1+3*delta)), 0, "phase multiplier")
    return w


def signed_coordinate(state):
    kind, sign, _, _ = state
    return kind * sign


def neighbor_matrix(states, shifts, delta):
    """Expand every destination, including both halves of the type-one plus group."""
    n = len(shifts)
    c = 1/3
    matrix = []
    for i, state in enumerate(states):
        kind, sign, _, _ = state
        shift = delta * signed_coordinate(state)
        moment = c * (1, -0.5, 0)[kind-1] * sign + delta * (1, -1, 0)[kind-1]
        t1, t2 = c + shift, c - shift
        plus = (t1 + moment) / 2
        if kind == 1:
            circle = [plus * shifts[(j-i) % n] if i < n else 0 for j in range(n)]
            zero = 0 if i < n else plus
        else:
            circle, zero = [plus/(2*n)] * n, plus/2
        row = circle + [zero, (t1-moment)/2, (t2-moment/2)/2, (t2+moment/2)/2, c]
        require(min(row) >= 0, "entrywise nonnegative Markov row")
        close(fsum(row), 1, "Markov row sum")
        matrix.append(row)
    return matrix


def verify_actions(states, matrix, turns, delta):
    masses = [state[3] for state in states]
    for i, x in enumerate(states):
        close(fsum(mass * row[i] for mass, row in zip(masses, matrix)),
              x[3], "stationary arrival mass")
        row = matrix[i]
        for k in range(1, 4):
            y = fsum(p for p, s in zip(row, states) if s[0] == k)
            close(y, 1/3 + (1, -1, 0)[k-1]*delta*signed_coordinate(x),
                  "type coordinate action")
        close(fsum(p * signed_coordinate(s) for p, s in zip(row, states)),
              0, "auxiliary coordinate disappears")
        phase = sum(p * s[2] for p, s in zip(row, states))
        close(abs(phase - x[2] * cmath.exp(2j*pi*turns)/3), 0, "rotation in quotient")


def edge_entropy(states, forward, reverse):
    cost = []
    for i, x in enumerate(states):
        for j, y in enumerate(states):
            a, b = x[3]*forward[i][j], y[3]*reverse[j][i]
            if a != b:
                require(a > 0 and b > 0, "bidirectional support")
                cost.append((a-b)*log(a/b))
    return fsum(cost)


def rotation():
    old, with_copies, normalizer = site_weights()
    # Continued fraction [0,2,2,...]. Start at the smallest denominator
    # in the construction range and take the next two as well.
    previous, denominator = 1, 2
    while denominator < 21:
        previous, denominator = denominator, 2*denominator+previous
    sizes = []
    for _ in range(3):
        sizes.append(denominator)
        previous, denominator = denominator, 2*denominator+previous
    require(sizes == [29, 70, 169], "consecutive denominators in range")
    for n in sizes:
        states = internal_states(n)
        require(len(states) == n + 5, "points per center")
        close(fsum(s[3] for s in states), 1, "internal mass")
        for x in states:
            outgoing = [leaf_value(x, g, sign) / 16 for g, sign in LEAVES]
            require(min(outgoing) >= 0, "nonnegative leaf rates")
            close(fsum(outgoing), 1, "total rate to leaves")
        for g, sign in LEAVES:
            back = [x[3] * 3 * leaf_value(x, g, sign) / 4 for x in states]
            close(fsum(back), 1, "normalized leaf law")
            for x, p in zip(states, back):
                close(x[3] * leaf_value(x, g, sign) / (8*16), p/96, "leaf balance")
            for j in (1, 2, 3):
                close(fsum(p for p, x in zip(back, states) if x[0] == j), g[j-1]/4,
                      "leaf return type")
            expected = sign * {0: 0, 1: 1, 3: 1j}[g[0]] / 16
            close(abs(sum(p*x[2] for p, x in zip(back, states)) - expected),
                  0, "leaf return phase")
            close(fsum(p*signed_coordinate(x) for p, x in zip(back, states)),
                  0, "leaf annihilates extra direction")
        d = abs(n*ALPHA - round(n*ALPHA))
        delta = 8*d/n**2
        require(0 < delta < 1/100 and n >= 21, "construction range")
        straight = shift_weights(n, 0, delta)
        turned = shift_weights(n, ALPHA, delta)
        kernels = [neighbor_matrix(states, w, delta) for w in
                   (straight, turned, [turned[0], *reversed(turned[1:])])]
        for kernel, turns in zip(kernels, (0.0, ALPHA, -ALPHA)):
            verify_actions(states, kernel, turns, delta)
        sigma = (3 * edge_entropy(states, kernels[0], kernels[0])
                 + edge_entropy(states, kernels[1], kernels[2])) / 8
        require(sigma > 0, "driven example")
        for copied, mass in ((False, {(v, 0): w for v, w in old.items()}),
                             (True, with_copies)):
            law = []
            baseline = []
            phase_mass = 0.0
            for (v, _), p in mass.items():
                if v % 13 == 0:
                    local = [float(p) * x[3] for x in states]
                    phase_mass += fsum(local[:n])
                    law.extend(local)
                    baseline.extend([fsum(local[:n]), *local[n:]])
                else:
                    law.append(float(p))
                    baseline.append(float(p))
            m = (4*(n+5)+48) * (2 if copied else 1)
            require(len(law) == m and min(law) > 0, "state count")
            close(fsum(law), 1, "global mass")
            entropy = -fsum(x*log(x) for x in law)
            base = -fsum(x*log(x) for x in baseline)
            b = fsum(v for (i, _), v in mass.items() if i % 13 == 0)
            close(phase_mass, b/12, "mass in growing groups")
            close(entropy, base + b/12 * log(n), "stationary entropy identity")
            cost = sigma / float(normalizer) if copied else sigma
            print(f"n={n} with_waits={copied} m={m} H={entropy:.9f} "
                  f"phase_mass={phase_mass:.11f} sigma={cost:.9g} "
                  f"sigma/delta^2={cost/delta**2:.6f}")


def sampled_labels():
    """For every 72-letter grouping check which local arguments apply."""
    index = {g: i for i, g in enumerate(LEAVES, 1)}
    groups, counts, min_margin = 0, Counter(), float("inf")
    for omega, _ in partitions():
        fixed = [i for i in range(4) if omega[i] == i]
        if not fixed:
            require(all((omega[i] - i) % 4 == 2 for i in range(4)), "opposite parents")
            counts[2] += 1
            continue
        require(set(fixed) & {0, 3}, "a fixed endpoint of the rotated edge")
        counts[1] += 1
        for i in fixed:
            for j, sign in product((1, 3), (-1, 1)):
                k = 4 - j
                du = 2 + 13*i + index[(j, 0, k), sign]
                dv = 2 + 13*i + index[(j, k, 0), sign]
                require(dv == du+2 and dv <= 53, "paired leaves have a rate gap of two")
                # In both conventions w_v/w_u >= sqrt(dv/du).
                # The reciprocal inequality gives the second sign in (33).
                require(F(dv, du) > (1 + F(j, 200*k))**2, "first derivative positive")
                require(F(du, dv) <= (1 - F(1, 53))**2, "second bracket bounded below")
                for ratio in (sqrt(dv/du), dv/du):
                    min_margin = min(min_margin, -j + 200*k*(ratio-1), 200*k*(1-1/ratio))
                    groups += 1
    require(counts == {1: 3, 2: 1} and min_margin > 0, "all partitions classified")
    print(f"72-letter comparison: {counts[1]} partitions with a fixed center, "
          f"{counts[2]} without. {groups} paired-leaf comparisons in (33), "
          f"minimum coefficient after division by w = {min_margin:.9f}.")


# Integer enclosures for Section 10.5. Every endpoint is in units of 1/Q.
Q = 1 << 112


class Interval:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        b = interval(other)
        return Interval(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        b = interval(other)
        ends = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return Interval(min(ends)//Q, -((-max(ends))//Q))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = interval(other)
        require(b.lo > 0, "positive interval divisor")
        return self * Interval(Q**2//b.hi, -((-Q**2)//b.lo))

    def __rtruediv__(self, other):
        return interval(other) / self

    def sqrt(self):
        require(self.lo >= 0, "nonnegative square root")
        return Interval(isqrt(Q*self.lo), 1 + isqrt(Q*self.hi))

    def __float__(self):
        return (self.lo + self.hi)/(2*Q)


def interval(x):
    if isinstance(x, Interval):
        return x
    require(isinstance(x, int), "integer or scaled interval")
    return Interval(Q*x, Q*x)


def enclosed_pi():
    """Machin's identity with two consecutive alternating partial sums."""
    def angle(b):
        a = sum(F((-1)**j, (2*j+1)*b**(2*j+1)) for j in range(26))
        return Interval(floor(Q*a), ceil(Q*(a+F(1, 53*b**53))))
    return 16*angle(5)-4*angle(239)


def phase(x):
    """Taylor through degree 64, with one tick of remainder on [-4,4]."""
    require(-4*Q <= x.lo <= x.hi <= 4*Q and Q*4**65 < factorial(65),
            "sine and cosine Taylor bound")
    term, c, s = interval(1), interval(1), interval(0)
    for j in range(1, 65):
        term = term*x/j
        if j % 2:
            s += term if j % 4 == 1 else -term
        else:
            c += term if j % 4 == 0 else -term
    return c+Interval(-1, 1), s+Interval(-1, 1)


def exact_phase_shifts(modes, turns, goal):
    """Correct the interpolated shift on the first harmonic only."""
    n = len(modes)
    a = n*turns
    j = a.lo//Q
    require(j == a.hi//Q, "bracketing phase indices")
    t = a-j
    weights = [interval(0)]*n
    weights[j % n], weights[(j+1) % n] = 1-t, t
    error = [goal[k]-sum(w*z[k] for w, z in zip(weights, modes)) for k in (0, 1)]
    for j, (c, s) in enumerate(modes):
        weights[j] += 2*(error[0]*c + error[1]*s)/n
    require(min(w.hi for w in weights) < 0, "signed pre-exponential shift")
    # Floating diagnostics only. Signs of the final matrices use interval endpoints.
    r = n*float(turns)
    close(fsum(map(float, weights)), 1, "total signed shift weight")
    require(abs(complex(*map(float, error))) <= 2*pi*pi*abs(r-round(r))/n**2+1e-14,
            "linear interpolation bound")
    for k in (0, 1):
        close(fsum(float(w*z[k]) for w, z in zip(weights, modes)), float(goal[k]),
              "first harmonic of the corrected shift")
    return weights


def signed_operator(n, t, waits):
    """Form t(G+cI) in symmetric coordinates, using only enclosed inputs."""
    radius = 2-t.sqrt()
    gamma = 1/(radius*radius)
    turns, two_pi = interval(2).sqrt()-1, 2*enclosed_pi()
    modes = [phase(two_pi*(j if 2*j <= n else j-n)/n) for j in range(n)]
    shifts = exact_phase_shifts(modes, turns, phase(two_pi*turns))
    zero = interval(0)
    centre = [(1, radius*c, radius*s, gamma/(3*n)) for c, s in modes]
    centre.extend([(1, zero, zero, (1-gamma)/3),
                   (2, zero, zero, interval(1)/3), (3, zero, zero, interval(1)/3)])
    width = len(centre)+12
    layer = 4*width
    size = layer*(2 if waits else 1)
    op = [{} for _ in range(size)]
    masses = [zero]*size
    clock = 53 if waits else 3

    def speed(v):
        return interval(2+v)/(6 if v % 13 == 0 else 2) if waits else interval(1)

    for i in range(4):
        offset, v = i*width, 13*i
        for r in range(width):
            j = offset+r
            site = v+max(0, r-len(centre)+1)
            original = centre[r][3]/8 if r < len(centre) else interval(1)/96
            masses[j] = original/speed(site)
            exit_rate = 3 if site == v else 1
            op[j][j] = interval(-exit_rate)
            if waits:
                masses[j+layer] = original*exit_rate
                op[j][j] = interval(-(2+site))
                op[j][j+layer] = interval(2+site)/2
                op[j+layer][j], op[j+layer][j+layer] = interval(1), interval(-1)
        for r, x in enumerate(centre):
            row = op[offset+r]
            for l, (g, sign) in enumerate(LEAVES):
                u = offset+len(centre)+l
                axis = {0: zero, 1: x[1], 3: x[2]}[g[0]]
                value = g[x[0]-1]+sign*axis/2
                row[u] = speed(v)*value/16
                op[u][offset+r] = speed(v+l+1)*3*x[3]*value/4
            for target in ((i-1) % 4, (i+1) % 4):
                turn = {(3, 0): 1, (0, 3): -1}.get((i, target), 0)
                start = target*width
                for j, y in enumerate(centre):
                    weight = y[3]
                    if x[0] == y[0] == 1:
                        if r == n or j == n or turn == 0:
                            weight = interval(int(j == r))/3
                        else:
                            weight = shifts[(turn*(j-r)) % n]/3
                    row[start+j] = speed(v)*weight
                block = [float(row[start+j]) for j in range(len(centre))]
                close(fsum(block), float(speed(v)), "target centre rate")
                for kind in (1, 2, 3):
                    close(fsum(w for w, y in zip(block, centre) if y[0] == kind),
                          float(speed(v))/3, "sampled type action")
                z = sum(w*complex(float(y[1]), float(y[2])) for w, y in zip(block, centre))
                wanted = complex(float(x[1]), float(x[2]))*cmath.exp(2j*pi*turn*ALPHA)
                close(abs(z-wanted*float(speed(v))/3), 0, "sampled generator on the phase")
        for l, (g, sign) in enumerate(LEAVES):
            back = [float(op[offset+len(centre)+l][offset+j]) for j in range(len(centre))]
            scale = float(speed(v+l+1))
            for kind in (1, 2, 3):
                close(fsum(w for w, y in zip(back, centre) if y[0] == kind),
                      scale*g[kind-1]/4, "sampled leaf return type")
            z = sum(w*complex(float(y[1]), float(y[2])) for w, y in zip(back, centre))
            wanted = sign*{0: 0, 1: 1, 3: 1j}[g[0]]*scale/16
            close(abs(z-wanted), 0, "sampled leaf return phase")
    total = sum(masses)
    root = [(m/total).sqrt() for m in masses]
    for i, row in enumerate(op):
        value = sum(row.values())
        require(value.lo <= 0 <= value.hi, "signed rate row sum enclosure")
        for j, x in row.items():
            gap = masses[i]*x-masses[j]*op[j][i]
            require(gap.lo <= 0 <= gap.hi, "signed rate symmetry enclosure")
    step = [{j: t*(x+clock) if i == j else t*x*root[i]/root[j]
             for j, x in row.items()} for i, row in enumerate(op)]
    return step, root, width, gamma, clock


def exponential_action(op, source, source_error):
    """Enclose exp(op) source by integer Horner sums. Errors are in ticks."""
    rows = [[(j, x.lo) for j, x in row.items() if x.lo] for row in op]
    norm = max(sum(max(abs(x.lo), abs(x.hi)) for x in row.values()) for row in op)
    width = max(sum(x.hi-x.lo for x in row.values()) for row in op)
    scale = F(norm, Q)
    require(0 < scale <= 9, "norm bound for the matrix argument")
    maximum = max(max(map(abs, row)) for row in source)
    degree, term = 0, scale
    while scale >= degree+2 or term/(1-scale/(degree+2)) > F(1, 2**88):
        degree += 1
        term *= scale/(degree+1)
    tail = ceil((maximum+source_error)*term/(1-scale/(degree+2)))
    error = source_error
    power = source
    for k in range(degree, 0, -1):
        divisor = Q*k
        error = source_error+1+(norm*error+width*maximum+divisor-1)//divisor
        updated = []
        for base, row in zip(source, rows):
            if not row:
                updated.append(base)
                continue
            dot = [0]*len(base)
            for j, x in row:
                dot = [v+x*y for v, y in zip(dot, power[j])]
            updated.append([a+v//divisor for a, v in zip(base, dot)])
        power = updated
        maximum = max(max(map(abs, row)) for row in power)
    return power, error+tail


def skew_generator(width, gamma, endpoint, angle):
    """The same within-letter rotation as in (33), in Euclidean coordinates."""
    n = width-15
    op = [{} for _ in range(8*width)]

    def couple(i, j, value):
        op[i][j], op[j][i] = value, -value

    unit = [(gamma/n).sqrt()]*n+[(1-gamma).sqrt()]
    for layer in (0, 4*width):
        base = layer+endpoint*width
        for j, x in enumerate(unit):
            couple(base+j, base+n+1, x*angle)
        couple(base+n+1, base+n+2, -200*angle)
        for j, sign in product((1, 3), (-1, 1)):
            k = 4-j
            a = base+n+3+LEAVES.index(((j, 0, k), sign))
            b = base+n+3+LEAVES.index(((j, k, 0), sign))
            couple(a, b, 200*angle)
    return op


def rotate_groups(vec, width, gamma, endpoint, angle):
    """Action of U on an ordinary Euclidean vector with the reference weights absorbed."""
    out = list(vec)
    n = width-15
    size = 200
    frequency = sqrt(1+size*size)
    s1 = sin(frequency*angle)/frequency
    s2 = 2*(sin(frequency*angle/2)/frequency)**2
    c, s = cos(size*angle), sin(size*angle)
    unit = [sqrt(gamma/n)]*n+[sqrt(1-gamma)]
    for layer in (0, 4*width):
        base = layer+endpoint*width
        # The type-one unit vector is constant in the reference space.
        u = fsum(x*y for x, y in zip(unit, vec[base:base+n+1]))
        v, w = vec[base+n+1:base+n+3]
        ax, ay, az = v, -u-size*w, size*v
        dx = s1*ax+s2*ay
        for j, weight in enumerate(unit):
            out[base+j] += weight*dx
        out[base+n+1] += s1*ay-s2*(ax+size*az)
        out[base+n+2] += s1*az+s2*size*ay
        for j, sign in product((1, 3), (-1, 1)):
            k = 4-j
            a = base+n+3+LEAVES.index(((j, 0, k), sign))
            b = base+n+3+LEAVES.index(((j, k, 0), sign))
            out[a], out[b] = c*vec[a]+s*vec[b], -s*vec[a]+c*vec[b]
    return out


def check_kernel(matrix, error, root, root_error, decay, expected, description):
    """Bound the minimum transition probability, then inspect floating diagnostics."""
    require(min(root) > root_error, "positive stationary vector")
    lower = upper = None
    for i, row in enumerate(matrix):
        for j, b in enumerate(row):
            require(b > error, f"{description}, unresolved sign at ({i},{j})")
            lo = (b-error)*(root[j]-root_error)//(root[i]+root_error)
            hi = -((-(b+error)*(root[j]+root_error))//(root[i]-root_error))
            lower = lo if lower is None else min(lower, lo)
            upper = hi if upper is None else min(upper, hi)
    units = 10**15
    lower = floor(decay[0]*lower*units/Q)
    upper = ceil(decay[1]*upper*units/Q)
    require(10**6 < lower == expected and upper == lower+1,
            f"{description}, unexpected minimum enclosure [{lower}, {upper}]")
    print(f"{description}, {len(root)} states, {len(root)**2} entries, "
          f"minimum in [{lower},{upper}] times 10^(-15).")

    # The algebraic identities follow from Sections 10.2-10.4. These diagnostics
    # do not enter the proof of the signs or the interval for the minimum.
    root = [x/Q for x in root]
    factor = float(decay[0])/Q
    matrix = [[factor*x for x in row] for row in matrix]
    close(fsum(x*x for x in root), 1, "stationary mass of sampled kernel")
    for i, row in enumerate(matrix):
        probabilities = [x*root[j]/root[i] for j, x in enumerate(row)]
        close(fsum(probabilities), 1, "sampled stochastic row")
        for j, p in enumerate(probabilities):
            close(root[i]**2*p, root[j]*matrix[j][i]*root[i], "sampled detailed balance")
    return matrix, root


def transformed_labels(width, endpoint, matrix, root, changed, new_root, rotate):
    """Check when the conjugation respects observed-letter projections."""
    sites = [(13*i + max(0, j-width+13), wait)
             for wait, i, j in product((0, 1), range(4), range(width))]
    binary = {key: color(*key) for key in sites}
    allowed, incompatible = 0, 0
    for omega, mapping in [(None, binary), *partitions()]:
        valid = omega is None or omega[endpoint] == endpoint
        groups = {}
        for j, key in enumerate(sites):
            groups.setdefault(mapping[key], []).append(j)
        require(len(groups) == (2 if omega is None else 72), "observed letter count")
        residual = 0.0
        for group in groups.values():
            vector = [0.0]*len(root)
            expected = [0.0]*len(root)
            for j in group:
                vector[j], expected[j] = root[j], new_root[j]
            target = rotate(vector)
            residual = max(residual, max(abs(x-y) for x, y in zip(target, expected)))
            if valid:
                # B' E_i v' = U B E_i v on every labelled group.
                old = [fsum(row[j]*root[j] for j in group) for row in matrix]
                new = [fsum(row[j]*new_root[j] for j in group) for row in changed]
                for x, y in zip(rotate(old), new):
                    close(x, y, "transfer of a one-step word")
        if valid:
            close(residual, 0, "transfer of each projected stationary vector")
            allowed += 1
        else:
            require(residual > 1e-10, "a rotation that crosses labels")
            incompatible += 1
    require((allowed, incompatible) == (3, 2), "five readings per endpoint")
    print(f"Endpoint {endpoint}: {allowed} compatible readings, "
          f"{incompatible} crossing label boundaries.")


def sampled_kernel():
    """Four finite matrices at one spacing. The uniform bounds are proved separately."""
    n, t = 29, interval(1)/8
    for waits in (False, True):
        op, roots, width, gamma, clock = signed_operator(n, t, waits)
        decay = exponential_interval(F(clock, 8))
        identity = [[Q*int(i == j) for j in range(len(op))] for i in range(len(op))]
        matrix, error = exponential_action(op, identity, 0)
        root = [x.lo for x in roots]
        root_error = max(x.hi-x.lo for x in roots)
        expected = 3491496 if waits else 1293196435
        old, v = check_kernel(matrix, error, root, root_error, decay, expected,
                              f"Discrete n={n}, t=1/8, waits={waits}")
        if waits:
            for endpoint in (0, 3):
                angle = t/100000
                skew = skew_generator(width, gamma, endpoint, angle)
                left, e1 = exponential_action(skew, matrix, error)
                right, e2 = exponential_action(skew, list(zip(*left)), e1)
                changed = list(zip(*right))
                moved, e3 = exponential_action(skew, [[x] for x in root], root_error)
                new, u = check_kernel(changed, e2, [x[0] for x in moved], e3,
                                      decay, 3493069 if endpoint == 0 else 3491496,
                                      f"Rotating endpoint {endpoint}")

                def rotate(row):
                    return rotate_groups(row, width, float(gamma), endpoint, float(angle))
                for x, y in zip(rotate(v), u):
                    close(x, y, "closed form of within-letter rotation")
                require(any(x != y for x, y in zip(v, u)), "active rotation")
                transformed_labels(width, endpoint, old, v, new, u, rotate)


def two_budgets():
    """Exact checks of (34) and the substitution in (39), not a net enumeration."""
    # A three-state directed cycle, each edge of flow 1/12, uniform occupancy.
    rho, h = F(1, 2), 1
    require(rho**(2*h+2) <= (2*h+1)*(1-rho**2)**2, "entropy tail condition")
    raw = [[F(int((i+1) % 3 == j), 12) for j in range(3)] for i in range(3)]
    f = [[((1+rho)*raw[i][j] + (1-rho)*raw[j][i])/2
          for j in range(3)] for i in range(3)]
    certificate = F(0)
    cost = 0.0
    for i, row in enumerate(f):
        require(sum(row) == sum(raw[i]) == sum(r[i] for r in f) <= F(1, 3),
                "mixing preserves row masses and stationarity")
        for j in range(i):
            x, y = raw[i][j], raw[j][i]
            w = x + y
            z = (x-y)/w
            certificate += 2*w*sum(z**(2*k)/(2*k-1) for k in range(1, h+1))
            a, b = f[i][j], f[j][i]
            cost += (a-b)*log(a/b)
    require(sum(map(sum, f)) == F(1, 4) and certificate == F(1, 2),
            "exact mismatch and entropy test")
    close(cost, log(3)/8, "three-edge current contraction")
    require(cost < certificate, "entropy below rational certificate")
    print(f"Mixed directed cycle: mismatch=1/4, entropy={cost:.9f} <= {certificate}.")
    w = F(1, 2)  # target switch rate 1, A = 1/2
    accept = 1/(1+w)
    require(1-accept == w*accept == F(1, 3), "balanced error in (39)")
    require(w / 2 < 1-accept, "maximum error differs from half the sum")
    print(f"Rate-one flip, A={w}: limiting sum={w}, limiting maximum={1-accept}.")


def score():
    """All eight three-letter scores, at a spacing of log(2)/2."""
    for rate in (1, 2):
        correlation = F(1, 2**rate)
        observed, mass = F(0), F(0)
        for x, y, z in product((-1, 1), repeat=3):
            p = F(1, 2) * (1 + x*y*correlation)/2 * (1 + y*z*correlation)/2
            residual = F(0)
            for label in (-1, 1):
                c = F(2 + label*y, 4)
                residual += (int(x == label) - c) * (int(z == label) - c)
            observed += p * residual
            mass += p
        norm_square = (correlation - F(1, 2))**2 / 2
        require(mass == 1 and observed == norm_square == {1: 0, 2: F(1, 32)}[rate],
                "time-reversal score on the full three-letter law")
        print(f"Flip rate {rate}: exact expected score {observed}.")
    print(f"Binary rotation: at most {4*136} word indicators per window.")


def independent_starts():
    """Minimize (A1) for (A5) by comparing squares and bounding exp(x) below."""
    for k in (2, 4, 8, 16, 32, 64):
        u, t = k**3, k**7
        seq2 = F(u, t)
        require(seq2 == F(1, k**4), "the two sequential terms agree after squaring")
        # s^2 exp(2U/a) = K^(-4) exp(2(U/a-K^2)).
        # For a=K the exponent vanishes. Else 1+x already proves strict loss.
        bounds = {}
        for a in range(1, k+1):
            power = 2*(F(u, a)-k**2)
            require(power >= 0 and (power == 0) == (a == k), "exponential comparison")
            time2 = F(u, t) * F(k, k-a+1)
            bounds[a] = max(time2, F(1, k**4)*(1+power))
        pre2 = bounds[k]
        require(all(value > pre2 for a, value in bounds.items() if a < k),
                "all other preset choices strictly worse")
        require(pre2 == k*seq2 == F(1, k**3), "preset optimum")
        print(f"Independent starts K={k}, minimizer a={k}: "
              f"d_seq^2={seq2}, d_pre^2={pre2}.")
    print(f"State cap powers in (A5): sequential {F(2,6)}, preset {F(3,12)}, "
          f"ratio {F(2,6)-F(3,12)}.")


def exact_returns():
    """Appendix D, two positive blocks. Sample at pi to keep rates rational."""
    delta, scale = F(1, 1024), F(1, 32)
    first, n = F(2**24), 33
    c = F(1, 8*n)
    beta, a, kappa = 2, first**-3, F(1, 100)
    tau, p = 2-64/first, F(1, 2)
    w, speed = F(1), first
    cancellations = [F(1), F(0), F(0)]
    # Auxiliary sites store (mass, block speed, y amplitude, Z amplitude
    # before subtracting d times y, L amplitude).
    aux = []
    for block in range(2):
        poly = [F(1)]
        for j in range(1, (n+1)//2):
            gamma = 2*j/(delta*speed)
            require(gamma <= c, "companion frequency")
            new = [F(0)]*(len(poly)+2)
            for i, value in enumerate(poly):
                for k, multiplier in enumerate((1, 2*c, c*c+gamma*gamma)):
                    new[i+k] += value*multiplier
            poly = new
        require(len(poly) == n and all(0 < 4*y <= x for x, y in zip(poly, poly[1:])),
                "companion polynomial")
        poly.append(F(0))
        last = [((1-c)*poly[n-1-i]-poly[n-i])*(1-c)**(i-n+1) for i in range(n)]
        require(min(last) > 0, "positive companion row")
        last[-1] += c
        require(sum(last) == 1, "stochastic final row")
        nu = [sum(last[:i+1])/(1-c) for i in range(n-1)] + [F(1)]
        total = sum(nu)
        nu = [x/total for x in nu]
        require(nu[-1] >= (1-c)/n, "last stationary mass")
        diagonal = [scale**(n-1-i) for i in range(n)]
        ell = sum(1/x for x in diagonal)*sum(x*y for x, y in zip(nu, diagonal))
        require(ell-n >= speed**6, "sampled coefficient lower bound")
        t2 = w/(ell-n)
        w = t2*ell
        cancellations[block] -= t2*(ell-n)
        cancellations[block+1] += t2*ell
        mass = a*t2/(first*kappa*kappa)
        # Form -H row and column sums and check every off-diagonal.
        rows, cols = [speed]*n, [speed]*n
        incoming = [F(0)]*n
        for i in range(n):
            edges = enumerate(last) if i == n-1 else ((i, c), (i+1, 1-c))
            for j, prob in edges:
                incoming[j] += nu[i]*prob
                value = speed*delta*prob*diagonal[j]/diagonal[i]
                require(value >= 0, "nonnegative shift of H")
                rows[i] -= value
                cols[j] -= value
        require(incoming == nu, "companion stationary law")
        for row, col in zip(rows, cols):
            require(F(4, 5)*speed <= min(row, col) <= max(row, col) <= speed,
                    "positive row and column sums of -H")
            aux.append((mass, speed, kappa, kappa*row, kappa*(col-beta)))
        speed *= 1-delta
    cancellations[-1] -= w
    require(cancellations == [0, 0, 0], "three sampled decay coefficients in (D3)")
    aux.append((a*w*speed**2/(first*kappa**2), speed, kappa/speed,
                kappa, -kappa*(1-beta/speed)))
    mu0 = a/(first*tau*tau)
    rest = p-mu0
    mass = sum(i[0] for i in aux)
    require(min(mu0, rest-mass, *(i[0] for i in aux)) > 0, "stationary masses")
    # x^* H y has opposite sign in the terminal coordinate.
    d = beta+2*a+2*sum(mu*amp*z for mu, _, amp, z, _ in aux[:-1])-2*a*w*speed/first
    require(1 < d < 3 and mass < rest/4 and rest > F(49, 100), "weight bounds")
    sites = [(F(0), F(0), F(0), F(0), F(0))] + [
        (mu, rate, amp, z-d*amp, b) for mu, rate, amp, z, b in aux]
    # Bounds for the basis functions in D.4. Use sqrt(1-x) in [1-x,1].
    # The above mass bounds imply every d_l in [1,3].
    center = a/(first*tau*p)
    lower = rest/p
    y0 = (tau*lower, tau)
    z0 = ((first-d)*y0[0], (first-d)*y0[1])
    l0 = ((first-beta)*y0[0], (first-beta)*y0[1])
    rounding = 2**80

    def enclose(low, high):
        return F((rounding*low)//1, rounding), F(-((-rounding*high)//1), rounding)

    values = [[enclose(*v) for v in (y0, z0, l0)]]
    errors = [3*sum(item[0]*abs(item[j]) for item in sites)
              for j in (2, 3, 4)]
    offsets = (center, center*(first-d), center*(first-beta))
    for item in sites:
        values.append([enclose(val-off/lower-err, val-off+err)
                       for val, off, err in zip(item[2:], offsets, errors)])
    shift = first*mu0/(p*rest) + 9*sum(mu*rate for mu, rate, *_ in aux)
    rates = [first] + [item[1] for item in sites]
    checked = 0
    for i, (y, z, _) in enumerate(values):
        for j, (_, _, ell) in enumerate(values):
            cross = [(1-v)*l for v in y for l in ell]
            require(d+z[0]+min(cross) > 0, "cross-colour rate")
            if i != j:
                # Drop the nonnegative double-indicator term of H.
                bound = 2*first if min(i, j) == 0 else F(4, 5)*(rates[i]+rates[j])-shift
                require(d+z[1]+max(cross) < bound, "within-colour rate")
            checked += 2 if i == j else 4
    size = 2*len(values)
    require(checked == size*(size-1), "all ordered edges by colour symmetry")
    print(f"Exact samples: grid pi, R={first}, {n} coordinates per block, "
          f"{size} states, {checked} positive directed rates, "
          "3 vanishing decay coefficients.")


def fill_edges():
    """Complete the three-site path in E.2, with sampling interval pi."""
    q, decay, eta = 6, 2**16, F(1, 2**96)
    frequencies = tuple(range(2, q+1, 2))
    nodes = frequencies + tuple(-k for k in frequencies)
    n, p = 3+2*q, F(1, 3)
    base = [[-1, 1, 0], [1, -2, 1], [0, 1, -1]]
    # phi is an eigenvector of B with eigenvalue -1. For z=-decay+i*k,
    # p(z)=z(z+1)(z+3) and prod(z-z')=i prod(k-k').
    phi, adj = (3, 0, -3), (1, 0, -1)

    def matrix():
        return [[F(0) for j in range(n)] for i in range(n)]

    def identity():
        out = matrix()
        for i in range(n):
            out[i][i] = F(1)
        return out

    def multiply(left, right):
        columns = tuple(zip(*right))
        return [[sum(x*y for x, y in zip(row, col) if x and y) for col in columns]
                for row in left]

    def shear(a, sign):
        out = identity()
        for i, j in product(range(n), repeat=2):
            out[i][j] += sign*a[i][j]
        return out

    operator, x, y = matrix(), matrix(), matrix()
    for i, j in product(range(3), repeat=2):
        operator[i][j] = F(base[i][j])
    for index, k in enumerate(frequencies):
        left, right = 3+2*index, 4+2*index
        operator[left][left] = operator[right][right] = F(-decay)
        operator[left][right], operator[right][left] = F(-k), F(k)
        denom = 1
        for l in nodes:
            if l != k:
                denom *= k-l
        re, im = 1, 0
        for shift in (0, 0, 1, 3, 3):
            value = shift-decay
            re, im = value*re-k*im, k*re+value*im
        # X acts by twice the real part of the product.
        xr, xi = F(im, denom), F(-re, denom)
        norm2 = (1-decay)**2+k*k
        yr, yi = F(1-decay, norm2), F(-k, norm2)
        for i in range(3):
            x[i][left], x[i][right] = 2*eta*phi[i]*xr, -2*eta*phi[i]*xi
            y[left][i], y[right][i] = eta*adj[i]*yr, eta*adj[i]*yi
    for i, j in product(range(3+q, n), repeat=2):
        operator[i][j] = F(decay, 8*q)-F(5*decay, 8)*(i == j)
    require(multiply(x, y) == matrix(), "XY vanishes exactly")
    xhy = multiply(x, multiply(operator, y))
    for i, j in product(range(n), repeat=2):
        value = eta**2*phi[i]*adj[j] if i < 3 and j < 3 else 0
        require(xhy[i][j] == value, "rank-one term in (E4)")
    d = multiply(shear(y, 1), shear(x, 1))
    inverse = multiply(shear(x, -1), shear(y, -1))
    require(multiply(d, inverse) == identity(), "inverse shears")
    transformed = multiply(d, multiply(operator, inverse))

    # Rational parameterization of u^2+(q/p)*root^2=1.
    t = F(1, 1024)
    u, root = (1-q*t*t/p)/(1+q*t*t/p), 2*t/(1+q*t*t/p)
    mu = root**2
    masses = [p, p-q*mu, p]+[mu/2]*(2*q)
    require(min(masses) > 0 and sum(masses) == 1 and p*u*u == masses[1],
            "weights for the split middle site")
    values = identity()
    for i in range(1, n):
        if i == 2:
            continue
        group = (i-3)//2
        values[i][1] = F(1)
        coefficient = 1/(p*u) if i == 1 else 1/(p*(1+u))
        for j in range(q):
            values[i][3+j] = F((-1)**((i-3) % 2), 1)/root if group == j else F(0)
            values[i][3+q+j] = int(group == j)/root-coefficient*root
    inverse_values = [[values[j][i]*masses[j]/(p if i < 3 else 1)
                       for j in range(n)] for i in range(n)]
    require(multiply(inverse_values, values) == identity(), "weighted basis")
    generator = multiply(values, multiply(transformed, inverse_values))
    require(all(sum(row) == 0 for row in generator), "row sums in the refinement")
    for j in range(n):
        require(sum(masses[i]*generator[i][j] for i in range(n)) == 0,
                "stationarity in the refinement")
    rates = [generator[i][j] for i, j in product(range(n), repeat=2) if i != j]
    require(min(rates) > 0, "each ordered edge present")
    require(p*generator[0][2] == p*generator[2][0] == eta*eta, "new endpoint flows")
    print(f"Path refinement: {n-2} middle sites, {n} states, {len(rates)} positive directed rates, "
          "endpoint flows 2^(-192), sampled coupling zero.")


def intermediate_colours():
    """Uniform three-colour chain, v0=1 and independent stopping rate 1."""
    d, p = 3, F(1, 3)
    for extra, expected in ((0, 0), (1, F(2, 5)), (3, F(2, 3)), (5, F(3, 4))):
        a1 = min(F(2*extra, 3), F(2))
        a2 = (extra-a1*F(3, 2))/2
        require(a2 >= 0, "nonnegative pure-return weight")
        c = [[F(0)]*d for _ in range(d)]
        for h in range(d):
            w = [F(int(j != h), d-1) for j in range(d)]
            for i, j in product(range(d), repeat=2):
                c[i][j] += a1*p*w[i]*w[j]
            c[h][h] += a2*p  # a different colour receives this pure return
        used = sum(map(sum, c))
        require(used+sum(c[i][i] for i in range(d)) == extra, "switch budget")
        require(used == min(F(2*extra, 3), F(1+extra, 2)), "bound in (B9)")
        require(all(0 <= c[i][j] <= p/2 for i, j in permutations(range(d), 2)),
                "flow available for each ordered pair")
        # Solve (I-G)r=1 exactly by the constant vector r=1/(1+used).
        r = 1/(1+used)
        for i in range(d):
            row = [F(-1) if i == j else F(1, 2) for j in range(d)]
            require(r-sum((x-y/p)*r for x, y in zip(row, c[i])) == 1,
                    "resolvent in (E10)")
        require(1-r == expected, "independent exponential duration")
        print(f"Uniform three colours: extra={extra}, visit rate={used}, "
              f"stopped TV limit={1-r}.")


def finer_clock():
    """One rational alias pair in G.2 and exact evaluations of (13)."""
    # k=4, superdiagonal 1/16, diagonal 14/16, 15i/16, -15i/16.
    # Apply the triangular matrix to its last coordinate, tracking real pairs.
    z, rho, step = F(14, 16), F(15, 16), F(1, 16)
    multiplier = (z*z+rho*rho)/(step*step)
    require(multiplier == 421, "top-right interpolation multiplier")
    xr, xi, yr, yi, zr, zi = F(0), F(0), F(0), F(0), F(1), F(0)
    for j in range(17):
        residual = z**j-rho**j-multiplier*xr
        if j % 4 == 0:
            require(residual == 0 and xi == 0, "sampled triangular entry")
        if j == 1:
            require(residual == -step, "one-step triangular entry")
        xr, xi, yr, yi, zr, zi = (z*xr+step*yr, z*xi+step*yi,
                                  -rho*yi+step*zr, rho*yr+step*zi,
                                  rho*zi, -rho*zr)
    print(f"Triangular interpolation: multiplier {multiplier}, one step {-step}, "
          "zero residual at powers 0,4,8,12,16.")
    # Equation (G5), square of the leaf contrast coefficient.
    contrasts = [2*g[0]-g[1]-g[2] for g in permutations((0, 1, 3))]
    q2 = F(sum(x*x for x in contrasts), 2*len(contrasts)*16)
    require(sum(contrasts) == 0 and q2 == F(7, 16), "leaf contrast normalization")

    def scale(u):
        # Since integer translation leaves the distance unchanged, compare
        # n*sqrt(2) with its two neighbours by squaring rational endpoints.
        for n in range(3, 2+isqrt(u.denominator//u.numerator)):
            sq = 2*n*n
            low = isqrt(sq)
            margin = u*n*n
            if (low+margin)**2 >= sq or max(0, low+1-margin)**2 <= sq:
                return n
        raise AssertionError("nearest integer bound for (13)")

    exponents = (F(2, 3), F(3, 2)/3)
    print(f"52 names: q^2={q2}, powers {exponents[0]}, {exponents[1]}, "
          f"log coefficients {exponents[0]/24}, {exponents[1]/24}.")
    print(f"With waits: coefficients of B_c log(1/h) are {exponents[0]/12}, "
          f"{exponents[1]/12} at full and hidden steps.")
    for k, expected in ((2**8, (29, 12)), (2**12, (169, 70)), (2**16, (985, 239))):
        h = F(1, k)
        ordinary, hidden = scale(2*h*h), scale(2*h*h+h/isqrt(k))
        require((ordinary, hidden) == expected, "least integers at the two tolerances")
        print(f"52 names, t=1, k={k}: N0={ordinary}, N1={hidden}.")


def letter_route():
    """A signed one-entry change with a rational sampled projection, H.8."""
    # The residues in H.1 may be represented by a rational companion block.
    # A=-1, x=1/4, theta=1/4, prescribed roots -4 +/- 2i.
    x, theta = F(1, 4), F(1, 4)
    q1, q0 = 8-theta, 20-theta
    b0, b1 = q1-2, q0-1-(q1-2)*q1
    link = F(1, 2)
    gen = ((-1-theta, link*b0, link*b1),
           (theta/link, 0, -q0),
           (0, 1, -q1))
    size = range(3)
    step = [[int(i == j)+x*gen[i][j] for j in size] for i in size]

    def multiply(a, b):
        return [[sum(a[i][l]*b[l][j] for l in size) for j in size] for i in size]

    row, col = (1, F(1, 2), -F(27, 8)), (1, F(27, 104), F(1, 26))
    for letter in ((0,), (1, 2)):
        require(sum(row[i]*col[i] for i in letter) == int(0 in letter),
                "compressed letter projection")
    for i in size:
        require(sum(step[i][j]*col[j] for j in size) == (1-x)*col[i],
                "right invariant line")
        require(sum(row[j]*step[j][i] for j in size) == (1-x)*row[i],
                "left invariant line")
    twice = multiply(step, step)
    sample = multiply(twice, twice)
    c = F(1, 2)**4
    for i, j in product(size, repeat=2):
        require(sample[i][j] == c*int(i == j)+col[i]*((1-x)**4-c)*row[j],
                "sampled word compression (H3)")
    require(step[0][0] == F(11, 16) and sample[0][0] == F(81, 256),
            "changed internal step and unchanged sample")
    print(f"Letter route: entry {1-x} to {step[0][0]}, "
          f"fourth power {sample[0][0]}, all 9 entries in (H3) exact.")

    # tau=1/4 makes both square roots in (H5) rational.
    root, offset = F(1, 2), F(3, 4)
    require(offset**2 == F(1, 2)+root**2/4, "three-copy coefficient")
    directions = [(root, 1, 1), (1, -root/2+offset, -root/2-offset),
                  (1, -root/2-offset, -root/2+offset)]
    for i, j in ((0, 1), (0, 2), (1, 2)):
        require(sum(a*b for a, b in zip(directions[i], directions[j])) == 0,
                "three-copy orthogonality (H5)")
    print(f"Three copies: time unit {root**2}, first-group multiplier {1/root}, "
          "all 3 mixed products zero.")


def inverse_moments():
    """Check (I9) over Q[zeta_8] by applying the triangular steps to columns."""
    # Tuples give coefficients of 1, z, z^2, z^3, reduced using z^4=-1.
    zero, one, root = (F(0),)*4, (F(1), F(0), F(0), F(0)), (0, 1, 0, 0)

    def scale(c, a):
        return tuple(c*x for x in a)

    def add(a, b):
        return tuple(x+y for x, y in zip(a, b))

    def sub(a, b):
        return tuple(x-y for x, y in zip(a, b))

    def mul(a, b):
        out = [F(0)]*4
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    out[(i+j) % 4] += x*y if i+j < 4 else -x*y
        return tuple(out)

    roots = [one]
    for _ in range(7):
        roots.append(mul(roots[-1], root))

    def inv(a):
        # Multiply by the other three embeddings. Their full product is rational.
        cofactor = one
        for j in (3, 5, 7):
            conj = zero
            for i, x in enumerate(a):
                conj = add(conj, scale(x, roots[i*j % 8]))
            cofactor = mul(cofactor, conj)
        norm = mul(a, cofactor)
        require(norm[0] != 0 and norm[1:] == zero[1:], "eighth-root norm")
        return scale(1/norm[0], cofactor)

    k, h, order, degree = 8, F(1, 8), 4, 5
    target = scale(F(1, 3), one)
    powers = (0, k, 2*k)
    total = {(i, j): zero for i in range(order+1) for j in powers}
    for rate in (1, 2, 3):
        radius = 1-h*rate
        nodes = [scale(radius, roots[a]) for a in range(order+1)]
        moment = [scale(h, inv(sub(one, y))) for y in nodes]
        for a, y in enumerate(nodes):
            weight = one
            for b, q in enumerate(moment):
                if a != b:
                    weight = mul(weight, mul(sub(target, q), inv(sub(moment[a], q))))
            if rate == 1:
                term = weight
                for i in range(order+1):
                    for j in powers:
                        total[i, j] = add(total[i, j], scale(radius**j, term))
                    term = mul(term, moment[a])
                continue

            old, link = radius+h, (rate-1)*h/2
            diag = [y]+[scale(old, roots[(a+b) % k]) for b in range(1, degree+1)]
            factor = weight
            for node in diag[1:]:
                factor = mul(factor, scale(1/link, sub(y, node)))

            def step(column):
                return [add(mul(node, entry), scale(link, nxt))
                        for node, entry, nxt in zip(diag, column, column[1:]+[zero])]

            inverse_diag = [inv(sub(one, node)) for node in diag]
            # P_a(Z)e_degree. Then solve (I-Z) next = h current for each moment.
            column = [zero]*degree+[one]
            for _ in range(order):
                column = [mul(inverse_diag[0], sub(left, right))
                          for left, right in zip(column, step(column))]
            for i in range(order+1):
                work = column
                for j in range(max(powers)+1):
                    if j in powers:
                        total[i, j] = add(total[i, j], mul(factor, work[0]))
                    if j < max(powers):
                        work = step(work)
                if i < order:
                    nxt = zero
                    for b in range(degree, -1, -1):
                        rhs = add(scale(h, column[b]), scale(link, nxt))
                        nxt = column[b] = mul(inverse_diag[b], rhs)

    for (i, j), value in total.items():
        require(value == scale(F(5, 8)**j * F(1, 3)**i, one),
                f"inverse moment {i}, power {j}")
    print(f"Inverse moments: k={k}, 5 orders, powers 0,8,16, "
          f"{len(total)} exact identities at radii 7/8,3/4,5/8.")


def sparse_angle():
    """J.6 at its first denominator, with rational bounds on the entire tail."""
    q = 4
    q_next = q * 2**(q*q)
    # q_3 exceeds q_2^4 and all later denominators at least double.
    low, high = F(1, q_next), F(1, q_next)+F(2, q_next**4)
    xlo, xhi = low/q, high/q
    steps = 10321
    require(steps**3*xhi**2 <= 1 < (steps+1)**3*xlo**2,
            "floor of x^(-2/3) over the tail interval")

    def distance_bounds(n):
        # Triangle inequality about a rational endpoint and symmetry about 1/2.
        value = n*(F(1, q)+low)
        part = value - floor(value)
        centre, radius = min(part, 1-part), n*(high-low)
        return centre-radius, centre+radius

    # N0 and N1 at h=1/steps, eta=h^2. Avoid rounding sqrt(steps).
    n0, n1 = None, None
    for n in range(3, 205):
        lower, upper = distance_bounds(n)
        if n0 is None:
            if upper*steps**2 <= 2*n*n:
                n0 = n
            else:
                require(lower*steps**2 > 2*n*n, "N0 separated endpoints")
        if n1 is None:
            ltest, utest = lower*steps**2-2*n*n, upper*steps**2-2*n*n
            if utest <= 0 or utest**2 <= n**4*steps:
                n1 = n
            else:
                require(ltest > 0 and ltest**2 > n**4*steps, "N1 separated endpoints")
    require((n0, n1) == (204, 4), "sparse-angle clock scales")

    # At x/q^4 the dependence on the same tail u cancels for multiples of q.
    first_small = None
    for n in range(3, q**5+1):
        if n % q:
            lower, _ = distance_bounds(n)
            require(lower > xhi*n*n/q**4, "nonmultiple fails the small tolerance")
        else:
            require(n*high < F(1, 2), "no wrap of an integer multiple")
            if n <= F(n*n, q**5):
                first_small = n
                break
    require(first_small == 1024, "first integer at x/q^4")
    print(f"Sparse angle: q={q}, next denominator {q_next}, k={steps}, "
          f"N0={n0}, N1={n1}, A(x/q^4)={first_small}.")
    print(f"At fourth-power state growth, coefficient of B_c log M = {F(1, 12)/4}.")


def silent_interval():
    """Enclose the sign change in (K22) for a prescribed duration of one."""
    speed, kappa, t = 32, F(1, 4), F(1, 1024)
    d = kappa*kappa/speed
    require(d == F(1, 512), "white contrast and black correction")

    def black(a):
        # The target and the split chain both put mass 1/4 at each black state.
        length = sum(x*x for x in a) or 1
        op = [{j: interval(1-(4+i)*int(i == j))
               - interval(a[i]*a[j])/(512*length) for j in range(3)}
              for i in range(3)]
        result, error = exponential_action(op, [[Q],[Q],[Q]], 0)
        return sum(row[0] for row in result), 3*error

    base, err = black((0, 0, 0))
    directions = [(1, 0, -1), (1, -2, 1)]
    directions += [(j, -2*j-1, j+1) for j in range(1, 7)]
    signs = []
    for a in directions:
        require(sum(a) == 0, "black contrast preserves the switch rate")
        value, radius = black(a)
        lo = (base-value-err-radius)*10**12//(4*Q)
        hi = -((-(base-value+err+radius)*10**12)//(4*Q))
        require(lo > 0 or hi < 0, "strict sign at duration one")
        signs.append(1 if lo > 0 else -1)
        print(f"Black direction {a}: no-switch deficit in [{lo},{hi}] times 10^(-12).")
    require(signs == [1, 1, 1, -1, -1, 1, 1, 1], "signs in the eight directions")
    # All p between 3/2 and 2 have a nonzero derivative on the short interval.
    require(F(1, 16)**2 < F(1, 16*14) and F(1, 16)-32*t >= F(1, 32),
            "uniform derivative and second-order remainder")
    gap = d*t**3/(6*32**2)
    require(gap == F(1, 6*2**49), "short black-interval discrepancy")
    print(f"Five states, kappa={kappa}, R={speed}. Matching duration 1 "
          f"at some p in (3/2,2) leaves a gap >= {gap} at {t}.")


def free_times():
    """The two freely spaced counts and a fourth-order statistic in L.6."""
    e, c = (1, 1, 1, 1), (1, 1, -1, -1)
    f, g = (1, -1, 1, -1), (1, -1, -1, 1)
    idx = range(4)

    def times(matrix, v):
        return [sum(row[j]*v[j] for j in idx) for row in matrix]

    def words(step, length):
        result = {}
        for word in product((1, -1), repeat=length):
            a = [F(c[i] == word[-1]) for i in idx]
            for sign in reversed(word[:-1]):
                a = [x if c[i] == sign else F(0) for i, x in enumerate(times(step, a))]
            result[word] = sum(a)/4
        require(min(result.values()) > 0 and sum(result.values()) == 1,
                "all word probabilities of the four-site model")
        return result

    triples, scores = [], []
    for theta, mix in ((0, 0), (1, 0), (0, 1)):
        gen = [[1-4*int(i == j)+F(c[i]*f[j]+f[i]*c[j]+theta*g[i]*g[j], 4)
                +F(mix*(f[i]*g[j]+g[i]*f[j]), 8) for j in idx] for i in idx]
        require(all(sum(row) == 0 for row in gen), "zero rate sums")
        require(all(gen[i][j] == gen[j][i] >= F(1, 4)
                    for i, j in product(idx, repeat=2) if i != j), "strictly positive edges")
        h1 = [e, c]
        for _ in range(3):
            h1.append(times(gen, h1[-1]))
        a2 = [[v[i] if c[i] == sign else 0 for i in idx]
              for sign, v in product((-1, 1), h1)]
        rh, ra = row_rank(h1), row_rank(a2)
        require((rh, ra) == (3+mix, 4), "delayed and letter-restricted word spans")
        print(f"Free times: theta={theta}, mixed term={mix}/2, ranks {rh},{ra}, "
              f"equilibrium count {4-int(rh == ra)}, linear path count 4.")
        if mix:
            continue
        step = [[F(1, 4)+F(5*(c[i]*c[j]+f[i]*f[j])+3*(c[i]*f[j]+f[i]*c[j]), 256)
                 +F(2**theta*g[i]*g[j], 64) for j in idx] for i in idx]
        require(all(min(row) > 0 and sum(row) == 1 for row in step),
                "transition at log 2")
        triples.append(words(step, 3))
        scores.append(sum(w[0]*w[3]*p for w, p in words(step, 4).items() if w[1:3] == (1, 1)))
    require(triples[0] == triples[1] and scores[1]-scores[0] == F(9, 262144),
            "three readings agree and four separate")
    print(f"At log 2: 8 triples agree, 16 quadruples per chain, "
          f"four-reading score difference {scores[1]-scores[0]}.")


def weighted_interval():
    """Estimate (M9) from the eight observed events with a constant centre."""
    c, f, g = (1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1)
    idx = range(4)
    signs = (1, -1)

    def condition(i, sign):
        # A lag of log 2 on the left or right, conditional on the hidden site.
        return F(64+sign*(5*c[i]+3*f[i]), 128)

    for i in idx:
        v = [(condition(i, p), 64*p-5*c[i]) for p in signs]
        require(sum(a for a, _ in v) == 1 and sum(a*b for a, b in v) == 3*f[i],
                "outside readings recover the letter contrast")

    def moments(theta):
        # Diagonal exits are retained, all transitions across colours are killed.
        op = [{j: interval(4-16*int(i == j)+c[i]*f[j]+f[i]*c[j]+theta*g[i]*g[j])/24
               for j in idx if c[i] == c[j]} for i in idx]
        identity = [[Q*int(i == j) for j in idx] for i in idx]
        m, err = exponential_action(op, identity, 0)
        silent = score_value = score_err = prob_err = largest = F(0)
        for p, colour, q in product(signs, repeat=3):
            y = 2*(1+F((64*p-5*colour)*(64*q-5*colour), 9))
            largest = max(largest, abs(y))
            probability = radius = F(0)
            for i, j in product(idx, repeat=2):
                if c[i] == c[j] == colour:
                    weight = condition(i, p)*condition(j, q)/(4*Q)
                    probability += weight*m[i][j]
                    radius += weight*err
            require(probability > radius, "positive constant-centre probability")
            silent += probability
            score_value += y*probability
            prob_err += radius
            score_err += abs(y)*radius
        require(largest == 1060 and 0 < silent < 1-prob_err, "range and survival")
        require(abs(score_value-F(sum(m[i][i] for i in idx), Q)) <= score_err+F(4*err, Q),
                "observed weighted sum and the trace")
        return [(silent, prob_err), (score_value, score_err)]

    low, high = moments(0), moments(1)
    for name, (x, ex), (y, ey), (lb, ub) in zip(
            ("unweighted", "weighted"), low, high, [(0, F(1, 10368)), (F(1, 24), 1)]):
        left = floor((y-x-ex-ey)*10**9)
        right = ceil((y-x+ex+ey)*10**9)
        require(right-left == 1 and lb < F(left, 10**9) < F(right, 10**9) < ub,
                "weighted interval comparison")
        print(f"Constant duration 1/6, {name} mean difference in "
              f"[{left}, {right}] times 10^(-9), maximal absolute score 1060.")


def heavy_tails():
    """Exact leaf ranks, clock masses and marked first-order cancellation in O."""
    for dim, marked in ((1, 0), (1, 1), (2, 1)):
        # m=1. Frequencies are (main exponent, t vector, marker exponent).
        origin = (0,)*dim
        units = [tuple(int(i == j) for i in range(dim)) for j in range(dim)]
        negative = [tuple(-x for x in u) for u in units]
        z, w, v = (1, origin, 0), (2, origin, 0), (2, origin, 1)
        h = [(2, u, 0) for u in units]
        base = [w]+h+([v] if marked else [])
        modes = [(2, k, q) for k in [origin]+units+negative
                 for q in range(-marked, marked+1)]
        columns = [None, z]+modes

        def row(values):
            require(set(values).issubset(columns), "Fourier frequency list")
            return [F(values.get(k, 0)) for k in columns]

        leaves = [row({None: 1, z: -1}), row({None: F(3, 2), z: -2, w: F(1, 2)})]
        caps = [2, 4]
        for mode in base[1:]:
            leaves.append(row({None: 1, mode: -1}))
            caps.append(2)
        for mode in modes:
            if mode in base:
                continue
            _, k, q = mode
            powers = [1-sum(k)-q, *k]+([q] if marked else [])
            size = sum(map(abs, powers))
            axes = [(x, *u, p) for x, u, p in base]
            require(tuple(sum(n*axis[i] for axis, n in zip(axes, powers))
                          for i in range(dim+2)) == (2, *k, q), "leaf product identity")
            terms = {None: size**2-1, mode: 1}
            terms.update({axis: -size*abs(n) for axis, n in zip(base, powers)})
            leaves.append(row(terms))
            caps.append(2*size**2)
        cap = 1+sum(caps)
        total = row({None: cap})
        leaves.append([x-sum(col) for x, col in zip(total, zip(*leaves))])
        require(all(r[0] > 0 for r in leaves) and
                [sum(col) for col in zip(*leaves)] == total, "constant sum and positive means")
        rank = row_rank(leaves)
        require(rank == len(columns), "all cosine columns recovered")
        dimension = 2*(4*(2*rank-1)+len(leaves))
        require(dimension == (82+108*dim if marked else 46+36*dim),
                "minimal target dimension after rotation")
        rho = [F(1, 5)]*4+[r[0]/(5*cap) for r in leaves]
        exits = [3, 2, 2, 2]+[1]*len(leaves)
        mass = [r*2*s/4**(i+1) for i, (r, s) in enumerate(zip(rho, exits))]
        waits = [r*s for r, s in zip(rho, exits)]
        require(sum(rho) == 1 and all(p*4**(i+1)/2 == waits[i] for i, p in enumerate(mass)),
                "waiting copy detailed balance")
        centre = mass[0]/(sum(mass)+sum(waits))
        require(4+F(2, 3)*(10 if marked else 5) < 16 and 0 < centre < 1,
                "decay separation and positive centre mass")

        if marked:
            # For m=1, c=3-2*sum(cos t_j)/dim. The first-order term in
            # the ratio of Y_{k,q} is proportional to c*exp(-i k.t)*c_hat(-k).
            coeff = {u: F(-1, dim) for u in units+negative}
            coeff[origin] = F(3)
            weights = {-1: F(1, 4), 0: F(1, 2), 1: F(1, 4)}
            for k in units+negative:
                residues = Counter()
                for q, weight in weights.items():
                    for u, value in coeff.items():
                        index = tuple(x-y for x, y in zip(u, k))
                        factor = (-1 if q else 1)*weight*value/coeff[origin]
                        residues[index] += factor*coeff[k]
                        residues[u] -= factor*coeff[origin]
                require(residues and not any(residues.values()), "cancelled redraw terms")
        print(f"Tail alpha={F(dim, 2)}, marker={marked}: cosine rank {rank}, "
              f"{len(leaves)} leaves, dimension {dimension}, {2*dimension-1} readings, "
              f"centre mass {centre}.")


def main():
    activity_certificate()
    grid_sharpness()
    fast_returns()
    fast_hidden_motion()
    exact_returns()
    fill_edges()
    intermediate_colours()
    rotation()
    sampled_labels()
    sampled_kernel()
    silent_interval()
    free_times()
    weighted_interval()
    heavy_tails()
    finer_clock()
    letter_route()
    inverse_moments()
    sparse_angle()
    two_budgets()
    score()
    independent_starts()


if __name__ == "__main__":
    main()
