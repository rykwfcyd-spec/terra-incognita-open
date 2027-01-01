"""Offline certificate for the pentagon. Python 3.8 or later, standard library only.

All determinant and probability claims use integer or rational bounds.
A numerical replay recovers the generator from color events. The resulting
rates, masses and inverse matrices are checked against the exact example
with rational bounds. No simulated samples are used.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial, prod  # math.prod was added in Python 3.8.
from operator import mul


def require(condition, msg):
    if not condition:
        raise AssertionError(msg)


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def multiply(x, y):
    columns = list(zip(*y))
    return [[sum(a*b for a, b in zip(row, column)) for column in columns]
            for row in x]


def generator(lambdas):
    m = len(lambdas)
    h = [[0]*(2*m) for _ in range(2*m)]
    for i, rate in enumerate(lambdas):
        for j in ((i-1) % m, (i+1) % m):
            h[i][j] = 1
        h[i][m+i] = 1
        h[m+i][i] = rate
    for i, row in enumerate(h):
        row[i] = -sum(row)
    return h


def pentagon():
    lam = [1, 2, 3, 4, 5]
    m = len(lam)
    h = generator(lam)
    weights = [F(1, m)]*m + [F(1, m*rate) for rate in lam]
    pi = [w/sum(weights) for w in weights]
    require(pi == [F(w, 437) for w in (60, 60, 60, 60, 60, 60, 30, 20, 15, 12)],
            "stationary masses")
    for i, row in enumerate(h):
        require(sum(row) == 0, "row sum")
        for j, x in enumerate(row):
            require(i == j or x >= 0, "negative rate")
            require(pi[i]*x == pi[j]*h[j][i], "detailed balance")
    require(sum(pi) == 1 and sum(pi[:m]) == F(300, 437), "normalization")
    print("Vertices", m, "states", len(h), "consecutive samples", 4*m-1)
    print("Exit to blue 1, private returns", *lam)
    print("Stationary masses in units of 1/437", *(x*437 for x in pi))
    print("Stationary red probability", sum(pi[:m]))
    return h, pi


def selectors(h):
    m = len(h)//2
    ab = [row[m:] for row in h[:m]]
    ba = [row[:m] for row in h[m:]]
    blue = [row[m:] for row in h[m:]]
    lam = [-blue[i][i] for i in range(m)]
    require(ba == [[-x for x in row] for row in blue], "return edges")
    require(ab == identity(m), "private departures")
    diagonal = [[lam[i]*int(i == j) for j in range(m)] for i in range(m)]
    require(ba == diagonal and min(lam) > 0, "full-rank return diagonal")
    print("Cross-color generator ranks", m, m)
    scores = []
    for i, u in enumerate(lam):
        # 4u F_BA F_AB (uI - H_BB)^(-2), with common d=1.
        resolvent = [[F(int(j == k), (u+v)**2) for k in range(m)]
                      for j, v in enumerate(lam)]
        op = multiply(multiply(ba, ab), resolvent)
        for j, row in enumerate(op):
            require(all(x == 0 or j == k for k, x in enumerate(row)), "off diagonal")
            value = 4*u*row[j]
            require(value == 1 - F(u-lam[j], u+lam[j])**2, "selector identity")
            require(0 < value <= 1 and (value == 1) == (i == j), "unique maximum")
            if i != j:
                scores.append(value)
    require(max(scores) == F(80, 81), "largest off-target multiplier")
    print("Selectors", m, "off-target entries", len(scores), "largest", max(scores))


def cone_factorization(h, pi):
    """Kuang's shifted block decomposition, in unnormalized coordinate rays."""
    n, m = len(h), len(h)//2
    shift = max(-row[i] for i, row in enumerate(h))
    shifted = [[x+shift*int(i == j) for j, x in enumerate(row)]
               for i, row in enumerate(h)]
    coef = [[x/p for x, p in zip(row, pi)] for row in shifted]
    require(all(min(row) >= 0 for row in coef), "negative cone coefficient")
    require(coef == [list(row) for row in zip(*coef)], "asymmetric coefficients")
    # The rays have squared lengths pi[i], are mutually orthogonal,
    # and the color vector is their sum. Record the rays actually used.
    sizes = []
    for states in (range(m), range(m, n)):
        used = [i for i in states if any(coef[i])]
        require(all(pi[i] > 0 for i in used), "zero ray")
        sizes.append(len(used))
    require(shift == 5 and sizes == [m, m], "shift or ray count")
    print("Generator shift", shift, "orthogonal rays per color", *sizes)


def common_rate():
    h = generator([1]*5)
    colors = [[int(i < 5), int(i >= 5)] for i in range(10)]
    require(multiply(h, colors) == multiply(colors, [[-1, 1], [1, -1]]),
            "common rate two-state reduction")
    print("Common return rate 1 gives the two-state generator with both rates 1")


def blue_spells(h, pi):
    """Compare the pentagon with frozen vertices at entrances to blue."""
    m = len(h)//2
    # I - Q is the negative of the red block at entry rate one.
    killed = [[-x for x in row[:m]] for row in h[:m]]
    first = [5, 2, 1, 1, 2]
    kernel = [[F(first[(j-i) % m], 11) for j in range(m)] for i in range(m)]
    require(multiply(killed, kernel) == identity(m), "red resolvent")
    require(all(min(row) >= 0 and sum(row) == 1 for row in kernel),
            "blue entry kernel")
    lam = [h[m+i][i] for i in range(m)]
    # The red survival law is exp(-t) since (-H_AA)1=1. At d=1 the
    # blue-red coefficient column equals that of the blue marginal.
    require(all(sum(row) == 1 for row in killed), "common red exit")
    column = [[F(v, m)] for v in lam]
    coeff = [[lam[i]*kernel[i][j]*lam[j]/m for j in range(m)] for i in range(m)]
    require(multiply(coeff, [[F(1, v)] for v in lam]) == column
            and all(v[0] > 0 for v in column), "blue-red coefficients")
    # K = diag(lambda) diag(p) R diag(lambda). Check its explicit inverse.
    inverse = [[F(m*killed[i][j], lam[i]*lam[j]) for j in range(m)] for i in range(m)]
    require(multiply(coeff, inverse) == identity(m), "two blue durations lose rank")
    print("Coefficient ranks, blue and next red 1, two successive blue visits", m)
    probe = [F(v, v+1) for v in lam]

    def paired(k):
        return sum(probe[i]*k[i][j]*probe[j]
                   for i in range(m) for j in range(m))/m

    moving, frozen = paired(kernel), paired(identity(m))
    require(0 < moving < frozen < 1, "two blue spells must distinguish the walk")
    require((moving, frozen) == (F(20161, 39600), F(9329, 18000)), "two-spell values")
    require(frozen-moving == F(907, 99000), "two-spell difference")
    print("Next blue entry from room 1", *kernel[0])
    print("Mean exp(-S-U) on the pentagon", moving, "at frozen vertices", frozen)
    print("Difference", frozen-moving)

    # Collapse the red states into one that chooses a fresh room on exit.
    # Entry to blue has rate one, so each component has rate 1/m.
    fresh = [F(1, m)]*m
    red = sum(pi[:m])
    require(sum(fresh) == 1 and all(red*fresh[i] == pi[m+i]*lam[i] for i in range(m)),
            "single red equilibrium")
    renewal = paired([fresh]*m)
    require(renewal == (sum(probe)/m)**2 == F(5041, 10000) < moving, "fresh room probe")
    print("Fresh room at each switch to blue, states", m+1, "mean exp(-S-U)", renewal)


def same_law(first, second):
    """Decide equality of two color laws at all times, exactly.

    Each argument is (generator, colors, stationary masses). The span of the
    joint future predictions is found by applying the masks and generators.
    """
    models = [first, second]
    colors = first[1]+second[1]
    signed = list(first[2])+[-x for x in second[2]]
    cut = len(first[1])

    def advance(v):
        parts = (v[:cut], v[cut:])
        return [sum(map(mul, row, part)) for (q, _, _), part in zip(models, parts)
                for row in q]

    basis = {}
    todo = [[F(1)]*len(colors)]
    while todo:
        v = todo.pop()
        if sum(map(mul, signed, v)):
            return False
        rest = v
        for pivot, b in basis.items():
            if rest[pivot]:
                rest = [x-rest[pivot]*y for x, y in zip(rest, b)]
        pivot = next((i for i, x in enumerate(rest) if x), None)
        if pivot is None:
            continue
        basis[pivot] = [x/rest[pivot] for x in rest]
        for c in "AB":
            masked = [x if d == c else F(0) for x, d in zip(v, colors)]
            todo += [masked, advance(masked)]
    return True


def linked_reversal(h, pi, lift, reverse, masses):
    """Join the unequal split to its reversal at one unsplit state."""
    n = len(masses)
    colors = "A"*5+"B"*5+"A"
    weights = [w/2 for w in masses]*2

    def linked(at):
        q = [row+[0]*n for row in lift]+[[0]*n+row for row in reverse]
        for i, j in ((at, n+at), (n+at, at)):
            q[i][j] += 1
            q[i][i] -= 1
        return q

    q = linked(5)
    require(all(weights[i]*q[i][j] == weights[j]*q[(j+n) % (2*n)][(i+n) % (2*n)]
                for i in range(2*n) for j in range(2*n)), "exchange reversal")
    reached = {0}
    for _ in range(2*n):
        reached |= {j for i in reached for j in range(2*n) if q[i][j] > 0}
    require(len(reached) == 2*n, "linked chain is irreducible")
    target = (h, colors[:-1], pi)
    require(same_law((q, colors*2, weights), target), "linked color law")
    # A link at a split state joins two different predictions.
    require(not same_law((linked(0), colors*2, weights), target), "link at a copy")
    print("Linked split and reversal", 2*n, "states, same color law at all times")


def reverse_split(h, pi, words, decoder):
    """Compare two 11-state chains with the same masses and color laws."""
    n = len(h)
    m = n//2
    # Split red vertex 1 (index 0) into copies at indices 0 and n.
    image = list(range(n)) + [0]
    projection = [identity(n)[i] for i in image]
    masses = [pi[0]/2] + pi[1:] + [pi[0]/2]
    require(multiply([masses], projection) == [pi], "projected masses")

    def split(from_blue, from_neighbor):
        matrix = [h[i]+[0] for i in image]
        matrix[-1][0], matrix[-1][-1] = 0, h[0][0]
        for j, fraction in ((m, from_blue), (1, from_neighbor), (4, F(1, 2))):
            matrix[j][0] = h[j][0]*fraction
            matrix[j][-1] = h[j][0]*(1-fraction)
        return matrix

    def reversed_rates(matrix):
        return [[matrix[j][i]*masses[j]/masses[i] for j in range(n+1)]
                for i in range(n+1)]

    equal = split(F(1, 2), F(1, 2))
    lift = split(F(3, 4), F(1, 4))
    change = [masses[j]*(lift[j][0]-equal[j][0]) for j in (m, 1, 4)]
    require(change == [F(15, 437), F(-15, 437), 0], "inflow redistribution")
    print("Change in stationary flow to the first copy", *change)
    reverse = reversed_rates(lift)
    for matrix in (equal, lift, reverse):
        for i, row in enumerate(matrix):
            require(sum(row) == 0 and all(i == j or x >= 0 for j, x in enumerate(row)),
                    "split generator")
        require(multiply([masses], matrix) == [[0]*(n+1)], "split stationarity")
    for matrix in (equal, lift):
        require(multiply(matrix, projection) == multiply(projection, h),
                "forward projection")
    require(equal == reversed_rates(equal), "equal split must be reversible")
    require(lift != reverse, "unequal split must be nonreversible")
    # Conditional averaging given the merged vertex. It intertwines in
    # the direction opposite to the pullback of a Markov factor.
    average = [[int(i == k)*w/pi[i] for k, w in zip(image, masses)] for i in range(n)]
    require(multiply(average, projection) == identity(n), "averaging the copies")
    require(multiply(average, reverse) == multiply(h, average), "reversed average")
    # Larget (8). With equal copy masses, P is also a Euclidean projector.
    p = multiply(projection, average)
    require(p == [list(row) for row in zip(*p)] and multiply(p, p) == p, "effective projection")
    require(multiply([masses], multiply(p, projection)) == [pi]
            and all(sum(row) == 1 for row in p), "effective masses and constants")
    goal = multiply(projection, h)
    for matrix, gap in ((equal, 0), (reverse, F(1, 2))):
        compressed = multiply(multiply(p, matrix), p)
        require(multiply(compressed, projection) == goal, "effective generator")
        merged = multiply(matrix, projection)
        residual = [sum(r[m:])-sum(s[m:]) for r, s in zip(merged, goal)]
        require(residual == [gap]+[0]*(n-1)+[-gap], "unprojected residual at blue")
        print("Projected generator agrees, unprojected blue residual at red copies",
              residual[0], residual[-1])
    require(all(sum(h[i][m:]) == 1 for i in range(m)), "target blue-entry rates")
    for matrix, expected, label in (
        (equal, [1, 1], "Equilibrium"),
        (reverse, [F(3, 2), F(1, 2)], "Reversed unequal"),
    ):
        rates = [sum(matrix[i][m:n]) for i in (0, n)]
        require(rates == expected, "split blue-entry rates")
        print(label, "split chain", len(matrix), "states, red copies enter blue at", *rates)
    linked_reversal(h, pi, lift, reverse, masses)

    eq_lo, eq_hi, den = exp_bounds(equal, 5, 125)
    colors = "A"*m + "B"*m + "A"
    check_parts(words, decoder, colors, eq_lo, eq_hi, den, "Equilibrium split", projection)

    # Test the conditional law at the actual spacing as well as at t=0.
    # In the split model the new red copy has index n, outside [m,n).
    _, target_hi, den = exp_bounds(h, 5, 125)
    reverse_lo, reverse_hi, reverse_den = exp_bounds(reverse, 5, 125)
    upper = max(sum(row[m:n]) for row in target_hi[:m])
    lower = sum(reverse_lo[0][m:n])
    require(20*upper < 7*den, "probability of blue from a red vertex")
    require(5*lower > 2*reverse_den, "probability of blue from reversed copy x")
    require(10*sum(reverse_hi[n][m:n]) < 3*reverse_den, "probability from reversed copy y")
    print("Blue one step later, every red vertex < 7/20, reversed copies x > 2/5 and y < 3/10")

    # Both sides have the same denominator reverse_den**2. In the reversed
    # model the past at a red state cannot be replaced by a second future.
    observed = conditional("BAB", reverse_hi, colors)
    future = conditional("AB", reverse_lo, colors)
    require(sum(w*x for w, x in zip(masses, observed))
            < sum(w*x*x for w, x in zip(masses, future)), "reversal example lost its gap")
    print("Reversed split, blue-red-blue probability < mean square of the AB prediction")


def exp_bounds(h, rate, order):
    """Enclose exp(h) entrywise between two rational matrices divided by den.

    h+rate*I is nonnegative with row sum at most rate. Bound each
    omitted entry and the normalizing exponential by a geometric tail.
    """
    n = len(h)
    eye = identity(n)
    b = [[h[i][j]+rate*eye[i][j] for j in range(n)] for i in range(n)]
    require(all(min(row) >= 0 and sum(row) <= rate for row in b), "tail hypothesis")
    require(order + 2 > rate, "tail ratio")
    # Horner evaluation of order! times the exponential partial sum.
    s = eye
    for k in range(order, 0, -1):
        s = multiply(b, s)
        coeff = factorial(order)//factorial(k-1)
        s = [[s[i][j]+coeff*eye[i][j] for j in range(n)] for i in range(n)]
    f = sum(rate**k * (factorial(order)//factorial(k)) for k in range(order+1))
    tail = F(rate**(order+1)*(order+2), (order+1)*(order+2-rate))
    # Common denominator for S/(f+tail) and (S+tail)/f.
    a, bden = tail.numerator, tail.denominator
    den = bden*f*(bden*f+a)
    lo = [[x*bden*bden*f for x in row] for row in s]
    hi = [[(x*bden+a)*(bden*f+a) for x in row] for row in s]
    require(all(0 <= left <= right for lr, hr in zip(lo, hi)
                for left, right in zip(lr, hr)), "invalid transition bounds")
    return lo, hi, den


def discrete_rotation(h, pi, lo, hi, den, words, decoder):
    """A reversible discrete chain with the same colors and no factor."""
    m, n = len(h)//2, len(h)
    u = [[10101*x for x in row] for row in identity(n)]
    for i in range(3):
        u[i][:3] = [(10100, -100, 101)[(j-i) % 3] for j in range(3)]
    scale = 10101
    ut = list(zip(*u))
    require(multiply(u, ut) == [[x*scale**2 for x in r] for r in identity(n)],
            "lost orthogonality")
    require(all(sum(row) == scale for row in u), "constant vector")
    require(multiply([pi], u) == [[scale*p for p in pi]], "rotated masses")
    require(all(not x or (pi[i] == pi[j] and (i < m) == (j < m))
                for i, row in enumerate(u) for j, x in enumerate(row)),
            "mixing across colors or masses")
    # T' = U T U^T. Negative coefficients exchange lower and upper bounds.
    def endpoint(left, right, upper):
        positive, negative = (hi, lo) if upper else (lo, hi)
        return sum(c*(positive[k][l] if c >= 0 else negative[k][l])
                   for k, a in enumerate(left) for l, b in enumerate(right)
                   for c in (a*b,))

    lower, upper = ([[endpoint(x, y, flag) for y in u] for x in u]
                    for flag in (False, True))
    minimum = min(map(min, lower))
    require(1000*minimum > den*scale**2, "nonpositive rotated transition")
    log_numerator = multiply(multiply(u, h), ut)
    require(u[0][1] < 0 and F(log_numerator[0][m+1], scale**2) == F(-100, 10101),
            "negative entry in the reversible logarithm")
    print("Discrete chain, all", n*n, "one-step probabilities > 1/1000")
    print("Entry from red 1 to blue 2 in the reversible logarithm",
          F(log_numerator[0][m+1], scale**2))
    # Six successive positive square roots give U exp(H/64) U^T.
    # The blue column is unchanged on the right. Bound the 1-to-2' entry.
    t = F(1, 64)
    early = [[x*t for x in row] for row in h]
    sub_lo, sub_hi, sub_den = exp_bounds(early, 5, 125)
    value = sum(x*(sub_hi if x >= 0 else sub_lo)[i][m+1]
                for i, x in enumerate(u[0]))
    top = F(value, scale*sub_den)
    path_bound = ((u[0][0]+u[0][2])*t*t/2+u[0][1]*t*(1-3*t))/scale
    require(top < path_bound < -F(1, 50000), "negative entry after halving")
    print("After 6 halvings, time", t, "entry from red 1 to blue 2 < -1/50000")

    expected = [[F(x, scale) for x in row] for row in u]
    check_parts(words, decoder, "A"*m+"B"*m, lower, upper, den*scale**2,
                "Signed rotation", expected)


def conditional(word, matrix, colors=None):
    """Word predictions, with any common step denominator left implicit."""
    if colors is None:
        colors = "A"*(len(matrix)//2) + "B"*(len(matrix)//2)
    require(len(colors) == len(matrix), "one color per state")
    v = [int(c == word[-1]) for c in colors]
    for letter in reversed(word[:-1]):
        v = [sum(x*y for x, y in zip(row, v)) if c == letter else 0
             for c, row in zip(colors, matrix)]
    return v


def determinant_bounds(low, high, scale):
    """Signed expansion for a square matrix of nonnegative entries."""
    n = len(low)
    require(len(high) == n and all(len(row) == n for row in low+high), "det shape")
    lower = upper = 0
    for cols in permutations(range(n)):
        odd = sum(x > y for j, x in enumerate(cols) for y in cols[j+1:]) % 2
        l = prod(low[i][j] for i, j in enumerate(cols))
        u = prod(high[i][j] for i, j in enumerate(cols))
        if odd:
            lower -= u
            upper -= l
        else:
            lower += l
            upper += u
    require(upper < 0 or lower > 0, "determinant interval contains zero")
    return F(lower, scale), F(upper, scale)


def block_bounds(words, rows, lo, hi, den):
    def block(t):
        return [[v[i] for i in rows] for v in (conditional(w, t) for w in words)]
    # Each row of this transpose has denominator den**(len(word)-1).
    scale = den**sum(len(w)-1 for w in words)
    return determinant_bounds(block(lo), block(hi), scale)


def shorter_window(lo, hi, den):
    """Test whether 19 readings are necessary at spacing one."""
    m, steps = len(lo)//2, 3
    size = 2*steps+3
    for i, color in enumerate("AB"):
        words = [color+"".join(tail) for tail in product("AB", repeat=steps)]
        require(len(words) == 8 and len(set(words)) == 8, "four-letter list")

        def row_gram(t):
            columns = [conditional(w, t)[m*i:m*(i+1)] for w in words]
            return multiply(list(zip(*columns)), columns)

        a, b = determinant_bounds(row_gram(lo), row_gram(hi), den**(2*steps*m))
        left, right, power = ((2, 3, 17), (1, 2, 14))[i]
        require(left < a*10**power <= b*10**power < right, "four-letter Gram bound")
        print(color, len(words), "four-letter words, row Gram determinant times",
              f"10^{power} lies between", left, "and", right)
    require(size == 9 and size < 4*m-1, "shorter-window substitution")
    print("All 16 four-letter words span at spacing 1, sufficient samples", size)


def reflected_words(words, weights, transition, scale, gap):
    """Gram calculation at one endpoint, with one denominator for all words."""
    radius = max(map(len, words))
    columns = []
    for w in words:
        values = conditional(w, transition)
        columns.append([x*scale**(radius-len(w)) for x in values])
    shifted = list(zip(*columns))
    for _ in range(gap):
        shifted = multiply(transition, shifted)
    weighted = [[x*w for x, w in zip(row, weights)] for row in columns]
    gram = multiply(weighted, shifted)
    return [[x*scale**(2-gap) for x in row] for row in gram]


def event(u, v, gap, radius):
    """The left word reads backwards from index radius-1. None = impossible."""
    pattern = ["?"]*(2*radius+1)
    for k, c in enumerate(u):
        pattern[radius-1-k] = c
    for k, c in enumerate(v):
        i = radius-1+gap+k
        if pattern[i] not in ("?", c):
            return None
        pattern[i] = c
    return pattern


def signed_step(h, scale):
    """Bound exp(h) from signed powers of h for the forward probabilities."""
    n, order = len(h), 200
    norm = max(sum(map(abs, row)) for row in h)
    require(norm == 10, "pentagon row norm")
    power = partial = identity(n)
    for k in range(1, order+1):
        power = multiply(power, h)
        # k! times the first k+1 terms, with their original signs.
        partial = [[k*x+y for x, y in zip(row, add)]
                   for row, add in zip(partial, power)]
    # ||exp(th)||_infty = 1 for t >= 0. Use the integral remainder.
    tail = norm**(order+1)
    den = factorial(order+1)
    require(tail*scale < den, "Taylor remainder exceeds the rounding step")
    lo = [[((order+1)*x-tail)*scale//den for x in row] for row in partial]
    hi = [[-(-((order+1)*x+tail)*scale//den) for x in row] for row in partial]
    require(all(min(row) > 0 for row in lo), "signed Taylor lower bounds")
    print("Chronological probabilities use signed powers through term", order)
    return lo, hi


def diagonalize(a):
    """Jacobi rotations for a real symmetric matrix in decimal arithmetic."""
    n = len(a)
    x = [[(a[i][j]+a[j][i])/2 for j in range(n)] for i in range(n)]
    v = [[Decimal(i == j) for j in range(n)] for i in range(n)]
    pairs = [(i, j) for i in range(n) for j in range(i+1, n)]
    while True:
        p, q = max(pairs, key=lambda ij: abs(x[ij[0]][ij[1]]))
        off = x[p][q]
        if abs(off) < Decimal("1e-100"):
            break
        tau = (x[q][q]-x[p][p])/(2*off)
        t = (1 if tau >= 0 else -1)/(abs(tau)+(1+tau*tau).sqrt())
        c = 1/(1+t*t).sqrt()
        s = c*t
        x[p][p] -= t*off
        x[q][q] += t*off
        x[p][q] = x[q][p] = Decimal(0)
        for k in range(n):
            if k != p and k != q:
                u, w = x[k][p], x[k][q]
                x[p][k] = x[k][p] = c*u-s*w
                x[q][k] = x[k][q] = s*u+c*w
            u, w = v[k][p], v[k][q]
            v[k][p], v[k][q] = c*u-s*w, s*u+c*w
    indices = sorted(range(n), key=lambda i: x[i][i])
    return [x[i][i] for i in indices], [[row[i] for i in indices] for row in v]


def spectral(a, function):
    values, vectors = diagonalize(a)
    require(min(values) > 0, "positive spectrum for numerical replay")
    factors = [function(x) for x in values]
    scaled = [[x*f for x, f in zip(row, factors)] for row in vectors]
    return multiply(scaled, list(zip(*vectors)))


def reconstruct(matrices, means):
    """Numerical readout at spacing one, given only color probabilities.

    The basis words starting in red come first. There are as many blue
    words as red ones. No hidden rates or masses enter this calculation.
    """
    m0, m1, m2 = matrices
    m = len(means)//2

    def dot(x, y):
        return sum(a*b for a, b in zip(x, y))

    def whiten(x):
        return multiply(multiply(r, x), r)

    r = spectral(m0, lambda x: 1/x.sqrt())
    z = [dot(row, means) for row in r]
    t = whiten(m1)
    defect = max(abs(x-y) for row, other in zip(whiten(m2), multiply(t, t))
                 for x, y in zip(row, other))
    a = spectral(t, lambda x: x.ln())
    ab = [row[m:] for row in a[:m]]
    d = dot(z[:m], [dot(row, z[m:]) for row in ab])/dot(z[:m], z[:m])
    rates, basis = diagonalize([[-x for x in row[m:]] for row in a[m:]])
    blue = []
    for v in zip(*basis):
        weight = dot(v, z[m:])
        blue.append([x*weight for x in v])
    red = [[dot(row, v)/d for row in ab] for v in blue]
    columns = [v+[0]*m for v in red] + [[0]*m+v for v in blue]
    mass = [dot(v, z) for v in columns]
    flow = multiply(multiply(columns, a), list(zip(*columns)))
    generator = [[x/w for x in row] for row, w in zip(flow, mass)]
    decoder = multiply(r, list(zip(*columns)))
    return defect, d, rates, mass, generator, decoder


def check_parts(words, decoder, colors, lo, hi, den, label, expected=None):
    """Bound the row-sum error of the actual finite-decimal readout."""
    n = len(words)
    x = [[F(y) for y in row] for row in decoder]
    target = identity(n) if expected is None else expected
    require(den > 0 and all(0 <= a <= b for l, u in zip(lo, hi)
                            for a, b in zip(l, u)), "step enclosure")
    require(len(lo) == len(hi) == len(target) == len(colors)
            and len(x) == n and all(len(row) == n for row in target+x),
            "readout shapes")

    def predictions(step):
        columns = []
        for w in words:
            scale = den**(len(w)-1)
            columns.append([F(y, scale) for y in conditional(w, step, colors)])
        return list(zip(*columns))

    error = 0
    for left, right, row in zip(predictions(lo), predictions(hi), target):
        require(all(0 <= a <= b for a, b in zip(left, right)), "prediction enclosure")
        total = 0
        for col, value in zip(zip(*x), row):
            low = sum(t*(a if t >= 0 else b) for a, b, t in zip(left, right, col))
            high = sum(t*(b if t >= 0 else a) for a, b, t in zip(left, right, col))
            total += max(abs(low-value), abs(high-value))
        error = max(error, total)
    require(error*10**70 < 1, "conditional readout")
    print(label, "readout", len(target), "by", n, "max row-sum error < 10^(-70)")
    if expected is None:
        # GX is close to I. Bound X - G^(-1) by the geometric series.
        norm = max(sum(map(abs, row)) for row in x)
        distance = norm*error/(1-error)
        require(distance*10**60 < 1 and n*distance*10**59 < 1, "inverse error")
        print(label, "inverse row-sum error < 10^(-60), prediction row error < 10^(-59)")


def frozen_events(words):
    """Alternative inputs from five disconnected vertex-room pairs."""
    pairs = [(v, (1-(-(1+v)).exp())/(1+v)) for v in map(Decimal, range(1, 6))]

    def probability(text):
        total = Decimal(0)
        for rate, switch in pairs:
            red = Decimal(60)/437
            blue = red/rate
            for j, letter in enumerate(text):
                if j:
                    net = (red-rate*blue)*switch
                    red, blue = red-net, blue+net
                if letter == "A":
                    blue = 0
                if letter == "B":
                    red = 0
            total += red+blue
        return total

    def joined(left, right, gap):
        if gap == 0:
            if left[0] != right[0]:
                return Decimal(0)
            return probability(left[::-1]+right[1:])
        return probability(left[::-1]+"?"*(gap-1)+right)

    events = [[[joined(u, v, g) for v in words] for u in words] for g in (0, 1, 2)]
    return events, [probability(w) for w in words]


def next_nine(lo, den, unit):
    """Lower bounds, in units of 1/unit, for the next nine colors from each state."""
    n = len(lo)
    step = [[int(x*unit//den) for x in row] for row in lo]
    halves = {"": [unit]*n}
    for _ in range(9):
        next_words = {}
        for c, block in zip("AB", (slice(0, n//2), slice(n//2, n))):
            for word, v in halves.items():
                next_words[c+word] = [
                    sum(x*y for x, y in zip(row[block], v[block]))//unit for row in step
                ]
        halves = next_words
    return halves


def complete_records(words, weights, lo, den, long, short):
    """Sum all 19-letter records through the state at the middle sample."""
    unit = 1 << 440
    halves = next_nine(lo, den, unit)
    require(len(halves) == 512 and min(map(min, halves.values())) > 0, "positive halves")

    def matches(text):
        return [(g, j) for g in range(3) for j, w in enumerate(words)
                if text.startswith(w, g)]

    totals = [[[0]*10 for _ in words] for _ in range(3)]
    singles = [0]*10
    prefixes = {v: 0 for v in halves}
    count = 0
    for c, block in zip("AB", (slice(0, 5), slice(5, 10))):
        # The row starts at time 8, one step to the left of the center.
        for first in "AB":
            hits = [(v[block], matches(first+c+word)) for word, v in halves.items()]
            for past, x in halves.items():
                if past[0] != first:
                    continue
                rows = [i for i, w in enumerate(words) if past.startswith(w)]
                left = [a*b for a, b in zip(x[block], weights[block])]
                mass = 0
                for future, columns in hits:
                    value = sum(a*b for a, b in zip(left, future))
                    mass += value
                    count += 1
                    for g, j in columns:
                        if g == 0:
                            singles[j] += value
                        for i in rows:
                            totals[g][i][j] += value
                prefixes[past[::-1]] += mass
    base = 437*unit**2
    deficit = base - sum(prefixes.values())
    require(count == 2**19 and 0 <= deficit*10**124 < base, "record enclosure")
    print("Records enumerated", count, "total missing mass < 10^(-124)")
    # The longest row starting in red and the longest all-blue column.
    u, v = "A"+"B"*8, "B"*9
    i, j = words.index(u), words.index(v)
    terms = [a*w*b for a, w, b in zip(halves[u], weights, halves[v])]
    require(totals[0][i][j] == 0 and totals[2][i][j] == sum(terms),
            "two completions of the example entry")
    print("Row", u, "column", v, "gap at time 9 gives", u[::-1]+"A"+v, "or", u[::-1]+"B"+v)
    matrices, means, scale = long
    law, nine_den = short

    def verify(value, pair, denominator):
        a, b = pair
        if not b:
            require(value == a == 0, "incompatible records")
        else:
            require(0 < value and a*base <= value*denominator
                    and (value+deficit)*denominator <= b*base,
                    "record sum outside marginal bounds")

    for key, value in prefixes.items():
        verify(value, law[key], nine_den)
    for i, value in enumerate(singles):
        verify(value, means[i], scale)
    for g, matrix in enumerate(totals):
        for i, row in enumerate(matrix):
            for j, value in enumerate(row):
                verify(value, matrices[g][i][j], scale)
    print("Enclosed by chronological bounds, 300 pairs, 10 means and 512 prefixes")


def smaller_equilibrium(weights, lo, den):
    """Compare all 19-letter laws of the pentagon and a six-state equilibrium chain."""
    # Masses and stationary flows are integers over 437, reds first.
    mass = [78, 167, 55, 55, 41, 41]
    flows = {(0, 1): 67, (1, 2): 41, (0, 3): 52, (1, 4): 153, (2, 5): 61, (0, 5): 22}
    require(sum(mass) == 437 and sum(mass[:3]) == sum(weights[:5]) == 300, "red masses")
    q = [[F(0)]*6 for _ in range(6)]
    for (i, j), flow in flows.items():
        q[i][j], q[j][i] = F(flow, mass[i]), F(flow, mass[j])
    for i, row in enumerate(q):
        row[i] = -sum(row)
    require(all(mass[i]*q[i][j] == mass[j]*q[j][i] for i in range(6) for j in range(6)),
            "six-state detailed balance")
    small_lo, _, small_den = exp_bounds(q, 5, 60)
    unit = 1 << 160
    chains = [(weights, next_nine(lo, den, unit)), (mass, next_nine(small_lo, small_den, unit))]

    base = 437*unit
    nine = [{w: sum(a*b for a, b in zip(p, v)) for w, v in halves.items()}
            for p, halves in chains]
    missing = sum(base-sum(law.values()) for law in nine)
    gap = sum(abs(x-nine[1][w]) for w, x in nine[0].items())
    short = [F(gap-missing, 2*base), F(gap+missing, 2*base)]

    # Split at the middle reading, as in complete_records.
    base *= unit
    totals, gap, low, high, largest = [0, 0], 0, 0, 0, 0
    names = list(chains[0][1])
    for color in (0, 1):
        sides = []
        for p, halves in chains:
            k = len(p)//2
            block = slice(color*k, (color+1)*k)
            right = [halves[w][block] for w in names]
            sides.append(([[a*b for a, b in zip(p[block], v)] for v in right], right))
        (left, right), (small_left, small_right) = sides
        for u, v in zip(left, small_left):
            for y, z in zip(right, small_right):
                a = sum(map(mul, u, y))
                b = sum(map(mul, v, z))
                totals[0] += a
                totals[1] += b
                d = abs(a-b)
                gap += d
                largest = max(largest, d)
                # 2(a+b) >= (sqrt(a)+sqrt(b))^2 >= a+b+2min(a,b)
                low += d*d//(2*(a+b))
                high += d*d//(a+b+2*min(a, b))+1
    missing = [base-x for x in totals]
    require(all(0 <= x*10**30 < base for x in missing), "comparison enclosure")
    wide = [F(gap-sum(missing), 2*base), F(gap+sum(missing), 2*base)]
    require(wide[1] < F(281, 10**6) and F(largest+max(missing), base) < F(28, 10**8),
            "stated distance bounds")
    # Restoring the missing masses moves sqrt(2h) by at most 2*10^(-15).
    require(high*10**6 < base, "Hellinger scale")
    slack = F(5, 10**18)
    h = [(F(low, base)-slack)/2, (F(high, base)+slack)/2]
    print("Six-state equilibrium chain, same red probability", F(300, 437))
    print("Total variation from the pentagon, 9 readings", rounded(short, 7),
          "and 19 readings", rounded(wide, 7), "< 0.000281")
    print("One minus the affinity for 19 readings times 10^8", rounded([x*10**8 for x in h], 2))
    print("Largest change in one 19-letter probability times 10^6",
          rounded([F(x*10**6, base) for x in (largest-max(missing), largest+max(missing))], 2))
    # Error sum at most 1/10 needs (1-h)^(2n) <= 19/100. Here -log(1-h) <= h/(1-h).
    n = 9*10**6
    y = 2*n*h[1]/(1-h[1])
    require(y < 2, "exponential tail")
    bound = sum(y**k/factorial(k) for k in range(12)) + y**12/factorial(12)*2
    require(bound < F(100, 19), "records that do not suffice")
    # The likelihood ratio test has error sum at most (1-h)^n <= exp(-nh).
    y = 27*10**6*h[0]
    require(sum(y**k/factorial(k) for k in range(12)) >= 10, "records that suffice")
    print("Independent 19-letter records for error sum 1/10, more than", n,
          "needed and", 27*10**6, "enough")


def nine_events(law, den, scale):
    """Build the short-window inputs using only nine-letter probabilities."""
    require(len(law) == 512 and all(0 < a <= b for a, b in law.values()), "nine-letter law")
    require(sum(l for l, _ in law.values()) <= den <= sum(u for _, u in law.values()),
            "nine-letter normalization")

    def marginal(pattern):
        if pattern is None:
            return 0, 0
        choices = ["AB" if c == "?" else c for c in pattern]
        low, high = zip(*(law["".join(w)] for w in product(*choices)))
        return sum(low)*scale//den, -(-sum(high)*scale//den)

    def joint(basis, gap):
        return [[marginal(event(u, v, gap, 4)) for v in basis] for u in basis]

    words = []
    for c in "AB":
        # Larget's C6 and C7 for a sampled step. Use only prefix probabilities.
        runs = [marginal(c*k+"?"*(9-k)) for k in range(1, 10)]
        same = [[runs[i+j] for j in range(5)] for i in range(5)]
        a, b = positive_determinant(same, scale)
        power = 31 if c == "A" else 24
        require(1 < a*10**power <= b*10**power < 2, "single-color run determinant")
        print(c, "run lengths 1 to 9, rank 5, determinant times",
              f"10^{power} lies between 1 and 2")

        options = [c+"".join(tail) for tail in product("AB", repeat=3)]
        gram = joint(options, 0)
        count = 0
        for indices in combinations(range(8), 5):
            principal = [[gram[i][j] for j in indices] for i in indices]
            positive_determinant(principal, scale)
            count += 1
        require(count == 56, "all choices of five words in a color")
        print(c, count, "positive five-word Gram determinants, using", *options[:5])
        words.extend(options[:5])
    matrices = [joint(words, j) for j in (0, 1, 2)]
    means = [marginal(w+"?????") for w in words]
    low, high = positive_determinant(matrices[2], scale)
    require(F(1, 10**77) < low <= high < F(1, 10**76), "nine-sample determinant")
    print("From all", len(law), "nine-letter probabilities, 10^(-77) < determinant < 10^(-76)")
    return matrices, means, words


def replay_events(long, short, scale, words, h, pi, step):
    """Compare the moving and frozen generators after numerical readout."""
    m, n = len(h)//2, len(h)

    def compare(label, recovered, target, basis, enclosure):
        defect, d, rates, mass, model, decoder = recovered
        # Each returned Decimal has an exact rational value, regardless
        # of the eigensolver's intermediate rounding. Compare it directly.
        require(defect < Decimal("1e-70"), "numerical two-step check")
        discrepancies = [abs(F(d)-1)]
        discrepancies.extend(abs(F(rates[i])-target[m+i][i]) for i in range(m))
        discrepancies.extend(abs(F(x)-p) for x, p in zip(mass, pi))
        discrepancies.extend(abs(F(model[i][j])-target[i][j])
                             for i in range(n) for j in range(n))
        require(max(discrepancies)*10**70 < 1, "recovered rates and masses")
        edges = [f"{i+1}-{j+1}" for i in range(m) for j in range(i+1, m)
                 if round(model[i][j]) == 1]
        print(label, "rounded entry rate", round(d), "and return rates", *map(round, rates))
        print("Red edges after rounding rates to integers", len(edges), *edges)
        check_parts(basis, decoder, "A"*m+"B"*m, *enclosure, label)
        return decoder

    with localcontext() as ctx:
        ctx.prec = 120

        def midpoint(pair):
            return Decimal(pair[0]+pair[1])/(2*scale)

        def read(matrices, means):
            events = [[[midpoint(p) for p in row] for row in a] for a in matrices]
            return reconstruct(events, [midpoint(p) for p in means])

        print("Numerical replay from color probabilities at spacing 1")
        decoder = compare("Walk with 19 samples", read(*long), h, words, step)
        matrices, means, basis = short
        compare("Walk with 9 samples", read(matrices, means), h, basis, step)

        # Reverse the list inside each color. The readout orders states by rate.
        basis = words[:m][::-1]+words[m:][::-1]
        frozen = reconstruct(*frozen_events(basis))
        no_walk = [[-int(i == j) for j in range(m)]+row[m:]
                   for i, row in enumerate(h[:m])] + h[m:]
        compare("Frozen", frozen, no_walk, basis, exp_bounds(no_walk, 5, 125))
        print("Numerical two-step residual < 10^(-70)")
        print("Recovered rate and mass errors < 10^(-70) by rational comparison")
        return decoder


def observable_rank(words, h, pi, lo, hi, den):
    """Use the three positions of the right word from Section 3.

    Use 19 positions for the original basis, nine for the shorter one.
    Question marks are unconstrained. Both determinants use forward bounds.
    """
    n, radius = len(words), max(map(len, words))
    weights = [int(437*p) for p in pi]
    require(all(F(x, 437) == p for x, p in zip(weights, pi)), "mass denominator")
    scale = 1 << 400
    lower = [[x*scale//den for x in row] for row in lo]
    upper = [[-(-x*scale//den) for x in row] for row in hi]

    chronological = signed_step(h, scale)
    for i in range(n):
        for j in range(n):
            require(max(chronological[0][i][j], lower[i][j])
                    <= min(chronological[1][i][j], upper[i][j]),
                    "disjoint exponential bounds")

    def forward(pattern, transition):
        if pattern is None:
            return 0
        v = weights[:]
        for k, letter in enumerate(pattern):
            if k:
                v = [sum(x*y for x, y in zip(v, col)) for col in zip(*transition)]
            if letter != "?":
                for j in range(n):
                    if (j < n//2) != (letter == "A"):
                        v[j] = 0
        return sum(v)

    denominator = 437*scale**(2*radius)
    matrices = []
    for gap in (0, 1, 2):
        gram_lo, gram_hi = (reflected_words(words, weights, t, scale, gap)
                            for t in (lower, upper))
        bounds = []
        conflicts = 0
        for i, u in enumerate(words):
            row = []
            for j, v in enumerate(words):
                pattern = event(u, v, gap, radius)
                conflicts += int(pattern is None)
                a, b = (forward(pattern, t) for t in chronological)
                c, d = gram_lo[i][j], gram_hi[i][j]
                require(0 <= min(a, c) and max(a, c) <= min(b, d), "disjoint marginal and Gram bounds")
                # A joint enclosure, not a test of exact equality by rounding.
                a0, b0 = min(a, c), max(b, d)
                require((b0-a0)*10**110 < denominator, "insufficient marginal precision")
                row.append((a*scale//denominator, -(-b*scale//denominator)))
            bounds.append(row)
        matrices.append(bounds)
        require(conflicts == (50 if gap == 0 else 0), "overlapping colors")
        print("Start separation", gap, "pairs", n*n, "incompatible", conflicts,
              "joint enclosure widths < 10^(-110)")
    means = []
    for w in words:
        a, b = (forward(event("", w, 0, radius), t) for t in chronological)
        means.append((a*scale//denominator, -(-b*scale//denominator)))
    law = {"".join(w): tuple(forward(w, t) for t in chronological)
           for w in product("AB", repeat=9)}
    nine_den = 437*scale**8
    complete_records(words, weights, lo, den, (matrices, means, scale), (law, nine_den))
    short = nine_events(law, nine_den, scale)
    decoder = replay_events((matrices, means), short, scale, words, h, pi, (lo, hi, den))
    low, high = positive_determinant(matrices[2], scale)
    require(F(1, 10**94) < low <= high < F(1, 10**93), "observable determinant magnitude")
    print("Observable marginals", n*n, "10^(-94) < determinant < 10^(-93)")
    print("Joint matrix rank", n)
    return (low, high), decoder


def positive_determinant(bounds, scale):
    """Return exact bounds for a positive determinant of interval entries."""
    n = len(bounds)
    # Expand the determinant by its last row for each subset of columns.
    # Subdeterminants can have either sign, hence the four endpoint products.
    intervals = [(1, 1)]
    for mask in range(1, 1 << n):
        i = bin(mask).count("1")-1
        l = u = 0
        for j, entry in enumerate(bounds[i]):
            if mask & (1 << j):
                minor = intervals[mask ^ (1 << j)]
                terms = [x*y for x in entry for y in minor]
                if bin(mask >> (j+1)).count("1") % 2:
                    l -= max(terms)
                    u -= min(terms)
                else:
                    l += min(terms)
                    u += max(terms)
        intervals.append((l, u))
    low, high = intervals[-1]
    require(0 < low <= high, "observable determinant is not certified positive")
    return F(low, scale**n), F(high, scale**n)


def rounded(pair, digits):
    def nearest(x):
        return (x*10**digits + F(1, 2)) // 1
    a, b = map(nearest, pair)
    require(a == b, "rounding is not certified")
    sign = "-" if a < 0 else ""
    integer, fraction = divmod(abs(a), 10**digits)
    return f"{sign}{integer}.{fraction:0{digits}d}"


def sampled_law(h, pi):
    m = len(h)//2
    order = 125
    lo, hi, den = exp_bounds(h, 5, order)
    require(all(sum(l) <= den <= sum(u) for l, u in zip(lo, hi)), "row intervals")
    require(all(min(row) > 0 for row in lo), "positive transitions between all states")
    print("Every finite color string leaves all", m, "red vertices possible at a red reading")
    # The left word starts at 8 and reads into the past.
    # The right word starts at 8, 9 or 10 and reads into the future.
    groups = (["A"+"B"*k for k in (1, 2, 4, 6, 8)],
              ["B"*k for k in (1, 3, 5, 7, 9)])
    require(2*max(map(len, sum(groups, [])))+1 == 4*m-1, "window size")
    print("Spacing 1, exponential series through term", order)
    blocks = []
    for i, words in enumerate(groups):
        rows = range(i*m, (i+1)*m)
        det = block_bounds(words, rows, lo, hi, den)
        blocks.append(sorted(map(abs, det)))
        print("Words", *words)
        k = (16, 13)[i]
        require(min(map(abs, det)) > F(1, 10**k), "block determinant lower bound")
        print(f"Certified |det| > 10^(-{k})")
    # The two nonsingular blocks have disjoint supports, each of size m.
    sizes = [len(g) for g in groups]
    rank, colors = sum(sizes), len(sizes)
    require(sizes == [m, m] and rank == 2*m, "prediction block sizes")
    window = 2*(rank-colors)+3
    require(window == 4*m-1 == 19, "fixed-window formula")
    print("Fixed-color prediction ranks", *sizes)
    print("Reflected rank", rank, "active colors", colors, "sufficient samples", window)
    shorter_window(lo, hi, den)
    basis = groups[0]+groups[1]
    direct, decoder = observable_rank(basis, h, pi, lo, hi, den)
    discrete_rotation(h, pi, lo, hi, den, basis, decoder)
    reverse_split(h, pi, basis, decoder)
    word = "A"*(4*m-1)
    red = [sum(p*v for p, v in zip(pi, conditional(word, t))) / den**(len(word)-1)
           for t in (lo, hi)]
    lower, upper, base = exp_bounds([[-1]], 1, order)
    trace = sum(row[i] for i, row in enumerate(h))
    require(trace == -30, "trace of the generator")
    # det M = (det G)^2 prod(pi) exp(2 tr H).
    formula = [(blocks[0][i]*blocks[1][i])**2 * prod(pi) *
               F(t[0][0], base)**(-2*trace) for i, t in enumerate((lower, upper))]
    require(max(direct[0], formula[0]) <= min(direct[1], formula[1]), "trace identity")
    combined = (min(direct[0], formula[0]), max(direct[1], formula[1]))
    mantissa = rounded([x*10**94 for x in combined], 12)
    require(mantissa == "4.671049652160", "observable determinant rounding")
    print("Trace", trace, "observable determinant", mantissa, "times 10^(-94)")
    uninterrupted = [sum(pi[:m])*F(t[0][0], base)**(len(word)-1)
                     for t in (lower, upper)]
    require(0 < uninterrupted[0] <= uninterrupted[1] < red[0] <= red[1] < 1,
            "sampled and continuous red events")
    sampled = rounded(red, 12)
    continuous = rounded(uninterrupted, 12)
    require(sampled == "0.002370524374", "sampled red probability")
    require(continuous == "0.000000010455", "continuous red probability")
    print("Red at all 19 samples", sampled)
    print("Uninterrupted red through time 18", continuous)
    smaller_equilibrium([int(437*p) for p in pi], lo, den)


def main():
    h, pi = pentagon()
    selectors(h)
    cone_factorization(h, pi)
    common_rate()
    blue_spells(h, pi)
    sampled_law(h, pi)


if __name__ == "__main__":
    main()

    # Symmetric matrix before conjugation, with a single swap edge.
    from fractions import Fraction as Exact
    for size in range(3, 33):
        weight = [1,2]*size
        for i,w in enumerate(weight):
            a,j = divmod(i,2)
            nbrs = [i^1]
            for step in (-1,1):
                b = (a+step)%size
                nbrs.append(2*b+(j ^ int(abs(a-b)>1)))
            diag = -Exact(sum(weight[l] for l in nbrs),w)
            assert diag == ((-5,-2) if a in (0,size-1) else (-4,Exact(-5,2)))[j]
    print("single swap rings through 32 colors")
