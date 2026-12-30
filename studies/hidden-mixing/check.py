"""Exact constants for hidden mixing. Standard library, no sampled paths."""

from fractions import Fraction as F


def times(x, y):
    a, b = x
    c, d = y
    return a*c - b*d, a*d + b*c


def power(z, n):
    if n < 0:
        assert z[0]**2 + z[1]**2 == 1
        return power((z[0], -z[1]), -n)
    y = (1, 0)
    for _ in range(n):
        y = times(y, z)
    return y


def convolve(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for j, p in enumerate(a):
        for k, q in enumerate(b):
            out[j+k] += p*q
    return out


def exits():
    # Laurent coefficients of each rate at center 0.
    b = [F(-1, 2), F(1), F(-1, 2)]
    b2 = convolve(b, b)
    other = [-x for x in b]
    other[1] += 2
    last = [-x-y for x, y in zip(b2, [0]+b+[0])]
    last[2] += 6
    mass = [F(x) for x in (10, 2, 2, 2)]
    deficits = []
    for branch, profiles in ((3, (b, other)), (5, (b, b2, last))):
        gain = F(0)
        for a in profiles:
            k = len(a) // 2
            assert a == a[::-1] and 2*k < branch
            average = a[k]
            assert average > 0
            variance = sum(t*t for t in a) - average**2
            gain += variance / average
            mass.append(average)
        deficits.append(sum(a[len(a)//2] for a in profiles) - gain)
    assert deficits == [1, F(58, 21)]
    weights = [x/(i+1) for i, x in enumerate(mass)] + mass
    total = sum(weights)
    dimensions = [15]*4 + [5]*2 + [3]*3
    assert 2*sum(dimensions) == 158
    ratio = max(total*d/p for d, p in zip(dimensions*2, weights))
    energy = 2 + 3*(10 + 3*6 + sum(2*(1+t) for t in (2, 2, 2, 4, 6)))
    assert energy == 212 and ratio == F(187753, 168) < 1300
    print("Rank 158, window 315, exit variance factors", *deficits)
    print(f"Total mass {total}, psi prefactor {ratio} < 1300, exponent at least 1/{energy}")


def planned_loops():
    gamma = (F(3, 5), F(4, 5))
    assert sum(x*x for x in gamma) == 1 and (2*gamma[0]).denominator != 1
    order = []
    c = [F(1)]
    for ell in range(1, 8):
        d = 1
        while power(gamma, 2*ell*d)[0] >= 0:
            d += 1
        order.append(d)
        a = [-2 * power(gamma, 2*ell*d)[0] if j == d else F(j in (0, 2*d))
             for j in range(2*d+1)]
        c = convolve(c, a)
    w = [x/sum(c) for x in c]
    count = len(w) - 1
    assert order == [1, 1, 3, 2, 1, 2, 4] and count == 28
    assert all(v > 0 for v in w) and sum(w) == 1
    for ell in range(-7, 8):
        # The planned orientation j carries the pointer through 2j-count turns.
        terms = [times((p, 0), power(gamma, ell*(2*j-count))) for j, p in enumerate(w)]
        assert tuple(map(sum, zip(*terms))) == (int(ell == 0), 0)
    # Success uses only main-to-main edges of the square. Each orientation
    # visits the four types once and has the same probability.
    per_step = [F(i+1, 20*d) for i, d in enumerate((10, 2, 2, 2))]
    forward, backward = F(1), F(1)
    for k in range(4):
        forward *= per_step[k]
        backward *= per_step[-k]
    assert forward == backward == F(3, 1600000)
    success = forward**count
    assert all((forward**j)*(backward**(count-j)) == success for j in range(count+1))
    assert min(per_step) == F(1, 200)
    assert min(1-F(2*(i+1), 20) for i in range(9)) >= F(1, 200)
    assert F(1, 20) >= F(1, 200)
    print("8 fresh phases cancel orders 1 through 7 by uniform summation.")
    assert all(k % 8 for k in range(1, 8))
    print(f"Orders {order}, loops {count}, nonzero plans {sum(x>0 for x in w)}")
    print(f"All 14 nonconstant signed modes cancel. One-loop probability {forward}.")
    print(f"Successful monitored steps {4*count}, common block length {4*count+4}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    exits()
    planned_loops()
