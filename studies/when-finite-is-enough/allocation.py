"""Fixed-size construction and direct checks for proofs/allocation.md, mpmath 1.3.0."""
from mpmath import mp
from onset import K, D, k, C, end, start, example

J = 2 * K - 3 * D
asymptotic = 27 * C / (4 * (3 - 2 * k)**3)


def steps():
    """Iterate using the other positive root of g, without any maximizer search."""
    yield 1, mp.mpf(0), mp.mpf(1), mp.mpf(1), mp.mpf(0)
    t = D
    n = 1
    while True:
        n += 1
        h = (2 * D - t - t * (t - D) / (t + 3 * J)) / K
        d = 1 / (t + J * h)
        p, s, y = 1 - h, t * d, (1 - h) * d
        coeff = y**2 * (1 - D * y) / (1 + 3 * J * y)
        assert 0 < p < 1 and 0 < s < 1 and 0 < y < end
        yield n, coeff, p, s, y
        z = 1 / y
        t = 2 * D * z / ((z - D) * (1 + mp.sqrt(1 + 4*D*z/((z-D)*(z+3*J)))))


def optimal(n):
    """Pairs (coordinate, mass) from the single-side recursion."""
    atoms = []
    for j, coeff, p, s, y in steps():
        atoms = [(start + s * (x - start), p * w) for x, w in atoms]
        atoms.append((y, 1 - p if j > 1 else mp.mpf(1)))
        if j == n:
            return coeff, atoms


def direct(points):
    """Reconstruct directly from the atoms, using the cut integral in ONSET."""
    assert abs(mp.fsum(w for x, w in points) - 1) < mp.mpf("1e-55")
    assert min(w for x, w in points) > 0
    value = mass = mean = 0
    last = None
    for x, w in points:
        if last is not None:
            assert x > last
            value += K * mean**2 / mass * (x - last)
        mass += w
        mean += w * x
        value += w * (-x**2 + D*x**3)
        last = x
    assert abs(mean) < mp.mpf("1e-55")
    return -value


if __name__ == "__main__":
    previous, increment = 0, mp.inf
    for n, coeff, p, s, y in steps():
        assert n == 1 or 0 < coeff - previous < increment
        if n > 1:
            increment = coeff - previous
        previous = coeff
        if n in (2, 3, 4, 8, 32, 100, 1000, 10000):
            print("n", n, "A", mp.nstr(coeff, 14),
                  "n^2(C-A)", mp.nstr(n*n*(C-coeff), 14))
            if n <= 100:
                _, points = optimal(n)
                assert abs(direct(points) - coeff) < mp.mpf("1e-52")
        if n == 10000:
            break
    print("predicted limit", mp.nstr(asymptotic, 14))
    # Same number of internal states. Use actual entropy, not the cut integral.
    mp.dps = 120  # Fast eigenvalues grow like 1/delta, cost gap like delta^3.
    for left, right in ((3, 1), (2, 2), (4, 3)):
        a, l = optimal(left)
        b, h = optimal(right)
        predicted = (a + b) / 2
        dilation = 1 + mp.mpf("0.00001") if left == right else mp.mpf(1)
        h = [(v * dilation, w) for v, w in h]
        x, wx = zip(*l)
        y, wy = zip(*h)
        observed = example(list(x), list(y), mp.mpf("1e-24"), wx, wy)
        print("sizes", left, right, "predicted", mp.nstr(predicted, 14),
              "direct", mp.nstr(observed, 14))
        assert abs(observed - predicted) < mp.mpf("1e-11")
