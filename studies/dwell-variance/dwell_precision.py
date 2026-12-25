"""Sharp mean/variance cost of two alternating colours in dwell-precision.md."""

import math

import numpy as np


def term(r, v, n):
    """Contribution and derivative for one colour. n=None denotes the limit."""
    if v >= 1:
        return 0., 0.
    h = (1 - v) / (1 + v)
    w = 2 * h * r**2 / (r**2 - h)
    dw = -4 * h**2 * r / (r**2 - h)**2
    if n is None:
        return w, dw
    k = n - 1
    z = w / (k * r)
    if z >= 1:
        return math.inf, -math.inf
    return k * r * math.atanh(z), k * math.atanh(z) + (dw - k*z)/(1 - z*z)


def optimum(blocks):
    """Return r and sigma/(2 * visits per time). Arguments are (CV^2, states)."""
    lo = 0.
    for v, n in blocks:
        if v <= 0 or (n is not None and (v < 1 and n*v <= 1 or v > 1 and n < 2)):
            raise ValueError("no finite-cost chain at this precision")
        if v < 1:
            h = (1 - v) / (1 + v)
            a = 0 if n is None else h / (n - 1)
            lo = max(lo, a + math.sqrt(h + a*a))
    if not lo:
        return 0., 0.

    def derivative(r):
        return (2 * (math.atanh(r) + r/(1-r*r))
                + sum(term(r, v, n)[1] for v, n in blocks))

    # The derivative increases from -inf to +inf, so bisection is enough.
    hi = math.nextafter(1., 0.)
    for _ in range(200):
        r = (lo + hi) / 2
        lo, hi = (r, hi) if derivative(r) < 0 else (lo, r)
    return r, 2*r*math.atanh(r) + sum(term(r, v, n)[0] for v, n in blocks)


def block(r, v, n):
    """Internal flows, occupation per visit, start and end distributions."""
    if v >= 1:
        if v == 1:
            return np.zeros((1, 1)), np.ones(1), np.ones(1), np.ones(1)
        # Mixture with exponential means 1/2 and v.
        p = np.array([(v-1)/(v-.5), .5/(v-.5)])
        return np.zeros((2, 2)), p * [.5, v], p, p
    h = (1-v)/(1+v)
    k = n - 1
    tau = k * (r*r-h) / (2*h)
    F = ((tau+r)/2 * np.eye(n, k=1) + (tau-r)/2 * np.eye(n, k=-1))
    w = np.full(n, (1-v)/k)
    w[[0, -1]] = (v+(1-v)/k)/2
    return F, w, np.eye(n)[0], np.eye(n)[-1]


def generator(blocks, means=(1., 1.)):
    r, optimum_cost = optimum(blocks)
    A, a, left, right = block(r, *blocks[0])
    B, b, start, end = block(r, *blocks[1])
    ab = (1+r)/2*np.outer(right, start) + (1-r)/2*np.outer(left, end)
    ba = (1+r)/2*np.outer(end, left) + (1-r)/2*np.outer(start, right)
    flows = np.block([[A, ab], [ba, B]])
    times = np.r_[means[0]*a, means[1]*b]
    Q = (flows - np.diag(flows.sum(axis=1))) / times[:, None]
    return Q, times/times.sum(), len(a), r, optimum_cost


def measure(Q, pi, n):
    F = pi[:, None] * Q
    rows, cols = np.where(np.triu(F > 0, 1))
    x, y = F[rows, cols], F[cols, rows]
    rate = F[:n, n:].sum()
    entropy = ((x-y) @ np.log(x/y)) / (2*rate)
    results = []
    for side in (np.arange(n), np.arange(n, len(Q))):
        other = np.setdiff1d(np.arange(len(Q)), side)
        entry = F[np.ix_(other, side)].sum(axis=0)/rate
        killed = -Q[np.ix_(side, side)]
        residual = np.linalg.solve(killed, np.ones(len(side)))
        mean = entry @ residual
        second = 2*entry @ np.linalg.solve(killed, residual)
        results.append((mean, second/mean**2-1))
    return results, entropy


if __name__ == "__main__":
    cases = [((.55, 2), (1., 1)), ((.55, 6), (1., 1)), ((.2, 24), (1., 1)),
             ((.2, 24), (.55, 6)), ((.35, 8), (2., 2)), ((1.3, 2), (1.8, 2))]
    for spec in cases:
        durations = (1., 2.)
        Q, pi, size, r, value = generator(spec, durations)
        stats, measured = measure(Q, pi, size)
        expected = [(m, block_[0]) for m, block_ in zip(durations, spec)]
        err = max(np.max(abs(pi @ Q)), abs(measured-value),
                  np.max(abs(np.array(stats)-expected)))
        assert err < 1e-10
        print(f"{spec}: r={r:.8f}, cost={measured:.10f}, residual={err:.2g}")
    for v in (.2, .05, .005, .0002):
        r, limit = optimum([(v, None)])
        print(f"v={v}, limit={limit:.10f}, "
              f"limit - 1/v - 2 log(1/v)={limit - 1/v - 2*math.log(1/v):.7f}")
