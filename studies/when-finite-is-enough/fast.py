"""Rational checks for the fast clock and the uniform constants of proofs/fast-clock.md."""
from fractions import Fraction as F
from special import log_bounds


def check_constants():
    # Evaluate the worst permitted endpoint of each one-sided estimate.
    lo, hi = F("1.95"), F("2.22")
    assert F(41,21) >= lo and F(42,19) <= hi
    assert 2*hi <= 5 and 4*hi <= 9
    error = F(42,19**3)
    assert error < F(1,100)
    assert 2-F(1,19)-error > F("1.9")
    assert 1+error/F("1.9") < F("1.01")**2
    curvature = 2*lo**2*(1-hi/160-F(2,19))-F("1.01")*F(9,19)**2/F("3.8")
    assert curvature > 6
    assert F("1.01")*9 <= 10
    print(f"Uniform curvature lower bound {float(curvature):.8f}")


def clock(r, tau, s):
    assert r*r+s*s == 1 and r > 0 and s > 0
    assert tau >= 20 and tau-1 >= 5/r+5*r/s
    D = tau*tau-r*r
    M = 1+2*tau+r*r
    u, c, K = (1+2*tau)/M, (1+tau)/M, M*M/D
    # State order A, left, right. Mean outside time 1.
    Q = [[-1, (1-r)/2, (1+r)/2],
         [1+r, -1-tau, tau-r],
         [1-r, tau+r, -1-tau]]
    mass = [F(1,2), F(1,4), F(1,4)]
    flow = [[m*q for q in row] for row, m in zip(Q, mass)]
    assert all(sum(row) == 0 for row in Q)
    assert all(sum(col) == 0 for col in zip(*flow))
    S = [row[1:] for row in Q[1:]]
    assert S[0][0]*S[1][1]-S[0][1]*S[1][0] == M
    assert -S[0][0]-S[1][1] == 2*(1+tau)
    # Solve -S x = 1 and -S y = x directly.
    def solve(b):
        return [(-S[1][1]*b[0]+S[0][1]*b[1])/M,
                (S[1][0]*b[0]-S[0][0]*b[1])/M]
    def enter(v):
        return sum(a*b for a, b in zip(Q[0][1:], v))
    x = solve([1, 1])
    assert enter(x) == 1 and enter(solve(x)) == u
    assert enter([Q[1][0], Q[2][0]]) == s*s
    assert x == [u-r/M, u+r/M]
    point_values = []
    for y0, d in zip(x, [-r, r]):
        y = 1/(y0-c)
        g = -c*K-y
        Cprime = g-y0*y*y+4*y
        assert Cprime == -2*y*(tau+r*r)/D
        assert g+y0*y*y+Cprime*d+K-y*y == 0
        point_values.append((y0*g, K*y0-g))
    assert point_values[0] == point_values[1]
    # Aggregate the entropy of the edges independently, per visit.
    bounds = [F(0), F(0)]
    for i in range(3):
        for j in range(i+1,3):
            p, q = sorted((flow[i][j],flow[j][i]))
            for k, value in enumerate(log_bounds(q/p)):
                bounds[k] += 2*(q-p)*value
    assert F(1699,1000) < bounds[0] <= bounds[1] < F(1700,1000)
    print(f"r={r}, tau={tau}, E[T^2]/2={u}, f(0)={s*s}, "
          f"cost/visit {float(bounds[0]):.12f}, per time {float(bounds[0]/2):.12f}")


if __name__ == "__main__":
    check_constants()
    clock(F(3,5), F(20), F(4,5))
