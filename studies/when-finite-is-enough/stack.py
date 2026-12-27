"""Exact test of the two-pair connection in proofs/pairing.md. No third-party packages."""
from fractions import Fraction as F

from poles import cost, eye, inverse, log_interval, product, show


def block(scale):
    q, lam, high = F(1, 16), F(scale), F(8*scale)
    m = [1-q, 1+q]
    T = [[(lam-high)/2 + (high if i == j else 0)
          for j in range(2)] for i in range(2)]
    w = [(1-q*q)/2] * 2
    return [[T[i][j]*m[j]/m[i] for j in range(2)] for i in range(2)], w


def bridge(pair, other, directed=0):
    # Solve X B - A X for the requested cross rates.
    A, u = pair
    B, w = other
    a = product([w], B)[0]
    b = [sum(row) for row in A]
    pairs = [(i, j) for i in range(2) for j in range(2)]
    op = [[(i == k)*B[h][j] - A[i][k]*(j == h) for k, h in pairs]
          for i, j in pairs]
    if directed:
        rhs = [[(F(directed) if (i, j) == (0, 0) else F(1, 100))/u[i]]
               for i, j in pairs]
    else:
        rhs = [[b[i]*a[j]] for i, j in pairs]
    sol = product(inverse(op), rhs)
    assert product(op, sol) == rhs
    return [[sol[2*i+j][0] for j in range(2)] for i in range(2)]


def example(scale, step, selective=False):
    blocks = [block(1), block(scale)]
    s = [[F(0)] * 4 for _ in range(4)]
    w = blocks[0][1]+blocks[1][1]
    Z = eye(4)
    for side in range(2):
        A = blocks[side][0]
        X = bridge(blocks[side], blocks[1-side], (1+2*side) if selective else 0)
        for i in range(2):
            row = 2*side+i
            for j in range(2):
                s[row][2*side+j] = -A[i][j]
                Z[row][2*(1-side)+j] = step*X[i][j]
                Z[row][row] -= step*X[i][j]
    changed = product(inverse(Z), product(s, Z))
    new_weights = product([w], Z)[0]
    assert all(sum(row) == 1 for row in Z)
    assert product(s, Z) == product(Z, changed)
    assert all(changed[i][j] > 0 for i in range(4) for j in range(4) if i != j)
    p, q = cost(s, w)
    r, t = cost(changed, new_weights)
    return (r-q)/step, (t-p)/step


def check_phase():
    # r=14/31, compute tau directly from z and q.
    q, z = F(1, 16), F(1, 2)
    r = (z-q)/(1-z*q)
    tau = r*(1+q*q)/(2*q)
    theta = r/(tau-r)
    l2, h2 = log_interval(F(2))
    l3, h3 = log_interval(F(3, 2))
    assert (1+r)/(1-r) == 3*(1-q)/(1+q)
    assert (tau+r)/(tau-r) == ((1+q)/(1-q))**2
    # 2 atanh(r) + atanh(r/tau) = log 3.
    lo, hi = (l2+l3-theta)/r, (h2+h3-theta)/r
    lower = 1-(1+r)**2*theta**2/r-((1-r*r)*hi/2)**2
    assert lo > 0 and lower > F(19, 100)
    print("F >", show(lower- F(1, 10**10)))


if __name__ == "__main__":
    check_phase()
    for scale, selective, sign in [(9, False, -1), (20, False, 1), (20, True, -1)]:
        for step in (F(1, 10**5), F(1, 10**9)):
            lo, hi = example(scale, step, selective)
            assert min(sign*lo, sign*hi) > 0 and hi-lo < F(1, 10**16)
            print("scale", scale, "selective", selective, "step", step,
                  "cost difference / step", show(lo))
