"""Exact residue and cost checks for a split pair with a common fast pole."""
from fractions import Fraction as F

from poles import cost, eye, log_interval, product, show

e = [F(1, 2)] * 4
d = [e[0], e[0], -e[0], -e[0]]
f = [e[0], -e[0], e[0], -e[0]]
slow = [[x*y for y in e] for x in e]
R = [[(x+z)*(y-t) for y, t in zip(d, f)] for x, z in zip(d, f)]
zero = [[F(0)]*4 for _ in range(4)]
assert product(R, R) == product(R, slow) == product(slow, R) == zero
assert product(slow, slow) == slow


def split(lam, q, eta):
    fast = [[a-b for a, b in zip(v, w)] for v, w in zip(eye(4), slow)]
    T = [[lam*slow[i][j] + fast[i][j] + eta*R[i][j]
          for j in range(4)] for i in range(4)]
    m, n = [x-q*y for x, y in zip(e, d)], [x+q*y for x, y in zip(e, d)]

    def term(mat):
        return product(product([n], mat), [[x] for x in m])[0][0]

    assert term(slow) == 1 and term(fast) == term(R) == -q*q
    S = [[-T[i][j]*m[j]/m[i] for j in range(4)] for i in range(4)]
    assert all(S[i][j] > 0 for i in range(4) for j in range(4) if i != j)
    return cost(S, [x*y for x, y in zip(m, n)]), -eta*term(R)


def P(lam, z, H):
    return (1-lam)/lam * (H/z + 1/(1-z*z))


if __name__ == "__main__":
    # Lambda=1, u=1 for both components. Set the amplitude derivatives nearly equal.
    lo, hi = log_interval(F(2))
    l1, z1, z2 = F(1, 8), F(1, 3), F(3, 5)
    value = P(l1, z1, lo/2)
    l2 = 1/(1+value/(lo/z2 + 1/(1-z2*z2)))
    l2 = l2.limit_denominator(10**10)
    assert abs(P(l1, z1, lo/2)-P(l2, z2, hi)) < F(1, 10**16)
    assert abs(P(l1, z1, hi/2)-P(l2, z2, lo)) < F(1, 10**16)
    q1, q2 = l1*z1, l2*z2
    print("lambda", l1, l2, show(l2), "P mismatch < 1e-16")
    for step in (F(1, 10**4), F(1, 10**8)):
        for sign in (1, -1):
            t1, t2 = sign*step, -sign*step*q1*q1/(q2*q2)
            (a, b), v1 = split(l1, q1, t1)
            (c, h), v2 = split(l2, q2, t2)
            assert v1 + v2 == 0 and v1 != 0
            (a0, b0), _ = split(l1, q1, F(0))
            (c0, h0), _ = split(l2, q2, F(0))
            left, right = (a+c-b0-h0)/step, (b+h-a0-c0)/step
            assert 0 <= right-left < F(1, 10**17)
            assert max(sign*left, sign*right) < 0
            print("step", sign*step, "cost difference / |step|", show(left))
    print("slope at exactly matched P", show(4*q1*q1*(lo/(2*z1)-lo/z2)))
