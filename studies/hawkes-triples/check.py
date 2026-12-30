"""Compare the exact formula in CALCULATION.md with the lower bound on random kernels."""
import random
from itertools import product
import mpmath as mp

mp.mp.dps = 120
random.seed(7)


def ratio(a, b, A, p):
    """(M(0,a,a+b) - M(0,b,a+b)) divided by the lower bound."""
    n = range(len(A))
    h = [sum(A[k]/(p[i]+p[k]) for k in n) for i in n]
    r = lambda t: sum(A[i]*mp.exp(-p[i]*t) for i in n)
    H = lambda t: sum(A[i]*h[i]*mp.exp(-p[i]*t) for i in n)
    T = a+b

    def F(a, b):
        total = r(a)*r(T) + r(a)*r(b) + H(a)*r(T) + r(a)*H(T) + H(a)*r(b)
        for i, j, k in product(n, repeat=3):
            u, v, w = p[i], p[j], p[k]
            P, S = mp.exp(-u*a - v*T), mp.exp(-w*a - v*b)
            J = a*P if u+v == w else (S-P)/(u+v-w)
            total += A[i]*A[j]*A[k]*(P*(1+h[i]+h[j]+h[k])/(u+v+w) + (1+h[k])*J)
        return total

    return (F(a, b) - F(b, a))/(r(T)*(r(a)-r(b)))


# One exponential has the closed form 1 + A/(3p).
assert abs(ratio(mp.mpf(1), mp.mpf(2), [mp.mpf(2)], [mp.mpf(3)]) - 1 - mp.mpf(2)/9) < mp.mpf(10)**-80
least = mp.inf
for _ in range(400):
    n = random.randint(1, 4)
    A = [mp.mpf(10)**random.uniform(-3, 3) for _ in range(n)]
    p = [mp.mpf(10)**random.uniform(-3, 3) for _ in range(n)]
    if n >= 3 and random.random() < .3:
        p[2] = p[0] + p[1]
    a = mp.mpf(10)**random.uniform(-2, 1)/random.choice(p)
    b = a*(1 + mp.mpf(10)**random.uniform(-3, 1))
    if (a+b)*min(p) > 100:
        continue
    least = min(least, ratio(a, b, A, p))
assert least >= 1
print("Smallest ratio to the lower bound", mp.nstr(least, 15))
