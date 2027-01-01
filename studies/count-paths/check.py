from fractions import Fraction as F
from math import erf, sqrt


def profile():
    r, u = F(1,3), F(2,3)
    values = []
    for v in (r, u):
        j = sum(v**(2*i) for i in range(100)) / (1-r*r)**2
        exact = 1 / ((1-r*r)**2 * (1-v*v))
        assert 0 < exact - j < F(1,10**30)
        values.append(erf(sqrt(float(j)/8)))
    assert values[0] < values[1]
    print("equilibrium limits for b = 1", values)


def equal_mean():
    # Half of the draw probabilities are one quarter, half three quarters.
    for n in (2, 4, 16):
        p = [F(1,4), F(3,4)] * (n//2)
        r = F(1,2)
        signal = sum((r*(1-r)*(x-y))**2 for i,x in enumerate(p)
                     for y in p[:i]) / n**3
        assert signal == 1 / (256*n)
        print(n,signal)


profile()
equal_mean()
