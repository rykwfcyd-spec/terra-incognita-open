from fractions import Fraction as F


def law(x, p):
    v = [x[j-1]+x[j] for j in range(4)]
    m = [a*b for a,b in zip(v,p)]
    c = [x[j]*p[j]*p[(j+1)%4] for j in range(4)]
    return m,c


if __name__ == "__main__":
    x = [F(q,16) for q in (25,15,9,15)]
    p = [F(q,8) for q in (5,5,3,3)]
    m,c = law(x,[F(1,2)]*4)
    assert (m,c)==law([1]*4,p)
    assert sum(x)==4 and m==[2*q for q in p] and c==[q/4 for q in x]
    assert all(4*c[j]==m[j]*m[(j+1)%4] for j in range(4))
    print(m,c,sum(x))
    for a,b in [(F(1,2),F(1,2)), tuple(p[:2])]:
        # Extra window confined to overlap zero, unknown positive signal mean.
        signal = F(1,7)
        triple = a*b*signal
        assert triple/(b*signal)==a and triple/(a*signal)==b
        print(a,b,triple)

# Binomial thinning, truncated only after both margins are formed.
from fractions import Fraction as Exact
from math import comb as binom
def capped(n, p, cap):
    row = [Exact(0)]*(cap+1)
    for i in range(n+1):
        row[min(i,cap)] += binom(n,i)*p**i*(1-p)**(n-i)
    return row
for cap in range(1,4):
    rates = (Exact(1,2), Exact(1,3))
    poly = [-1,1]
    for root in {1-p for p in rates} | {(1-p)*(1-q) for p in rates for q in rates}:
        for _ in range(2*cap):
            poly = [x-root*y for x,y in zip([0]+poly,poly+[0])]
    assert sum(poly)==0 and sum(i*x for i,x in enumerate(poly))!=0
    for p in rates:
        for q in rates:
            delta = [[0]*(cap+1) for _ in range(cap+1)]
            for n, coeff in enumerate(poly):
                for i,x in enumerate(capped(n,p,cap)):
                    for j,y in enumerate(capped(n,q,cap)):
                        delta[i][j] += coeff*x*y
            assert not any(map(any,delta))
print("saturation levels 1 through 3")
