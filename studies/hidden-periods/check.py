from fractions import Fraction as F
from math import factorial, gcd

H = {(2,0):1,(0,2):1,(2,2):F(-1,2),(3,2):F(1,2),(2,3):F(1,2)}
def coefficient(a,b,i,j):
    return sum(v*F(a)**(i-k)*F(b)**(j-l)/(factorial(i-k)*factorial(j-l))
               for (k,l),v in H.items() if i>=k and j>=l)

for a,b in ((1,0),(0,1)):
    assert all(coefficient(a,b,i,j)>=0 for i in range(17) for j in range(17))
mid = coefficient(F(1,2),F(1,2),2,2)
assert mid == F(-1,4)
print("midpoint coefficient",mid)

# Shortest circular arc covering each rational orbit.
for d in range(2,60):
    for p in range(1,d):
        orbit = sorted({(p*i)%d for i in range(d)})
        gap = max(y-x for x,y in zip(orbit,orbit[1:]+[d]))
        assert gap == gcd(p,d) and 2*gap<=d
print("nontrivial orbits through denominator",d)
