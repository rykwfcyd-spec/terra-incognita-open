"""Two observationally identical models on every triple."""
from fractions import Fraction as Q
from math import prod

l,u=Q(1,4),Q(3,4)
v=[(l+u-(u-l)*x)/2 for x in (1,Q(1,2),Q(-1,2),-1)]
w=[prod(-y/(x-y) for y in v if x!=y) for x in v]
for sign in (1,-1):
    print([(str(x),str(abs(y))) for x,y in zip(v,w) if sign*y>0])
assert sum(w)==1
for k in (1,2,3):
    assert sum(y*x**k for x,y in zip(v,w))==0
ratio=sum(w)/sum(map(abs,w))
assert ratio==Q(1,26)
print(ratio)
