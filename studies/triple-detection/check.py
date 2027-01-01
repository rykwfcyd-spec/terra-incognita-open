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

# Two atomic mixtures with matching orders 1 through 3.
from fractions import Fraction as Exact
from math import comb as choose
for scale in (5, 7, 11):
    def moment(side, order):
        return sum(choose(4,i)*Exact(i,scale)**order for i in range(1,5) if i%2 == side)
    assert [k for k in range(5) if moment(0,k)!=moment(1,k)] == [0,4]
print("distinct totals and fourth moments")
