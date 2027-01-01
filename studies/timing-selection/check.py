from fractions import Fraction as F
from itertools import combinations, product

pairs = list(combinations(range(4),2))
good = [6-i-j >= 3 for i,j in pairs]
def tail(weights):
    return F(sum(w for w,a in zip(weights,good) if a),sum(weights))

independent = max(tail([o[i]*o[j] for i,j in pairs])
                  for o in product((1,2),repeat=4))
edges = [(i,j) for i,j in combinations(range(6),2) if set(pairs[i]) & set(pairs[j])]
swap = max(tail([2**v for v in h]) for h in product(range(3),repeat=6)
           if all(abs(h[i]-h[j])<=1 for i,j in edges))
assert (independent,swap) == (F(7,9),F(4,5))
print(independent,swap)

for n in (1,3,8):
    grid = [F(2*i+1,2*n) for i in range(n)]
    for t,u in product(grid,repeat=2):
        assert (max(abs(t-u),abs(t-u-1))<=1) == (t>=u)
    assert F(1,2)*F(1,2) > 0
    for i in range(n):
        for half in (0,1):
            for end in (0,1):
                t = F(2*i+half+end,2*n)
                u = F(i+end,n)
                assert max(abs(t-u),abs(t-u-1))<=1+F(1,2*n)
