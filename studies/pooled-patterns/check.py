from itertools import combinations, product
from math import gcd, prod

def det(rows):
    if not rows:
        return 1
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in rows[1:]])
               for j,x in enumerate(rows[0]))

def index(patterns):
    cols = [(1,)+x for x in patterns]
    return gcd(*(det(rows) for rows in combinations(cols,len(cols[0]))))

for n in range(3,5):
    even,odd = [[x for x in product((0,1),repeat=n) if sum(x)%2 == bit]
                for bit in (0,1)]
    for size in range(n+1):
        for indices in combinations(range(n),size):
            a,b = [sum(prod(x[i] for i in indices) for x in group)
                   for group in (even,odd)]
            assert abs(a-b) == int(size==n)
    result = index(even),index(even+odd[:1]),index(odd+even[:1])
    assert result == (2,1,1)
    print(n,result)
