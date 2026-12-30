from itertools import permutations, combinations

def det(q, subset):
    total = 0
    for p in permutations(subset):
        v = 1
        for i,j in enumerate(p):
            v *= q[subset[i]][j]*(-1)**sum(x>j for x in p[:i])
        total += v
    return total

q = [[-7,1,4,2],[4,-7,2,1],[1,2,-7,4],[2,4,1,-7]]
# Transpose the second diagonal block and exchange the two right factors.
r = [[-7,1,2,4],[4,-7,1,2],[2,4,-7,1],[1,2,4,-7]]
for a in (q,r):
    assert all(sum(row)==0 for row in a)
for k in range(1,5):
    for s in combinations(range(4), k):
        assert det(q,s)==det(r,s)
print("Equal principal minors for the two four-state generators")
