"""Compare direct products, predicted maxima, and the inverse calculation."""
from collections import Counter
from math import comb
from itertools import permutations, accumulate


def table(n, family):
    if family == "alternating":
        group = [p for p in permutations(range(4))
                 if sum(p[i] > p[j] for j in range(4) for i in range(j)) % 2 == 0]
        return [[group.index(tuple(a[i] for i in b)) for b in group] for a in group]

    def mul(i, j):
        if family == "cyclic":
            return (i+j) % n
        if family == "binary":
            return i ^ j
        m = n//2
        s,a = divmod(i,m)
        t,b = divmod(j,m)
        if family == "direct":
            return (s ^ t)*m + (a+b) % m
        twist = m//2 if family == "dicyclic" and s*t else 0
        return (s ^ t)*m + (a + (-b if s else b) + twist) % m
    return [[mul(i,j) for j in range(n)] for i in range(n)]


def predict(h, sizes):
    m = sum(sizes)//h
    ends = list(accumulate(v//h for v in sizes))
    gaps = [0]
    for k in range(1,m*h+1):
        if k <= m:
            rows = next(i for i,v in enumerate(ends,1) if v >= k)
        else:
            rows = max(len(sizes), (k+h-1)//h)
        gaps.append(h*(min(k,m)-rows))
    return gaps


def recover(gaps):
    h = gaps[2]
    if not h:
        assert not any(gaps)
        return None
    m = (len(gaps)-1)//h
    counts = {}
    for k in range(1,m+1):
        r = k-gaps[k]//h
        counts[r] = counts.get(r,0)+h
    return list(counts.values())


def histogram(h, sizes):
    counts = Counter({(0,0):1})
    for size in sizes:
        t = size//h
        local = Counter()
        for a in range(t+1):
            for b in range(t+1):
                for i in range(a+1):
                    for j in range(b+1):
                        ways = (comb(t,a)*comb(t,b)*comb(a,i)*comb(b,j)
                                * (-1)**(a+b-i-j))
                        capacity = i*j*(h//t)
                        for k in range(capacity+1):
                            local[k,h*(b-a)] += ways*comb(capacity,k)
        merged = Counter()
        for (u,v),copies in counts.items():
            for (k,g),num in local.items():
                if num:
                    merged[u+k,v+g] += copies*num
        counts = merged
    return counts


def check(n, family):
    op = table(n,family)
    group = range(n)
    inv = [row.index(0) for row in op]
    assert all(op[op[a][b]][c]==op[a][op[b][c]] for a in group for b in group for c in group)
    total = 0
    for mask in range(1,1<<n,2):
        H = [a for a in group if mask>>a&1]
        if any(not (mask>>op[a][b]&1) for a in H for b in H):
            continue
        total += 1
        blocks = {frozenset(op[op[a][x]][b] for a in H for b in H) for x in group}
        sizes = sorted(map(len,blocks),reverse=True)
        products = [sum(1<<op[a][b] for a in H) for b in group]
        direct = Counter()
        gaps = [-n]*(n+1)
        for B in range(1<<n):
            left = right = 0
            for b in group:
                if B>>b&1:
                    left |= products[b]
                    right |= products[inv[b]]
            k = B.bit_count()
            direct[k,left.bit_count()-right.bit_count()] += 1
            gaps[k] = max(gaps[k],left.bit_count()-right.bit_count())
        assert predict(len(H),sizes)==gaps
        assert recover(gaps)==(sizes if sizes[0]>len(H) else None)
        restored = recover(gaps)
        if restored:
            assert histogram(gaps[2],restored)==direct
        else:
            assert direct==Counter({(k,0):comb(n,k) for k in range(n+1)})
        if family=="dihedral" and H==[0,4]:
            assert sizes==[4,2,2] and gaps==[0,0,2,2,2,2,2,0,0]
            print("square reflection",gaps)
        if family=="alternating" and len(H)==3:
            assert sizes==[9,3] and gaps[1:5]==[0,3,6,6]
    print(family,n,total)
    return total


if __name__ == "__main__":
    families = [(n,f) for n in (8,12) for f in ("cyclic","direct","dihedral","dicyclic")]
    families += [(8,"binary"), (12,"alternating")]
    print("subgroups",sum(check(n,f) for n,f in families))
