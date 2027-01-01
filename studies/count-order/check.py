"""Ranks from observable words and transition blocks for the two-person example."""
from fractions import Fraction as Q
from itertools import product
from math import prod


def rank(rows):
    basis={}
    for row in rows:
        for i in range(len(row)):
            x=row[i]
            if not x:
                continue
            if i not in basis:
                basis[i]=[t/x for t in row]
                break
            row=[a-x*b for a,b in zip(row,basis[i])]
    return len(basis)


states=list(product(range(2),repeat=2))
T={(a,b):prod(Q(3 if (a[i]==b[i])==(i==0) else 1,4) for i in range(2))
   for a,b in product(states,repeat=2)}
for k,l in product(range(3),repeat=2):
    assert rank([[T[a,b] for b in states if sum(b)==l] for a in states if sum(a)==k])==1
for length,expected in [(1,2),(2,4)]:
    m=3**length
    M=[[Q(0) for _ in range(m)] for _ in range(m)]
    for w in product(states,repeat=2*length):
        i,j=[sum(3**h*sum(a) for h,a in enumerate(part)) for part in (w[:length],w[length:])]
        M[i][j]+=prod(T[a,b] for a,b in zip(w,w[1:]))/4
    print(length,rank(M))
    assert rank(M)==expected
for lag in (1,2):
    corr=sum((sum(w[0])-1)*(sum(w[-1])-1)*prod(T[a,b] for a,b in zip(w,w[1:]))/2
             for w in product(states,repeat=lag+1))
    print(lag,corr)
    assert corr==[0,Q(1,4)][lag-1]


# Four people, fixed intermediate counts. Compare the two endpoints.
states = list(product((0, 1), repeat=4))
P = {(x,y):prod(Q(3 if (u==v)==(i<2) else 1,4)
                for i,(u,v) in enumerate(zip(x,y))) for x,y in product(states,repeat=2)}
for h in range(2,7):
    mass = {x:Q(int(sum(x)==0),16) for x in states}
    total = {x:Q(1,16) for x in states}
    def step(mu):
        return {y:sum(w*P[x,y] for x,w in mu.items()) for y in states if sum(y)==2}
    for j in range(h):
        total, mass = step(total), step(mass)
    def end(mu):
        return sum(w*P[x,(0,0,0,0)] for x,w in mu.items())/sum(mu.values())
    gap = end(mass)-end(total)
    print(h,gap)
    assert gap != 0
