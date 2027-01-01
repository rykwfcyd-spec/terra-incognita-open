"""Compare explicit regular spreads with switched spreads as entire vector sets."""
from itertools import product
def add(x,y):
    return sum((x//p + y//p) % 3 * p for p in (1,3,9,27))


def mul(x,y):
    # t^4 + t + 2 = 0, so t^4 = 1 + 2t, encoded by 7.
    z = 0
    for p in (27,9,3,1):
        z = add(3*(z % 27), (0,7,5)[z//27])
        for _ in range(y//p % 3):
            z = add(z,x)
    return z


K = range(81)
A = [[add(x,y) for y in K] for x in K]
M = [[mul(x,y) for y in K] for x in K]
assert all(set(row) == set(K) for row in M[1:])


def mul256(x,y):
    z = 0
    while y:
        if y & 1:
            z ^= x
        x = (x << 1) ^ (285 if x & 128 else 0)  # t^8+t^4+t^3+t^2+1
        y >>= 1
    return z


def verify(q,add,mul,c):
    Q = q*q
    K = range(Q*Q)
    assert all(set(row)==set(K) for row in mul[1:])

    def power(x,e):
        a = 1
        while e:
            if e & 1:
                a = mul[a][x]
            x = mul[x][x]
            e >>= 1
        return a

    sigma = [power(x,Q) for x in K]
    norm = [power(x,(len(K)-1)//(q-1)) for x in K]
    mid = [x for x in K if sigma[x]==x]
    assert len(mid)==Q and norm[c] not in (0,1)
    U = set(product(K,repeat=2))
    if q == 3:
        a = mul[c][sigma[c]]
        u = next(x for x in K if mul[x][x]==a)
        assert u not in mid and c not in mid
        g = {add[x][mul[y][u]]:add[x][mul[y][c]] for x,y in product(mid,repeat=2)}
        assert len(g)==len(set(g.values()))==len(K)
        assert all(g[mul[u][x]]==mul[c][sigma[g[x]]] for x in K)
        move = {(x,y):(g[x],g[y]) for x,y in U}
    else:
        f = [add[x][mul[c][sigma[x]]] for x in K]
        assert set(f)==set(K)
        alpha = next(x for x in K if x not in mid)
        backward = {(add[x][y],add[mul[alpha][x]][mul[sigma[alpha]][y]]):(x,y)
                    for x,y in U}
        assert len(backward)==len(U)
        move = {(x,y):backward[f[x],f[y]] for x,y in U}
    assert set(move.values())==U
    vertical = frozenset((0,y) for y in K)
    twists = [[power(x,q**i) for x in K] for i in range(4)]

    def graph(z,i):
        return frozenset((x,mul[z][twists[i][x]]) for x in K)

    D = [{graph(z,i) for z in K} | {vertical} for i in range(4)]
    chosen = {graph(z,0 if norm[z] in (0,1) else 2) for z in K} | {vertical}
    extra = {frozenset(move[v] for v in col) for col in D[0]}
    for family in [*D,chosen,extra]:
        assert len(family)==len(K)+1 and all(len(col)==len(K) for col in family)
        assert set().union(*family)==U
    overlap = [len(extra & fam) for fam in D]
    print("q",q,"individual",overlap,"assigned",len(extra & chosen))
    assert overlap==([10,2,10,2] if q==3 else [17,0,2,0])
    assert len(extra & chosen)==(2*Q if q==3 else Q+3)


if __name__ == "__main__":
    verify(3,A,M,3)
    verify(4,[[x^y for y in range(256)] for x in range(256)],
           [[mul256(x,y) for y in range(256)] for x in range(256)],2)
