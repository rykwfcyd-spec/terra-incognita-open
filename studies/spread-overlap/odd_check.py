"""Cubic example: enumerate the underlying fields by conjugating every basis."""
from collections import Counter
from itertools import permutations,product


def add(x,y):
    return sum((x//b+y//b)%3*b for b in (1,3,9))


def mul(x,y):
    z = 0
    for b in (9,3,1):
        z = add(3*(z%9),4*(z//9))  # t^3=t+1
        for _ in range(y//b%3):
            z = add(z,x)
    return z


K = range(27)
A = [[add(x,y) for y in K] for x in K]
P = [[mul(x,y) for y in K] for x in K]
assert all(set(row)==set(K) for row in P[1:])
cube = [P[x][P[x][x]] for x in K]


def all_fields():
    fields = set()
    bases = 0
    for x,y,z in permutations(range(1,27),3):
        g = [A[P[x][b%3]][A[P[y][b//3%3]][P[z][b//9]]] for b in K]
        if len(set(g))!=27:
            continue
        bases += 1
        inv = [0]*27
        for i,b in enumerate(g):
            inv[b] = i
        fields.add(frozenset(tuple(g[P[b][j]] for j in inv) for b in K))
    assert bases==11232 and len(fields)==144
    fields.discard(frozenset(map(tuple,P)))
    assert len(fields)==143
    return fields


def image(v,w,c,j):
    g = [None]*27
    for x in K:
        y = P[c][cube[x] if j==1 else cube[cube[x]]]
        # The ordered axes go to slopes v,w. None denotes infinity.
        if w is None:
            a,b = x,A[P[v][x]][y]
        else:
            a,b = A[x][y],A[P[v][x]][P[w][y]]
        if g[a] is not None:
            return None
        g[a] = b
    return tuple(g)


def run():
    fields = all_fields()
    alpha = 3
    # Fractional transformations over GF(3) act regularly on K minus GF(3).
    orbit = set()
    for a,b,c,d in product(range(3),repeat=4):
        if (a*d-b*c)%3:
            numerator = A[a][P[b][alpha]]
            denominator = A[c][P[d][alpha]]
            orbit.add(P[denominator].index(numerator))
    assert orbit == set(range(3,27))
    cases = [(0,None)] + [(alpha,w) for w in [None,*K] if w!=alpha]
    report = Counter()
    single_axis = []
    for v,w in cases:
        choices = {(c,j):image(v,w,c,j) for c in range(1,27) for j in (1,2)}
        kind = ("both" if v==0 else "one" if w is None or w<3 else
                "conjugate" if w in (cube[v],cube[cube[v]]) else "separate")
        for E in fields:
            hits = [(c,j) for (c,j),graph in choices.items() if graph in E]
            report[kind,len(hits)] += 1
            if v==alpha and w is None and hits:
                single_axis.extend(hits)
            assert len(hits)<=(0 if kind=="both" else 1 if kind!="separate" else 2)
            if len(hits)==2:
                assert sum(j for c,j in hits)==3
    print("conjugate fields except the ordinary one",len(fields))
    print("ordered axis placements after normalization",len(cases))
    print("counts",sorted(report.items()))
    print("one axis example v=t w=infinity",sorted(single_axis))
    assert (1,1) in single_axis and sum(report.values())==4004


def two_extra():
    # K=GF(125), v=t, t^3+t^2-t+1=0.  C(x,y)=(x+y,t(x-y)).
    V = range(125)
    def plus(x,y):
        return sum((x//b+y//b)%5*b for b in (1,5,25))
    def times(x,y):
        z = 0
        for b in (25,5,1):
            top,z = z//25,5*(z%25)
            for _ in range(top):
                z = plus(z,109)
            for _ in range(y//b%5):
                z = plus(z,x)
        return z
    A5 = [[plus(x,y) for y in V] for x in V]
    M5 = [[times(x,y) for y in V] for x in V]
    assert all(set(row)==set(V) for row in M5[1:])
    fifth = [M5[x][M5[M5[x][x]][M5[x][x]]] for x in V]
    norm = [M5[x][M5[fifth[x]][fifth[fifth[x]]]] for x in V]
    def coordinate(x,y):
        return A5[x][y],M5[5][A5[x][M5[4][y]]]
    def graph(c,j):
        return frozenset(coordinate(x,M5[c][(x,fifth[x],fifth[fifth[x]])[j]]) for x in V)
    H = dict(graph(3,1))
    assert len(H)==125
    vertical = frozenset((0,y) for y in V)
    T = {vertical}
    for a,b,d in product(range(5),repeat=3):
        T.add(frozenset((x,plus(M5[a][x],plus(M5[b][H[x]],M5[d][H[H[x]]]))) for x in V))
    assert len(T)==126 and set().union(*T)==set(product(V,repeat=2))
    hits = [[(c,norm[c]) for c in range(1,125) if graph(c,j) in T] for j in range(3)]
    assert len(hits[0])==6 and set(n for c,n in hits[0])=={1,4}
    assert hits[1:]==[[(3,2)],[(2,3)]]
    print("Q=5 extra pair with their norms",hits)


if __name__ == "__main__":
    run()
    two_extra()
