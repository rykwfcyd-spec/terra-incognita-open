"""Exact profile envelopes and bracketed equal-total constructions."""
from fractions import Fraction as F
from pathlib import Path
import csv


def advance(p):
    a,b,c = sum(p[:3])/3, sum(p[3:13])/10, sum(p[13:])/3
    return 5*((a+c)/2-b), a-c


def check(rows, totals, expected, twin):
    S = [sum(r[3:]) for r in rows]
    U = [sum(r) for r in rows]
    assert (sum(S),sum(U)) == totals
    caps = [F(s,u) for s,u in zip(S,U)]
    print(totals)
    def missing(p):
        assert all(0 < v <= c for c,v in zip(caps,p))
        return 1-sum(U)/sum(s/v for s,v in zip(S,p))
    for d in range(4):
        pos = [min(13,max(2+d,i%16+d*(i//16))) for i in range(32)]
        f = [min(c for c,j in zip(caps,pos) if j<=k) for k in range(2+d,14)]
        f[-1] = min(f[-1],4*f[0]/5)
        p = [f[j-2-d] for j in pos]
        x,a = advance(p[:16])
        y,b = advance(p[16:])
        assert a==b and (y-x)/a==F(d,2)
        answer = round(float(missing(p)),5)
        assert answer == expected[d]
        print(d,answer)
    g = [1-F(min(8,max(0,i-5)),40) for i in range(18)]
    lo,hi = F(0),F(1,20)
    print("maximum offset",float(hi))
    def diff(z):
        return sum(s*(1/(v+z)-1/u) for s,u,v in zip(S[16:],g,g[2:]))
    for _ in range(60):
        mid=(lo+hi)/2
        if diff(mid)>0:
            lo=mid
        else:
            hi=mid
    assert diff(lo)>=0>=diff(hi)
    for z in (lo,hi):
        f = g[:16]*2
        h = g[:16]+[v+z for v in g[2:]]
        r = min(c/max(i,j) for c,i,j in zip(caps,f,h))
        x,a=advance(h[:16])
        y,b=advance(h[16:])
        assert a==b==F(1,5) and (y-x)/a==1
        assert max(abs(i/j-1) for i,j in zip(f,h)) < F(1,25)
        for model in (f,h):
            assert round(float(missing([r*v for v in model])),5)==twin
    print("common omission",twin,"offset bracket",float(lo),float(hi))


if __name__=="__main__":
    with Path(__file__).with_name("counts.csv").open() as stream:
        rows=[list(map(int,r)) for r in csv.reader(stream)]
    assert len(rows)==64 and all(len(r)==7 and min(r)>=0 for r in rows)
    check(rows[:32],(9022,54523),[.08812,.09162,.09768,.10594],.13958)
    check(rows[32:],(7602,47075),[.11493,.14252,.15198,.16129],.20504)

import oracle
oracle.verify()
