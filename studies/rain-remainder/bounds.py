"""Attainable difference in detected weak events, short minus long dry intervals.
Rain sequence, tip totals and arbitrary nonnegative losses are simultaneous.
Water unit is .0001 mm. Strict inequalities are preserved on continuous amounts.
"""
from dataclasses import dataclass
from math import gcd

from rain_remainder import chains,dataset



@dataclass
class ResidualPath:
    low: int
    high: int
    prev: object = None
    l: int = 0
    u: int = 0
    off: int = 0
    effect: int = 0


def solve_chain(a,seq,weights,margin,extra=1):
    t = round(a.tip*10000)
    paths = {(0,0):ResidualPath(0,t)}
    for (e,x,z),w in zip(seq,weights):
        width = margin+extra*z     # extra=1 means 10% of larger, in the finer unit
        lo,hi = max(0,10*x-width),10*z+width
        updated = {}
        for (cost,score),p in paths.items():
            for off,l,u in [(0,lo,hi),(1,0,(e.m+1)*t)]:
                if w and e.m==1:
                    options = [(max(l,t),u,0)]
                    if l<t:
                        options.append((l,min(u,t),w))
                else:
                    options = [(l,u,0)]
                for left,right,delta in options:
                    low,high = max(0,left-e.m*t),min(t,p.high+right-e.m*t)
                    if left>right or low>=high:
                        continue
                    key = cost+off,score+delta
                    if key not in updated or updated[key].high<high:
                        updated[key] = ResidualPath(low,high,p,left,right,off,delta)
        paths = updated
    # The last residual does not constrain a different chain.
    best = {}
    for (cost,score),p in paths.items():
        if score not in best or cost<best[score][0]:
            best[score] = cost,p
    return best


def whole(rows,margin=500,extra=1):
    ns = sum(i>0 and e.x<a.tip and e.gap<6 for a,seq in rows for i,(e,x,z) in enumerate(seq))
    nl = sum(i>0 and e.x<a.tip and e.gap>=48 for a,seq in rows for i,(e,x,z) in enumerate(seq))
    assert min(ns,nl)>0
    unit = gcd(ns,nl)
    denom = ns*nl//unit
    sol = {0:(0,[])}
    forced,hitlong = [],0
    for a,seq in rows:
        coeff = []
        for i,(e,x,z) in enumerate(seq):
            w = 0
            if i>0 and e.x<a.tip:
                if e.gap<6:
                    w = nl//unit
                    if e.m==1:
                        forced.append(round(a.tip*10000)-(10+extra)*z)
                if e.gap>=48:
                    w = -ns//unit
                    hitlong += int(e.m==1)
            coeff.append(w)
        d = solve_chain(a,seq,coeff,margin,extra)
        joined = {}
        for k,(v,history) in sol.items():
            for k2,(v2,p) in d.items():
                key = k+k2
                if key not in joined or joined[key][0]>v+v2:
                    joined[key] = v+v2,history+[p]
        sol = joined
    e0 = min(v for v,p in sol.values())
    scores = [k for k,(v,p) in sol.items() if v==e0]
    smin,smax = min(scores),max(scores)
    def cost_if(ok):
        return min((v for k,(v,p) in sol.items() if ok(k)),default=None)
    stats = dict(short=ns,long=nl,short_one=len(forced),long_one=hitlong,
                 short_forced=sum(x>margin for x in forced),exceptions=e0,
                 denominator=denom,lower=smin,upper=smax,
                 allow_nonpositive=cost_if(lambda k:k<=0),allow_reverse=cost_if(lambda k:k<0))
    return stats,sol
