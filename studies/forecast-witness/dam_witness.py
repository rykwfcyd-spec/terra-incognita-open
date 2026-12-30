"""Exact, independent feasibility check for the extremal trees in dam-witness.md.
Standard library only. A subtree is a tuple of (observed inflow, child) pairs.
"""
import argparse
from fractions import Fraction as Q
from functools import cache
import json
from pathlib import Path

CAP, MAX, STEP, INIT, PREV = 8, 16, 8, 5, 10


def prepend(a, child=()):
    return ((a, child),)


def merge(a,b):
    assert set(dict(a)).isdisjoint(dict(b))
    return a+b


@cache
def upper(h,z):
    if h==1:
        return prepend(24-z)
    other=prepend(6-z) if h==2 else (prepend(6-z,prepend(0)) if h==3 else prepend(6,lower(h-2,z)))
    return prepend(14,merge(upper(h-1,z),other))


@cache
def lower(h,z):
    assert h>=2
    if h==2:
        return prepend(6-z,prepend(22))
    return prepend(6,merge(lower(h-1,z),prepend(14,upper(h-2,z))))


def extremal(h):
    if h<1:
        raise ValueError('A positive horizon is required')
    if h==1:
        return prepend(20)
    if h==2:
        return upper(2,4)
    return prepend(9,merge(upper(h-1,4),lower(h-1,5)))


def leaves(node):
    if not node:
        yield ()
    for a,child in node:
        for tail in leaves(child):
            yield (a,)+tail


def remove_leaf(node,path):
    if not path:
        assert not node
        return None
    out=[]
    for a,nxt in node:
        sub=remove_leaf(nxt,path[1:]) if a==path[0] else nxt
        if sub is not None:
            out.append((a,sub))
    return tuple(out) if out else None


@cache
def project(node):
    # Continuous controls. Exact lower/upper bounds on x-j*u, indexed by j.
    lo,hi=[Q(0)],[Q(CAP)]
    for a,child in node:
        poly=project(child)
        if poly is None:
            return None
        l,b=poly
        while len(lo)<=len(l):
            lo.append(None)
            hi.append(None)
        for j in range(len(l)):
            if l[j]>b[j]:
                return None
            lo[0]=max(lo[0],l[j]-a)
            hi[0]=min(hi[0],b[j]-a+(j+1)*MAX)
            low=l[j]-a-(j+1)*STEP
            high=b[j]-a+(j+1)*STEP
            lo[j+1]=low if lo[j+1] is None else max(lo[j+1],low)
            hi[j+1]=high if hi[j+1] is None else min(hi[j+1],high)
            for k in range(len(l)):
                if j==k:
                    continue
                t=((k+1)*b[j]-(j+1)*l[k])/(k-j)-a
                if j<k:
                    hi[0]=min(hi[0],t)
                else:
                    lo[0]=max(lo[0],t)
    return tuple(lo),tuple(hi)


def real_ok(node):
    p=project(node)
    return p is not None and all(l<=INIT-j*PREV<=b for j,(l,b) in enumerate(zip(*p)))


# For the opposite direction, enumerate integer states directly, without using projection.
W=MAX+1
ALL=(1<<((CAP+1)*W))-1


def bit(x,u):
    return 1<<(x*W+u)


@cache
def predecessor(a,allowed):
    result=0
    while allowed:
        last=allowed & -allowed
        allowed-=last
        y,v=divmod(last.bit_length()-1,W)
        x=y-a+v
        if 0<=x<=CAP:
            low=max(0,v-STEP)
            high=min(MAX,v+STEP)
            result|=((1<<(high-low+1))-1)<<(x*W+low)
    return result


@cache
def integer_states(node):
    result=ALL
    for a,child in node:
        result&=predecessor(a,integer_states(child))
    return result


def policy(node,x=INIT,u=PREV):
    # One action per history, chosen after seeing that edge's inflow.
    moves={}
    for a,child in node:
        for v in range(max(0,u-STEP),min(MAX,u+STEP)+1):
            y=x+a-v
            if 0<=y<=CAP and integer_states(child)&bit(y,v):
                moves[a]=dict(release=v,storage=y,then=policy(child,y,v))
                break
        else:
            raise ValueError((x,u,a))
    return moves


def fibonacci(t):
    a,b=0,1
    for _ in range(t):
        a,b=b,a+b
    return a


def certify(h,dump=False):
    tree=extremal(h)
    words=list(leaves(tree))
    assert len(words)==fibonacci(h+1) and all(len(w)==h for w in words)
    assert not real_ok(tree)
    cases=[]
    for w in words:
        part=remove_leaf(tree,w) or ()
        assert integer_states(part)&bit(INIT,PREV),w
        if dump:
            cases.append(dict(omitted=w,decisions=policy(part)))
    if dump:
        p=Path(f'dam-witness-{h}.json')
        report=dict(horizon=h,capacity=CAP,max_release=MAX,max_change=STEP,initial_storage=INIT,
                    previous_release=PREV,forecasts=words,policies=cases)
        p.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(f'T={h}  leaves={len(words)}  full=impossible (real)  omissions={len(words)} feasible (integer)')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('horizons',nargs='+',type=int)
    parser.add_argument('--dump',action='store_true',help='Write a concrete policy for every deletion')
    args=parser.parse_args()
    for t in args.horizons:
        certify(t,args.dump)
