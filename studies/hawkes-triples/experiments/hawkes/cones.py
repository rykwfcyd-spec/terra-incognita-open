"""Exact conic subdivision for the three inequalities of the lag contrast."""
import itertools
import math
import sys
from collections import Counter

def forms(case):
    n = 4 if case == 0 else 3
    for i,j in itertools.combinations(range(n),2):
        yield lambda v,i=i,j=j: v[4]-v[i]-v[j]
    for i,j in itertools.permutations(range(n),2):
        yield lambda v,i=i,j=j: v[4]-2*v[i]-v[j]
    for i in range(1,n):
        yield lambda v,i=i: v[5]-v[i]
    for i,j in itertools.combinations(range(n),2):
        yield lambda v,i=i,j=j: v[5]-v[i]-v[j]
    for i,j,k in itertools.combinations(range(4),3):
        yield lambda v,i=i,j=j,k=k: v[i]+v[j]-v[k]

def initial(case):
    order = [0,1,2,3,4] if case == 0 else [0,1,2,4,3]
    v = []
    for i in range(6):
        ray = [0]*6
        for j in order[i:]:
            ray[j] = 1
        ray[5] = int(i==0 or i==5)
        v.append((tuple(ray),63^(1<<i)))
    return v

def split(rays, planes, ix=0):
    while ix<len(planes):
        key = planes[ix]
        bit = 1<<(6+ix)
        ix+=1
        p,m,h=[],[],[]
        for v,s in rays:
            t=key(v)
            if t==0:
                h.append((v,s|bit))
            elif t>0:
                p.append((v,s,t))
            else:
                m.append((v,s,-t))
        if ix==1 and not p:
            return
        if not p or not m:
            continue
        for a,aa,ka in p:
            for b,bb,kb in m:
                f=aa&bb
                if f.bit_count()<4:
                    continue
                if any(f&s==f and v!=a and v!=b for v,s in rays):
                    continue
                c=[ka*y+kb*x for x,y in zip(a,b)]
                g=math.gcd(*c)
                h.append((tuple(x//g for x in c), f|bit))
        yield from split(h+[(v,s) for v,s,k in p],planes,ix)
        if ix==1:
            return
        rays=h+[(v,s) for v,s,k in m]

    yield rays

def simplices(rays,dim=6):
    assert len(rays)>=dim
    if len(rays)==dim:
        yield tuple(v for v,s in rays)
        return
    faces = {}
    for i,(v,s) in enumerate(rays):
        while s:
            h=s&-s
            faces[h]=faces.get(h,0)|(1<<i)
            s-=h
    full=(1<<len(rays))-1
    tops=[]
    for f in sorted(set(faces.values()),key=int.bit_count,reverse=True):
        if f!=full and f.bit_count()>=dim-1 and not any(f&g==f for g in tops):
            tops.append(f)
    def cost(i):
        return sum((h.bit_count()+2-dim)**2 for h in tops if not h>>i&1)
    i=min(range(len(rays)),key=cost)
    for h in tops:
        if not h>>i&1:
            sub=[v for j,v in enumerate(rays) if h>>j&1]
            for part in simplices(sub,dim-1):
                yield (rays[i][0],)+part

def build(case,out=None):
    hist=Counter()
    count=bound=0
    for region in split(initial(case),list(forms(case))):
        hist[len(region)]+=1
        for simplex in simplices(region):
            count+=1
            vals=sum(simplex,())
            bound=max(bound,*vals)
            if out is not None:
                print(*vals,file=out)
    print('case',case,'cells',sum(hist.values()),'rays per cell',hist,
          'simplices',count,'max coordinate',bound)

if __name__=='__main__':
    for i in range(2):
        if len(sys.argv)>1:
            with open(sys.argv[1]+str(i)+'.dat','w',encoding='ascii') as out:
                build(i,out)
        else:
            build(i)
