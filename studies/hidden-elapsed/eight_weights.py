from itertools import permutations, product, groupby
from functools import lru_cache
from collections import Counter
from math import gcd, prod
@lru_cache(None)
def perms(ns):
    v=0
    ranges=[]
    for n in ns:
        ranges.append(range(v,v+n))
        v+=n
    ans=[]
    for a in product(*(permutations(r) for r in ranges)):
        p=sum(a,())
        if p==tuple(range(v)):continue
        f=[0]
        for j in p:
            f.extend([x+(1<<j) for x in f])
        ans.append(f)
    return ans
@lru_cache(None)
def rowsplits(counts):
    return sorted([(sum(c),c) for c in product(*(range(n+1) for n in counts))],reverse=True)
def antichain(cols,sizes=(),limit=6,code=()):
    d=len(sizes)
    if d and cols[0]:yield cols,sizes
    if d==limit:return
    numbers=Counter(cols)
    kinds=tuple(numbers)
    counts=tuple(numbers.values())
    for n,choice in rowsplits(counts):
        if n==0 or (d and n>sizes[-1]):continue
        common=(1<<d)-1; unions=0
        for v,t,x in zip(kinds,counts,choice):
            if x:common&=v
            if x<t:unions|=v
        if common or unions!=(1<<d)-1:continue
        C=tuple([v for v,t,x in zip(kinds,counts,choice) for _ in range(t-x)]+[v+(1<<d) for v,x in zip(kinds,choice) for _ in range(x)])
        S=sizes+(n,)
        ns=tuple(len(tuple(i)) for k,i in groupby(S))
        Y=code+(C,)
        def better(p):
            moved=[p[x] for x in C]
            for h in range(1,d+1):
                D=tuple(sorted(x&((1<<(h+1))-1) for x in moved))
                if D!=Y[h]:return D<Y[h]
            return False
        if not any(better(p) for p in perms(ns)):
            yield from antichain(C,S,limit,Y)
def feasible(A):
    # strict linear inequalities t[0]+...>0
    if not A: return True
    A=set(A)
    while len(next(iter(A)))>1:
        k=min(range(1,len(next(iter(A)))),key=lambda j:sum(t[j]>0 for t in A)*sum(t[j]<0 for t in A))
        L=[];R=[];B=set()
        for t in A:
            v=t[k]
            u=t[:k]+t[k+1:]
            if not v:
                B.add(u)
            elif v>0:L.append((v,u))
            else:R.append((-v,u))
        for a,p in L:
            for b,q in R:
                t=tuple(a*y+b*x for x,y in zip(p,q))
                if not any(t[1:]) and t[0]<=0:return False
                g=gcd(*t) or 1
                B.add(tuple(x//g for x in t))
        if not B:return True
        A=B
    return min(A)[0]>0
from math import lcm
def lform(u):
    d=lcm(*(int(x.denominator) for x in u))
    t=tuple(int(x*d) for x in u)
    g=gcd(*t) or 1
    return tuple(x//g for x in t)
def strict(S,groups,r):
    A=set()
    for (t,j),G in zip(S,groups):
        if G[0]!=(1<<r)-1:A.add(lform((t[0]-1,)+t[1:]))

        for (u,l),H in zip(S,groups):
            if any(x!=y and x&y==x for x in G for y in H):
                A.add(lform(tuple(x-y for x,y in zip(t,u))))
    return feasible(A)
from fractions import Fraction as F
def orbit(cols,sizes):
    kinds=tuple(dict.fromkeys(cols))
    n=len(kinds)
    parent=list(range(n))
    ns=tuple(len(tuple(g)) for v,g in groupby(sizes))
    D=Counter(cols)
    for p in perms(ns):
        if all(D[p[x]]==D[x] for x in kinds):
            for i,x in enumerate(kinds):
                j=kinds.index(p[x])
                a,b=parent[i],parent[j]
                if a!=b: parent=[b if x==a else x for x in parent]
    return tuple(tuple(x for i,x in enumerate(kinds) if parent[i]==j) for j in sorted(set(parent)))
def reduceeq(cols,sizes):
    groups=orbit(cols,sizes); r=len(sizes); m=len(cols)
    A=[[sum(cols.count(x) for x in G if (x>>j)&1) for G in groups]+[m] for j in range(r)]
    n=len(groups)
    mult=tuple(sum(cols.count(x) for x in G) for G in groups)
    piv=[];free=[]
    for i in range(n):
        a=len(piv)
        u=next((j for j in range(a,r) if A[j][i]),None)
        if u==None:
            free.append(i)
            continue
        piv.append(i)
        A[a],A[u]=A[u],A[a]
        for h in range(r):
            if h!=a and A[h][i]:
                w=[A[a][i]*x-A[h][i]*y for x,y in zip(A[h],A[a])]
                g=gcd(*w) or 1
                A[h]=[x//g for x in w]
    if any(b[-1] for b in A[len(piv):]):return
    sol=[]
    for j in range(n):
        if j in free:
            terms=(0,)+tuple(int(i==j) for i in free)
        else:
            row=A[piv.index(j)]
            terms=(F(row[-1],row[j]),)+tuple(F(-row[i],row[j]) for i in free)
        if terms[0]+sum(terms[1:])+(m-1)*sum(max(b,0) for b in terms[1:])<1:return
        sol.append((terms,mult[j]))
    if strict(sol,groups,r):return tuple(sorted(sol))
def enumerate7(m=7,r=6):
    unique=set()
    for C,S in antichain((0,)*m,limit=r):
        sol=reduceeq(C,S)
        if sol and sol not in unique:
            unique.add(sol)
            yield sol

from itertools import combinations
from math import inf
def vv(x,p):
    if not x:return inf
    def single(a):
        s=0
        while a%p==0:
            a//=p
            s+=1
        return s
    return single(x.numerator)-single(x.denominator)
def score(x):return 10*vv(x,2)+vv(x,3)+10*vv(x,5)
def mat(S,K):
    p=len(K)
    A=[list(f[1:])+[f[0]] for f,k in S]
    for j,x in enumerate(K):
        y=next((d for d in range(j,p) if A[x][d]),None)
        if y is None:return
        for row in A:
            row[y],row[j]=row[j],row[y]
        root=[F(t,A[x][j]) for t in A[x]]
        for row in A:
            val=row[j]
            if val:
                for h in range(p+1):
                    if h!=j:row[h]-=val*root[h]
                row[j]=F(val,A[x][j]) if row is not A[x] else row[j]
        A[x]=[int(i==j) for i in range(p+1)]
    return A
def upper(S,matrices,l):
    v=lambda x:vv(x,l)
    p=len(S[0][0])-1
    weights=[k for f,k in S]
    def bad(A,q):
        D=[min(a+b for a,b in zip(row,q)) for row in A]
        if all(x<inf for x in q):
            return sum(val*ww for val,ww in zip(D,weights))
        U=[j for j in range(p) if q[j]>=inf]
        W=v(sum(w for w,s in zip(weights,D) if s>=inf))
        out=-inf
        for j in U:
            bound=max((s+W-r[j]-v(w) for r,s,w in zip(A,D,weights) if s<inf),default=-inf)
            if bound>-inf:
                new=q[:];new[j]=bound
                out=max(out,bad(A,new))
        return out
    return max(bad([[v(x) for x in row] for row in B],[inf]*p+[0]) for B in matrices)
def risk(S):
    p=len(S[0][0])-1
    matrices=[t for K in combinations(range(len(S)),p) if (t:=mat(S,K)) is not None]
    return 10*upper(S,matrices,2)+upper(S,matrices,3)+10*upper(S,matrices,5)>=120

import numpy as np
def fullrank(m=7,threshold=120):
    pre=np.array(list(product((0,1),repeat=m)),np.int32)
    queries=0
    for s in range(1,33):
        z=range(-(-s//m),s+1)
        w=sorted(z,key=score,reverse=True)
        def go(l,j,c,k):
            if j==0:
                if k<=0 and gcd(*c,s)==1:yield c
                return
            for ix in range(l,len(w)):
                i=w[ix]
                if j*score(i)<k:break
                yield from go(ix,j-1,c+[i],k-score(i))
        for c in go(0,m,[],threshold+m*score(s)-m*score(m)):
            queries+=1
            a=pre[(pre@np.array(c,dtype=np.int32))==s]
            if len(a)<m or min(a.sum(0))==0:continue
            x=a.tolist()
            r=0
            for j in range(m):
                i=next((i for i in range(r,len(x)) if x[i][j]),None)
                if i is None:break
                x[i],x[r]=x[r],x[i]
                for h in range(r+1,len(x)):
                    x[h]=[a*x[r][j]-b*x[h][j] for a,b in zip(x[h],x[r])]
                r+=1
            if r==m:yield s,c
    print("full rank screened",queries)
F7=list(fullrank());print("full rank unresolved",len(F7),F7[:5])

import sympy as sy
def detpoly(sol):
    n=len(sol);p=len(sol[0][0])-1
    xs=sy.symbols('x:'+str(p)); ys=sy.symbols('y:'+str(n)); T=sy.Symbol('T')
    eqs=[sum(f[j+1]*k*y for (f,k),y in zip(sol,ys)) for j in range(p)]
    rel=next(iter(sy.linsolve(eqs,*ys)))
    sub=[y for y,z in zip(ys,rel) if z==y]
    cs=[sum(a*b for a,b in zip(f,(1,)+xs)) for f,k in sol]
    equations=[x*y-1 for x,y in zip(cs,rel)]
    V=xs+tuple(sub)
    G=sy.groebner(equations,*V,order='grevlex',domain=sy.QQ)
    if not G.is_zero_dimensional:
        if G.contains(sy.Integer(1)):return sy.Poly(1,T)
        raise ValueError(sol)
    lm=[tuple(f.LM(order=G.order)) for f in G.polys]
    def ok(d):return all(any(u>v for u,v in zip(x,d)) for x in lm)
    B=[(0,)*len(V)]
    for b in B:
        for j in range(len(V)):
            d=b[:j]+(b[j]+1,)+b[j+1:]
            if d not in B and ok(d):B.append(d)
    Z=[prod(x**a for x,a in zip(V,b)) for b in B]
    def action(x):
        mat=[]
        for y in Z:
            r=sy.Poly(G.reduce(x*y)[1],*V,domain=sy.QQ)
            mat.append([r.coeff_monomial(z) for z in B])
        return sy.Matrix(mat)
    mats=[sy.eye(len(B))]+[action(x) for x in xs]
    A=sy.eye(len(B))
    for f,k in sol:A*=sum((a*b for a,b in zip(f,mats)),sy.zeros(len(B)))**k
    return sy.Poly(A.charpoly(T).as_expr(),T,domain=sy.QQ)
def checkP(p):
    for q,m in p.factor_list()[1]:
        x=F(int(q.TC().as_numer_denom()[0])*int(q.LC().as_numer_denom()[1]),int(q.TC().as_numer_denom()[1])*int(q.LC().as_numer_denom()[0]))
        if score(x)>=120*q.degree() and any(a<0 for a in q.all_coeffs()) and any(a>0 for a in q.all_coeffs()):return False
    return True

counts=Counter();unresolved=[];dims=Counter();ranks=Counter()
for S in enumerate7():
    p=len(S[0][0])-1
    dims[p]+=1
    if not risk(S):continue
    counts[p]+=1
    P=detpoly(S)
    ranks[P.degree()]+=1
    if not checkP(P):
        unresolved.append((S,P))
        if len(unresolved)<6:print("unresolved",S,P,flush=True)
print("systems",dims,"residual",counts,"degrees",ranks,"unresolved",len(unresolved))
