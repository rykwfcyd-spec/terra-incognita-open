import numpy as np
import sympy as sy
from scipy.optimize import linprog
from math import sqrt

def shapes(p,q,d):
    n=(q-p)//2
    B=((p-2)*q+p)//2
    K=n+1+d
    L=B-2-3*d
    if L<0:return
    for S in range(3):
        for G in range(2):
            for U in range(p):
                R=2*(p*q-1-q*(S+U))-q*G
                if R<0:break
                w=(R*pow(4,-1,p))%p
                for D in range(w,d+1,p):
                    for E in range(G,d+1,2):
                        y=(R-4*D-p*E)//(2*p)
                        if y<0:break
                        assert (R-4*D-p*E)==2*p*y
                        a=max(0,-((L-y)//p));b=min(K,y//p)
                        if a<=b:
                            yield (1,int(S==0),int(S==2),G,U,D,E,a)
                            if a<b:yield (1,int(S==0),int(S==2),G,U,D,E,b)

def rhs(p,q,d):
    n=(q-p)//2
    B=((p-2)*q+p)//2
    K=n+1+d
    R=sy.Rational
    return sy.Matrix([[1,0],[R(1,2),-R(1,2)],[R(1,2),-R(1,2)],[R(2*n,q),0],
                [R(B,q),0],[R(d,2),0],[R(2*d,p),0],[R(K,p*p),0]])

def witness(p,q,rows,A):
    if not rows:return
    m=np.array(rows).T
    b=np.array(A,float)@np.array([1,sqrt(p/q)])
    sol=linprog(np.zeros(len(rows)),A_eq=m,b_eq=b,bounds=(0,None),method='highs')
    if not sol.success:return
    basis=[u for u,z in zip(rows,sol.x) if z>1e-10]
    M=sy.Matrix(basis).T
    try:
        res,pars=M.gauss_jordan_solve(A)
    except ValueError:return
    def nonneg(a,b):
        if a>=0 and b>=0:return True
        if a>=0:return a*a*q>=b*b*p
        return b>0 and b*b*p>=a*a*q
    if pars.rows or not all(nonneg(a,b) for a,b in res.tolist()):return
    assert M*res==A
    return basis

def find(p,q):
    for d in range(1,2*p+5):
        if 2*d*q<p*(q-p):continue
        rows=list(shapes(p,q,d))
        if witness(p,q,rows,rhs(p,q,d)):return d

extras={
    (3,11): [(4,2),(6,3),(11,2),(22,3),(9,2),(18,3),(33,2)],
    (3,13): [(6,6),(26,8),(9,5),(18,1)],
    (3,15): [(4,2),(6,3),(30,9),(9,8),(18,1)],
    (3,17): [(3,1),(6,7),(17,6),(34,4),(18,8)],
    (3,19): [(6,9),(38,11),(9,8),(18,1)],
    (3,21): [(4,2),(6,6),(42,12),(9,11),(18,1)],
    (3,25): [(6,12),(50,14),(9,11),(18,1)],
    (3,27): [(4,2),(6,9),(27,1),(54,14),(9,13),(18,2)],
    (5,7): [(4,3),(5,1),(10,4),(7,1),(14,12),(25,2),(50,3)],
    (5,9): [(4,4),(10,6),(9,1),(18,15),(25,5),(50,2)]
}

def attempt(p,q,T):
    n=(q-p)//2
    m=p*q-1
    R=sy.Rational
    assert all(v>=2 and r>=1 for v,r in T)
    assert q+n+sum(r for v,r in T)==m
    assert R(2*q,q-p)**n * sy.prod(R(v,2)**r for v,r in T) == R(
        p**(p*((q-1)//2))*q**(q*((p-1)//2)),(q-p)**n)
    rhs=sy.Matrix([[1,0],[R(1,2),-R(1,2)],[R(1,2),-R(1,2)],[R(2*n,2*q),0]]+
                [[R(2*r,v),0] for v,r in T[:-1]])
    rows=[]
    ordered=sorted(range(len(T)),key=lambda j:-T[j][0])
    cnt=[0]*len(T)
    def rec(h,tot):
        if h==len(ordered):
            if not tot:yield tuple(cnt[:-1])
            return
        j=ordered[h]
        w,r=T[j]
        for l in range(0,min(r,tot//w)+1):
            cnt[j]=l
            yield from rec(h+1,tot-w*l)
    for S in range(3):
        for G in range(2):
            tot=2*(m-q*S)-2*q*G
            for l in rec(0,tot):
                rows.append((1,int(S==0),int(S==2),G)+l)
    return witness(p,q,rows,rhs)

counts=[0,0,0]
for p in (3,5,7,11,13,17,19,23,29,31):
    for q in range(p+2,81,2):
        if (p,q) in ((3,5),(3,7),(3,9)):
            counts[0]+=1
        elif (p,q) in extras:
            assert attempt(p,q,extras[p,q]),(p,q)
            counts[1]+=1
        else:
            assert find(p,q),(p,q)
            counts[2]+=1
print(counts)
