from fractions import Fraction as F
def bound(m):
    h,k=m//2,m//4
    C=F(m**m,(m+1)**(m+1))
    q=F({8:340,9:387,10:360,11:400,13:340,15:340,19:340}.get(m,320),400)
    w=[F(1)]*(m+1)
    charge=total=F(0)
    for i in range(1,h+1):
        u,t=(9*q,3*q*q) if i<=k else (4,0)
        total+=w[i]*C*(u+t)
        charge+=w[i]*t
        w[2*i]-=w[i]*C*u
        if i<=k:
            w[4*i]-=w[i]*C*t
    assert min(w)>0 and sum(w[h+1:])>=charge
    return total
print(min(int(10**9*bound(m)) for m in range(8,34)))

from fractions import Fraction as F
def bound(m,q,p,r):
    C=F(m**m,(m+1)**(m+1)); n=m-6
    w=(1-9*q*C)/(1+C)
    u=3*q*q-2*p*w+p*p*w
    t=(1-2*p*w*C)/(1+C/2)
    v=(1-C*(u+1/r**2))/(1+n*C/3)
    L=2/r-1/r**2-u+1+t+v+n
    R=C*(9*q+w+2*p*w+t/2+u+1/r**2+n*v/3)
    valid=min(w,u,t,v,1-t,1-v,3*q*q-2*p*w,L)>=0
    return valid,R,L

for m,q,z,r in [(6,103,173,57),(7,114,181,53)]:
    valid,R,L=bound(m,F(q,100),F(z,100),F(r,100))
    assert valid
    print(m,int(10**9*R))

from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

def critical(H):
    # H gives twice the quadratic form, constant coordinate last.
    n=len(H)-1
    for j in range(n):
        if H[j][j]<=0:
            return None
        for i in range(j+1,n+1):
            H[i]=[x*H[j][j]-H[i][j]*y for x,y in zip(H[i],H[j])]
    x=[F(1)]*(n+1)
    for j in range(n-1,-1,-1):
        x[j]=-sum(H[j][l]*x[l] for l in range(j+1,n+1))/H[j][j]
    return x,H[n][n]

def certify(m,D,g,b,M,l):
    A=m**m
    B=(m+1)**(m+1)
    assert g*A>D*B and g<=b[0] and min(b)>=0 and l[0]==D
    assert len(l)==1<<m and min(l)>=0 and max(l)<=D
    assert critical([[r+t for r,t in zip(row,col)]+[0] for row,col in zip(M,zip(*M))]
                    + [[0]*(m+2)]) is not None
    count=0
    for mask in range(1,1<<m):
        active=[(mask>>j)&1 for j in range(m)]
        def P(w):
            e=w[-1]
            u=w[:-1]
            f=[i*z for i,z in zip(active,u[1:m]+[e])]+[e]
            v=[r*e+sum(a*z for a,z in zip(row,u)) for r,row in zip(b,M)]
            return (D*D*B*sum(active)*e*e
                  -g*((D-l[mask])*A*e+l[mask]*B*u[0])*e
                  -D*B*sum(vj*(fj-uj) for vj,fj,uj in zip(v,f,u)))
        assert P([0]*(m+1)+[1])>=0
        for flags in product(range(3),repeat=m):
            free=[j for j,v in enumerate(flags) if v==2]
            for moving in [False,True]:
                n=len(free)+int(moving)
                basis=[]
                for j in range(n+1):
                    e=int(j==n)
                    t=int(j==len(free))
                    y=[v*t if v<2 else int(j==free.index(i)) for i,v in enumerate(flags)]
                    basis.append(y+[t,e])
                diag=list(map(P,basis))
                H=[[P([x+y for x,y in zip(a,c)])-s-t
                    for c,t in zip(basis,diag)] for a,s in zip(basis,diag)]
                out=critical(H)
                if out is None:
                    continue
                x,val=out
                t=x[len(free)]
                if 0<=t<=1 and all(0<=v<=t for v in x[:len(free)]):
                    count+=1
                    assert val>=0,(m,mask,flags,moving,x)
    print(m,count)

for row in json.loads(Path(__file__).with_name("clock-matrices.json").read_text(encoding="utf-8-sig")):
    certify(**row)

from importlib.util import find_spec

# Extra elimination checks require SymPy.
if find_spec("sympy") is not None:
    import clock_weights
    import composite_weights
    import eight_weights
    assert not eight_weights.F7 and not eight_weights.unresolved
else:
    print("Symbolic enumeration requires SymPy. See the proof for the separate scripts.")
