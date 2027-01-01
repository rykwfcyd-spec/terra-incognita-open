"""Power certificates for a fixed two-season experiment."""
from pathlib import Path
import csv
import numpy as np
from fractions import Fraction as Q
from collections import defaultdict
from functools import cmp_to_key
from math import log, floor
D=1<<31
U=1<<116
G=128
ALPHA=Q(1,20)


def shape(d,i):
    def h(x):return Q(1,2)-Q(min(8,max(0,x-5)),8)
    x=h(i+1)+Q(1-2*d,16)
    y=h(i+2*d)
    assert abs(x-y)==Q(1,16)
    return x,y



def design():
    with Path(__file__).with_name("design.csv").open() as f:
        raw=list(csv.reader(f))[1:]
    assert len(raw)==512
    rows=[]
    for name in ("spring","fall"):
        n=np.zeros((8,2,16),int)
        b=n.copy()
        for season,j,d,i,r,s in raw:
            if season==name:
                key=int(j),int(d),int(i)
                assert 0<=int(s)<=int(r) and not n[key]
                n[key],b[key]=int(r),int(s)
        assert n.min()>0
        N=[int(s.sum()) for s in n]
        mu=[Q(int(k.sum()),j) for k,j in zip(b,N)]
        a=[x*(1-x) for x in mu]
        mean=[sum(int(n[j,d,i])*sum(shape(d,i)) for d,i in np.ndindex(2,16))/(2*N[j]) for j in range(8)]
        k=int(b.sum())/sum(r*t*(Q(9,2)+h) for r,t,h in zip(N,a,mean))
        amplitude=[k*x for x in a]
        base=[p-r*h for p,r,h in zip(mu,amplitude,mean)]
        C=sum(x*y for x,y in zip(amplitude,N))/sum(N)
        M=sum(x*y for x,y in zip(base,N))/sum(N)
        assert C/(M+C/2)==Q(1,5)
        print(name,sum(N),int(b.sum()),*np.round([float(q) for q in (k,M,C)],6),flush=True)
        for j in range(8):
            mass=Q(0)
            for d,i in np.ndindex(2,16):
                count=int(n[j,d,i])
                val=int(b[j,d,i])
                p,q=[base[j]+amplitude[j]*t for t in shape(d,i)]
                assert 0<p<1 and 0<q<1
                mass+=count*(p+q)/2
                rows.append([name,j,d,i,count,val,p,q])
            assert mass==int(b[j].sum())
    return rows


def binom(n,p):
    """Lower bounds for all binomial masses in units of 1/U, by outward ratios from a mode."""
    x=p.numerator;y=p.denominator-x
    m=(n+1)*x//(x+y)
    lower=[0]*(n+1)
    lower[m]=U;total=U
    for step in [-1,1]:
        a=b=U
        for i in range(m,0 if step<0 else n,step):
            f,g=(i*y,(n-i+1)*x) if step==-1 else ((n-i)*x,(i+1)*y)
            assert 0<f<=g
            a=a*f//g
            b=(b*f+g-1)//g
            total+=b
            lower[i+step]=a
    ret=[v*U//total for v in lower]
    assert sum(ret)<=U
    return ret


def bounds(z):
    """Numerators L,H over the shared denominator den for r^z and r^(z+1)."""
    if z>=0:return (G+1)**z*G,(G+1)**(z+1),G**(z+1)
    return G**(-z),G**(-z-1)*(G+1),(G+1)**(-z)


def batches(n,p,q):
    # Record both an attainable coarsening and a more informative likelihood refinement.
    out=defaultdict(lambda:[0,0,0,0])
    for u,v in zip(binom(n,p),binom(n,q)):
        if min(u,v)*D<U:continue
        z=floor(log(v/u)/log(1+1/G))
        while True:
            l,h,den=bounds(z)
            if v*den<u*l:z-=1
            elif v*den>u*h:z+=1
            else:break
        # Nearest ratio for the lower bound. Relabeling a whole count is attainable.
        j=z+int(2*v*den>u*(l+h))
        out[j][0]+=u;out[j][1]+=v
        # Split the (u,v) submass into two pairs of exact likelihood ratio.
        for w,t,e in [(u*h-v*den,l,z),(v*den-u*l,h,z+1)]:
            assert w>=0
            out[e][2]+=w//(h-l)
            out[e][3]+=w*t//((h-l)*den)
    x=min(out);y=max(out)
    a=np.asarray([[t*D//U for t in out[j]] for j in range(x,y+1)],np.int64).T.copy()
    assert max(a.sum(1))<=D
    return x,a


def merge(first,second):
    x,a=first;y,b=second
    # Every convolution coefficient is nonnegative and at most D*D=2^62.
    c=np.array([np.convolve(u,v)//D for u,v in zip(a,b)])
    assert min(c.min(1))>=0 and max(c.sum(1))<=D
    use=np.flatnonzero(c.any(0))
    return x+y+int(use[0]),c[:,use[0]:use[-1]+1].copy()


B=10**8


def sort_grid(data,tag,fields):
    rows=[(int(r['index']),int(r[fields[0]]),int(r[fields[1]])) for r in data if r['season']==tag]
    total=[sum(v[k] for v in rows) for k in [1,2]]
    def cmp(a,b):
        z=a[1]*b[2]-b[1]*a[2]
        return (z>0)-(z<0)
    rank=sorted([r for r in rows if r[2]],key=cmp_to_key(cmp))
    return total,rank


def region(s,f,a,b):
    z=len(f)
    p=sum(v[1] for v in f)
    q=sum(v[2] for v in f)
    costs=[0]*4
    boundary=[]
    for i,u,v in s:
        def keep(m):
            _,r,w=f[m]
            return a*u*w+b*v*r<B*v*w
        while z and not keep(z-1):
            z-=1
            p-=f[z][1];q-=f[z][2]
        assert (not z or keep(z-1)) and (z==len(f) or not keep(z))
        boundary.append((i,z))
        costs=[k+h for k,h in zip(costs,[u*p,u*q,v*p,v*q])]
    return [Q(c,D**2) for c in costs],boundary



def verify():
    data=[]
    rows=design()
    for tag in ('spring','fall'):
        groups=defaultdict(int)
        for season,j,d,i,n,z,p,q in rows:
            if tag==season:
                groups[p,q]+=n
        assert len(groups)==144
        law=(0,np.full((4,1),D,np.int64))
        for (p,q),n in groups.items():
            law=merge(law,batches(n,p,q))
        off,x=law
        for i,(u,v,r,w) in enumerate(x.T):
            data.append(dict(index=off+i,lower0=u,lower1=v,split0=r,split1=w))
            data[-1]["season"]=tag
    for name,a,b in [('lower',159218849,214237984),('split',159063327,213985185)]:
        fields=(name+'0',name+'1')
        ts,s=sort_grid(data,'spring',fields)
        tf,f=sort_grid(data,'fall',fields)
        missing=[1-Q(x*y,D**2) for x in ts for y in tf]
        costs,_=region(s,f,a,b)
        if name=='lower':
            scale=min([Q(1)]+[(ALPHA-m)/h for m,h in zip(missing[:3],costs[:3]) if h])
            assert 0<=scale<=1 and all(scale*h+m<=ALPHA for m,h in zip(missing[:3],costs[:3]))
            lo=scale*costs[3]
        else:
            hi=missing[3]+costs[3]+Q(a,B)*(ALPHA-costs[1])+Q(b,B)*(ALPHA-costs[2])
    assert Q(3603,10000)<lo<=hi<Q(3611,10000)
    print("36.03% < optimal power < 36.11%",float(lo),float(hi))
