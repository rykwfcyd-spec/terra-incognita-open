"""Long-run repair costs on 50 to 200 variables with rules that expire. Needs numba.

python large.py check       compares the search with a full listing on small systems
python large.py out.json    the runs behind large.npz: columns of cost are a random smallest repair, the smallest repair with the most
                            free variables, and one extra change when it frees at least 3, 5 or 7 more variables
"""
import sys, json, itertools
import numpy as np, numba as nb
CAP=60000; HS=1<<18; DMAX=8
@nb.njit
def flip(v,x,V,sg,occ,no,cnt,viol,pos,nv):
    x[v]^=1
    for k in range(no[v]):
        c=occ[v,k]
        for l in range(3):
            if V[c,l]==v:
                if x[v]==sg[c,l]:
                    cnt[c]+=1
                    if cnt[c]==1:
                        p=pos[c]; nv-=1; q=viol[nv]; viol[p]=q; pos[q]=p; pos[c]=-1
                else:
                    cnt[c]-=1
                    if cnt[c]==0: viol[nv]=c; pos[c]=nv; nv+=1
    return nv
@nb.njit
def freevars(x,V,sg,cnt,act,mark,stamp):
    n=len(x); f=n
    for c in range(len(cnt)):
        if act[c] and cnt[c]==1:
            for l in range(3):
                v=V[c,l]
                if x[v]==sg[c,l] and mark[v]!=stamp: mark[v]=stamp; f-=1
    return f
@nb.njit
def search(D,x,V,sg,occ,no,cnt,viol,pos,nv,act,keys,table,mark,st,sols,Fs):
    """List all sets of exactly D changes after which every rule holds."""
    n=len(x); ns=0; path=np.empty(D+1,np.int64); it=np.zeros(D+1,np.int64); cl=np.full(D+1,-2,np.int64); inp=np.zeros(n,np.uint8)
    used=np.empty(CAP,np.int64); d=0; h=0; over=False
    while True:
        if d==D:
            if nv==0:
                j=h&(HS-1); seen=False
                while table[j]!=0:
                    if table[j]==h: seen=True;break
                    j=(j+1)&(HS-1)
                if not seen:
                    if ns<CAP:
                        table[j]=h; used[ns]=j; st[0]+=1; Fs[ns]=freevars(x,V,sg,cnt,act,mark,st[0])
                        for k in range(D): sols[ns,k]=path[k]
                        ns+=1
                    else: over=True
            d-=1
            if d<0: break
            v=path[d]; nv=flip(v,x,V,sg,occ,no,cnt,viol,pos,nv); inp[v]=0; h^=keys[v]; continue
        if cl[d]==-2: cl[d]=viol[0] if nv>0 else -1; it[d]=0
        lim=3 if cl[d]>=0 else n; moved=False
        while it[d]<lim:
            v=V[cl[d],it[d]] if cl[d]>=0 else it[d]; it[d]+=1
            if inp[v]: continue
            path[d]=v; inp[v]=1; h^=keys[v]; nv=flip(v,x,V,sg,occ,no,cnt,viol,pos,nv); d+=1
            if d<D: cl[d]=-2
            moved=True; break
        if not moved:
            cl[d]=-2; d-=1
            if d<0: break
            v=path[d]; nv=flip(v,x,V,sg,occ,no,cnt,viol,pos,nv); inp[v]=0; h^=keys[v]
    for k in range(ns): table[used[k]]=0
    return ns,over
@nb.njit
def pick(Fs,ns):
    b=-1;k=0;r=0
    for i in range(ns):
        if Fs[i]>b: b=Fs[i];k=1;r=i
        elif Fs[i]==b:
            k+=1
            if np.random.randint(k)==0: r=i
    return b,r
@nb.njit
def simulate(n,m,burn,T,seed,theta):
    np.random.seed(seed); P=len(theta); M=m+1
    keys=np.empty(n,np.int64)
    for i in range(n): keys[i]=(np.random.randint(1,1<<30)<<32)|np.random.randint(1,1<<31)
    V=np.zeros((M,3),np.int64); sg=np.zeros((M,3),np.uint8); act=np.zeros(M,np.uint8); occ=np.zeros((n,M),np.int64); no=np.zeros(n,np.int64)
    X=np.zeros((P,n),np.uint8); s0=np.random.randint(0,2,n)
    for p in range(P):
        for i in range(n): X[p,i]=s0[i]
    cnt=np.zeros((P,M),np.int64); viol=np.zeros((P,M),np.int64); pos=np.full((P,M),-1,np.int64)
    table=np.zeros(HS,np.int64); mark=np.zeros(n,np.int64); st=np.zeros(1,np.int64); sols=np.zeros((CAP,DMAX+1),np.int64); Fs=np.zeros(CAP,np.int64); s2=np.zeros((CAP,DMAX+1),np.int64); F2=np.zeros(CAP,np.int64)
    cost=np.zeros(P); cost2=np.zeros(P); Fm=np.zeros(P); extra=np.zeros(P); rej=0; ov=0; new=np.zeros((P,DMAX+1),np.int64); nn=np.zeros(P,np.int64)
    for t in range(m+burn+T):
        slot=t%M
        if t>=m:   # the oldest rule expires
            o=(t-m)%M; act[o]=0
            for l in range(3):
                v=V[o,l]
                for k in range(no[v]):
                    if occ[v,k]==o: no[v]-=1; occ[v,k]=occ[v,no[v]]; break
        while True:
            a=np.random.randint(n);b=np.random.randint(n);c=np.random.randint(n)
            while b==a: b=np.random.randint(n)
            while c==a or c==b: c=np.random.randint(n)
            V[slot,0]=a;V[slot,1]=b;V[slot,2]=c
            for l in range(3): sg[slot,l]=np.random.randint(2); v=V[slot,l]; occ[v,no[v]]=slot; no[v]+=1
            act[slot]=1; ok=True
            for p in range(P):
                k=0
                for l in range(3): k+=X[p,V[slot,l]]==sg[slot,l]
                cnt[p,slot]=k; pos[p,slot]=-1; nn[p]=0
                if k>0: continue
                viol[p,0]=slot; pos[p,slot]=0; ns=0; d=0
                while ns==0 and d<DMAX:
                    d+=1; ns,o1=search(d,X[p],V,sg,occ,no,cnt[p],viol[p],pos[p],1,act,keys,table,mark,st,sols,Fs); ov+=o1
                if ns==0: ok=False
                else:
                    f,r=pick(Fs,ns)
                    if theta[p]<0: r=np.random.randint(ns)
                    nn[p]=d
                    for k in range(d): new[p,k]=sols[r,k]
                    if theta[p]>0:
                        n2,o1=search(d+1,X[p],V,sg,occ,no,cnt[p],viol[p],pos[p],1,act,keys,table,mark,st,s2,F2); ov+=o1; f2,r2=pick(F2,n2)
                        if n2>0 and f2>=f+theta[p]:
                            nn[p]=d+1
                            for k in range(d+1): new[p,k]=s2[r2,k]
            if ok: break
            rej+=t>=m+burn; act[slot]=0
            for l in range(3): no[V[slot,l]]-=1
        for p in range(P):
            nv=1 if nn[p]>0 else 0
            for k in range(nn[p]): nv=flip(new[p,k],X[p],V,sg,occ,no,cnt[p],viol[p],pos[p],nv)
            assert nv==0
            if t>=m+burn:
                cost[p]+=nn[p]; cost2[p]+=nn[p]**2; st[0]+=1; Fm[p]+=freevars(X[p],V,sg,cnt[p],act,mark,st[0])/n
    return cost/T,cost2/T,Fm/T,rej/T,ov,X[0].copy(),V,sg,act
def job2(a):
    n,al,s=a; m=int(round(al*n)); r=simulate(n,m,6*m,400*m,s,np.array([-1,0,3,5,7])); return [n,al,s,*[r[i].tolist() for i in range(3)],float(r[3]),int(r[4])]
def check():
    rng=np.random.default_rng(1); bad=0; tot=0
    for rep in range(300):
        n=10;m=int(rng.integers(15,36)); x=rng.integers(0,2,n).astype(np.uint8); V=np.zeros((m,3),np.int64); sg=np.zeros((m,3),np.uint8)
        for c in range(m):
            while True:
                V[c]=rng.choice(n,3,replace=False); sg[c]=rng.integers(0,2,3)
                if c==m-1 or (x[V[c]]==sg[c]).any(): break
        sg[m-1]=1-x[V[m-1]]
        occ=np.zeros((n,m),np.int64);no=np.zeros(n,np.int64)
        for c in range(m):
            for v in V[c]: occ[v,no[v]]=c;no[v]+=1
        ok=lambda y:all((y[V[c]]==sg[c]).any() for c in range(m))
        sets={k:[] for k in range(1,11)}
        for z in range(1,1<<n):
            y=x^np.array([(z>>i)&1 for i in range(n)],np.uint8)
            if ok(y): sets[bin(z).count('1')].append((z,sum(ok(y^np.eye(n,dtype=np.uint8)[i]) for i in range(n))))
        d0=next((k for k in range(1,9) if sets[k]),None)
        if d0 is None or d0>7: continue
        keys=rng.integers(1,2**62,n);table=np.zeros(HS,np.int64);sols=np.zeros((CAP,9),np.int64);Fs=np.zeros(CAP,np.int64)
        for D in range(1,d0+2):
            cnt=np.array([(x[V[c]]==sg[c]).sum() for c in range(m)]);viol=np.zeros(m,np.int64);viol[0]=m-1;pos=np.full(m,-1);pos[m-1]=0
            ns,_=search(D,x.copy(),V,sg,occ,no,cnt,viol,pos,1,np.ones(m,np.uint8),keys,table,np.zeros(n,np.int64),np.zeros(1,np.int64),sols,Fs)
            got=sorted((sum(1<<int(v) for v in sols[i,:D]),int(Fs[i])) for i in range(ns)); tot+=1; bad+=got!=sorted(sets[D])
    print(tot,'cases,',bad,'differ')
if __name__=='__main__':
    if sys.argv[1]=='check': check()
    else:
        from multiprocessing import Pool
        jobs=[(n,al,50000000+1000*n+int(al*10)*100000+s) for n in (200,100,50) for al in (3.5,3.,2.5) for s in range({50:480,100:240,200:120}[n])]
        with Pool() as p: json.dump(p.map(job2,jobs,chunksize=1),open(sys.argv[1],'w'))
