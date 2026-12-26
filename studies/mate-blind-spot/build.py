"""Scores for attack and pairs of positions for defence. Run after extract.py: python build.py early, then python build.py late. No names are written to data.npz."""
from pathlib import Path
import sys
import numpy as np
from scipy.special import expit
import duckdb

D=Path('data')
db=duckdb.connect(config={'threads':6})
db.execute("set enable_progress_bar=false")
rng=np.random.default_rng(201704)
# Exact comparisons use the first occurrence of the game's position key.
def read(phase):
    wanted=22 if phase=='early' else 24
    assert len(list(D.glob(phase+'*.txt')))==wanted
    print(phase,'games seen, parsed, rejected',np.sum([np.loadtxt(f,dtype=int) for f in D.glob(phase+'*.log')],axis=0),flush=True)
    cols=','.join(f'column{i:02}::integer' for i in [1,*range(4,26)])
    sql=f"""with games as (
    select column00 as who,column02, column03,{','.join('column%02d'%i for i in [1,*range(4,26)])}
    from read_csv('data/{phase}*.txt',delim=' ',header=false,all_varchar=true,quote='')
    where column00 in (select who from players)
    qualify row_number() over(partition by column00,column03 order by column01::int,column02,column25::int,column26)=1)
    select id,{cols} from games join players using(who) order by id,column01::int,column02,column25::int,column03"""
    a=db.execute(sql).fetchnumpy()
    return np.stack(list(a.values()),axis=1).astype(np.int32)

db.execute("""create table players as select column0 as who, row_number() over(order by column0)-1 as id from
 read_csv('data/eligible',header=false,all_varchar=true)""")
N=db.execute('select count(*) from players').fetchone()[0]
def sumid(i,x):return np.bincount(i,weights=x,minlength=N)
def rate(i,x,w):return sumid(i,x*w)/np.maximum(1,sumid(i,w))
def std(x):return (x-x.mean(0))/np.maximum(x.std(0),1e-7)
def cov(a):
    i,day,t,y,elo,opp,clock,base,inc,moves,risky,k,l=a[:,:13].T
    col=[elo,opp,np.log1p(clock),clock<=5,np.log1p(base),np.log1p(inc),np.log(moves),a[:,23],*a[:,13:23].T]
    for sq in (k,l):
        f,r=sq%8,sq//8
        col.extend([np.minimum(f,7-f),np.minimum(r,7-r),np.isin(f,[0,7]),np.isin(r,[0,7]),f>=4,r>=4])
    col.extend([np.maximum(abs(k%8-l%8),abs(k//8-l//8)),risky/moves,np.log((risky+.5)/(moves-risky+.5))])
    return np.column_stack(col)

def fit(X,y,w=None,start=None):
    b=np.zeros(X.shape[1]) if start is None else start.copy()
    eye=np.eye(len(b))*1e-5
    if w is None:w=np.ones(len(y))
    for step in range(35):
        p=expit(X@b)
        delta=np.linalg.solve(X.T@((w*p*(1-p))[:,None]*X)+eye,X.T@(w*(y-p))-eye@b)
        b+=delta
        if max(abs(delta))<1e-7:return b
    raise ArithmeticError('logistic fit failed to converge')

def early():
    a=read('early')
    i,day,t,y=a[:,:4].T
    nums=np.stack([sumid(i,t==k) for k in (0,1)],axis=1)
    assert nums.min()>0
    elo=rate(i,a[:,4],np.ones(len(a)))
    group=np.random.default_rng(17).permutation(N)%5
    pred=np.zeros(len(a))
    for k in (0,1):
        sel=t==k
        X=np.column_stack([np.ones(sel.sum()),std(np.column_stack([cov(a[sel]),np.log1p(nums[i[sel]])]))])
        cond=group[i[sel]]
        u=y[sel]
        print('attack',k,len(u),u.sum(),flush=True)
        p=np.empty(len(u))
        for f in range(5):
            train=cond!=f
            p[~train]=expit(X[~train]@fit(X[train],u[train]))
        pred[sel]=p
    def bias(mask):
        return rate(i,y-pred,mask&(t==1))-rate(i,y-pred,mask&(t==0))
    np.savez(D/'scores.npz',a=bias(day<=7),b=bias(day>7),full=bias(day>0),elo=elo,nums=nums)
    print('attack complete',N,len(i),flush=True)

def late():
    z=np.load(D/'scores.npz')
    rows=read('late')
    i,day,t,y=rows[:,:4].T
    counts=np.stack([sumid(i,t==k) for k in (0,1)],axis=1)
    ok=counts.min(1)>0
    ids=np.flatnonzero(ok)
    print('both defence types',len(ids),'of',N,'total usable positions',len(rows),flush=True)
    for k in (0,1):
        mask=ok[i]&(t==k)
        print('defence',k,mask.sum(),y[mask].sum())
    score=np.zeros(N)
    score[ok]=std(z['full'][ok])
    # Within each player, the first position of one type is paired with the first of the other, and so on, without looking at the outcome.
    period=day<=21
    v=[]
    for k in (0,1):
        idx=np.flatnonzero(period&ok[i]&(t==k))
        n=np.bincount(i[idx],minlength=N)
        sizes=n if k==0 else np.minimum(sizes,n)
        v.append(idx)
    people=np.repeat(np.arange(N),sizes)
    rank=np.arange(len(people))-np.repeat(np.cumsum(sizes)-sizes,sizes)
    near,far=[idx[np.searchsorted(i[idx],people)+rank] for idx in v]
    dis=y[near]!=y[far]
    near,far,j=near[dis],far[dis],people[dis]
    X=np.column_stack([cov(rows[far])-cov(rows[near]),np.log1p(z['nums'][j]),z['elo'][j]])
    new=np.random.default_rng().permutation(len(ids)); number=np.zeros(N,int); number[ids]=new
    order=np.argsort(number[j],kind='stable'); back=ids[np.argsort(new)]
    table=[[int(((t==k)&ok[i]).sum()),int(y[(t==k)&ok[i]].sum())] for k in (0,1)]
    np.savez_compressed('data.npz',week1=z['a'][back].astype('f4'),week2=z['b'][back].astype('f4'),both=z['full'][back].astype('f4'),
        chances=z['nums'][back].astype('i2'),person=number[j][order].astype('i4'),x=X[order].astype('f4'),far_failed=y[far][order].astype(bool),defence=table,pairs=len(people))
    print('players',len(ids),'pairs',len(people),'informative',int(dis.sum()))
if __name__=='__main__':
    {'early':early,'late':late}[sys.argv[1]]()
