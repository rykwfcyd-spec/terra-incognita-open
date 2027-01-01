from pathlib import Path
import numpy as np

PASSES = np.array([912,1776])
I_ENDS = np.array([0,5])
TRAIN=5*240       # Jan 1..5
COV=9*240         # Jan 6..9
PRE=14*240        # Jan 10..14 used for injection / comparison
LAG=(PASSES[1]-PASSES[0])//6
DT=np.arange(-72,49,6)//6
GAP=40
BASE=PRE+PASSES[0]//6
MODEL='grid1'



def atmos():
    return P,T


def features(Y,j,b):
    # For the contrast between b and j, use water only up to b.
    # Weather is observed through j.  All level features are linear.
    y=Y[b]
    return np.hstack([y-y.mean(axis=1,keepdims=True)]+
                     [y-Y[b-d] for d in (1,2,3,5,10,20,40)])


def weather(j,b):
    P,T=atmos()
    return np.hstack([P[b]-P[b].mean(axis=1,keepdims=True),P[j]-P[b],
                      P[b]-P[b-3],P[b]-P[b-10],T[j],T[b],T[b-3],T[b-10],T[b-20],
                      np.array([T[z:t+1].mean(axis=0) for t,z in zip(j,b)])])


def windows(valid,first,last):
    # include every pair with complete water histories for both passages
    ix=np.arange(first-DT[0]+GAP+1,last-DT[-1]-LAG)
    mask=np.isfinite(valid).all(axis=1)
    bad=np.r_[0,np.cumsum(~mask)]
    for l in [0,LAG]:
        ix=ix[bad[ix+l+DT[-1]+1]==bad[ix+l+DT[0]-GAP-1]]
    return ix


class Regress:
    """A separate conditional increment forecast for each requested horizon."""
    def __init__(self,Y,horizon):
        self.d=horizon
        j=np.arange(GAP+self.d,TRAIN)
        b=j-self.d
        wet=features(Y,j,b)
        ext=weather(j,b)
        x=np.hstack([wet,ext])
        y=Y[j]-Y[b]
        good=np.isfinite(x).all(axis=1)&np.isfinite(y).all(axis=1)
        x,y=x[good],y[good]
        mean=x.mean(0);sd=x.std(0)
        sd[sd<1e-10]=1
        z=(x-mean)/sd
        beta=np.linalg.solve(z.T@z+(.05*len(z))*np.eye(len(sd)),z.T@(y-y.mean(0)))/sd[:,None]
        self.a,self.e=beta[:wet.shape[1]],beta[wet.shape[1]:]
        self.c=y.mean(0)-mean@beta

    def residual(self,Y,j,increment=False):
        b=j-self.d
        r=Y[j]-Y[b]-features(Y,j,b)@self.a
        if not increment:
            r=r-weather(j,b)@self.e-self.c
        return r


def paired(X,ix):
    return X[ix[:,None,None]+np.array([0,LAG])[None,:,None]+DT[None,None,:]]


def joint(Y,P,ix,reg):
    j=np.arange(GAP+1,len(Y))
    e=np.zeros_like(Y)
    e[j]=reg[1].residual(Y,j)
    h=np.zeros_like(P)
    j=np.arange(GAP+1,len(P))
    h[j]=reg[1].residual(P,j,True)
    test=paired(e,ix)
    alt=paired(h,np.array([BASE]))[0]
    return test,alt


def masked_joint(Y,P,ix,reg):
    # Preserve the original forecasts, applying the event's actual missingness
    # pattern to all paired controls as well. Replace unavailable lag features
    # only by the last measurement, never a later water level. Omit increments
    # without both endpoints from the match.
    R,V=joint(Y,P,ix,reg)
    observed=np.ones(V.shape,bool)
    a=reg[1]
    for k in [0,1]:
        event=BASE+k*LAG
        for l,d in enumerate(DT):
            j=ix+k*LAG+d
            t=event+d
            ok=np.isfinite(Y[t])&np.isfinite(Y[t-1])
            observed[k,l]=ok
            steps=(1,2,3,4,6,11,21,41)
            if np.isfinite(Y[t-np.array(steps)]).all() and ok.all():
                continue
            times=[]
            for delay in steps:
                v=np.full(Y.shape[1],delay,dtype=int)
                for i in range(len(v)):
                    while not np.isfinite(Y[t-v[i],i]):
                        v[i]+=1
                times.append(v)
            col=np.arange(Y.shape[1])
            def inc(Z,idx):
                past=[Z[idx[:,None]-shift,col] for shift in times]
                u=past[0]
                design=np.hstack([u-u.mean(axis=1,keepdims=True)]+[u-o for o in past[1:]])
                return Z[idx]-u-design@a.a
            R[:,k,l]=inc(Y,j)-weather(j,j-1)@a.e-a.c
            V[k,l]=inc(P,np.array([t]))[0]
    assert np.isfinite(R[:,observed]).all()
    return R,V,observed


def gain(R,h,cv,cal):
    # Shrink to a diagonal covariance by 30 percent.
    A=R.reshape(len(R),-1)
    v=h.flatten()
    M=A[cv]
    C=np.atleast_2d(np.cov(M.T))
    coef=np.linalg.solve(.7*C+.3*np.diag(C.diagonal()),v)
    coef/=coef@v
    scores=(A-M.mean(0))@coef
    lo,q20,med,q95,hi=np.quantile(scores[cal],[.025,.2,.5,.95,.975])
    freq=lambda a:float(np.mean(scores[cal]+a>q95))
    return scores,[lo,med,hi,q95,freq(0),freq(1),q95-q20]




def compare(signal):
    global P,T
    with np.load(Path(__file__).with_name("controls.npz")) as inputs:
        Y,P,T = inputs['Y'],inputs['P'],inputs['T']
    cov = windows(Y,TRAIN,COV)
    hold = windows(Y,COV,PRE)
    ix = np.r_[cov,hold,BASE]
    r,h,ok = masked_joint(Y,signal,ix,{1:Regress(Y,1)})
    for a,b in [(r[...,I_ENDS],h[...,I_ENDS]),(r[:,ok],h[ok])]:
        scores,values = gain(a,b,ix<COV,(ix>=COV)&(ix<PRE))
        lo,med,hi,cut,false,hit,required = values
        print(len(cov),len(hold),scores[-1],scores[-1]-hi,scores[-1]-lo,hit)
        assert scores[-1]-hi < 0 and scores[-1]-lo > 1 and hit < .07
