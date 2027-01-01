from pathlib import Path
from datetime import date,timedelta
import numpy as np
from scipy.optimize import nnls,brentq

data=np.load(Path(__file__).with_name("winters.npz"))
threshold=0.8
sunny=data["ratio"]>=threshold
clear=data["dry"]&sunny&np.roll(sunny,1)
print("Minimum solar ratio on both days",threshold)
source=data["source"]
calendar=[date(1987,1,1)+timedelta(days=i) for i in range(len(source))]
year=np.array([d.year-(d.month<11) for d in calendar])
winter=np.array([d.month>=11 or d.month<=3 for d in calendar])&(year>=1987)
wave=np.zeros((len(year),24,11))
for i in range(11):
    wave[:,6+i:14+i,i]=source
valid=np.isfinite(source).all(1)
wave[~valid]=0

def fit(X,y):
    # Solve the mass constraint by searching its Lagrange multiplier.
    R=np.linalg.cholesky(X.T@X).T
    xy=X.T@y
    def solve(lam):
        return nnls(R,np.linalg.solve(R.T,xy-lam))[0]
    b=solve(0)
    if b.sum()>1:
        b=solve(brentq(lambda v:solve(v).sum()-1,0,max(xy)))
    return b

def changes(z):
    d=z-np.roll(z,1,axis=0)
    return d-d.mean(axis=1,keepdims=True)

for site in ("06730200","06727500"):
    c=data[site]
    target=np.roll(c.ravel(),-12).reshape(c.shape)
    usable=winter&valid&np.isfinite(target).all(1)
    pairs=usable&np.roll(usable,1)
    X,Y=changes(wave),changes(target)
    err=0
    contrasts=[]
    for block in np.unique(year[winter&np.isfinite(c[:,0])]):
        train=pairs&(year!=block)
        test=pairs&(year==block)
        b=fit(X[train].reshape(-1,11),Y[train].ravel())
        err+=np.sum((Y[test]-X[test]@b)**2)
        if site=="06730200":
            use=winter&(year==block)&clear&(c.mean(1)>0)
            if not use.any():continue
            h=np.minimum(c,np.roll((wave@b).ravel(),12).reshape(c.shape))
            missing=~np.roll(valid,1)
            h[missing,6:12]=c[missing,6:12]
            sign=np.array([1]*6+[-1]*12+[1]*6)
            contrasts.append([(z[use]@sign).mean()/12 for z in (c,h)])
    gain=100*(1-err/np.sum(Y[pairs]**2))
    print(site,pairs.sum(),gain)
    if site=="06730200":
        A,H=np.mean(contrasts,axis=0)
        print(A,H,100*H/A)
        assert (round(A,2),round(H,2),round(100*H/A),round(gain))==(18.93,15.76,83,41)
    else:
        assert gain<0

# Hourly contrast and the half-hour obstruction in partial-volume.md
def partial_volume():
    from fractions import Fraction
    ell = [Fraction(-1 if 6 <= i < 18 else 1, 12) for i in range(24)]
    q = [-sum(ell[:i])-ell[i]/2 for i in range(24)]
    assert all(q[i-1]-q[i] == (ell[i-1]+ell[i])/2 for i in range(24))
    sources = {19, 32}
    targets = {18, 31}
    assert {i-1 for i in sources} == targets
    assert not ({i-s for i in sources for s in (0, 2)} & targets)
    assert sorted(i%2 for i in sources) == sorted(i%2 for i in targets)
    print("partial volume: equal position totals, all water advances half an hour")

partial_volume()
