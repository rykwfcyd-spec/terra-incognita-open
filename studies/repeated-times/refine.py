"""Retain exact contacts for all regions not excluded by a witnessed lower bound."""
from pathlib import Path
import csv
import sys
import numpy as np

RATE=819200000000
SCALE=1<<96
R=3*SCALE
ROOT=Path(__file__).resolve().parent


def exact(x):
    a,b=float(x).as_integer_ratio()
    assert SCALE%b==0
    return a*(SCALE//b)*10**9


def extract(run,source):
    a=np.sort(np.fromfile(source/'Alice'/f'longdist{run}_V.dat',dtype='>f8').astype(float))
    with np.load(ROOT/'segments.npz') as z:
        b,c=max((z[k] for k in z.files if k.startswith(f'{run}_Bob_')),key=lambda v:v.shape[1])
    assert exact(c[0])-exact(b[-1])>2*R
    shift=round((c[0]-b[0])*1e9/163840)*131072
    t=np.rint(a*RATE).astype(np.int64)
    x=np.rint((b-b[0])*RATE).astype(np.int64)
    rows=np.load(ROOT/f'bounds-{run}.npz')['rows']
    with (ROOT/f'contacts-{run}.csv').open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['region','side','i','j','lag_ticks'])
        # Include equality for at least one region attaining each target.
        target={6:20,7:10,8:18,21:19}[run]
        found=False
        for bound,h in rows:
            if bound<target or (found and bound==target):
                break
            lags=[[],[]]
            for side,data in enumerate((b,c)):
                left=x+(h+side*shift)*1024
                lo=np.searchsorted(t,left)
                hi=np.searchsorted(t,left+6144)
                for i in np.flatnonzero(hi>lo):
                    for j in range(lo[i],hi[i]):
                        d=exact(a[j])-exact(data[i])
                        out.writerow([h,side,i,j,d])
                        lags[side].append((d,i,j))
            for center in {d-R for hits in lags for d,i,j in hits}:
                sizes=[]
                for hits in lags:
                    last=prev=-1
                    size=0
                    for d,i,j in hits:
                        if i>prev and j>last and abs(d-center)<=R:
                            last,prev=j,i
                            size+=1
                    sizes.append(size)
                if min(sizes)>=target:
                    found=True
                    break
        assert found


if __name__=='__main__':
    for run in map(int,sys.argv[2:]):
        extract(run,Path(sys.argv[1]))
