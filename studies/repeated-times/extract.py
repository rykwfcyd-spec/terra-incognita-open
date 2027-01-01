"""Extract every potentially qualifying stretch. Input values are seconds."""
import csv
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np

IDS = (0,1,2,3,4,5,6,7,8,10,11,12,13,20,21,22,23,30,31,32,33,34,35,36,37)
SCALE = 1 << 56
LIMIT = 14416  # 2e-13 * 2**56 plus rounding allowance


def shortlist(t):
    assert np.all((t>=0)&(t<64))
    z = np.rint(t*SCALE).astype(np.int64)
    # Every thousand positions include a multiple of 500 and the next 499.
    span=z[499:]-z[:-499]
    order=span.argsort()
    h=span[order]
    starts=np.arange(0,len(span),500)
    l=h.searchsorted(span[starts]-LIMIT)
    r=h.searchsorted(span[starts]+LIMIT,'right')
    a=np.repeat(starts,r-l)
    b=order[np.arange(len(a))+np.repeat(l-np.cumsum(r-l)+(r-l),r-l)]
    use=(b>a)&(abs((z[b+31]-z[b])-(z[a+31]-z[a]))<=LIMIT)
    for d in np.unique(b[use]-a[use]):
        delta=z[d:]-z[:-d]
        cut=np.r_[0,np.flatnonzero(abs(np.diff(delta))>LIMIT)+1,len(delta)]
        for j in np.flatnonzero(np.diff(cut)>=1000):
            yield int(d),int(cut[j]),int(cut[j+1])


def extract(folder, extra):
    segments={}
    with open("streams.csv","w",newline="") as f:
        out=csv.writer(f,lineterminator="\n")
        out.writerow(["run","side","entries","sha256","segments"])
        for run in IDS:
            for side in ("Alice","Bob"):
                path=extra/(side.lower()+".dat") if run==35 else folder/side/f"longdist{run}_V.dat"
                raw=path.read_bytes()
                t=np.sort(np.frombuffer(raw,dtype=">f8").astype(float))
                found=list(shortlist(t))
                for d,i,j in found:
                    segments[f"{run}_{side}_{i}_{d}"]=np.stack([t[i:j],t[i+d:j+d]])
                out.writerow([run,side,len(t),sha256(raw).hexdigest(),len(found)])
    np.savez_compressed("segments.npz",**segments)


if __name__=="__main__":
    extract(Path(sys.argv[1]),Path(sys.argv[2]))
