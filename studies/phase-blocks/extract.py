"""Reduce sorted binary64 times to integer cross-products of phase-bin counts."""
import hashlib
import sys
from pathlib import Path
import numpy as np

BASE = Path(sys.argv[1])
slots = 2400000
result = {}
for name in ("scanblue","scanred"):
    for i in range(110,122):
        run=name+str(i)
        streams=[]
        for side in ("Alice","Bob"):
            raw=(BASE/side/(run+"_V.dat")).read_bytes()
            t=np.frombuffer(raw, dtype=">f8").astype(float)
            print(run,side,len(t),hashlib.sha256(raw).hexdigest())
            assert t.max()>=4.801
            streams.append(t)
        for half,(lo,hi) in enumerate(((.001,2.401),(2.401,4.801))):
            sparse=[]
            for t in streams:
                u=t[(t>=lo)&(t<hi)]
                slot=np.floor(u*1e6).astype(int)-round(lo*1e6)
                phase=np.floor((u*1e7%1)*8).astype(int)
                assert slot.min()>=0 and slot.max()<slots
                sparse.append((slot,phase))
            result[run+"_"+str(half)]=np.stack([np.bincount(q,minlength=8) for _,q in sparse])
            for width in ((1,) if not half else (1,4,16,64)):
                cols=[]
                for slot,phase in sparse:
                    block=slot//width
                    diff=np.bincount(8*(block//2)+phase,weights=1-2*(block%2),
                                     minlength=8*(slots//(2*width))).reshape(-1,8)
                    cols.append(diff)
                result[f"{run}_{half}_{width}"]=(cols[0].T@cols[1]).astype(np.int64)
np.savez_compressed("products.npz",**result)
