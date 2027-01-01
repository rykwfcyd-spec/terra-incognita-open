"""Derive slot numbers from the big-endian V files. Preserve repeated slots."""
import sys
from pathlib import Path
import numpy as np

out={}
for series in ('scanblue','scanred'):
    for i in range(122,141):
        run=series+str(i)
        for side in ('Alice','Bob'):
            t=np.fromfile(Path(sys.argv[1])/side/(run+'_V.dat'),dtype='>f8').astype(float)
            assert t.max()>=4.801
            ticks=np.sort(np.floor(t*1e7).astype(np.int64))-10000
            gaps=np.diff(ticks,prepend=0)
            assert np.array_equal(np.cumsum(gaps.astype(np.int32)),ticks)
            out[run+side]=gaps.astype(np.int32)
np.savez_compressed('arrivals.npz',**out)
