"""Upper bounds on both matches for all real offsets, streamed in 163.84 microsecond slices."""
from collections import deque
from fractions import Fraction
from pathlib import Path
from time import perf_counter

from numba import njit
import numpy as np

import sys

DATA = Path(__file__).resolve().parent
BINS = 131072
TICKS = 1024
RATE = 819_200_000_000
RETAIN = {7: 7, 6: 16, 8: 15, 21: 15}


def segments(j):
    a=np.sort(np.fromfile(Path(sys.argv[1])/'Alice'/f'longdist{j}_V.dat',dtype='>f8').astype(float))
    with np.load(DATA/'segments.npz') as z:
        b,c=max((z[k] for k in z.files if k.startswith(f'{j}_Bob_')),key=lambda v:v.shape[1])
    periods=round((c[0]-b[0])*1e9/163840)
    assert abs(c-b-periods*163840e-9).max()<9e-13
    return a,b,c,periods


@njit
def tile(a, x, first, cursors, carry, marked, previous, active, threshold):
    hist = np.zeros(BINS + 5, dtype=np.int32)
    hist[:5] = carry
    for i in range(len(x)):
        pos = cursors[i]
        origin = first + x[i]
        end = origin + BINS * TICKS
        while pos < len(a) and a[pos] < end:
            cell = (a[pos] - origin) >> 10
            hist[5 + cell] += 1
            pos += 1
        cursors[i] = pos
    carry[:] = hist[-5:]
    c = np.int64(hist[:5].sum())
    used = 0
    for p in range(BINS):
        c += hist[p + 5]
        if c >= threshold:
            marked[used] = (p << 32) | c
            used += 1
        c -= hist[p]
    i, j, out = 0, 0, 0
    while i < len(previous) and j < used:
        p = previous[i] >> 32
        q = marked[j] >> 32
        if p < q:
            i += 1
        elif p > q:
            j += 1
        else:
            active[out] = min(previous[i], marked[j])
            out += 1
            i += 1
            j += 1
    return used, out


def calculate(j, threshold):
    start = perf_counter()
    a0, b0, _, periods = segments(j)
    a = np.rint(a0 * RATE).astype(np.int64)
    x = np.rint((b0 - b0[0]) * RATE).astype(np.int64)
    if not (0 < periods and len(x) * 16 < 2**31 and (a[16:] - a[:-16]).min() > 6 * TICKS):
        raise ValueError("Counter size bound needs revisiting")
    first = (a[0] - x[-1]) // (TICKS * BINS)
    stop = ((a[-1] - x[0]) // TICKS + 5) // BINS + 1
    cursors = np.zeros(len(x), dtype=np.int64)
    carry = np.zeros(5, dtype=np.int32)
    marked = np.empty(BINS, dtype=np.int64)
    active = np.empty_like(marked)
    empty = np.empty(0, dtype=np.int64)
    history = deque()
    regions = []
    print("record", j, "pairs", len(a) * len(x), "tiles", stop - first, flush=True)
    for block in range(first, stop):
        previous = history.popleft() if len(history) == periods else empty
        used, out = tile(a, x, block * TICKS * BINS, cursors, carry, marked, previous, active, threshold)
        history.append(marked[:used].copy() if used else empty)
        if out:
            # The rolling sum is indexed by its final bin. Store the start of the earlier window.
            h = (block - periods) * BINS + (active[:out] >> 32) - 5
            upper = active[:out] & 0xffffffff
            regions.append(np.stack((upper, h), axis=1))
    if not np.all(cursors == len(a)):
        raise ValueError("Not all differences were assigned")
    rows = np.concatenate(regions) if regions else np.empty((0, 2), dtype=np.int64)
    rows = rows[np.argsort(-rows[:, 0])]
    np.savez_compressed(DATA / f"bounds-{j}.npz", rows=rows, threshold=threshold)
    print("record", j, "seconds", round(perf_counter() - start, 1),
          "upper counts", np.unique(rows[:, 0], return_counts=True), flush=True)


if __name__ == "__main__":
    for record, floor in RETAIN.items():
        calculate(record, floor)
