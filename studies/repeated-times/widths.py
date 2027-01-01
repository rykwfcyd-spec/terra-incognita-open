"""Rebuild the two phase comparisons and peaks selected after seeing the data."""
import numpy as np
import csv
from pathlib import Path
from hashlib import sha256
import sys

DT = 0.05
def nearby(a, b, distance=100e-9):
    left, right = np.searchsorted(b, (a - distance, a + distance), side="left")
    indices = np.repeat(np.arange(len(a)), right - left)
    offsets = np.arange(len(indices)) - np.repeat(np.cumsum(right - left) - (right - left),
                                                   right - left)
    return a[indices], b[left[indices] + offsets]


def phases(t):
    return np.floor((t * 1e7 % 1) * 10).astype(int)


def train(t, start):
    lo, hi = np.searchsorted(t, [start, start + DT / 2])
    counts = np.bincount(phases(t[lo:hi]), minlength=10) + 0.5
    return counts / counts.sum()
WIDTHS = (3, 6, 12, 24, 48)
CONTAMINATION = 0.10
SHIFTS = [i * 1e-5 for i in range(-4, 5) if i]


def interval(t, start, stop):
    i, j = np.searchsorted(t, (start, stop))
    return t[i:j]


def phase_counts(own, other, cut_block, blocks, controls=False):
    # All times have already been put on the A clock.
    times_used = []
    masks = []
    for i in range(cut_block, blocks):
        start = i * DT
        mid, end = start + DT / 2, (i + 1) * DT
        gate = np.argsort(train(other, start), kind="stable")[:2]
        tags = interval(own, mid, end)
        times_used.append(tags)
        masks.append(np.isin(phases(tags), gate))
    tags = np.concatenate(times_used)
    in_gate = np.concatenate(masks)
    counts = []
    for shift in [0] + (SHIFTS if controls else []):
        targets = tags + shift
        radius = max(WIDTHS) * 1e-9
        lo = np.searchsorted(other, targets - radius, side="left")
        hi = np.searchsorted(other, targets + radius, side="right")
        ix = np.repeat(np.arange(len(tags)), hi - lo)
        before = np.cumsum(hi - lo) - (hi - lo)
        iy = lo[ix] + np.arange(len(ix)) - before[ix]
        delay = abs(targets[ix] - other[iy]) * 1e9
        row = [(len(tags), in_gate.sum())]
        for w in WIDTHS:
            hit = delay <= w
            row.append((hit.sum(), (hit & in_gate[ix]).sum()))
        counts.append(row)
    return np.array(counts)


def evaluate(a, b, controls=False, broad=False):
    blocks = int(min(a[-1], b[-1]) / DT)
    half = blocks // 2
    cut = half * DT
    coarse, radius = 0, 1000
    if broad:
        x, y = nearby(a[a < 1], b[b < 1], 1e-3)
        hist, edges = np.histogram((y - x) * 1e9, bins=np.arange(-1000000, 1000001, 10))
        coarse, radius = edges[hist.argmax()] + 5, 80
    x, y = nearby(a[a < cut], b[b < cut] - coarse * 1e-9, radius * 1e-9)
    hist, edges = np.histogram((y - x) * 1e9, bins=np.arange(-radius, radius + 1))
    lag = coarse + edges[hist.argmax()] + 0.5
    aligned = b - lag * 1e-9
    return lag, (phase_counts(a, aligned, half, blocks, controls),
                 phase_counts(aligned, a, half, blocks, controls))


TICK = 1e-7
N = 1 << 20
LENGTHS = N, N + 1024


def folded(a, b, length):
    def spectrum(t):
        ix = np.floor(t / TICK).astype(np.int64) % length
        counts = np.bincount(ix, minlength=length)
        return np.fft.rfft(counts - counts.mean())

    corr = np.fft.irfft(spectrum(a).conj() * spectrum(b), n=length)
    # A constant delay can cross one of the 100 ns bin edges.
    joined = corr + np.roll(corr, -1)
    return joined / joined.std()


def find_lag(a, b, cut):
    first = folded(a, b, LENGTHS[0])
    second = folded(a, b, LENGTHS[1])
    best = first.argmax()
    turns = int(np.ceil(cut / (N * TICK)))
    index = best + N * np.arange(-turns, turns + 1)
    index = index[abs(index * TICK) < cut]
    supports = second[index % LENGTHS[1]]
    chosen = index[supports.argmax()]
    center = (chosen + 0.5) * TICK
    x, y = nearby(a, b - center, 250e-9)
    hist, edges = np.histogram((y - x) * 1e9, bins=np.arange(-250, 251))
    delay = 1e9 * center + edges[hist.argmax()] + 0.5
    return delay, first[best], supports.max(), hist.max()



def rebuild(root):
    with Path(__file__).with_name("streams.csv").open() as f:
        hashes = {(int(r["run"]), r["side"]):r["sha256"] for r in csv.DictReader(f)}
    def stream(j,side):
        p = root / side / f"longdist{j}_V.dat"
        assert sha256(p.read_bytes()).hexdigest() == hashes[j,side]
        return np.sort(np.fromfile(p,dtype=">f8").astype(float))
    rows = []
    for j in sorted({k for k,s in hashes}-{0,35}):
        a,b = stream(j,"Alice"),stream(j,"Bob")
        for wide in range(1+int(j in (6,7,8,21))):
            delay,counts = evaluate(a,b,True,wide)
            for side,r in zip("AB",counts):
                for i in (1,2,3,4,5):
                    rows.append([j,wide,delay,side,WIDTHS[i-1],*r[0,0],*r[0,i],*r[1:,i].sum(0)])
        if j==8:
            peaks = []
            for k in (0,2,4,6,8,14,15,16):
                x = interval(a,k-3,k+4)
                y = interval(b,k,k+1)
                peaks.append(round(find_lag(x,y,4)[0],1))
            print(peaks)
    with open("widths.csv","w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow("run broad lag_ns side width_ns singles low pairs paired_low controls control_low".split())
        w.writerows(rows)

if __name__=="__main__":
    rebuild(Path(sys.argv[1]))
