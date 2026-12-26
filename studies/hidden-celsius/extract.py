"""Read the US stations of GHCN-Daily and recover the whole degrees Fahrenheit that were written down.

python extract.py ghcnd_all.tar.gz us_temps.npz

ghcnd_all.tar.gz: https://www.ncei.noaa.gov/pub/data/ghcn/daily/ (version of 2026-12-25)
"""
import sys
import tarfile
import numpy as np

DT = np.dtype([('sid', 'i4'), ('date', 'i4'), ('f', 'i2'), ('min', 'u1'), ('src', 'u1'), ('qc', 'u1')])


def parse(raw):
    """One station. A .dly line has 269 characters and holds one month."""
    lines = [l for l in raw.split(b'\n') if l[17:21] in (b'TMAX', b'TMIN') and len(l.rstrip(b'\r')) >= 269]
    if not lines:
        return None
    a = np.frombuffer(b''.join(l[:269] for l in lines), 'S1').reshape(-1, 269)
    ym = a[:, 11:17].copy().view('S6').ravel().astype(int)
    is_min = (a[:, 19] == b'I').astype('u1')
    d = a[:, 21:].reshape(-1, 31, 8)
    v = d[:, :, :5].copy().view('S5').reshape(-1, 31).astype(int)
    row, day = np.nonzero(v != -9999)
    c = v[row, day]
    f = np.rint(c * .18 + 32).astype(int)
    ok = np.abs(np.rint((f - 32) * 50 / 9) - c) <= 0.5      # keep only values that came from whole °F
    row, day, f = row[ok], day[ok], f[ok]
    out = np.zeros(len(row), DT)
    out['date'], out['f'], out['min'] = ym[row] * 100 + day + 1, f, is_min[row]
    out['src'], out['qc'] = d[row, day, 7].view('u1'), d[row, day, 6].view('u1')
    return out


def main(src, dst):
    parts, names = [], []
    with tarfile.open(src, 'r|gz') as t:
        for m in t:
            n = m.name.rsplit('/', 1)[-1]
            if not n.startswith(('USC', 'USW')) or not n.endswith('.dly'):
                continue
            r = parse(t.extractfile(m).read())
            if r is not None:
                r['sid'] = len(names)
                names.append(n[:-4])
                parts.append(r)
    np.savez(dst, x=np.concatenate(parts), names=np.array(names))


if __name__ == '__main__':
    main(*sys.argv[1:])
