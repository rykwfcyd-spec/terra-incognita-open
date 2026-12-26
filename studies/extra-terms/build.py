"""Guess a linear recurrence from part of a sequence and see whether later terms break it.

python build.py stripped.gz names.gz BFILES
stripped.gz and names.gz are the files of the On-Line Encyclopedia of Integer Sequences (December 2026). BFILES is a folder with the
long tables of the sequences listed as `long` in data.npz, named 000034.txt and so on.
"""
import gzip
import re
import sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np

P = (1 << 61) - 1


def recurrence(s):
    """Shortest linear recurrence of the terms modulo P (Berlekamp-Massey): coefficients and order."""
    C, B, L, m, b = [1], [1], 0, 1, 1
    for n in range(len(s)):
        d = sum(C[i] * s[n - i] for i in range(min(L + 1, len(C)))) % P
        if d == 0:
            m += 1
            continue
        T, q = C[:], d * pow(b, P - 2, P) % P
        C = C + [0] * (len(B) + m - len(C))
        for i, x in enumerate(B):
            C[i + m] = (C[i + m] - q * x) % P
        if 2 * L <= n:
            L, B, b, m = n + 1 - L, T, d, 1
        else:
            m += 1
    return (C + [0] * (L + 1))[:L + 1], L


def test(s, m):
    """Guess from the first m terms. Returns order, extra terms, their bits, and whether a later term breaks the guess."""
    C, L = recurrence(s[:m])
    if L == 0 or len(set(s[:2 * L + 2])) < 2:
        return None
    k = m
    while k < len(s) and sum(C[i] * s[k - i] for i in range(L + 1)) % P == 0:
        k += 1
    small = all(min(x, P - x) < 2 ** 30 for x in C[1:])
    return L, m - 2 * L, sum(abs(v).bit_length() + 1 for v in s[2 * L:m]), k < len(s), small


def halves(x):
    a, s = x
    r = test(s, len(s) // 2)
    return (a, len(s), *r[:4]) if r and r[1] >= 4 and r[4] else None


def growing(x):
    """The same sequence, guessed from more and more terms m and tested up to 2 m."""
    a, s = x
    return [(m, r[0], r[3]) for m in (11, 16, 22, 32, 45) if (r := test(s[:2 * m], m)) and r[1] >= 4]


def long_table(x):
    a, s, path = x
    d = {}
    for l in open(path, encoding='utf-8', errors='replace'):
        l = l.split('#')[0].split()
        if len(l) >= 2:
            d[int(l[0])] = int(l[1])
    n, t = min(d), []
    while n in d:
        t.append(d[n])
        n += 1
    assert tuple(t[:len(s)]) == s
    r = test(t, len(s))
    return (a, len(s), *r[:4])


def family(name):
    """The name without its numbers, so that sequences differing only in a parameter fall together."""
    s = re.sub(r'\d+(st|nd|rd|th)?', '#', name.lower())
    return re.sub(r'(\s*[#,;+*/^()\-]\s*)+', '#', s).strip()


def main(terms, names, folder):
    read = lambda p: [l.split(' ', 1) for l in gzip.open(p, 'rt', encoding='utf-8') if l[0] == 'A']
    seq = {int(a[1:]): tuple(map(int, b.strip().strip(',').split(','))) for a, b in read(terms) if b.strip().strip(',')}
    name = {int(a[1:]): b.strip() for a, b in read(names)}
    pick = np.load('data.npz')['long'][:, 0].tolist() if Path('data.npz').exists() else np.loadtxt('numbers.txt', int).tolist()
    with Pool() as p:
        L = np.array(p.map(long_table, [(a, seq[a], f'{folder}/{a:06d}.txt') for a in pick], chunksize=20))
        rest = [(a, s) for a, s in seq.items() if len(s) >= 16 and a not in set(pick)]
        H = np.array([r for r in p.map(halves, rest, chunksize=500) if r])
        G = np.array([r for o in p.map(growing, [(a, s) for a, s in seq.items() if len(s) >= 90], chunksize=200) for r in o])
    fam = lambda A: np.unique([family(name.get(a, '')) for a in A[:, 0].tolist()], return_inverse=True)[1]
    np.savez_compressed('data.npz', long=L.astype('i4'), half=H.astype('i4'), long_family=fam(L).astype('i4'), half_family=fam(H).astype('i4'), growing=G.astype('i2'))


if __name__ == '__main__':
    main(*sys.argv[1:])
