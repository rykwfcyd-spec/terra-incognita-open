"""One label per pair of sensors against one label per sensor. Needs numpy.

python check.py             both data sets, from the stored averages of products of signs
python check.py --data DIR  the same from the original files beijing.zip and pems.zip (about 30 s)
"""
import csv
import io
import json
import sys
from pathlib import Path
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent


def beijing(folder):
    with ZipFile(folder / "beijing.zip") as z:
        inner = z.read("PRSA2017_Data_20130301-20170228.zip")
    grid = np.arange("2013-03-01T00", "2017-03-01T00", dtype="datetime64[h]")
    split = np.searchsorted(grid, np.datetime64("2015-03-01T00"))
    with ZipFile(io.BytesIO(inner)) as z:
        files = sorted(f for f in z.namelist() if f.endswith(".csv"))
        x = np.full((len(files), len(grid)), np.nan)
        for i, name in enumerate(files):
            for row in csv.reader(io.TextIOWrapper(z.open(name), encoding="utf-8-sig")):
                if row[0] != "No" and row[5] != "NA":
                    t = np.datetime64(f"{row[1]}-{int(row[2]):02}-{int(row[3]):02}T{int(row[4]):02}")
                    x[i, int((t - grid[0]) / np.timedelta64(1, "h"))] = float(row[5])
    for part in (x[:, :split], x[:, split:]):
        s = np.sign(np.diff(part, axis=1))
        s = s[:, np.isfinite(s).all(0)]
        yield s @ s.T / s.shape[1]


def traffic(folder):
    with ZipFile(folder / "pems.zip") as z:
        for split in ("PEMS_train", "PEMS_test"):
            days = [np.array(line.strip().strip(b"[]").replace(b";", b" ").split(), float).reshape(963, 144)
                    for line in z.open(split) if line.strip()]
            s = np.concatenate([np.sign(np.diff(d, axis=1)) for d in days], 1).astype(np.float32)
            yield np.rint(s.astype(float) @ s.T.astype(float)).astype(int), s.shape[1]


def upper(m):
    return m[np.triu_indices(len(m), 1)]


def two_levels(values):
    """Best split into two groups (least squares): threshold side and group means."""
    o = np.argsort(values)
    v = values[o]
    cuts = np.flatnonzero(np.diff(v) > 0) + 1
    left = np.cumsum(v)[cuts - 1]
    k = cuts[np.argmax(left**2 / cuts + (v.sum() - left)**2 / (len(v) - cuts))]
    fit = np.empty_like(v)
    fit[o[:k]], fit[o[k:]] = v[:k].mean(), v[k:].mean()
    return fit, v[:k].mean(), v[k:].mean()


def best_sensor_labels(m):
    """Best possible gain of one binary label per sensor, chosen with the test data. Exhaustive."""
    n = len(m)
    i, j = np.triu_indices(n, 1)
    y = m[i, j] - m[i, j].mean()
    best = 0
    for code in range(2 ** (n - 1)):
        bit = code >> np.arange(n) & 1
        kind = bit[i] + bit[j]
        best = max(best, (np.bincount(kind, y)**2 / np.maximum(1, np.bincount(kind))).sum())
    return best / len(y) / y.var()


def decompose_matrix(m):
    n = len(m)
    c = m - upper(m).mean()
    np.fill_diagonal(c, 0)
    a = c.sum(1) / (n - 2)
    r = c - a[:, None] - a[None, :]
    np.fill_diagonal(r, 0)
    return a, r


def bound_sensor_labels(m):
    """Joint spectral-and-support upper bound on one binary label per sensor (h = 0.08)."""
    n = len(m)
    a, r_mat = decompose_matrix(m)
    values, basis = np.linalg.eigh(r_mat)
    u = basis[:, -1]
    u = u - u.mean()
    u /= np.linalg.norm(u)
    margin = 1e-6
    r = max(values[-2], -values[0]) + margin
    gap = max(0.0, values[-1] - (r - margin))
    for mat in (r * np.eye(n) - r_mat + gap * np.outer(u, u), r * np.eye(n) + r_mat):
        root = np.linalg.cholesky(mat - 0.5 * margin * np.eye(n))
        assert np.linalg.norm(mat - root @ root.T - 0.5 * margin * np.eye(n)) < 1e-9

    s = np.arange(1, n // 2 + 1)
    t = n - s

    def support(v):
        v = np.sort(v)
        return np.maximum(np.cumsum(v[::-1])[s - 1], -np.cumsum(v)[s - 1])

    h = 0.08
    A, U = support(a), support(u)
    C = np.maximum(support(a + h * u), support(a - h * u))
    C = np.minimum(C + 1e-9, A + h * U)
    assert np.all(C >= np.maximum(A, h * U) - 1e-12)

    def score(x, z):
        base = n * (n - 2) * x**2 / (s * t)
        q = r * s * t / n + gap * z * z
        base[1:] += ((n - 1) * (n - 2) * q**2 / (2 * s * t * np.maximum(s - 1, 1) * (t - 1)))[1:]
        return base

    best = np.maximum(score(A, (C - A) / h), score(C - h * U, U))
    return best.max() / (n * (n - 1) / 2) / upper(m).var()


def top_effect_witness(m, k):
    """Explicit binary sensor split taking the k sensors with largest main effect."""
    a, _ = decompose_matrix(m)
    ij = np.triu_indices(len(m), 1)
    target = m[ij]
    group = np.zeros(len(m), dtype=int)
    group[np.argsort(a)[::-1][:k]] = 1
    kind = group[ij[0]] + group[ij[1]]
    means = np.bincount(kind, target) / np.bincount(kind)
    return gain(means[kind], target)


def gain(pred, truth):
    return 1 - ((pred - truth)**2).mean() / truth.var()


def analyse(name, train, test, sensors):
    out = {"same pairs": (gain(two_levels(upper(train))[0], upper(test)), sensors(test))}
    print(f"{name}, history of the same pairs: pair label {out['same pairs'][0]:.3f}, sensor labels {out['same pairs'][1]:.3f}")
    for start in (0, 1):
        a, b = slice(start, None, 2), slice(1 - start, None, 2)
        ref, cross = train[b, b], train[a, b]
        _, low, high = two_levels(upper(ref))
        mean = cross.mean(1)
        scores = {"sum": mean[:, None] + mean[None, :] - upper(ref).mean(),
                  "projection": cross @ np.linalg.pinv(ref, hermitian=True) @ cross.T}
        g = [gain(np.where(upper(s) > (low + high) / 2, high, low), upper(test[a, a])) for s in scores.values()]
        out[start] = (*g, sensors(test[a, a]))
        print(f"{name}, half {start} hidden: sum {g[0]:.5f} ({g[0]:.3f}), projection {g[1]:.5f} ({g[1]:.3f}), sensor labels {out[start][2]:.5f} ({out[start][2]:.3f})", flush=True)
    return out


if __name__ == "__main__":
    if sys.argv[1:2] == ["--data"]:
        folder = Path(sys.argv[2])
        m = list(beijing(folder))
        if "--store" in sys.argv:
            (HERE / "beijing.json").write_text(json.dumps([x.tolist() for x in m]) + "\n", newline="\n")
        roads = list(traffic(folder))
        if "--store" in sys.argv:
            i = np.triu_indices(963)
            np.savez_compressed(HERE / "roads.npz", sums=np.array([(s[i] + n).astype(np.uint32) for s, n in roads]), steps=[n for _, n in roads])
        roads = [s / n for s, n in roads]
    else:
        m = [np.array(x) for x in json.loads((HERE / "beijing.json").read_text())]
        stored, roads = np.load(HERE / "roads.npz"), []
        for s, n in zip(stored["sums"], stored["steps"]):
            x = np.zeros((963, 963))
            x[np.triu_indices(963)] = s.astype(float) - n
            roads.append((x + np.triu(x, 1).T) / n)
    r = analyse("Beijing", *m, best_sensor_labels)
    assert r["same pairs"][0] > r["same pairs"][1]
    assert all(0 < r[h][0] < r[h][2] and r[h][1] < 0 for h in (0, 1))
    r = analyse("Roads", *roads, bound_sensor_labels)
    assert r["same pairs"][0] > r["same pairs"][1]
    assert all(r[h][1] > r[h][2] for h in (0, 1))
    for h, k in ((0, 61), (1, 59)):
        w = top_effect_witness(roads[1][h::2, h::2], k)
        assert r[h][0] < w
        print(f"Roads, half {h} top-{k} sensor witness: {w:.5f} ({w:.3f}) > sum {r[h][0]:.5f}")
    print("Beijing remains refuted; on Roads, projection beats the tightened sensor-label bound on both halves while additive sum loses to explicit splits.")
    print("OK")
