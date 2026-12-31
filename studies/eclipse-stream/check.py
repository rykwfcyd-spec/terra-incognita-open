import csv
from datetime import date, timedelta
from pathlib import Path

import numpy as np

import andrews
import gauges


def read(name):
    with Path(__file__).with_name(name+'.csv').open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def compare():
    selected = list(gauges.measurements())
    dates = [str(date(2017, 6, 22)+timedelta(days=k)) for k in gauges.DAYS]
    for group, expected, ranks in [("totality", [15, 14], [0, 1]),
                                   ("partial", [15, 13], [12, 26])]:
        stations = {s["site"]: v for s, _, v in selected if s["group"] == group}
        print(group, "selected", len(stations))
        if group == "totality":
            glacier = stations.pop("06221400")
            assert glacier[-1, 0] > 0
            print("Dinwoody scores", *glacier[-1])
        assert len(stations) == (16 if group == "totality" else 25)
        saved = read(group+"-scores")
        assert len(saved) == len(stations) and {r["site"] for r in saved} == set(stations)
        for r in saved:
            scores = np.array([float(r[t]) for t in dates])
            np.testing.assert_allclose(stations[r["site"]][:, 0], scores, rtol=1e-9, atol=1e-8)

        values = np.stack(list(stations.values()))
        valid = np.isfinite(values).all(2).sum(0)
        positive = (values > 0).sum(0)
        for r in read("flank-components"):
            if (r["col"], r["offset"], int(r["outer"])) == ("q", "30", int(group == "partial")):
                np.testing.assert_allclose(stations[r["site"]][-1],
                                           [float(r["original"]), float(r["corrected"])],
                                           rtol=1e-9, atol=1e-8)
        rows = {r["date"]: r for r in read("flank-summary")
                if r["col"] == "q" and r["offset"] == "30" and r["group"] == group.removesuffix("ity")}
        for j, t in enumerate(dates):
            r = rows[t]
            assert valid[j] == int(r["n"])
            assert list(positive[j]) == [int(r["positive"]), int(r["corrected_pos"])]

        use = valid[:-1]*4 >= 3*valid[-1]
        count = (positive[:-1]*valid[-1] >= positive[-1]*valid[:-1, None])[use].sum(0)
        assert valid[-1] == len(stations) and list(positive[-1]) == expected
        assert use.sum() == 54 and list(count) == ranks
        print(group, "n", valid[-1], "positive, before and after adjustment", *positive[-1],
              "days as high", *count, "of", use.sum())


compare()
andrews.check()
