"""Fit on early years and score later years. All amounts in mm."""
import numpy as np
from rain_remainder import dataset, chains, alternate
from rain_forecast import calibration, plan, profile, masks, physical, empirical, COLUMNS
from bounds import whole


def predict(uk, variant="calibrated"):
    train, test = dataset(uk), dataset(uk, True)
    cal = calibration(train, uk)
    if variant == "raine":
        train, test = list(map(alternate, train)), list(map(alternate, test))
    early, late = (plan(data, cal, variant) for data in (train, test))
    a = masks(late)
    rates, _ = profile(early, {"weather": COLUMNS["weather"]})
    models = physical(late, rates)
    if variant == "calibrated":
        models["regression"] = empirical(early, late)
    print("UK" if uk else "AT", variant, rates, flush=True)
    print("observed", a.obs[a.weak].sum(), a.weak.sum(), a.wet[a.ok].sum(), a.ok.sum())
    result = {}
    for name, model in models.items():
        p, q = model.event[a.weak], model.day[a.ok]
        result[name] = np.array([p.sum(), q.sum(), ((p-a.obs[a.weak])**2).mean(),
                                 ((q-a.wet[a.ok])**2).mean()])
        print(name, *result[name], flush=True)
    if variant != "calibrated":
        if uk:
            assert rates["weather"] == 0
        return
    target = [229, 740] if uk else [20, 130]
    assert [a.obs[a.weak].sum(), a.wet[a.ok].sum()] == target
    assert [a.weak.sum(), a.ok.sum()] == ([541,1540] if uk else [746,224])
    w = result["weather"]
    assert np.allclose(w[:2], [247.71885,707.46286] if uk else [10.05038,92.17429], atol=1e-5, rtol=0)
    assert np.all(abs(w[:2]-target) < abs(result["empty"][:2]-target))
    assert np.all(result["regression"][2:] < w[2:])
    if uk:
        b = masks(early)
        dry = a.ok & (a.ref==0)
        print("bucket only", a.wet[dry].sum(), "reference only", a.ref[a.ok & (a.wet==0)].sum())
        extra = sum((dry & (a.dg==site)).sum()*b.wet[b.ok & (b.ref==0) & (b.dg==site)].mean()
                    for site in set(b.dg))
        corrected = [models[n].day[a.ok & ~dry].sum()+extra for n in ("empty","weather")]
        print("dry corrected", corrected)
        assert 740 < corrected[0] < corrected[1]
        hours = a.met[:,0]
        for lo,hi in zip([1,3,12,24],[3,12,24,np.inf]):
            ix = np.array([r.weak and r.linked and r.complete for r in late[0]]) & (hours>=lo) & (hours<hi)
            print(lo, ix.sum(), a.obs[ix].sum(), models["weather"].carry[ix].mean())
        station = dataset(True,True)[-1]
        j = station.t.searchsorted(np.datetime64("2025-09-15"))
        u = slice(j-1,j+49)
        upper = np.maximum(station.rain[u], station.other[u]).sum()*1.1+.05
        assert np.isclose(station.tip-upper,.0343) and np.isclose(station.bucket[j:j+48].sum(),station.tip)
        print(round(np.maximum(station.rain[u],station.other[u]).sum(),3), station.site, station.t[j], station.tip, upper, station.tip-upper)
    for y in sorted(set(a.gy)):
        print(y, [(k, round(v.event[a.weak & (a.gy==y)].sum(),3),
                   round(v.day[a.ok & (a.dgy==y)].sum(),3)) for k,v in models.items()],
              a.obs[a.weak & (a.gy==y)].sum(), a.wet[a.ok & (a.dgy==y)].sum())


def intervals():
    for held, gap, pad, margin, lower, upper, denom in [
        (True,2,1,500,2,47,120), (True,2,1,590,0,47,120), (True,2,1,634,-1,47,120),
        (True,2,0,500,16,32,376), (True,4,1,500,3,170,527), (True,4,0,500,0,3,42),
        (False,2,1,500,-173,240,588)]:
        rows = list(chains(dataset(True, held), True, gap, pad))
        s, _ = whole(rows, margin)
        print(held, gap, pad, margin/10000, s)
        assert (s["lower"],s["upper"],s["denominator"]) == (lower,upper,denom)
        if held and gap == 2 and pad == 1:
            assert (s["short"],s["long"],s["exceptions"]) == (120,20,8)


if __name__ == "__main__":
    intervals()
    predict(True)
    predict(False)
    predict(True,"literal")
    predict(True,"raine")
