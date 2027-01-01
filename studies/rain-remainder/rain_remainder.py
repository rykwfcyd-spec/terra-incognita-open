from pathlib import Path
from types import SimpleNamespace
from functools import lru_cache
import numpy as np

UK = ("chimn", "sheep", "waddn")


@lru_cache(None)
def dataset(uk=False, test=False):
    with np.load(Path(__file__).with_name("measurements.npz")) as z:
        rows = {}
        for key in z.files:
            site, year, field = key.split("_")
            if (site in UK) == uk and (int(year) >= (2024 if uk else 2009)) == test:
                v = z[key]
                rows.setdefault((site, year), {})[field] = v if v.ndim else v.item()
    return [SimpleNamespace(**r) for r in rows.values()]


def spells(mask):
    edges = np.flatnonzero(np.diff(np.r_[False,mask,False].astype(int)))
    return list(zip(edges[::2],edges[1::2]))


def events(a,gap=None,pad=1,deg=4):
    """Half-open event windows [l,r). Gaps use the unpadded supports [s,e)."""
    if gap is None:
        gap = round(1/a.step)
    assert 2*pad<=gap
    out = []
    rain = a.rain
    ok = a.good & (a.temp>=deg)
    for first,last in spells(a.good):
        wet = first + np.flatnonzero(rain[first:last]>0)
        for b in np.split(wet,np.flatnonzero(np.diff(wet)>gap)+1):
            if not len(b):
                continue
            s,e = int(b[0]),int(b[-1]+1)
            l,r = s-pad,e+pad
            if l<first or r>last or not ok[l:r].all():
                continue
            prev = out[-1] if out and ok[out[-1].r:l].all() and not (rain[out[-1].r:l]>0).any() else None
            p = slice(prev.e if prev else max(first,s-gap),s)
            x = round(float(rain[s:e].sum()),6)
            m = int(np.rint(a.bucket[l:r].sum()/a.tip))
            out.append(SimpleNamespace(y=a.y,site=a.site,s=s,e=e,l=l,r=r,x=x,m=m,prev=prev,
                                       gap=s-prev.e if prev else None,p=p))
    return out


def days(a,deg=4):
    complete = (a.good & (a.temp>=deg)).reshape(-1,a.nd).all(1)
    ref = (a.rain>0).reshape(-1,a.nd).any(1)
    obs = (a.bucket>0).reshape(-1,a.nd).any(1)
    return complete,ref,obs


def alternate(a):
    """Use the additional gauge; require records for both independent comparisons."""
    return SimpleNamespace(**(vars(a) | dict(rain=a.other,other=a.rain,good=a.good & np.isfinite(a.other))))


def weather(a):
    """Hourly components integrated per bin. Missing points use fixed, shared defaults."""
    t = np.nan_to_num(a.temp,nan=10)
    rh = np.clip(np.nan_to_num(a.rh,nan=80.),0,100)
    v = .6108*np.exp(17.27*t/(t+237.3))*(1-rh/100)
    w = np.maximum(0,np.nan_to_num(a.wind,nan=2))
    s = np.maximum(0,np.nan_to_num(a.solar,nan=0))
    return a.step*np.array([np.ones(len(t)),v,v*w/3,s/200]).T


def chains(data,third=False,gap=None,pad=1,deg=4):
    """One event may be shared by two pairs; keep it only once. Break at unmeasured flux."""
    for a in data:
        chain = []
        prev = None
        for e in events(a,gap,pad,deg):
            u = float(np.sum(a.other[e.l:e.r])) if third else e.x
            if not np.isfinite(u):
                continue
            link = e.prev is not None and e.prev is prev
            if link:
                sl = slice(prev.r,e.l)
                link = np.sum(a.bucket[sl])==0 and (not third or np.sum(a.other[sl])==0)
            if not link and chain:
                yield a,chain
                chain = []
            chain.append((e,round(1000*min(e.x,u)),round(1000*max(e.x,u))))
            prev = e
        if chain:
            yield a,chain
