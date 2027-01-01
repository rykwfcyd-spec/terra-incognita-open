import sys, json
from pathlib import Path
import numpy as np

RAW=Path(sys.argv[1])
COAST = ('9063085','9063079','9063063','9063053','9063028','9063020')
# WGS-84 latitude, longitude in the CO-OPS station metadata
COORD = np.array([[41.693554,-83.472275],[41.54364,-82.73139],[41.54086,-81.635475],
                  [41.75975,-81.28106],[42.691307,-79.04733],[42.877445,-78.89047]])


def noaa(site,prod,held=False):
    start='20220115' if held else '20220101'
    path=RAW/f'{site}-{prod}-{start}.json'
    if not path.exists() and len(sys.argv)>2:
        path=Path(sys.argv[2])/path.name
    raw=json.loads(path.read_bytes())
    return raw if isinstance(raw,list) else raw['data']


def records(site,prod,held=False):
    """UTC 6 min epochs from 1 Jan or 15 Jan for the held-out data."""
    r=noaa(site,prod,held)
    start='2022-01-15' if held else '2022-01-01'
    n=240*(3 if held else (14 if prod=='water_level' else 17))
    j=(np.array([v['t'] for v in r],dtype='datetime64[m]')-np.datetime64(start)).astype(int)//6
    def series(key):
        a=np.full(n,np.nan)
        b=(j>=0)&(j<n)
        a[j[b]]=np.array([float(v[key] or 'nan') for v in r])[b]
        return a
    if prod=='wind':
        s,d=series('s'),np.radians(series('d'))
        return np.array([-s*np.sin(d),-s*np.cos(d)])
    return series('v')


def fill(x):
    b=np.isfinite(x)
    return np.interp(np.arange(len(x)),np.where(b)[0],x[b])


def heights(reveal=False):
    a=np.array([records(s,'water_level') for s in COAST])
    if reveal:
        b=np.array([records(s,'water_level',True) for s in COAST])
        a=np.hstack([a,b])
    return ((a.T-174.5)*1000).round(6)



def atmos():
    p=np.stack([fill(records(s,'air_pressure')) for s in COAST],axis=1)
    # Long records at Toledo, Marblehead, Fairport and Buffalo
    u=np.stack([np.stack([fill(x) for x in records(COAST[i],'wind')],axis=1)
                for i in [0,1,3,5]],axis=1)
    stress=u*np.linalg.norm(u,axis=2,keepdims=True)
    return p,stress.reshape(len(stress),-1)



if __name__=='__main__':
    p,t=atmos()
    np.savez_compressed('controls.npz',Y=heights(True),P=p,T=t)
