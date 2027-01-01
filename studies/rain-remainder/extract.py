"""Vernagtbach and COSMOS-UK. Escher-Vetter, Braun & Siebers (2014), PANGAEA.829530, CC BY 3.0.
Training stops at 2008 for Vernagtbach and 2023 in the UK.
"""
from pathlib import Path
from types import SimpleNamespace
from functools import lru_cache


import numpy as np

ROOT = Path.cwd()
DATA = ROOT
IDS = dict(enumerate([829516,829517,829528,829519,829520,829521,829522,829523,829524,829525,829526],2002))
TRAIN = tuple(range(2002,2009))
TEST = tuple(range(2009,2013))
# Technical comments §5 table 2, inclusive
GERTSCH = dict(enumerate([
    ('05-02','11-30'),('04-30','10-20'),('04-27','10-24'),('04-29','10-24'),
    ('04-27','11-22'),('04-29','12-16'),('04-30','11-05'),('06-04','11-16'),
    ('04-09','10-23'),('04-29','09-28'),('05-02','10-25')],2002))


def source(y):
    return (DATA / f"{IDS[y]}.tsv").read_bytes()


def tsv(y):
    return source(y).decode('utf-8-sig').split('*/',1)[1].strip('\r\n').splitlines()


@lru_cache(None)
def read(y):
    lines = tsv(y)
    cols = lines[0].split('\t')
    meta = source(y).decode('utf-8-sig').split('*/')[0]
    ttt = [q for q in meta.splitlines() if '(TTT)' in q and 'averaging' in q and 'maximum' not in q.lower() and 'minimum' not in q.lower()]
    j = [i for i,s in enumerate(cols) if s.startswith('TTT [')][next(i for i,q in enumerate(ttt) if 'ventilation fan' in q)]
    idx = [j]+[next(i for i,s in enumerate(cols) if s.startswith(key)) for key in
               ('Precip sum [','Precip diff [','Precip [','RH [','ff [','SWD [')]
    v = np.genfromtxt(lines[1:],usecols=idx,delimiter='\t',comments=None)
    d = np.array([s.split('\t',1)[0] for s in lines[1:]],dtype='datetime64[m]')
    t = np.arange(f'{y}-01-01T00:05',f'{y+1}-01-01T00:00',np.timedelta64(10,'m'),dtype='datetime64[m]')
    b = np.full((len(t),len(idx)),np.nan)
    u = t.searchsorted(d)
    assert len(np.unique(d))==len(u) and (t[u]==d).all(),y
    b[u] = v
    temp, level, rain, bucket, rh, wind, solar = b.T
    start,end = [np.datetime64(f'{y}-{a}') for a in GERTSCH[y]]
    summer = (t>=np.datetime64(f'{y}-05-01')) & (t<np.datetime64(f'{y}-11-01'))
    within = summer & (t>=start) & (t<end+1)
    good = within & np.isfinite(rain) & np.isfinite(bucket) & np.isfinite(temp)
    return SimpleNamespace(y=y,t=t,temp=temp,level=level,rain=rain,bucket=bucket,rh=rh,
                           site='vern',tip=TIP,step=1/6,nd=144,
                           wind=wind,solar=solar,within=within,good=good)

TIP = .096


UK = ('chimn','sheep','waddn')
UK_ID = 'dde10e2b-ee1a-4b2b-a247-176db2f7bb31'
UK_TRAIN = tuple(range(2020,2024))
UK_TEST = (2024,2025)
UK_TIP = dict(zip(UK,[.199,.197,.202]))
# EIDC COSMOS-UK 2013-2025, Open Government Licence v3.0. Supporting information §§3,7.
INSTALLED = dict(zip(UK,['2020-02-12','2020-02-11','2020-02-13']))


def ukfile(site,suffix=''):
    return DATA / f"cosmos-uk_{site}_hydrosoil_sh_2013-2025{suffix}.csv"


@lru_cache(None)
def uksite(site,test=False):
    years = UK_TEST if test else UK_TRAIN
    fields = ['TA','PRECIP','PRECIP_TIPPING','RH','WS','SWIN','PRECIP_RAINE']
    t0,t1 = [f'{y}-01-01T00:00:00Z' for y in (years[0],years[-1]+1)]
    tm = np.arange(t0[:-1],t1[:-1],np.timedelta64(30,'m'),dtype='datetime64[s]')
    b = np.full((len(tm),len(fields)),np.nan)
    with (ukfile(site).open(encoding='utf-8-sig',newline='') as d,
          ukfile(site,'_flags').open(encoding='utf-8-sig',newline='') as f):
        cn,cf = next(d).strip().split(','),next(f).strip().split(',')
        jn = [cn.index(q) for q in fields]
        jf = [cf.index(q+'_FLAG') for q in fields]
        old = -1
        for row,flags in zip(d,f,strict=True):
            stamp = row[:20]
            if stamp<=t0:
                continue
            if stamp>t1:
                break
            assert stamp==flags[:20] and stamp.endswith('Z')
            i = int((np.datetime64(stamp[:-1])-tm[0])/np.timedelta64(30,'m'))-1
            assert i>old and tm[i]+np.timedelta64(30,'m')==np.datetime64(stamp[:-1])
            old = i
            v,z = row.rstrip().split(','),flags.rstrip().split(',')
            b[i] = [float(v[j]) if not z[k] and v[j] and float(v[j])!=-9999 else np.nan for j,k in zip(jn,jf)]
    out = []
    for y in years:
        year = (tm>=np.datetime64(f'{y}-01-01')) & (tm<np.datetime64(f'{y+1}-01-01'))
        t = tm[year].astype('datetime64[m]')
        temp,rain,bucket,rh,wind,solar,other = b[year].T
        within = t>=np.datetime64(INSTALLED[site])
        good = within & np.isfinite(rain) & np.isfinite(bucket) & np.isfinite(temp)
        out.append(SimpleNamespace(y=y,site=site,t=t,temp=temp,rain=rain,bucket=bucket,
                                   rh=rh,wind=wind,solar=solar,other=other,good=good,
                                   within=within,tip=UK_TIP[site],step=.5,nd=48))
    return out


if __name__ == "__main__":
    import csv
    import hashlib
    import sys
    DATA = Path(sys.argv[1])
    with open("inputs.csv", encoding="utf8") as stream:
        for row in csv.DictReader(stream):
            k = row["part"]
            path = DATA / (str(IDS[int(k)])+".tsv" if k.isdigit() else row["url"].split("/")[-1])
            assert hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"]
    arrays = {}
    for a in [read(y) for y in TRAIN + TEST] + [a for site in UK for test in (False,True) for a in uksite(site,test)]:
        for field, val in vars(a).items():
            if field != "within":
                arrays[f"{a.site}_{a.y}_{field}"] = val
    np.savez_compressed("measurements.npz", **arrays)
