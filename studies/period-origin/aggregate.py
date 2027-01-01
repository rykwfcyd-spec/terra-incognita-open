"""Aggregate HiSPARC Event Summary Data, GPS calendar, from a local directory."""
import sys
import csv
from pathlib import Path
from datetime import datetime,timedelta,timezone
from hashlib import sha256
import numpy as np

ROOT = Path(sys.argv[1])
SITES = (501,510,512,513)
WINDOW = 2000
CONTROL = 2000000
MARGIN = CONTROL + WINDOW
manifest = {}


def events(site,start,end):
    path = ROOT / f"s{site}-{start:%Y%m%dT%H%M%S}-{end:%Y%m%dT%H%M%S}.tsv"
    raw = path.read_bytes()
    assert b"HiSPARC data is licensed under Creative Commons Attribution-ShareAlike 4.0" in raw
    manifest[path.name] = sha256(raw).hexdigest()
    t = np.loadtxt(path, usecols=(2,3), dtype=np.int64)
    x = t[:,0]*10**9+t[:,1]
    return (np.sort(x[(x>=ns(start)) & (x<ns(end))]),)


def ns(date):
    return int(date.replace(tzinfo=timezone.utc).timestamp()) * 10**9


def hits(x, y):
    left = np.searchsorted(y, x-WINDOW)
    count = np.searchsorted(y, x+WINDOW, side="right") - left
    return left, count


def clusters(data, a, b, sites):
    minutes = (b-a)//(60*10**9)
    width = 2**len(sites)
    rows = np.concatenate([np.column_stack([data[s][0], np.full(len(data[s][0]), 1 << i)])
                           for i, s in enumerate(sites)])
    if len(rows) == 0:
        return np.zeros((minutes, width), dtype=np.int64), 0
    rows = rows[rows[:, 0].argsort(kind="stable")]
    first = np.r_[0, np.flatnonzero(np.diff(rows[:, 0]) > WINDOW)+1]
    last = np.r_[first[1:]-1, len(rows)-1]
    tag = np.bitwise_or.reduceat(rows[:, 1], first)
    use = (rows[first, 0] >= a+MARGIN) & (rows[last, 0] < b-MARGIN)
    size = np.array([int(j).bit_count() for j in tag])
    bad = (rows[last, 0]-rows[first, 0] > WINDOW) | (last-first+1 != size)
    group = (rows[first, 0]-a)//(60*10**9)
    counts = np.bincount((tag+width*group)[use & ~bad], minlength=width*minutes)
    return counts.reshape(-1, width), int(bad[use].sum())


J = 1_000_000
M = 200_000_000_000
P = 100_000
SCALE = 10**6


def readings(a, data, start, end):
    i = SITES.index(a)
    b, c = (SITES+SITES)[i+1:i+3]
    x = data[a][0]
    margin = CONTROL + WINDOW
    x = x[(x >= ns(start)+margin) & (x < ns(end)-margin)]
    z = (hits(x, data[b][0])[1] > 0).astype(np.int64) + 2*(hits(x, data[c][0])[1] > 0)
    print("day", start.date(), a, len(x), np.bincount(z, minlength=4).tolist(), flush=True)
    return x-ns(start), z


def consecutive(x, mark):
    left = np.arange(0, len(x)-1, 2)
    gap = x[left+1]-x[left]
    use = (gap <= 5_000_000_000) & (mark[left]+mark[left+1] == 3)
    first = mark[left[use]]
    return gap[use], np.where((first == 0) | (first == 3), 1, -3)


def frequency_scores(gaps, signs):
    delta = np.zeros(J+2, dtype=np.int64)
    for g, val in zip(gaps.tolist(), signs.tolist()):
        d = 2*g
        r = 17_000_000_000-g
        if d == 0:
            delta[0] += val
            continue
        n = (d*J+r)//M + 1
        centers = np.arange(n, dtype=np.int64)*M
        start = np.maximum(0, (centers+d-1-r)//d)
        after = np.minimum(J, (centers+r)//d)+1
        # 同じ組の適用区間は離れており、各配列内に重複番地はない。
        delta[start] += val
        delta[after] -= val
    return delta[:-1].cumsum()


def residue_scores(x, mark, first, last):
    out=np.zeros(last-first+1,dtype=np.int64)
    for p in range(first,last+1):
        a,b,c,d=np.bincount(4*(x%p)+mark,minlength=4*p).reshape(-1,4).T
        n=a+b+c+d
        out[p-first]=((a*d-2*b*c)*SCALE//np.maximum(1,n-1+n%2)).sum()
    return out


def write(name,fields,rows):
    with open(name,'w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(rows)


def stamps(day,h,length,sites):
    start=datetime.fromisoformat('2019-'+day)+timedelta(hours=h)
    end=start+timedelta(hours=length)
    return {s:events(s,start,end) for s in sites},start,end


def ratios():
    rows=[]
    for day in ("05-12","05-19","06-03"):
        data,start,end=stamps(day,0,12,SITES)
        for site in (513,510):
            counts,bad=clusters(data,ns(start),ns(end),(501,512,site))
            assert bad==0
            rows.extend([[site,*row] for row in counts])
    write("minutes.csv","site 0 1 2 3 4 5 6 7",rows)


def grouped():
    rows=[]
    for day in ('05-12','05-19','06-03','05-14','05-21','06-05','05-30'):
        for sites in ([SITES,SITES[1:]] if day=='05-30' else [SITES]):
            for h in (0,12):
                data,start,end=stamps(day,h,12,sites)
                counts,bad=clusters(data,ns(start),ns(end),sites)
                x=counts.sum(axis=0).tolist()
                if len(sites)==3:
                    x=[v for k in x for v in (k,0)]
                rows.append([day,h,len(sites),bad,*x])
    write('groups.csv','day hour sites excluded '+' '.join(map(str,range(16))),rows)


def clocks():
    results=[]
    sets=[stamps(day,0,4,SITES) for day in ('05-11','05-18','06-02')]
    for site in SITES:
        days=[readings(site,*row) for row in sets]
        counts=sum(np.bincount(m,minlength=4) for x,m in days)
        e=int(sum(counts))//1000
        g,v=zip(*(consecutive(x,m) for x,m in days))
        score=frequency_scores(np.concatenate(g),np.concatenate(v))-3*e
        assert all(len(x)<100000 for x,m in days)
        exact=sum(residue_scores(x,m,1,P) for x,m in days)-2*e*SCALE
        results.append([site,*counts,e,exact.argmin()+1,exact.min(),score.argmin(),score.min()])
        print(results[-1],flush=True)
    write('clocks.csv','site neither B C both errors p micro_score j score',results)


if __name__=='__main__':
    ratios()
    grouped()
    clocks()
    write('sources.csv','file sha256',sorted(manifest.items()))
