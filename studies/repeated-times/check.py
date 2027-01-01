"""Exact comparisons of saved binary64 timestamps and closed lag intervals."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import csv
import numpy as np

ROOT=Path(__file__).resolve().parent
TARGET={(6,'Alice'):(21453,3036),(6,'Bob'):(21656,3831),(7,'Bob'):(5098,3859),
        (8,'Bob'):(19626,3781),(21,'Bob'):(21391,4671)}


def streams():
    with (ROOT/'streams.csv').open() as f:
        info={(int(r['run']),r['side']):(int(r['entries']),int(r['segments']))
              for r in csv.DictReader(f)}
    assert len(info)==50 and max(n for n,k in info.values())<2000000
    total=0
    step=F(163840,10**9)
    with np.load(ROOT/'segments.npz') as z:
        groups=defaultdict(list)
        for key in z.files:
            run,side,start,d=key.split('_')
            n=int(run)
            a,b=z[key]
            assert len(a)>=1000 and int(start)+int(d)+len(a)<=info[n,side][0]
            assert np.all(np.diff(a)>=0) and np.all(np.diff(b)>=0)
            delta=[F(float(v))-F(float(u)) for u,v in zip(a,b)]
            lo,hi=min(delta),max(delta)
            center=(lo+hi)/2
            steps=round(center/step)
            assert hi-lo<=F(2,10**13)
            assert abs(center-steps*step)<F(1,10**15)
            groups[n,side].append((len(a),steps))
            print(key,len(a),steps)
        assert set(groups)==set(TARGET)
        for key,(length,count) in info.items():
            assert len(groups[key])==count
            if count:
                assert max(groups[key])==TARGET[key]
                if key[1]=='Bob':
                    total+=info[key[0],'Alice'][0]*TARGET[key][0]
        assert len(z.files)==16 and total==100314841246
        print(len(info),len(z.files),total,"step ns",163840,"tolerance ns",1e-4)


def contacts(run,target):
    with np.load(ROOT/f'bounds-{run}.npz') as data:
        upper={int(i):int(n) for n,i in data['rows']}
        assert int(data['threshold'])<=target
    groups=defaultdict(list)
    with (ROOT/f'contacts-{run}.csv').open() as f:
        for row in csv.DictReader(f):
            h,s,i,j,d=map(int,row.values())
            groups[h].append((s,i,j,d))
    assert all(n<=target or i in groups for i,n in upper.items())
    radius=3*2**96
    best=unique=0
    for pairs in groups.values():
        for edge in {d-radius for _,_,_,d in pairs}:
            hits=[set(),set()]
            for side,i,j,d in pairs:
                if abs(edge-d)<=radius:
                    hits[side].add((i,j))
            best=max(best,min(len({i for i,j in h}) for h in hits))
            # Exhibit disjoint pairs directly, including across copies.
            taken=set()
            sizes=[]
            for h in hits:
                seen=set()
                for i,j in sorted(h):
                    if i not in seen and j not in taken:
                        seen.add(i)
                        taken.add(j)
                sizes.append(len(seen))
            unique=max(unique,min(sizes))
    assert best==unique==target and 200*best<TARGET[run,'Bob'][0]
    print(run,len(upper),len(groups),best,unique)


if __name__=='__main__':
    print("bin ns", 1024*10**9/819200000000, "enlarged radius ns", 3+1/100)
    streams()
    for run,answer in [(6,20),(7,10),(8,18),(21,19)]:
        contacts(run,answer)

def window_checks():
    tests = defaultdict(list)
    with (ROOT/'widths.csv').open() as f:
        for r in csv.DictReader(f):
            j,b,w,n,l,p,e,c,d = [int(r[k]) for k in
                'run broad width_ns singles low pairs paired_low controls control_low'.split()]
            assert 0<=e<=p and 0<=l<=n and 0<=d<=c
            if w not in (3,48):
                continue
            a,q = F(l,n),F(e,p)
            gap = 8*p>c and a-F(8*e-d,8*p-c)>F(3,100)
            bound = q<F(9,10) and 1-9*(1-a)/(9-10*q)>F(1,40)
            peak = 10*c<8*p
            tests[b,j].append((gap,bound if w==48 else True,peak if w==48 else True,
                               w==48 or (abs(float(r['lag_ns']))>1000 and peak)))
    misses={6,7,8,21}
    for (b,j),values in tests.items():
        assert len(values)==4
        results=list(map(all,zip(*values)))
        if b:
            assert not results[3]
        else:
            assert results[:3]==[j not in misses]*3
    assert {j for b,j in tests if b}==misses
    assert len(tests)==27
    peaks=[-1872235617.5,-1241615457.5,-622136417.5,-620334177.5,
           -1245547617.5,-1872890977.5,-2492206178.5,-3110374498.5]
    assert all(abs((x+35937.5+81920)%163840-81920)<=1 for x in peaks)
    x,y=[int(peaks[i+1]-peaks[i]) for i in (0,2)]
    assert F(x,y)==F(3849,11) and F(y+4,11)<F(163840364,1000)
    assert 4*(F(x,y)+1)/163840<F(1,11)
    print("phase windows 19/23, recovery 0/4, lag grid 163840 ns")

window_checks()
