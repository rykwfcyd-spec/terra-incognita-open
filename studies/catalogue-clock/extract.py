'Rebuild weekday morning catalogue intersections from the files in inputs.csv.'
import datetime as dt
import csv
import hashlib
import re
import sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

RAW=Path(sys.argv[1])
EPOCH=dt.date(2008,1,1)
YEARS=range(2008,2018)

with open('inputs.csv') as stream:
    for row in csv.DictReader(stream):
        assert hashlib.sha256((RAW/row['file']).read_bytes()).hexdigest()==row['sha256']


def scsn():
    rows=[]
    for y in YEARS:
        for line in (RAW/f'{y}.catalog').read_text().splitlines():
            if not line.strip() or line.startswith('#'):
                continue
            date,t,kind,r,m,typ,lat,lon,z,q,i,n,ng=line.split()
            date=dt.date.fromisoformat(date.replace('/','-'))
            h,mi,s=t.split(':')
            sec=(date-EPOCH).days*86400+3600*int(h)+60*int(mi)+float(s)
            rows.append((sec,int(i),float(lat),float(lon),float(z),float(m),kind=='qb'))
    return dict(zip('t id lat lon z m blast'.split(),map(np.asarray,zip(*rows))))


def white():
    with (RAW/'white-2021.csv').open() as f:
        next(f)
        rows=[a for line in f if (a:=line.split()) and int(a[5][:4]) in YEARS]
    values=np.asarray([a[:5] for a in rows],float)
    data=dict(zip('id lat lon z m'.split(),values.T))
    data['id']=data['id'].astype(int)
    data['t']=(np.array([a[5] for a in rows],dtype='datetime64[us]')-np.datetime64('2008-01-01')).astype('int64')/1e6
    return data


def qtm():
    d=np.loadtxt(RAW/'qtm_final_9.5dev.hypo',skiprows=1,usecols=range(11))
    d=d[(d[:,10]>=0)&(d[:,10]<2)]
    day=dates(*d[:,:3].T)
    t=day*86400+d[:,3]*3600+d[:,4]*60+d[:,5]
    return dict(t=t,id=d[:,6].astype(int),lat=d[:,7],lon=d[:,8],z=d[:,9],m=d[:,10])


def dates(y,m,d):
    a=np.array([[0]+[(dt.date(k,h,1)-EPOCH).days for h in range(1,13)]
                for k in YEARS])
    return a[np.asarray(y,dtype=int)-EPOCH.year,np.asarray(m,dtype=int)]+np.asarray(d,dtype=int)-1


def limit(year,spring):
    date=dt.date(year,3 if spring else 11,8 if spring else 1)
    return (date-EPOCH).days+(6-date.weekday())%7


def civil(seconds):
    """PST through the year. Easterly shift means summer clock time minus 1 h."""
    day=np.floor((seconds-28800)/86400).astype(int)
    hour=(seconds/3600-8)%24
    weekday=(day+EPOCH.weekday())%7
    boundaries=np.array([limit(y,a) for y in YEARS for a in [True,False]])
    ii=np.argmin(abs(day[:,None]-boundaries[None,:]),axis=1)
    offset=day-boundaries[ii]
    spring=ii%2==0
    dst=np.where(spring,offset>=0,offset<0)
    return dict(day=day,hour=hour,dow=weekday,edge=ii,rel=offset,spring=spring,dst=dst)


def dxy(lat,lon):
    return np.column_stack([(lon+117)*92.2,(lat-34)*111.2])


def polygons(urban):
    import zipfile
    with zipfile.ZipFile(RAW/'states.zip') as f:
        doc=f.read(next(x for x in f.namelist() if x.endswith('.kml'))).decode('utf-8')
    polys=[]
    for mark in doc.split('<Placemark')[1:]:
        if not urban and '<td>CA</td>' not in mark:continue
        flag='U' if ('<td>U</td>' in mark or not urban) else 'C'
        for polygon in mark.split('<Polygon>')[1:]:
            rings=[]
            for part in re.findall('<coordinates>(.*?)</coordinates>',polygon.split('</Polygon>')[0],re.S):
                v=np.fromstring(part.replace(',',' '),sep=' ').reshape(-1,3)[:,:2]
                if v[:,1].max()<31 or v[:,1].min()>38 or v[:,0].max()<-123 or v[:,0].min()>-113:continue
                rings.append(v)
            if rings:polys.append((flag,rings))
    return polys


def inside_ring(lon,lat,ring):
    # Scan each non-horizontal edge over its own half-open latitude interval.
    order=np.argsort(lat)
    y=lat[order]
    inside=np.zeros(len(y),bool)
    cuts=np.searchsorted(y,ring[:,1])
    for j in np.flatnonzero(np.diff(cuts)):
        a,b=cuts[j:j+2]
        sel=order[min(a,b):max(a,b)]
        x0,y0=ring[j]
        x1,y1=ring[j+1]
        inside[sel]^=lon[sel]<x0+(lat[sel]-y0)*(x1-x0)/(y1-y0)
    return inside


def california(lat,lon):
    result=np.zeros(len(lat),bool)
    for _,rings in polygons(False):
        poly=inside_ring(lon,lat,rings[0])
        for r in rings[1:]:
            poly &= ~inside_ring(lon,lat,r)
        result|=poly
    return result


def match(t0,x0,t1,x1,sec=2.,km=8.):
    # Sparse one-to-one match. Shortest normalized 3-dimensional offset takes priority.
    order=np.argsort(t1)
    tt=t1[order]
    left,right=np.searchsorted(tt,t0-sec),np.searchsorted(tt,t0+sec,side='right')
    sizes=right-left
    a=np.repeat(np.arange(len(t0)),sizes)
    b=order[np.repeat(left-(np.cumsum(sizes)-sizes),sizes)+np.arange(len(a))]
    dist=np.linalg.norm(x0[a]-x1[b],axis=1)
    cost=(dist/km)**2+((t0[a]-t1[b])/sec)**2
    ix=np.flatnonzero(dist<=km)
    out=np.full(len(t0),-1,int)
    claimed=np.zeros(len(t1),bool)
    for j in ix[np.argsort(cost[ix],kind='stable')]:
        if out[a[j]]==-1 and not claimed[b[j]]:
            out[a[j]]=b[j]
            claimed[b[j]]=True
    return out


def restrict(d,sel):
    return {k:v[sel] for k,v in d.items()}


def eligible(d,side='weekday',clean=True,days=56):
    if side=='weekday':
        weekdays=d['dow']<5
    elif side=='weekend':
        weekdays=d['dow']>=5
    else:
        weekdays=True
    keep=(weekdays&(abs(d['rel'])<=days)&(d['rel']!=0)&(d['hour']>=2)&(d['hour']<10)&
          (d['m']>=0)&(d['m']<2)&d['ca']&~d['blast'])
    if clean:
        keep &= (d['blast_km']>=5)&(d['z']>=3)
    return keep



def selected(d):
    d.update(civil(d['t']))
    d['ca']=np.ones(len(d['t']),bool)
    d['blast_km']=tree.query(dxy(d['lat'],d['lon']))[0]
    a=restrict(d,eligible(d))
    return restrict(a,california(a['lat'],a['lon']))


s=scsn()
tree=cKDTree(dxy(s['lat'],s['lon'])[s['blast']])
s['event']=s['id']
q,w=qtm(),white()
q['blast']=np.isin(q['id'],s['id'][s['blast']])
q['event']=np.where(np.isin(q['id'],s['id']),q['id'],-1)
j=match(w['t'],dxy(w['lat'],w['lon']),s['t'],dxy(s['lat'],s['lon']))
w['event']=np.where(j>=0,s['id'][j],-1)
w['blast']=(j>=0)&s['blast'][j]
q,w,s=map(selected,(q,w,s))
a,b=[restrict(d,d['event']<0) for d in (w,q)]
j=match(a['t'],dxy(a['lat'],a['lon']),b['t'],dxy(b['lat'],b['lon']))
take=~np.isin(w['event'],q['event'])
take[w['event']<0]=j<0
extra=~np.isin(s['id'],np.r_[q['event'],w['event']])
cells=np.zeros((2,2,16,7),int)
design=np.zeros((2,8,2,16,2),int)
flags_q=np.where(q['event']>=0,6,2)
flags_q[np.isin(q['event'],w['event'][w['event']>=0])]+=1
flags_q[np.flatnonzero(q['event']<0)[j[j>=0]]]+=1
for d,flags in [(q,flags_q),(restrict(w,take),np.where(w['event'][take]>=0,5,1)),
                (restrict(s,extra),np.full(extra.sum(),4))]:
    key=(d['edge']%2,(4*d['m']).astype(int),d['dst'].astype(int),((d['hour']-2)*2).astype(int))
    np.add.at(design[...,0],key,1)
    np.add.at(design[...,1],key,flags>=4)
    np.add.at(cells,(d['edge']%2,d['dst'].astype(int),((d['hour']-2)*2).astype(int),flags-1),1)
np.savetxt('counts.csv',cells.reshape(-1,7),fmt='%d',delimiter=',')
print(cells.sum((1,2,3)),cells[:,:,:,3:].sum((1,2,3)))

with open('design.csv','w',newline='') as f:
    writer=csv.writer(f,lineterminator='\n')
    writer.writerow('season bin summer halfhour n listed'.split())
    for s,j,d,i in np.ndindex(2,8,2,16):
        writer.writerow([('spring','fall')[s],j,d,i,*design[s,j,d,i]])
