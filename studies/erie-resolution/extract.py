'Rebuild the pressure-only response on the original bathymetry.'
import csv, json, tarfile, sys
from pathlib import Path
import numpy as np
from scipy.ndimage import label, gaussian_filter1d
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
from numba import njit

RAW=Path(sys.argv[1])
PORTS = ('9063085','9063020')
COAST = ('9063085','9063079','9063063','9063053','9063028','9063020')
# WGS-84 latitude, longitude in the CO-OPS station metadata
COORD = np.array([[41.693554,-83.472275],[41.54364,-82.73139],[41.54086,-81.635475],
                  [41.75975,-81.28106],[42.691307,-79.04733],[42.877445,-78.89047]])


def stations():
    data = json.loads((RAW/'asos.json').read_bytes())['features']
    return sorted(q['id'] for q in data if -84.8<q['geometry']['coordinates'][0]<-77.5 and
                  40<q['geometry']['coordinates'][1]<44 and
                  (q['properties']['archive_begin'] or '')<='2022-01-15' and
                  (q['properties']['archive_end'] or '2099')>='2022-01-16')



def noaa(site,prod,held=False):
    start='20220115' if held else '20220101'
    path=RAW/f'{site}-{prod}-{start}.json'
    if not path.exists() and len(sys.argv)>2:
        path=Path(sys.argv[2])/path.name
    raw=json.loads(path.read_bytes())
    return raw if isinstance(raw,list) else raw['data']


ORIGIN = np.array([42.2, -81.2])
KM = np.pi*6371/180 * np.array([np.cos(np.radians(ORIGIN[0])), 1])
PASSES = np.array([15*60+12, 24*60+5*60+36])  # nominal centers, UTC minutes since Jan 15


def xy(latlon):
    return (np.asarray(latlon)-ORIGIN)[...,::-1]*KM


def airport_pressure():
    sites=stations()
    a=np.full((len(sites),2880,3),np.nan)
    coords=np.zeros((len(sites),2))
    with (RAW/'pressure.csv').open(encoding='utf-8') as f:
        c=csv.reader(f)
        next(c)
        for name,_,lat,lon,t,*p in c:
            i=sites.index(name)
            m=(int(t[8:10])-15)*1440+int(t[11:13])*60+int(t[14:16])
            if 0<=m<2880:
                coords[i]=[float(lat),float(lon)]
                a[i,m]=[float(v) if v not in ('M','') else np.nan for v in p]
    a[(a<20)|(a>34)]=np.nan
    available=np.any(np.isfinite(a),axis=2)
    # At most five intervening minutes interpolated within either pass.
    ok=available.copy()
    for m in PASSES:
        b=available[:,m-150:m+151]
        ok &= (~np.any(~np.lib.stride_tricks.sliding_window_view(b,6,axis=-1).any(axis=-1),
                       axis=-1))[:,None]
    keep=ok.any(axis=1)
    a=a[keep]
    avail=available[keep]
    p=np.full(avail.shape,np.nan)
    p[avail]=np.nanmedian(a[avail],axis=-1)*33.86389
    for i,b in enumerate(avail):
        p[i]=np.interp(np.arange(2880),np.flatnonzero(b),p[i,b])
    return np.array(sites)[keep],coords[keep],p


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


def topo():
    with tarfile.open(RAW/'erie.flt.tar.gz') as z:
        return np.frombuffer(z.extractfile('erie_lld/erie_lld.flt').read(),dtype='<f4').reshape(2401,7201)



def fit(delay_xy,p,m,width=48,band=9,start=None):
    """Slowness (min/km) maximizing aligned energy fraction after temporal bandpass."""
    a=np.arange(-100,101)
    v=p[:,m+a]
    v=gaussian_filter1d(v,1.0,axis=1)-gaussian_filter1d(v,band,axis=1)
    a0=np.arange(-width,width+1)
    c=CubicSpline(a,v,axis=1).c
    ii=np.arange(len(v))[:,None]
    def score(s):
        delay=(delay_xy@s)[:,None]
        k=np.floor(delay).astype(int)
        f=delay-k
        b0,b1,b2,b3=c[:,k+a0+100,ii]
        b=((b0*f+b1)*f+b2)*f+b3
        return -np.sum(b.mean(0)**2)/np.sum((b*b).mean(0))
    if start is None:
        grid=np.mgrid[-.08:.081:.01,-.08:.081:.01].reshape(2,-1).T
        start=min(grid,key=score)
    solution=minimize(score,start,method='Nelder-Mead',bounds=[(-.08,.08)]*2,
                      options=dict(xatol=1e-7,fatol=1e-9))
    return solution.x,-solution.fun,-score(-solution.x),-score(np.zeros(2))


def velocity(s):
    return 1000/60/np.linalg.norm(s),np.degrees(np.arctan2(*s))%360


def align(X,p,s,m,t):
    return np.array([CubicSpline(np.arange(len(v)),v)(m+t+d) for v,d in zip(p,X@s)])



def pressure(t,b,hp=30):
    # Median station residual after removal of the temporal background.
    d=b-gaussian_filter1d(b,hp,axis=1,mode='nearest')
    d-=np.mean(d[:,(t>=-80)&(t<=-60)],axis=1)[:,None]
    window=np.sin(np.pi*.5*np.clip((80-np.abs(t))/20,0.,1.))**2
    return np.median(d,axis=0)*window


def fronts():
    sites,c,p=airport_pressure()
    X=xy(c)
    t=np.arange(-125,126)
    for m in PASSES:
        s=fit(X,p,m)[0]
        b=align(X,p,s,m,t)
        yield m,s,t,pressure(t,b)


G=9.81
RHO=1000.
LWD=173.5
I_ENDS=np.array([0,5])


def level():
    return round(np.nanmedian([records(s,'water_level') for s in COAST])-LWD,4)


def grid(z,n,water,cut=None):
    # Keep wet faces of the largest four-connected basin. Eastern and western
    # river reaches in the DEM are part of the domain. No flux at its limits.
    if cut is None:
        cut=water
    blocks=(2400//n,n,7200//n,n)
    assert 2400%n==0
    a=z[:2400,:7200]
    wet=(a<cut)&(a>-100)
    num=wet.reshape(blocks).sum(axis=(1,3),dtype=np.int32)
    h0=(water-a).astype('float32')
    h0[~wet]=0
    h=h0.reshape(blocks).sum(axis=(1,3))/np.maximum(1,num)
    lab,k=label((num>=.5*n*n)&(h>0))
    good=(lab==np.argmax(np.bincount(lab.ravel())[1:])+1)
    i,j=np.where(good)
    coords=np.column_stack([43-(i*n+(n-1)/2)/1200,-84+(j*n+(n-1)/2)/1200])
    return i,j,h[i,j],coords


def graph(z,n,water,cut=None):
    i,j,h,c=grid(z,n,water,cut)
    X=xy(c)
    dxy=1000*n*KM/1200
    L=len(i)
    cells=np.full((2400//n+2,7200//n+2),-1,np.int32)
    cells[i+1,j+1]=np.arange(L,dtype=np.int32)
    nn=np.empty((L,4),np.int32)
    w=np.empty((L,4))
    for r,(di,dj) in enumerate([(0,-1),(0,1),(-1,0),(1,0)]):
        b=cells[i+1+di,j+1+dj]
        nn[:,r]=np.maximum(0,b)
        w[:,r]=np.where(b>=0,2*G*h*h[b]/(h+h[b])/dxy[r//2]**2,0.)
    pos=xy(COORD)
    gauges=[]
    for a in pos:
        d2=(X[:,0]-a[0])**2+(X[:,1]-a[1])**2
        near=d2.argmin()
        gauges.append((near,np.sqrt(d2[near]),np.union1d([near],np.flatnonzero(d2<1.5**2))))
    return h,c,X,dxy,nn,w,gauges


@njit
def march(nn,w,k,f,head,dt,t0,nstep,ix,ice_drag):
    # eta_tt + r eta_t = div[gh grad(eta + p/(rho g))].
    L=len(k)
    prev=np.zeros(L)
    cur=np.zeros(L)
    phi=np.empty(L)
    obs=np.empty((nstep+1,len(ix)))
    for t in range(nstep+1):
        for a in range(len(ix)):
            obs[t,a]=cur[ix[a]]
        if t==nstep:
            break
        for i in range(L):
            l=t0+t*dt+k[i]
            phi[i]=cur[i]+(head[l]+f[i]*(head[l+1]-head[l]))
        for i in range(L):
            force=0.
            for j in range(4):
                force+=w[i,j]*(phi[nn[i,j]]-phi[i])
            prev[i]=(2*cur[i]-(1-ice_drag[i])*prev[i]+dt*dt*force)/(1+ice_drag[i])
        prev,cur=cur,prev
    return obs


def simulate(domain,s,t,p,damping=0.,end=60):
    h,c,X,dxy,nn,w,gauges=domain
    bound=.94/np.sqrt(G*h.max()*np.sum(1/dxy**2))
    dt=max(d for d in (1,2,3,5,6,10,15,30) if d<=bound)
    delay=-60*(X@s)
    k=np.floor(delay).astype(np.int32)
    f=delay-k
    head=CubicSpline(t*60,p)(np.arange(-7500,7501))*1e5/(G*RHO) # mm
    ix=np.concatenate([np.r_[a,b] for a,_,b in gauges]).astype(np.int32)
    start=-100
    nt=(end-start)*60//dt
    assert (start+125)*60+k.min()>0 and (end+125)*60+k.max()+1<len(head)
    drag=np.broadcast_to(damping,len(k)).copy()*dt/2
    obs=march(nn,w,k,f,head,dt,7500+start*60,nt,ix,drag)
    seconds=start*60+np.arange(nt+1)*dt
    raw=[]
    j=0
    for a,_,b in gauges:
        raw.append([obs[:,j],obs[:,j+1:j+1+len(b)].mean(axis=1)])
        j+=1+len(b)
    return seconds,np.array(raw)


def sample(sec,out,minute):
    # A centered 3-min average at each NOAA 6-min reporting time.
    dt=sec[1]-sec[0]
    j=(np.asarray(minute)*60-sec[0])//dt
    r=90//dt
    assert j.min()>=r and j.max()+r<len(sec)
    w=np.ones(2*r+1)
    w[[0,-1]]=.5
    return (out[...,j[:,None]+np.arange(-r,r+1)]@w)/(2*r)



TIMES=np.arange(-96,55,6)
FIRST=np.array([-43,-5])
START=np.array([-47,-26])
MAIN=np.array([-17,-5])


def marks(k,d):
    # Last average ending before the pressure crosses +.1 hPa,
    # first centered report after crossing, nearest the two crests.
    return np.array([np.floor((START[k]+d-1.5)/6),np.ceil((START[k]+d)/6),
                     np.round((FIRST[k]+d)/6),np.round((MAIN[k]+d)/6)],int)*6



if __name__=='__main__':
    dom=graph(topo(),1,level())
    print('wet cells',len(dom[0]),flush=True)
    with open('response.csv','w',newline='') as stream:
        wr=csv.writer(stream,lineterminator='\n')
        wr.writerow(['pass','station','minutes','level_mm','signal_mm','phase'])
        for k,(m,s,t,p) in enumerate(fronts()):
            sec,out=simulate(dom,s,t,p)
            y=sample(sec,out,TIMES)
            print(k,s,abs(y[I_ENDS,0]).max(),flush=True)
            for i,site in enumerate(COAST):
                readings=records(site,'water_level',True)
                base,first=marks(k,xy(COORD[i])@s)[:2]
                for minute,h in zip(TIMES,y[i,0]):
                    r=readings[(m+minute)//6]
                    if np.isfinite(r):
                        wr.writerow([k+1,site,minute,round(1000*r)-174500,round(h,8),
                                     'base' if minute==base else 'first' if minute==first else ''])
