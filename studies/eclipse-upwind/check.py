"""ASOS five-minute cloud proxy, NASA Bessel elements."""
import csv, pathlib, collections
from math import sin,cos,tan,radians,degrees,atan,acos,sqrt,hypot,pi
import numpy as np
from scipy.optimize import minimize_scalar, brentq

def obsc(t,lat,lon):
    u=atan(.99664719*tan(radians(lat)))
    h=radians(89.59122+15.004084*t+lon-70.6*360/86164.1)
    d=radians(7.58620+.014844*t-.000002*t*t)
    x=-.318157+.5117105*t+.0000326*t*t-.0000085*t**3-cos(u)*sin(h)
    y=.219747+.2709586*t-.0000594*t*t-.0000047*t**3-.99664719*sin(u)*cos(d)+cos(u)*cos(h)*sin(d)
    z=.99664719*sin(u)*sin(d)+cos(u)*cos(h)*cos(d)
    l=.535813+.0000618*t-.0000128*t*t-.0046683*z
    m=-.010274+.0000615*t-.0000127*t*t-.004645*z
    a,b,r=(l+m)/2,(l-m)/2,hypot(x,y)
    if r>=l:return 0.
    if r<=abs(m):return min(1.,(b/a)**2)
    A=acos((r*r+a*a-b*b)/(2*r*a))
    B=acos((r*r+b*b-a*a)/(2*r*b))
    return (a*a*A+b*b*B-r*a*sin(A))/(pi*a*a)

def ingress(lat,lon,late=False):
    f=lambda t:obsc(t,lat,lon)
    t=minimize_scalar(lambda t:-f(t),bounds=(-3,3),method='bounded').x
    if f(t)<.15:return None
    if late and f(3)>=.15:return None
    bounds=(t,3) if late else (-3,t)
    return brentq(lambda x:f(x)-.15,*bounds)*3600-70.6,f(t)

def read(day):
    path=pathlib.Path(__file__).with_name(f'eclipse{day}.csv')
    sites=collections.defaultdict(dict)
    with path.open() as fp:
        for row in csv.DictReader(fp):
            st,dt,lo,la,wd,ws,cover,base=row.values()
            if 'M' in (lo,la,wd,ws,cover):continue
            if cover not in ('FEW','SCT','BKN','OVC','CLR','SKC'):continue
            if base=='M' and cover not in ('CLR','SKC'):continue
            if not (25<float(la)<50 and -125<float(lo)<-66):continue
            h,m=map(int,dt[-5:].split(':'))
            v=float(ws)*.514444
            ang=radians(float(wd))
            low=base!='M' and 0<float(base)<=6500
            sites[st][3600*(h-18)+60*m]=(float(la),float(lo),v*cos(ang),v*sin(ang),int(low),float(base) if low else 0)
    return sites

def sample(day):
    sites=read(day)
    out=[]
    for st,obs in sites.items():
        la,lo=list(obs.values())[0][:2]
        event=ingress(la,lo)
        if not event:continue
        t,peak=event
        pre=[v for k,v in obs.items() if -1800<=k-t<0]
        post=[v for k,v in obs.items() if 1200<=k-t<3000]
        if len(pre)<5 or len(post)<5:continue
        n,e,y=np.mean(pre,axis=0)[2:5]
        if y==0:continue
        base=np.mean([v[5] for v in pre if v[4]])
        def shift(sec,late=False):
            up=ingress(la+degrees(n*sec/6371000),lo+degrees(e*sec/(6371000*cos(radians(la)))),late)
            here=ingress(la,lo,True) if late else event
            return up[0]-here[0] if up and here else np.nan
        gone=min([k-t for k,v in obs.items() if 0<=k-t<3600 and not v[4]]+[3600])
        if sum(0<=k-t<3600 for k in obs)<11:gone=np.nan
        out.append((st,la,lo,t,peak,hypot(n,e),base,y,np.mean(post,axis=0)[4],shift(1200),shift(-1200),gone,shift(1200,True)))
    print(day,len(sites),len(out))
    return out

if __name__ == "__main__":
    from scipy.spatial.distance import pdist
    data=sample(8)
    lat,lon=np.radians(np.array([r[1:3] for r in data]).T)
    xyz=np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])
    dist=12742*np.arcsin(pdist(xyz)/2)
    shifts=np.array([r[9] for r in data])
    ratios=pdist(shifts[:,None])/dist
    i,j=[idx[np.argmax(ratios)] for idx in np.triu_indices(len(data),1)]
    print("seconds/km",ratios.max(),data[i][0],data[j][0])
    rows=[]
    for row in data:
        st,lat,lon,t,peak,*_=row
        start2=t+row[9]
        end2=ingress(lat,lon,True)[0]+row[12]
        def level(t,h):
            return obsc((t-h+70.6)/3600,lat,lon)
        def gap(h):
            return level(start2,h)-level(end2,h)
        h=brentq(gap,-60,60)
        q=level(start2,h)
        for time,direction in [(start2,1),(end2,-1)]:
            assert level(time-direction,h)<q<level(time+direction,h)
        rows.append([h,q,peak-q,abs(gap(h))])
    print("local parameters",np.min(rows,axis=0),np.max(rows,axis=0))
    assert len(data)==273 and {data[i][0],data[j][0]}=={"BFI","RNT"}
    assert round(ratios.max(),6)==0.677730
    assert max(r[3] for r in rows)<1e-12 and min(r[2] for r in rows)>0
    assert max(abs(r[1]-.15) for r in rows)<.0021

    import repeated
    repeated.check()
