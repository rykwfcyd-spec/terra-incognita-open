"""Predictions from adjacent gauges and weather. Time splits live in rain_remainder."""
import numpy as np
from scipy.optimize import minimize
from types import SimpleNamespace
from rain_remainder import dataset, days, events, spells, weather, alternate, UK

# theta times the chosen dose is the potential loss in fractions of one tip.
RATES = np.r_[0.,2.**(np.arange(-30,10)/3)]   # about .001 to 8 tips / dose
COLUMNS = dict(weather=(1,2,3),clock=(0,),vapour=(1,),no_sun=(1,2),no_wind=(1,3),sun=(3,))
KEY = lambda a,s: (a.site,a.y,s)


def net(a,s,e,x):
    """Net rise through a Vernagtbach event. Do not credit servicing jumps."""
    if s<4 or e+4>len(a.t):
        return x
    y = np.median(a.level[e:e+4])-np.median(a.level[s-4:s])
    return np.clip(y,0,x) if np.isfinite(y) else x


def calibration(data,uk):
    """All empirical distributions are estimated from the training part alone."""
    if not uk:
        ratios = []
        for a in data:
            for e in events(a):
                z = net(a,e.s,e.e,e.x)
                if z>=5*a.tip:
                    ratios.append(e.m*a.tip/z)
        return dict(factors=np.quantile(ratios,(np.arange(51)+.5)/51))
    scale,lib = {},[]
    for site in UK:
        collection = []
        for a in data:
            if a.site==site:
                for e in events(a):
                    z = np.sum(a.other[e.l:e.r])/a.tip
                    if np.isfinite(z):
                        collection.append((e.x/a.tip,z,e.m,KEY(a,e.s)))
        scale[site] = np.median([m/z for x,z,m,_ in collection if min(x,z)>=5])
        lib.extend((x,z*scale[site]-x,key) for x,z,m,key in collection)
    return dict(scale=scale,x=np.array([r[0] for r in lib]),err=np.array([r[1] for r in lib]),
                lookup={r[2]:i for i,r in enumerate(lib)})


def inflow(a,s,e,x,cal,variant):
    """Equally weighted support in mm, before rounding into the .001 mm state."""
    if variant=='literal':
        return np.array([x])
    if a.site=='vern':
        return net(a,s,e,x)*cal['factors']
    if variant=='raine':
        return np.array([x*cal['scale'][a.site]])
    z = x/a.tip
    dx = abs(np.log1p(cal['x'])-np.log1p(z))
    j = cal['lookup'].get(KEY(a,s))
    if j is not None:
        dx[j] = np.inf
    ok = dx <= np.partition(dx,30)[30]
    return a.tip*np.maximum(0,z+cal['err'][ok]*np.sqrt((1+z)/(1+cal['x'][ok])))


def met_features(a,l,r):
    means = []
    for z,d in [(a.rh,80.),(a.wind,2.),(a.temp,10.),(a.solar,0.)]:
        q = z[l:r]
        means.append(float(np.mean(q[np.isfinite(q)])) if np.isfinite(q).any() else d)
    return means


def plan(data,cal,variant='calibrated'):
    """All input distributions are constructed without bucket outcomes from data.
    The two outcome fields label responses for scoring only.
    """
    records,daylist = [],[]
    for a in data:
        t = round(a.tip*1000)
        scores = {q.s:q for q in events(a)}
        good = a.good & (a.temp>=4)
        met = weather(a)
        daystart = len(daylist)
        complete,ref,obs = days(a)
        for i in range(len(complete)):
            l,r = i*a.nd,(i+1)*a.nd
            if complete[i]:
                z = a.rain[l:r]/a.tip
                feat = [np.sum(z),np.max(z),np.sum(z>0),*met_features(a,l,r)]
            else:
                feat = np.zeros(7)
            daylist.append(SimpleNamespace(site=a.site,y=a.y,date=a.t[l].astype('datetime64[D]'),
                                            ok=complete[i],ref=ref[i],obs=obs[i],feat=feat))
        for start,last in spells(good):
            wet = start + np.flatnonzero(a.rain[start:last]>0)
            if not wet.size:
                continue
            cut = np.flatnonzero(np.diff(wet)>round(1/a.step))+1
            prev = start
            prevx = 0.
            for i,b in enumerate(np.split(wet,cut)):
                s,e = int(b[0]),int(b[-1]+1)
                q = scores.get(s)
                x = round(float(np.sum(a.rain[s:e])),6)
                if q is not None:
                    assert e==q.e
                z = inflow(a,s,e,x,cal,variant)
                amt = np.maximum(0,np.rint(z*1000).astype(int))
                h = np.bincount(amt,minlength=t)/len(amt)
                fold = np.bincount(amt%t,minlength=t)/len(amt)
                # p(tip | r=j) = 1 - P(A <= t-1-j).
                hit = np.clip(1-np.cumsum(h[:t])[::-1],0,1)
                di,df = s//a.nd,(e-1)//a.nd
                pieces = None
                if df>di:
                    # Exact calendar split with the empirical inflows proportional
                    # to the weighing-gauge trace inside this event.
                    edges = np.array([s]+[d*a.nd for d in range(di+1,df+1)]+[e])
                    amount = np.cumsum([round(np.sum(a.rain[l:r])*1000) for l,r in zip(edges,edges[1:])])
                    pieces = np.vstack([np.zeros(len(amt),dtype=int),
                                        (amount[:,None]*amt)//amount[-1]])
                dose = np.sum(met[prev:s],axis=0)
                f = met_features(a,s,e)
                records.append(SimpleNamespace(t=t,s=s,site=a.site,y=a.y,dt=a.t[s],x=x/a.tip,
                         use=q is not None,weak=q is not None and x<a.tip,
                         obs=bool(q.m) if q else False, prior=i==0,dose=dose,
                         m=q.m if q else None,linked=q is not None and q.prev is not None,
                         complete=np.isfinite((a.rh[prev:s]+a.solar[prev:s]+a.wind[prev:s])).all(),
                         day=di+daystart,end=df+daystart,split=pieces,h=h[:t],fold=fold,hit=hit,
                         mean_in=amt.mean()/t,feat=[x/a.tip,max(a.rain[s:e])/a.tip,(e-s)*a.step,
                                                  *f,*dose,prevx,float(i==0)]))
                prev,prevx = e,x/a.tip
    assert sum(q.use for q in records)==sum(len(events(a)) for a in data)
    return records,daylist


def reduce_water(p,u):
    """Shift mass down by u cells, absorbing at zero. Linear interpolation."""
    k = int(u)
    if k>=len(p)-1:
        a = np.zeros_like(p)
        a[0] = p.sum()
        return a
    frac = u-k
    out = np.zeros_like(p)
    n = len(p)-k
    out[:n] = (1-frac)*p[k:]
    out[:n-1] += frac*p[k+1:]
    out[0] += np.sum(p[:k])+p[k]*frac
    return out


def forecast(spec,dose,details=True,empty_start=False):
    """Joint recursion of mass and its submass on paths with no tip so far today."""
    rows,days0 = spec
    pred = np.zeros(len(rows))
    carry,after = np.zeros((2,len(rows)))
    dayprob = np.zeros(len(days0))
    last = -1
    reset = dose is None
    for i,row in enumerate(rows):
        t = row.t
        if reset or row.prior:
            p = np.full(t,1/t) if not (reset or empty_start) else np.zeros(t)
            if reset or empty_start:
                p[0] = 1
        if details and row.day!=last:
            q = p.copy()
        if reset:
            if details and row.day==last:
                q = p*q.sum()
        elif dose[i]>0:
            p = reduce_water(p,dose[i]*t)
            if details:
                q = reduce_water(q,dose[i]*t)
        pred[i] = p@row.hit
        if details:
            carry[i] = p@np.arange(t)/1000
            if row.split is None:
                q = np.convolve(q,row.h)[:t]
            else:
                r = np.arange(t)[:,None]
                shift = ((r+row.split[-1])%t).ravel()
                for d,(before,end) in enumerate(zip(row.split,row.split[1:]),row.day):
                    keep = ((r+before)//t)==((r+end)//t)
                    weights = ((q if d==row.day else p)[:,None]*keep)/len(end)
                    if d<row.end:
                        dayprob[d] = 1.-weights.sum()
                    else:
                        q = np.bincount(shift,weights.ravel(),minlength=t)
            dayprob[row.end] = 1.-q.sum()
            last = row.end
        if not reset:
            conv = np.convolve(p,row.fold)
            p = conv[:t]
            p[:-1] += conv[t:]
            p /= p.sum()
            if details:
                after[i] = p@np.arange(t)/1000
    return SimpleNamespace(event=np.clip(pred,0,1),day=np.clip(dayprob,0,1),carry=carry,after=after)


def masks(spec):
    ev,dy = spec
    def array(seq,name,dtype=None):
        return np.array([getattr(z,name) for z in seq],dtype=dtype)
    return SimpleNamespace(weak=array(ev,'weak'),obs=array(ev,'obs',float),x=array(ev,'x'),
               use=array(ev,'use'),prior=array(ev,'prior'),met=array(ev,'dose'),ok=array(dy,'ok'),
               ref=array(dy,'ref',float),wet=array(dy,'obs',float),g=array(ev,'site'),gy=array(ev,'y'),
               dg=array(dy,'site'),dgy=array(dy,'y'))


def profile(spec,columns=COLUMNS,verbose=False):
    a = masks(spec)
    scores = {}
    curves = {}
    # Objective is the Brier score of weak events. No fit to the daily counts.
    ix = np.flatnonzero(a.weak)
    for name,k in columns.items():
        q = a.met[:,k].sum(1)
        curve = []
        preds = []
        for alpha in RATES:
            p = forecast(spec,q*alpha,False).event[ix]
            curve.append(np.mean((a.obs[ix]-p)**2))
            preds.append(p)
        best = np.argmin(curve)
        scores[name] = RATES[best]
        curves[name] = np.asarray(preds)
        if verbose:
            print(name,scores[name],np.round([curve[0],curve[best],curve[-1]],6),flush=True)
    return scores,curves


def physical(spec,rates):
    met = masks(spec).met
    pred = dict(empty=forecast(spec,None),full=forecast(spec,met[:,0]*0))
    for name,alpha in rates.items():
        pred[name] = forecast(spec,alpha*met[:,COLUMNS[name]].sum(1))
    return pred


def regressors(rows,isd):
    f = np.array([r.feat for r in rows])
    x,peak,duration,rh,w,t,sun = f[:,:7].T
    month = np.array([int(str(r.date if isd else r.dt)[5:7]) for r in rows])
    z = np.log1p(x)
    cov = [z,np.minimum(x,1),np.minimum(x,2),np.minimum(x,5),x>0,
           np.log1p(peak),np.log1p(duration),rh,w,t,np.maximum(0,sun),
           np.sin(month*np.pi/6),np.cos(month*np.pi/6)]
    if not isd:
        cov.extend(np.log1p(abs(f[:,7:])).T)
    else:
        prior = np.r_[0,z[:-1]]
        good = np.r_[False,[v.ok and v.site==u.site and v.y==u.y for v,u in zip(rows,rows[1:])]]
        cov.extend([prior*good,good])
    met = cov[7:11]
    for q in met:
        cov.extend([q*np.minimum(x,1),q*q])
    cov.extend([[r.site==s for r in rows] for s in UK])
    return np.array(cov,dtype=float).T


def empirical(train,spec):
    """A statistical competitor without a water store. Ridge logistic regressions."""
    from scipy.special import expit
    p = []
    m = masks(train)
    for j,ix,y in [(0,m.use,m.obs),(1,m.ok,m.wet)]:
        f = regressors(train[j],j)[ix]
        mu,sd = f.mean(0),f.std(0)
        sd[sd<1.e-7] = 1.
        def X(z):
            return np.column_stack((np.ones(len(z)),(z-mu)/sd))
        A = X(f)
        def objective(b):
            z = A@b
            loss = (np.logaddexp(0,z)-y[ix]*z).sum()+.5*b[1:]@b[1:]
            grad = A.T@(expit(z)-y[ix])+np.r_[0.,b[1:]]
            return loss,grad
        fit = minimize(objective,np.zeros(A.shape[1]),jac=True,method='L-BFGS-B',
                       options=dict(ftol=1e-11,maxiter=2000))
        if not fit.success:
            raise ValueError(fit.message)
        p.append(expit(X(regressors(spec[j],j))@fit.x))
    return SimpleNamespace(event=p[0],day=p[1])
