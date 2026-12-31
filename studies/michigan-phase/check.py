from pathlib import Path
import csv

def read(name):
    with Path(__file__).with_name(name+'.csv').open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))

score, = [r for r in read("scores") if (r["wind"],r["method"],r["anchor"])==("1","raw","north")]
assert score["call"]=="west" and float(score["gain_for_true_east"])<0
print(score["call"],score["adjusted"],score["gain_for_true_east"])
witness = read("feasibility-witness")
assert len(witness)==192
for d in ("east","west"):
    for r in witness:
        total=sum(float(r[k]) for k in ("background","carry",d+"_signal",d+"_noise"))
        assert abs(total-float(r["observed"]))<1e-8
    result, = [r for r in read("feasibility") if r["assumed"]==d]
    assert float(result["value"])<float(result["radius"])
    print(d,len(witness),result["value"],result["radius"])
import numpy as np

def load(name):
    return np.load(Path(__file__).with_name(name+'.npz'))

m=load('modes')
def amplitude(pair,event):
    site=[r for r in read('observations') if int(r['pair'])==pair and int(r['event'])==event]
    t,w,e,bw,be=np.array([[float(r[k]) for k in ('time','west','east','pred_w','pred_e')] for r in site]).T
    mode=np.exp(t*(-m['gamma']+1j*m['omega']))
    matrix=np.column_stack((mode.real,-mode.imag,np.ones(len(t)),t))
    u,v,*_=np.linalg.lstsq(matrix,(e-be)-(w-bw),rcond=None)[0]
    return u+1j*v

pred=amplitude(0,0)*m['C'][1]/m['C'][0]/np.diff(m['shape'][:2])[0]
phase=np.angle(amplitude(1,1)/pred,deg=True)
assert abs(phase-float(score['adjusted']))<1e-7 and abs(phase)<90
for event in (1,2):
    z=np.array([[float(r[k]) for k in ('lon','lat','minute')] for r in read('pressure-stations') if int(r['arrival'])==event])
    dx=np.linalg.lstsq(np.column_stack((z[:,:2],np.ones(len(z)))),z[:,2],rcond=None)[0][0]
    print(event,dx)
    assert (dx>0)==(event==1)

f=load('precision')
L=np.linalg.cholesky(f['precision'])
radius=np.quantile(np.linalg.norm(f['other'].reshape(-1,192)@L,axis=1),.95)
obs=[r for r in read('observations') if r['pair']==r['event']=='1']
assert len(obs)==96
for i,row in enumerate(witness):
    x=obs[i//2]
    assert x['utc']==row['utc'] and x[['west','east'][i%2]]==row['observed']
    assert x[['pred_w','pred_e'][i%2]]==row['background']
    assert float(row['east_signal'])==-float(row['west_signal'])
for d in ('east','west'):
    value=np.linalg.norm(np.array([float(r[d+'_noise']) for r in witness])@L)
    result,=[r for r in read('feasibility') if r['assumed']==d]
    assert value<radius and abs(radius-float(result['radius']))<1e-8
    assert abs(value-float(result['value']))<1e-8
    print(phase,d,value,radius)
