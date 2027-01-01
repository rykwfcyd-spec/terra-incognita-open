"""Compute all predictions from integer products of binned counts."""
from pathlib import Path
import numpy as np


def main():
    z=np.exp(2j*np.pi*(np.arange(8)+.5)/8)
    losses=np.zeros(4)
    observed=np.zeros(3)
    expected=np.zeros(3)
    failures=[]
    widths=np.array([1,4,16,64])
    with np.load(Path(__file__).with_name("products.npz")) as data:
        for group in ('scanblue','scanred'):
            for i in range(110,122):
                run=group+str(i)
                n=data[run+'_0']
                assert min(n.sum(1))>0 and min(data[run+'_1'].sum(1))>0
                m=n@z/n.sum(1)
                early=data[run+'_0_1']
                g=z@early@z.conj()/early.sum()
                p=np.array([g,g.conjugate()])*m[::-1]
                late=np.stack([data[run+'_1_'+str(w)] for w in widths])
                c=late.sum((1,2))
                assert early.sum()>0 and c[0]>0
                s=np.stack((late.sum(2)@z,late.sum(1)@z),axis=1)-c[:,None]*m
                d=s[0]/c[0]
                errs=abs(d-p)
                if not (min(early.sum(),c[0])>1500 and .08<min(abs(m))
                        and max(abs(m))<.17 and abs(g)>.70 and max(errs)<.08):
                    failures.append(run)
                    print(run,errs)
                alt=np.array([p,np.zeros(2),m,np.array([g.conjugate(),g])*m[::-1]])
                losses+=(abs(d-alt)**2).sum(1)
                observed+=(abs(np.diff(s,axis=0))**2).sum(1)
                scale=np.prod(n.sum(1).astype(float))*sum(1-abs(m)**2)/2400000
                expected+=2*(widths[:-1]+widths[1:])*scale
    ratios=losses[0]/losses[1:]
    print("passed",24-len(failures),"of 24",losses,ratios)
    print("thresholds",.08,.17,.70,.22,.25,.50,.5,1.6,"seconds",.001,2.401,4.801)
    print(observed,expected,observed/expected,observed[-1]/observed[0])
    assert failures==['scanblue120','scanred117']
    assert (ratios<[.22,.25,.50]).all() and np.allclose(ratios,[.14202,.11782,.10032],atol=.000005)
    assert np.all((observed>.5*expected)&(observed<1.6*expected))
    assert observed[-1]>8*observed[0]


if __name__=='__main__':
    main()
