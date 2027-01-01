from math import isqrt
from threshold_bounds import B, G, ERR, q, pdf, flo, cei, times, uptimes, frac, short

# U の真の標準正規の裾。s の格子番号 v に対する L(s) の上限。
def odds_derivative(v):
    return cei((pdf(v)+ERR)*B, (q(v)-ERR)*(B-q(v)-ERR))


def center_interval(y0, y1, der, h, odds):
    # u の正負を別々に、v=|u| により開く。引数 y0,y1 は格子番号。
    y, Y = y0*(B//G), y1*(B//G)
    total = 0
    for i in range(0,8*G,h):
        j = i+h
        lo, hi = i*(B//G), j*(B//G)
        L = odds[i]
        C = uptimes(frac("1.28"), hi+frac("0.12"))
        for pos in (True,False):
            if der:
                g0 = 2*(B + (times(lo,y) if pos else -uptimes(hi,Y)) - uptimes(hi,hi))
                g1 = 2*(B + (uptimes(hi,Y) if pos else -times(lo,y)) - times(lo,lo))
            else:
                g0 = 2*(y - (hi if pos else -lo))
                g1 = 2*(Y - (lo if pos else -hi))
            if j<=G//2:
                neg = uptimes(frac("1.28"), max(0,frac("0.134")-lo))
                g0 -= uptimes(hi,neg) if der else (neg if pos else C)
                assert g0>=0
                val = times(4*(frac("0.388")-uptimes(frac("0.484"),hi)),g0)
            elif j<=2*G:
                if der:
                    val = times(L,min(0,g0))
                elif pos:
                    k = max(0,-g0)
                    val = -min(uptimes(k,L), cei(k*k,4*B*frac("0.28")))
                else:
                    assert g0>=C
                    val = 0
            else:
                val = -uptimes(L,max(abs(g0),abs(g1))+(uptimes(hi,C) if der else C))
            # e^{-(u-y/2)^2} に比例する密度。√2 の定数因子は除く。
            a = (2*i if pos else -2*j)-y1
            b = (2*j if pos else -2*i)-y0
            if val>=0:
                ix = (max(abs(a),abs(b))*707107+999999)//1000000
                density = pdf(ix)-ERR
            else:
                ix = max(a,-b,0)*707106//1000000
                density = pdf(ix)+ERR
            total += times(val,density)
    return total*h//G - B//10**12


def central():
    assert pdf(1200)-ERR-frac("0.007") > frac("0.388")
    assert 2*(pdf(G)+ERR)<frac("0.484")
    assert B-2*(q(3660)+ERR)>frac("0.28")
    h = 50
    odds = {i:odds_derivative(i+h+1200) for i in range(0,8*G,h)}
    for a,b,der in [(0,7000,True),(7000,19000,False)]:
        pieces = [center_interval(i,i+h,der,h,odds) for i in range(a,b,h)]
        print("derivative" if der else "positive", short(min(pieces)), a+h*pieces.index(min(pieces)), flush=True)
        assert min(pieces)>0


# 14 より遠い裾は 0 に置いても、密度・確率ともに BIG/B 以内。
BIG = 10**56


def fa_pdf(i):
    return pdf(i) if abs(i)<=14*G else 0


def fa_q(i):
    return q(i) if abs(i)<=14*G else (B if i<0 else 0)


def mean_bounds(r, u):
    # s=±0.14 での L_s の下限と H_s の上限
    shift = u*(B//G)
    low, high = 100*B, -100*B
    for s in (-1400,1400):
        p = fa_q(s-u)-fa_q(r-u)+fa_q(r+u)
        num = fa_pdf(s-u)-fa_pdf(r-u)-fa_pdf(r+u) - 3*BIG
        adjust = (3*BIG if num>=0 else -3*BIG)
        assert min(p,B-p)>3*BIG
        low = min(low, shift+flo(num, p+adjust))
        high = max(high, shift-flo(num, B-p+adjust))
    return low, high


def side_lower(r, R, u, U, b0, b1):
    left = b0[0]
    right = b1[1]
    lo,hi = r*(B//G),R*(B//G)
    if left < -lo:
        left = min(0,2*u)*(B//G)-frac("1.34")
    tail = 0
    if U*(B//G) + cei(fa_pdf(1400-U)+BIG,fa_q(1400-U)-BIG) > lo:
        tail = 2*max(0,U-r)*(B//G) + frac("1.2")
    loss = max(0,hi-left,tail)
    gain = max(0,lo-right)
    return (gain*gain-loss*loss)//B


def far_piece(r, h, step):
    # 真の R∈[r,r+h]。判定用の境界 c=r/2-0.25 は区間内の R で共通。
    R=r+h
    c=r//2-2500
    assert 2*(c+2500)==r and c%step==0
    total,core = 0,10000*B
    b0=bm0=mean_bounds(r,0)
    for u in range(0,R//2+55000,step):
        U=u+step
        b1=mean_bounds(r,U)
        bm1=mean_bounds(r,-U)
        pos=side_lower(r,R,u,U,b0,b1)
        neg=side_lower(r,R,-U,-u,bm1,bm0)
        b0,bm0=b1,bm1
        # 負側の密度との比 exp(-2 R v)
        if neg>=0:
            ix=isqrt(4*R*U)+1
            ratio=max(0,flo(fa_pdf(ix)-BIG,pdf(0)+ERR))
        else:
            ix=isqrt(4*r*u)
            ratio=cei(fa_pdf(ix)+BIG,pdf(0)-ERR)
        pair = pos + times(neg,ratio)
        if U<=c:
            core=min(core,pair)
        else:
            pair=min(0,pair)
        a,b=2*u-R,2*U-r
        if pair>=0:
            density=pdf((max(abs(a),abs(b))*707107+999999)//1000000)-ERR
        else:
            density=pdf(max(a,-b,0)*707106//1000000)+ERR
        total+=times(pair,density)
    return min(core,total*step//G-B//10**8)


def far():
    assert pdf(14*G)+ERR<BIG and q(14*G)+ERR<BIG
    assert q(4000)+ERR<frac("0.35")
    assert cei(pdf(17600)+ERR,pdf(0)-ERR)<frac("0.22")
    vals=[]
    for a,b,h,step in [(19000,25000,200,100),(25000,40000,500,50),
                       (40000,80000,1000,250),(80000,140000,1000,250)]:
        for r in range(a,b,h):
            val=far_piece(r,h,step)
            vals.append((val,r))
            if val<=0:
                print("tight",r,short(val),flush=True)
    print("far",short(min(vals)[0]),min(vals)[1],flush=True)
    assert min(vals)[0]>0

if __name__ == "__main__":
    central()
    far()
