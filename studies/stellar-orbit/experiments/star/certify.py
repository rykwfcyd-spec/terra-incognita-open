"""恒星の例での係数を、整数区間と保存済みの有理数から挟む。"""
import json
from functools import lru_cache
from math import isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
S = 10**55


class I:
    """端点を S で割った閉区間。加減乗除・平方根は外向き。"""
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, y):
        if type(y) is int:
            return I(self.lo + y*S, self.hi + y*S)
        return I(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        if type(y) is int:
            return I(self.lo*y, self.hi*y) if y >= 0 else I(self.hi*y, self.lo*y)
        p = self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi
        return I(min(p)//S, -(-max(p)//S))

    __rmul__ = __mul__

    def __truediv__(self, y):
        if type(y) is int:
            if y < 0:
                return (-self)/(-y)
            return I(self.lo//y, -(-self.hi//y))
        if y.hi < 0:
            return (-self)/(-y)
        assert y.lo > 0
        return self * I(S*S//y.hi, -(-S*S//y.lo))

    def sqrt(self):
        return I(isqrt(self.lo*S), isqrt(self.hi*S)+1)

    def rounded(self, scale):
        v = ((self.lo+self.hi)*scale + S)//(2*S)
        assert (v-1)*S <= self.lo*scale and self.hi*scale <= (v+1)*S
        return v


ONE = I(S, S)
ZERO = I(0, 0)
s, c, u = ONE*4/5, ONE*3/5, ONE*3/5


def atan_recip(n):
    # 52 項で交代級数の次項は 1/S 未満
    assert n**105 > S
    return sum(ONE*(-1)**j / ((2*j+1)*n**(2*j+1)) for j in range(52)) + I(-1, 1)


PI = 16*atan_recip(5) - 4*atan_recip(239)


@lru_cache(None)
def trig0(p, q):
    # 引数は 0 から π。Taylor の剰余は 4^101/101! より小さい。
    x = PI*p/q
    w = -x*x
    v, t = x, ONE
    for j in range(50, 0, -1):
        v = x + w*v/((2*j)*(2*j+1))
        t = ONE + w*t/((2*j)*(2*j-1))
    return v+I(-1, 1), t+I(-1, 1)


def trig(p, q):
    p %= 2*q
    if p <= q:
        return trig0(p, q)
    v, t = trig0(2*q-p, q)
    return -v, t


def moments(j, m, cap, N):
    """正規化前の f_0..f_(N+1)。半可視域は α²、常時可視域は π² で除算済み。"""
    if cap:
        r = c*j/m
        z = (1-r*r).sqrt()
        alpha = PI
    else:
        cos_a = trig(j, m)[1]
        den = (c*c+s*s*cos_a*cos_a).sqrt()
        r, z = c/den, -s*cos_a/den
        if j == 0:
            return r, z, [(1-u)*s*r/3]*(N+2)
        alpha = PI*j/m
    a, v = c*z, s*r
    a0 = (1-u)*a + u*(a*a+v*v/2)
    a1 = v*(1-u+2*u*a)/2
    a2 = u*v*v/4
    norm = ONE/(alpha*alpha)
    if cap:
        return r, z, [a0*norm, a1*norm, a2*norm] + [ZERO]*(N-1)
    sinc = [ONE] + [trig(j*k, m)[0]/(alpha*k) for k in range(1, N+4)]
    F = [(a0*sinc[n] + a1*(sinc[abs(n-1)]+sinc[n+1])
          + a2*(sinc[abs(n-2)]+sinc[n+2]))*norm for n in range(N+2)]
    return r, z, F


def triplets(r, z, F):
    # 各次数とも 2(f_n,k_n-cg_n,g_n)。n>=2 では零制約の基底を替えただけ。
    return [(2*F[n], 2*(c*r*F[n+1]-s*z*F[n]), r*(F[n-1]-F[n+1]))
            for n in range(1, len(F)-1)]


def get_file(name):
    return json.loads((HERE/(name+'.json')).read_text(encoding='ascii'))


def interpolation():
    """−4 から 5 の十節点での値を [0,1] 上の Bernstein 係数に移す。"""
    from math import comb
    import numpy as np
    D = 15240960
    cols = []
    for j in range(-4,6):
        den = 1
        p = [1]
        for k in range(-4,6):
            if j == k:
                continue
            den *= j-k
            # t-k = -k(1-t)+(1-k)t
            p = [-k*a+(1-k)*b for a,b in zip(p+[0],[0]+p)]
        col = []
        for i,x in enumerate(p):
            v,r = divmod(D*x,den*comb(9,i))
            assert r == 0
            col.append(v)
        cols.append(col)
    W = np.array(cols,dtype=np.int64)
    assert 3*np.abs(W).sum(axis=0).max() < 5*D
    return W,D


def upper(name,U):
    import numpy as np
    from math import factorial, ceil
    from fractions import Fraction
    from numpy.lib.stride_tricks import sliding_window_view
    data = get_file(name)
    N, dual = data['N'], data['coef']
    assert N <= 40 and len(dual) == 3*N
    assert dual[2] == 10**13 and sum(map(abs, dual)) <= 6*10**13
    assert 0 < U < 10**8
    dual = [ONE*j/10**13 for j in dual]
    B, T = 10**12, 10**6
    M, J = 1536, 1024

    def row(j, cap):
        r, z, F = moments(j, M, cap, N)
        vals = [F[0]*U/10**8]
        for k, vec in enumerate(triplets(r, z, F)):
            vals.append(-sum(a*b for a,b in zip(vec, dual[3*k:3*k+3])))
        out = [v.rounded(B) for v in vals]
        assert sum(map(abs,out))+len(out) < 2*B
        return out

    ct = [trig(k,J)[1].rounded(B) for k in range(J+1)]
    assert max(map(abs,ct)) <= B
    cosine = np.array([[ct[J-abs((j*n)%(2*J)-J)] for j in range(-4,J+5)]
                       for n in range(N+1)], dtype=np.int64)
    W,D = interpolation()
    def convert(a):
        assert np.max(np.abs(a)) <= 3*10**11
        return sliding_window_view(a,10,axis=-1)@W//D

    lat = 3600*10**5*Fraction(16,M)**10
    lon = 2*3600*Fraction(126,J)**10/factorial(10)
    error = 126+ceil(B*(lat+Fraction(5,3)*lon))
    for cap in (False,True):
        R = np.array([row(j,cap) for j in range(-4,M+5)],dtype=np.int64)
        # 余弦の上下六桁を分け、内積を B で割った床を得る。
        grid = (R@(cosine//T)+(R@(cosine%T))//T)//T
        along = convert(grid)
        margin = B
        for j in range(0,M,16):
            # 16 個の緯度区間を覆うのは 25 行。
            patch = convert(along[j:j+25].transpose(1,2,0))
            margin = min(margin,int(patch.min())-error)
        print('upper x 10^8',U,'cap' if cap else 'partial',
              'margin x 10^12',margin,'error',error,flush=True)
        assert margin > 0


def det(a,b,d):
    return (a[0]*(b[1]*d[2]-b[2]*d[1])
            -a[1]*(b[0]*d[2]-b[2]*d[0])
            +a[2]*(b[0]*d[1]-b[1]*d[0]))


def lower(name, L):
    data = get_file(name)
    N, na, nb, nl = (data[k] for k in ('N','na','nb','nl'))
    assert min(N,na,nb,nl) > 0

    @lru_cache(None)
    def vecs(j,m,cap=False):
        r,z,F = moments(j,m,cap,N)
        assert F[0].lo > 0
        return triplets(r,z,[v/F[0] for v in F])

    mass = ZERO
    residual = [[ZERO]*3 for _ in range(N)]
    for i,j,w in data['masses']:
        assert 0 <= i <= na+nb and 0 <= j <= nl and w >= 0
        v = vecs(i,na) if i <= na else vecs(na+nb-i,nb,True)
        mass += ONE*w/10**15
        for k, row in enumerate(v):
            scale = trig(j*(k+1),nl)[1]*w/10**15
            for a in range(3):
                residual[k][a] += scale*row[a]
    goal = I(residual[0][2].lo,residual[0][2].lo)
    residual[0][2] -= goal

    # 各次数の残差を 3 緯度の非負な角度密度で厳密に消す。
    # 係数を選ぶときだけ近似量を使い、最後の不等式は整数で調べる。
    added = 0
    for k, row in enumerate(residual):
        candidates = [vecs(i,48)[k] for i in range(49)]
        candidates += [vecs(1,2*(k+1))[k], vecs(1,k+1)[k]]
        a = candidates[0]
        b = max(candidates,key=lambda vec:abs(vec[2].lo))
        d = max(candidates,key=lambda vec:abs(det(a,b,vec).lo))
        den = det(a,b,d)
        assert den.lo > 0 or den.hi < 0
        for num in (det(row,b,d),det(a,row,d),det(a,b,row)):
            w = -num/den
            added += 2*max(abs(w.lo),abs(w.hi))
    bound = goal*trig(1,N+2)[1]/(mass+I(added,added))
    print('lower', name, 'extra mass upper x 10^15', -(-added*10**15//S),
          'lower x 10^11',bound.lo*10**11//S, flush=True)
    assert goal.lo > 0 and bound.lo*10**11 > L*S


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('区間判定には assert が必要です。最適化フラグを外してください。')
    if sys.argv[1:] == ['quick']:
        lower('primal',7304600000)
        upper('dual',7325000)
    elif not sys.argv[1:]:
        lower('primal100',7315141884)
        upper('dual40',7319534)
    else:
        raise SystemExit('python certify.py [quick]')

