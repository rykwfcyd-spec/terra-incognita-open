"""古い一ビットの利得。bit-crossing.md の (1)〜(3) を整数で比較する。"""

from math import isqrt
from threshold_bounds import G, B, ERR, q, pdf, jhi, jlo, PI
import numpy as np

# 位置の単位は 1/G。確率、対数、積分の重み、隣接点の密度比の単位。
P, L, W, U = 10**9, 10**6, 10**8, 10**5
T = 14*G
FAR = 24*G
END = 45*G//10
assert G == 10000 and 2*B*1000 < 637*PI
assert jhi(16000)*1000 < 245*B and q(16000)-ERR > B//20
assert (pdf(16000)+ERR)**2*1000 < 245*(q(16000)-ERR)*(B-q(16000)-ERR)
# 上の最後の不等式から |Φ⁻¹(p)|<1.6 の場合には m>φ(1.6) が必要。
dens = np.array([pdf(i)*P//B for i in range(T+1)], dtype=np.int64)
right = np.array([q(i)*P//B for i in range(T+1)], dtype=np.int64)
radius = np.array([isqrt(max(i-2450,0)*G*G//6250)+1 for i in range(6371)], dtype=np.int64)
assert radius[-1] <= 8000


def log_lo(j):
    # 4096 ≤ j ≤ 8192。log(j/4096) の下側、誤差は 2/L 未満。
    x = (j-4096)*B//(j+4096)
    y, total = x, 0
    for k in range(20):
        total += 2*y//(2*k+1)
        y = (y*x*x)//(B*B)
    return total*L//B


logs = np.array([log_lo(j) for j in range(4096,8193)], dtype=np.int64)


def weights(h):
    # r が変わるときの係数を外から内へ一つずつ評価する。
    out = []
    for i in range(0,END,h):
        j = i+h
        top = ((pdf(i)-pdf(j)+2*ERR)*W+B-1)//B
        ratio = (pdf(j)-ERR)*U//(pdf(i)+ERR)
        bot = (pdf(i)-pdf(j)-2*ERR)*W*ratio//(B*U)
        assert 0 <= bot <= top and 0 < ratio < U
        out.append((bot,top,ratio))
    return np.array(out,dtype=np.int64)


def compare():
    # |W|≤1.6 で二次上界、外で 0.637 を使う。積分は部分積分で求める。
    # 0.245+0.625/4=321/800, 0.637-321/800=943/4000.
    up = (1605*B+1886*(q(16000)+ERR)-2000*(pdf(16000)-ERR))
    assert up < 373*4*B

    # 幅 3.75 の交互の帯。g はこの幅の周期で偶なので半周期だけを積分。
    width = 37500
    half = width//2
    h = 5
    total = 0
    assert (pdf(75000)+ERR)*P < B and (q(75000)+ERR)*P < B
    for j in range(0,half,h):
        mass, moment = 0, 0
        for k in (-1,0,1):
            a = 2*k*width-j
            c = a+width
            mass += q(a)-q(c)
            moment += pdf(a)-pdf(c)
        bound = 10*B//P+h*B//(2*G)
        n = max(0,abs(moment)-bound)
        total += n*n*L//(mass*(B-mass)+bound*B)
    low = total*h//half
    print('upper, lower / 1000000', (up*L+4000*B-1)//(4000*B), low,flush=True)
    assert low > 376000



def full():
    from pathlib import Path
    import subprocess
    import tempfile
    import shutil
    import os

    here = Path(__file__).resolve().parent
    data = [dens, right, radius, logs, weights(1000), weights(250)]
    stdin = " ".join(str(int(x)) for row in data for x in row.flat)
    with tempfile.TemporaryDirectory(dir=here) as tmp:
        exe = Path(tmp) / ("boxes.exe" if os.name == "nt" else "boxes")
        src = here / "boxes.cpp"
        if shutil.which("cl"):
            cmd = ["cl", "/std:c++17", "/EHsc", "/O2", str(src), "/Fe:" + str(exe)]
        else:
            cmd = ["c++", "-std=c++17", "-O3", str(src), "-o", str(exe)]
        subprocess.run(cmd, cwd=tmp, check=True)
        counts = [int(x) for x in subprocess.check_output([str(exe)], input=stdin, text=True).split()]
    total, small, first, coarse, fine = counts
    assert total+1 == 2*(small+coarse+fine)
    assert small+coarse+fine == 593526 and first == 1158746 and fine == 411874
    print("boxes", counts)
