"""Compile the exhaustive search in a temporary directory and parse its output."""
from pathlib import Path
import os
import shutil
import subprocess
import tempfile


def results():
    src = Path(__file__).with_name("search.cpp").resolve()
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / ("search.exe" if os.name == "nt" else "search")
        compiler = shutil.which("g++") or shutil.which("clang++")
        if compiler:
            cmd = [compiler, "-std=c++20", "-O3", "-march=native", str(src), "-o", str(exe)]
        else:
            cmd = ["cl", "/nologo", "/std:c++20", "/O2", "/EHsc", str(src), "/Fe:"+str(exe)]
            if not shutil.which("cl"):
                roots = [Path(os.environ[k]) / "Microsoft Visual Studio"
                         for k in ("ProgramFiles(x86)", "ProgramFiles") if k in os.environ]
                vc = next(p for root in roots for p in root.glob("*/*/VC/Auxiliary/Build/vcvars64.bat"))
                # Import the toolchain variables only in the compiler process.
                cmd = 'cmd.exe /d /c call "'+str(vc)+'" >nul && '+subprocess.list2cmdline(cmd)
        subprocess.run(cmd, cwd=tmp, check=True)
        lines = subprocess.check_output([str(exe)], cwd=tmp, text=True).splitlines()
    for line in lines:
        print(line)
        yield line.split()

from itertools import combinations, product


def collinear(a, b, c):
    return all((b[i]-a[i])*(c[j]-a[j]) == (b[j]-a[j])*(c[i]-a[i])
               for i, j in combinations(range(len(a)), 2))


def valid(points, mode):
    if mode == 1:
        return not any(collinear(*t) for t in combinations(points, 3))
    if mode == 0:
        return not any(all(x+y == 2*z for x,y,z in zip(a,b,c))
                       for a,b in combinations(points, 2) for c in points)
    seen = {}
    for a,b in combinations(points, 2):
        s = tuple(x+y for x,y in zip(a,b))
        for c in seen.setdefault(s, []):
            if mode == 2 or not collinear(a,b,c):
                return False
        seen[s].append(a)
    return True


def check():
    targets = {(kind,dim,n): k for kind,dim,start,values in [
        (3,3,2,[5,9,14]), (2,2,2,[3,5,7,8,10]),
        (0,2,3,[6,9,16,17,21]), (1,2,3,[6,8,10,12,14])]
        for n,k in enumerate(values,start)}
    for row in results():
        kind,dim,n,k,mask = map(int,row)
        pts = [p for i,p in enumerate(product(range(n), repeat=dim)) if mask>>i&1]
        assert len(pts) == k == targets.pop((kind,dim,n))
        assert valid(pts,kind)
        if dim == 3:
            print("cube", n, pts)
    assert not targets
    for n,expected in enumerate([2,3,4,4,4],3):
        pts = list(product(range(n),repeat=1))
        assert max(k for k in range(n+1) for a in combinations(pts,k)
                   if valid(a,0)) == expected
        assert valid([(i,0) for i in range(n)]+[(0,i) for i in range(1,n)],3)


if __name__ == "__main__":
    check()
