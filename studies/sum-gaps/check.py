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


def integer_pairs():
    maxima = [0]*11
    count = 0
    # The larger diameter is exact. Exchange inputs to put it on the left.
    for d in range(11):
        for a in range(1 << d, 2 << d):
            if not a&1:
                continue
            for b in range(1,2 << d,2):
                rev = int(bin(b)[2:][::-1],2)
                sums = diffs = 0
                for i in range(d+1):
                    if a>>i&1:
                        sums |= b<<i
                        diffs |= rev<<i
                gap = sums.bit_count()-diffs.bit_count()
                maxima[d] = max(maxima[d],gap)
                if d == 9 and gap == 5:
                    count += 1 if b>>d else 2
                    print("diameter nine", a,b)
    assert maxima == [0,0,0,1,1,2,3,3,4,5,5] and count==4


def check():
    expected = {}
    for i,(n,k) in enumerate([(14,4),(17,2),(24,4),(25,2),(0,0)],1):
        expected["first",i] = [n,k]
    for n in range(3,32):
        expected["cycle",n] = [int(n>=12 and n!=13)+int(n>=20)+int(n in (28,30))]
    for n in range(3,18):
        expected["group",0,n] = [(n-3)//3,0,0,0]
    for n,v in enumerate([0,2,4,4,6,6],2):
        s=2*((n-1)//2)
        expected["group",1,2*n] = [v,s,s,0]
    for kind,n,m,h in [(2,8,1,0),(2,12,3,0),(3,8,0,0),(4,8,1,0),(4,12,4,4),(5,12,6,6)]:
        expected["group",kind,n]=[m,h,0,0]
    for tag,*rest in results():
        values=list(map(int,rest))
        split=2 if tag=="group" else 1
        assert expected.pop((tag,*values[:split])) == values[split:]
    assert not expected
    for a,g in [([0,2,3,4,7,11,12,15,19,20,22,24],3),
                ([0,1,2,4,5,9,12,13,17,20,21,22,24],3),
                ([0,1,2,4,5,9,12,13,17,20,21,25,28,29,30,32],5),
                ([0,2,4,5,9,12,13,17,20,21,25,28,29,30,32],5)]:
        assert len({i+j for i in a for j in a})-len({i-j for i in a for j in a}) == g
        assert a != [a[-1]-i for i in reversed(a)]
    integer_pairs()


if __name__ == "__main__":
    check()
