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

from itertools import combinations


def check():
    direct, bounds, shapes = {}, {}, set()
    for name,*row in results():
        d,*values = map(int,row)
        if name=="direct":
            direct[d]=values
        elif name=="bounds":
            bounds[d]=values
        else:
            assert name=="shape"
            shapes.add((d,*values))
    assert set(direct)==set(range(3,33))
    assert set(bounds)==set(range(4,33,2))
    for d,(copy,full) in direct.items():
        assert full-copy == int(d in (16,20,24))
        if d%2==0:
            assert bounds[d]==[copy,full+int(d in (16,32)),full+int(d==16),full]
    assert shapes=={(16,9,3,1,2,0,2),(16,9,3,1,2,1,2),
                    (20,11,3,1,2,0,2),(20,11,3,1,2,1,2),
                    (24,13,5,2,6,0,4),(24,13,5,2,6,1,3)}
    for d,a in [(16,[0,1,5,6,8,17,18,21,22]),
                (20,[0,1,6,7,9,10,21,22,26,27,29]),
                (24,[0,1,15,19,21,25,26,28,36,39,40,43,45])]:
        assert len(set(a)) == direct[d][1]
        assert all((3*i-x-y-z)%(2*d) for x,y,z in combinations(a,3) for i in (x,y,z))


if __name__=="__main__":
    check()
