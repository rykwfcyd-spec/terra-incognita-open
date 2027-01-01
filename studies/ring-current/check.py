import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
from fractions import Fraction
from four import main, boxes
from sign import certify

assert len(list(boxes())) == 104
main()
for n in range(5,8):
    for m in range(2,n):
        certify(n, m, Fraction(1), Fraction(1), 10, Fraction(1,1000))
