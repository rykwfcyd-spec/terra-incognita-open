from pathlib import Path
import runpy
from math import exp, erfc, pi, sqrt


def boundary():
    step = 1 / 4096
    total = 0
    for j in range(8 * 4096):
        x = (j + 0.5) * step
        p = erfc(x / sqrt(2)) / 2
        total += (exp(-x*x/2)/sqrt(2*pi))**3 / (p*(1-p))
    value = 2 * step * total
    assert abs(value - 0.480538) < 1e-7
    print("midpoint estimate", value)


if __name__ == "__main__":
    boundary()
    for module in ("threshold_bounds", "threshold_switch"):
        runpy.run_path(str(Path(__file__).with_name(module + ".py")), run_name="__main__")
