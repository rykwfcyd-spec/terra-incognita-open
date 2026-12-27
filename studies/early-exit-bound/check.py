"""Two-sided certificates in exact fractions. Standard library only.

verify.py asserts 2.56167 < infimum < 2.56184 and, with E exp(T), more than 2.62623."""
import runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = ["verify.py", "positive_laplace.py"]

if __name__ == "__main__":
    for name in SCRIPTS:
        print(f"-- {name}", flush=True)
        runpy.run_path(str(HERE / name), run_name="__main__")
    print("OK")
