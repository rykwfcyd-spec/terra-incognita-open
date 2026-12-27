"""Exact and high-precision checks for the criterion and its consequences.

Needs mpmath, numpy and scipy. grid.py minimises the cost without using the criterion."""
import runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = ["fast.py", "phase.py", "poles.py", "jordan.py", "stack.py", "slow.py", "onset.py", "allocation.py", "grid.py"]

if __name__ == "__main__":
    for name in SCRIPTS:
        print(f"-- {name}", flush=True)
        runpy.run_path(str(HERE / name), run_name="__main__")
    print("OK")
