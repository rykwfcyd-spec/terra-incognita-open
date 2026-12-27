"""Subdivided machines in exact fractions, and bounds for limited bias and speed. Standard library only.

invisible_bound.py asserts 0.00180 and 0.00199 as strict bounds."""
import runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = ["activity.py", "rate.py", "invisible_bound.py", "invisible_path.py"]

if __name__ == "__main__":
    for name in SCRIPTS:
        print(f"-- {name}", flush=True)
        runpy.run_path(str(HERE / name), run_name="__main__")
    print("OK")
