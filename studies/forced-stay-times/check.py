"""Rings near the minimum approach the predicted distribution, and a 75-state machine beats the sum of two minima.

Standard library only. The 75-state machine is checked in exact fractions."""
import runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = ["verify.py", "renewal.py"]

if __name__ == "__main__":
    for name in SCRIPTS:
        print(f"-- {name}", flush=True)
        runpy.run_path(str(HERE / name), run_name="__main__")
    print("OK")
