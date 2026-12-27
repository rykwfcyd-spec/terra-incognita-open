"""Exact certificates for the results on P_q. Standard library only.

verify.py asserts, in fractions, that the 97-state machine costs less than 2.72684
and that machines restricted to the two visible decay rates cost more than 2.72732.
The lower limit 2.62623 for all machines is proved in ../early-exit-bound."""
import runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = ["verify.py", "attainment.py", "general.py"]

if __name__ == "__main__":
    for name in SCRIPTS:
        print(f"-- {name}", flush=True)
        runpy.run_path(str(HERE / name), run_name="__main__")
    print("OK")
