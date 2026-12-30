from pathlib import Path
import runpy
example = runpy.run_path(str(Path(__file__).parent/'experiments/star/certify.py'))
example['lower']('primal',73046)
example['upper']('dual',73250,4096,3072)
