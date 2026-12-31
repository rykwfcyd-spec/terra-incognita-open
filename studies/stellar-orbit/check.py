from pathlib import Path
import runpy

runpy.run_path(str(Path(__file__).parent/'experiments/star/certify.py'), run_name='__main__')
