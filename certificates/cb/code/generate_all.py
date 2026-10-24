"""Regenerate all new search certificates; requires NumPy and SciPy.
The supplied 16-polynomial M=2 cover is retained without alteration.
"""
import subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
if __name__=='__main__':
    st=time.perf_counter()
    for name in ('generate_compact.py','generate_lower.py','generate_high.py','generate_small.py'):
        subprocess.run([sys.executable,str(ROOT/'code'/name)],cwd=ROOT,check=True)
    print('New certificate generation completed in',time.perf_counter()-st,'seconds; review the outputs, rebuild manifests with common/write_manifests.py, then run cb/verify.py.')
