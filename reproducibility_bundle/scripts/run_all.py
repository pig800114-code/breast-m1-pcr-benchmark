"""From the project root run python scripts/run_all.py. Add --refresh-doi for a new Crossref query."""
from pathlib import Path
import subprocess,os,sys,shutil
for p in ['logs','data','results','manuscript','figures','reproducibility_bundle','for_gemini_review']:Path(p).mkdir(exist_ok=True)
os.environ.update(OPENBLAS_NUM_THREADS='1',PYTHONUTF8='1',MKL_NUM_THREADS='1')
for step in ['01_fetch_and_audit','02_reproduce_v4','diff','03_v5_upgrades','refs','verify','04_figures','05_build_docs','package']:
 if step=='refs' and '--refresh-doi' not in sys.argv:
  cache=Path('reproducibility_bundle/citation_snapshot.csv')
  if cache.exists():
   shutil.copyfile(cache,'results/citation_verification.csv');continue
 print(step,flush=True)
 with open('logs/'+step+'.log','w',encoding='utf8') as log:
  subprocess.run([sys.executable,'-u','scripts/'+step+'.py'],stdout=log,stderr=subprocess.STDOUT,check=True)
