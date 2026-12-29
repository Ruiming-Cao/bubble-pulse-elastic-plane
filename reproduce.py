"""Rebuild the computations with python -B reproduce.py [--proofs]."""
from pathlib import Path
import os,sys,subprocess
base=Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
if os.name=="nt" and base.drive.upper()=="C:":
    raise RuntimeError("Use a non-system drive for this project.")
os.chdir(base)
for path in ['data','figures','work/tmp','work/cache','work/mpl']:
    (base/path).mkdir(exist_ok=True,parents=True)
for var in ['TMPDIR','TMP','TEMP']:
    os.environ[var]=str(base/'work/tmp')
os.environ.update(PYTHONDONTWRITEBYTECODE="1",PYTHONUTF8="1",PYTHONIOENCODING="utf-8",MPLCONFIGDIR=str(base/'work/mpl'),
                  XDG_CACHE_HOME=str(base/'work/cache'),OPENBLAS_NUM_THREADS='1',
                  MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
jobs=['certificate','stationary','harmonic','single_coincidence','terminal_peak','halfspace','limit_proof','return_proof','endpoint_count']
if '--gap-only' in sys.argv:
    jobs=['gap_proof']
elif '--without-gap' not in sys.argv:
    jobs+=['gap_proof']
if not {'--proofs','--gap-only'} & set(sys.argv):
    jobs+=['time_domain','illustrations','acoustic','window_mass','dispersion_check','branch','mechanism','extension','branch_figures']
for item in jobs:
    print("Running",item,flush=True)
    p=subprocess.run([sys.executable,'-B',str(base/'code'/(item+'.py'))],capture_output=True)
    if p.stderr:
        print(p.stderr.decode('utf-8','replace'),file=sys.stderr)
    p.check_returncode()
    # Binary output prevents Windows text-mode translation of canonical LF.
    log=p.stdout.decode('utf-8').replace('\r\n','\n').replace('\r','\n')
    (base/'data'/(item+'.txt')).write_bytes(log.encode('utf-8'))
print(len(jobs),"programs completed.")
