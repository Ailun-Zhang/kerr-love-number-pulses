"""Local reproduction launcher. All generated material lives below build/."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import time

base=Path(__file__).resolve().parent
scripts=base/'scripts'
build=base/'build'
env=dict(os.environ)
for key in ('PYTHONPATH','PYTHONHOME','DK','NS','NG','DEPTH3','KN_RADIAL_DEPTH'):
    env.pop(key,None)
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    env[key]='1'
env.update(PYTHONDONTWRITEBYTECODE='1',PYTHONIOENCODING='utf-8',
           MPLBACKEND='Agg',MPLCONFIGDIR=str(build/'matplotlib'))
stages={
    'packets':['rebuild_packets'],
    'projection':['projection_check'],
    'static':['vacuum','check_stationary','quadrupole'],
    'pulse':['experiment --freeze','experiment --measure','extrapolate','richardson','conditioning','weak_form','extract_record'],
    'controls':['auxiliary/transfer','auxiliary/wave','auxiliary/paired','auxiliary/receiver'],
    'check':['verify','compare'],
    'figures':['draw','signal_figure'],
    'preview':['draw --snapshots','signal_figure --snapshots'],
}
def run(spec):
    program,*args=spec.split()
    print('\nRunning',spec,flush=True)
    start=time.perf_counter()
    subprocess.run([sys.executable,'-B',str(scripts/(program+'.py')),*args],cwd=base,env=env,check=True)
    print('Finished',spec,'in %.1f s'%(time.perf_counter()-start),flush=True)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run Python without optimization so all scientific checks are active.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['full','reproduce',*stages],nargs='?',default='full')
    args=parser.parse_args()
    build.mkdir(parents=True,exist_ok=True)
    seq=['pulse','static','controls','check','figures']
    if args.stage=='full': seq=['packets']+seq+['projection']
    elif args.stage!='reproduce': seq=[args.stage]
    for stage in seq:
        for spec in stages[stage]: run(spec)
    print('\nComplete',', '.join(seq))

