"""Compute finite-record Kerr readouts from four stationary source packets."""
from pathlib import Path
import os,sys,time,subprocess,argparse,csv,math,hashlib,json

BASE=Path(__file__).resolve().parent
SCRIPTS=BASE/'scripts'
RESULT=BASE/'build'/'results'
TARGET=BASE/'data'
ENV=dict(os.environ)
for key in ('PYTHONPATH','PYTHONHOME'):
    ENV.pop(key,None)
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    ENV[key]='1'
ENV.update(PYTHONIOENCODING='utf-8',PYTHONDONTWRITEBYTECODE='1')

def call(name,*args):
    start=time.perf_counter()
    print('Starting',name,*args,flush=True)
    subprocess.run([sys.executable,'-B',str(SCRIPTS/(name+'.py')),*map(str,args)],cwd=BASE,env=ENV,check=True)
    print('Finished',name,'after %.1f s'%(time.perf_counter()-start),flush=True)

def archive_check():
    with (RESULT/'headline.csv').open(encoding='utf8') as f:
        new=list(csv.DictReader(f))
    with (TARGET/'headline.csv').open(encoding='utf8') as f:
        old=list(csv.DictReader(f))
    diffs=[]
    for a,b in zip(new,old,strict=True):
        assert a['L']==b['L']
        for key in ('C_re','C_im','D_re','D_im','noise6','cond','whitened_cond'):
            diffs.append(abs(float(a[key])-float(b[key])))
    assert max(diffs)<1e-7
    keys=['headline.csv','readings.csv','refinements.csv','angular_stress.csv','window_checks.json','mirror.json']
    result=dict(max_change=max(diffs),byte_equal={k:(TARGET/k).read_bytes()==(RESULT/k).read_bytes() for k in keys})
    (RESULT/'crosscheck.json').write_text(json.dumps(result,indent=2)+'\n',encoding='ascii')
    print('Cross-check against the supplied tables',result,flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('The numerical checks need Python assertions enabled.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('what',choices=['full','pilot','records','read','check'],nargs='?',default='full')
    mode=p.parse_args().what
    start=time.perf_counter()
    if mode=='pilot':
        call('generate','pilot',0,512)
        call('finite','pilot',0,512)
    if mode in ('full','records'):
        for tag in ('main','fine','quick'):
            for i in ([0] if tag=='quick' else [0,-1,1]):
                lengths=[128,192,256,384,512,768,1024,1536,2048,3072,4096,8192,16384] if i==0 else [256,512,1024,2048,4096]
                call('generate',tag,i,*lengths)
        call('angular_stress')
    if mode in ('full','read'):call('finite')
    if mode in ('full','check','read'):
        call('check_window')
        archive_check()
    print('Finished',mode,'in %.1f s'%(time.perf_counter()-start),flush=True)

