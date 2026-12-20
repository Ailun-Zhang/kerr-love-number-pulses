"""Rebuild static source and zero-moment trial packets from the supplied lower fields."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

base=Path(__file__).resolve().parents[1]
src=base/"stationary"
build=base/"build"
work=build/"stationary"
work.mkdir(parents=True,exist_ok=True)
env=dict(os.environ)
for key in ("PYTHONPATH","PYTHONHOME","DK","NS","NG","DEPTH3","KN_RADIAL_DEPTH"):
    env.pop(key,None)
for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    env[key]="1"
env["PYTHONIOENCODING"]="utf-8"
env["PYTHONDONTWRITEBYTECODE"]="1"
files=json.loads((src/"origins.json").read_bytes())
for rel,digest in files.items():
    path=src/rel
    dat=path.read_bytes()
    if hashlib.sha256(dat).hexdigest()!=digest:
        if path.suffix!=".py" or hashlib.sha256(dat.replace(b"\r\n",b"\n")).hexdigest()!=digest:
            raise ValueError("Stationary source or data changed: "+rel)
    (work/rel).parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(path,work/rel)
out={}
steps=[
 ("switch/forcing.py",{"switch/HPZ_force.json":"HPZ_force.json","switch/PPN_force.json":"PPN_force.json"}),
 ("switch/actuator.py",{"switch/HPZ_actuator.json":"HPZ_actuator.json","switch/PPN_actuator.json":"PPN_actuator.json"}),
 ("slow22/ruler.py",{"slow22/trial.json":"trial22.json"}),
 ("resum/cubic_source.py",{"resum/source1.json":"source22.json"}),
]
for name,pairs in steps:
    print("Rebuilding from supplied lower metrics",name,flush=True)
    subprocess.run([sys.executable,"-B",str(work/name)],cwd=work,env=env,check=True)
    for output,packet in pairs.items():
        data=(work/output).read_bytes()
        ref=(base/"inputs"/packet).read_bytes()
        lhs,rhs=map(json.loads,(data,ref))
        for k in ("trial","terms"):
            if k in lhs:
                lhs[k]=sorted(lhs[k])
                rhs[k]=sorted(rhs[k])
        if lhs!=rhs:
            raise ValueError("Exact packet mismatch: "+packet)
        out[packet]={"all_terms_equal":True,"byte_identical":data==ref,"sha256":hashlib.sha256(data).hexdigest()}
        print("All terms equal",packet,flush=True)
(build/"stationary_rebuild.json").write_text(json.dumps(out,indent=2)+"\n",encoding="ascii")

