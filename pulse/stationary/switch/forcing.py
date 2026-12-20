"""Recompute the exact raw cubic force, never computing a third-order solution.
Input: the calibrated exact pair metrics and the Kerr background.
"""
from pathlib import Path
import os,sys,json
switch_out=Path(__file__).resolve().parent
sys.path.insert(0,str(switch_out.parent/'three'))
from cubic import *
initialize()
pairs={name:readmat(out/f'{name}_fixed.json')for name in ('HZ','PN','PZ')}
for ty in ('HPZ','PPN'):
    ricci=history(ty,pairs)
    v=op.project(sourcebasis(ricci,7,1),3,1).norm()
    p=toobj(v)
    (switch_out/f'{ty}_force.json').write_text(json.dumps(p,separators=(',',':')),encoding='utf8')
    print(ty,'exact force',v.k,v.p.degrees(),len(v.p.monoms()),flush=True)