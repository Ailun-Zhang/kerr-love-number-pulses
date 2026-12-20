"""Additional algebra after the force rebuild. No fitted regular third-order moment enters."""
from pathlib import Path
import json
import os
import subprocess
import sys

base=Path(__file__).resolve().parents[1]
work=base/'build'/'stationary'
if not (base/'build'/'stationary_rebuild.json').is_file():
    raise RuntimeError("Run the packets stage before the additional projection checks.")

def part(sub,s):
    subprocess.run([sys.executable,'-B','-c',s],cwd=work/sub,check=True)

part("resum","from forcing import proof; proof()")
part("three",r"""
from cubic import *
initialize()
op.exact(3)
for f,m in [('P',2),('Z',1),('HZ_fixed',1),('PN_fixed',1),('PZ_fixed',3),('../pairs/pp_zero',4),('../resum/regular_pair',2)]:
    h=readmat(out/(f+'.json'))
    assert all(v.norm().k[2]>=0 for row in h for v in row if v)
    assert not axis_test(h,m)
    print(f,'polar and horizon checks passed',flush=True)
for f,(h,d,m) in inputs().items():
    old=readmat(out/(f+'.json'))
    assert all(not (old[i][j]-h[i][j]).norm() for i in range(4) for j in range(4)),f
pairs={name:readmat(out/f'{name}_fixed.json') for name in ('HZ','PN','PZ')}
for tag in ('HPZ','PPN'):
    ricci=history(tag,pairs)
    for t in [1,-1]:
        v=op.project(sourcebasis(ricci,7,t),3,t).norm()
        if t==1:
            test_in=json.loads((out.parent/'switch'/(tag+'_force.json')).read_bytes())
            assert not (v-fromobj(test_in)).norm()
        V,P=invert(v,3,t,5)
        W,o=full3(P,3,t,5,True)
        data1={'V':toobj(V),'W':toobj(Rat(W)),'o':{j:toobj(Rat(q))for j,q in o.items()}}
        (out/f'fix{tag}_prop{t}.json').write_text(json.dumps(data1,separators=(',',':')))
        print(tag,t,'proper part and resonances computed',flush=True)
""")
part("three",r"""
import os
os.environ['DEPTH3']='11'
from trial33 import *
for tag in ('HPZ','PPN'):
    fields,d,m=fromco(tag)
    for ix in (3,5,6):
        label=''.join(t for i,t in enumerate(tag) if ix & (1<<i))
        if label not in ('HZ','PN','PZ'):
            continue
        paired=read(label+'_fixed')
        assert all(not (fields[ix][i][j]-paired[i][j])for i in range(4)for j in range(4)),label
    result=gauge(tag)
    (r0/(tag+'_meter.json')).write_text(json.dumps(result,indent=2))
""")
alpha={'HPZ':{'0':'-896/1485','2':'512/135'},'PPN':{'0':'1792/4455','2':'56704/4455'}}
out={}
for tag in ('HPZ','PPN'):
    t=json.loads((work/'three'/(tag+'_meter.json')).read_bytes())
    assert not t['even'] and t['alpha']==alpha[tag]
    assert t['difference']==json.loads((base/'inputs'/(tag+'_comparison.json')).read_bytes())['difference']
    out[tag]={'alpha':t['alpha'],'ordinary_remainder':t['difference'],'even_remainder':t['even']}
    print(tag,'checked alpha and every listed odd coefficient')
(base/'build'/'stationary_proof.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')

