"""Prepare trial data without constructing a horizon-connected cubic field.
Reads background, first and second order data, homogeneous linear growth
waves and the apparatus calibration. No regular cubic wave is used."""
from pathlib import Path
import os,sys,json
switch_out=Path(__file__).resolve().parent
sys.path.insert(0,str(switch_out.parent/'three'))
os.environ['DEPTH3']='11'
from trial33 import *
def prepare_shell(ty):
    q=fromco(ty);f,d,m=q
    assert 7 not in f or no((f[7],[zero]*4))
    compute(ty,q,zero)
    old=observe(f,d,m)
    adj,amp=normalize(old[7],7,3)
    f[7]=addm(f[7],adj)
    obs=observe(f,d,m)[7]
    assert all(not grow(obs,7,l)for l in range(3,8))
    xi=ord0(ord0(obs[3],0,11),3,0)
    # Pure homogeneous ordinary decay with no horizon boundary condition.
    # The subsequent terms do not enter these exterior slots.
    f[7]=addm(f[7],mulm(decay3(),-xi*z**11))
    new=observe(f,d,m)[7]
    assert all(not grow(new,7,l)for l in range(3,8))
    assert not ord0(ord0(new[3],0,11),3,0)
    t=curv(f[7],1)
    assert not t-curv(f[7],-1)
    mult=2 if ty=='PPN'else 1
    packet={'trial':[[int(i),int(k),int(l),str(q/mult)]for(i,y,k,l),q in t.p.terms()],
         'moment':[], 'notes':'Trial 33 moment exactly zero. Only the required asymptotic coefficients through 1/r^6 are exported, not a finite-radius stress.'}
    (switch_out/f'{ty}_actuator.json').write_text(json.dumps(packet,separators=(',',':')),encoding='utf8')
    print(ty,'growth=0, moment=0, agreement of both helicities, entries',len(packet['trial']),flush=True)
if __name__=='__main__':
    for tag in ('HPZ','PPN'):prepare_shell(tag)