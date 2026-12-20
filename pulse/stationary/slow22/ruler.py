"""Extract m=2 calibration to all spin orders at the ordinary slot.
Never apply the charged-sector degree-derivative prescription or choose a horizon amplitude."""
from pathlib import Path
import sys,os,json
target=Path(__file__).resolve().parent
sys.path.insert(0,str(target.parent/'resum'))
from read_exact import *
def direct():
    pair=pair_read()
    import high
    def base():
        q={0:g0.bg}
        for i,h,d,m in [(1,h20,2,0),(2,h2020,4,0),(3,h22,2,2)]:
            extend(q,i,*h,d,m)
            assert no(calc(q,i,d,m))
        return q
    q=base();extend(q,4,*pair,4,2)
    tab=geo.readout(q,2)
    r0=deg0(tab[0][2],5);r1=deg0(tab[1][2],7)
    print('linear',r0,'HP',r1,flush=True)
    assert not r0+16*u*(1-3*u*u)/15
    assert not r1+F(R(2,21))+5224*u**2/315-173776*u**4/10395-256*u**6/45045
    high.check0=base
    q,h,out,lg=formal(pair,offset=zero)
    meter,cal=measure_candidate(q,out,lg)
    f=plus(cal,scale(lg,F(Q)))
    v=projection(f,6,sg=1)/4
    assert not v-projection(f,6,sg=-1)/4
    # For trial calibration to zero, shift arbitrary free metric decay by -meter.
    # This subtracts the same amount from the ordinary r^-5 radial coefficient.
    trial=v-meter*z**9
    tr=[[int(n),int(k),int(l),str(q0)]for(n,y,k,l),q0 in trial.p.terms()]
    assert all(not y for n,y,k,l in trial.p.monoms()) and not trial.b
    a={'K':scalar(r0),'HP':scalar(r1),'trial':tr}
    (target/'trial.json').write_text(json.dumps(a,indent=1)+'\n',encoding='utf8')
    print('rows',len(tr))
if __name__=='__main__':direct()