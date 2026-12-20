"""No incident probe overtones in the angular-metric convention. 
Fit all axisymmetric x data using the fixed Shoom coordinate spheres.
At each probe order H^j B, set the coefficients of x^l Y_l2 in xi to zero for j>=1.
This concerns regular powers only. Keep the calculated logs.
"""
from geometric import *
@lru_cache(None)
def addwave(d,l):
    assert 2<=l<=d
    # Chiral difference sources an axial mode
    return scale(incoming[l],z**(d-l))
def fix(q,tag,h,log=zero,want=None,debug=False):
    d=2*(tag%3+tag//3)
    chosen={}
    def rerun(h):
        extend(q,tag,*h,d,2)
        return readout(q,tag-2,log)[-1]
    a=rerun(h)
    if debug:prints([{}]*(tag-3)+[a])
    for l in reversed(range(2,d+1)):
        tgt=want.get(l,zero) if want else zero
        v=tgt-deg0(a.get(l,zero),d-l)
        assert not v.b
        if not v:continue
        wave=addwave(d,l)
        hnew=plus(h,scale(wave,v))
        anew=rerun(hnew)
        if tgt-deg0(anew[l],d-l):
            hnew=plus(h,scale(wave,-v))
            v=-v
            anew=rerun(hnew)
        assert not tgt-deg0(anew[l],d-l),(l,tgt,v,deg0(anew[l],d-l))
        h,a=hnew,anew
        chosen[l]=str(v)
    for l in range(2,d+1):
        tgt=want.get(l,zero) if want else zero
        assert not (tgt-deg0(a.get(l,zero),d-l))
    if debug:fp('chosen',tag,chosen)
    return h,a
def full(want=None,debug=False,seeds=None):
    q=check0()
    a,l1,co=series(source(q,4),4,4+NS,grow=seeds)
    assert not l1
    a,va=fix(q,4,a,want=want,debug=debug)
    assert no(calc(q,4,4,2))
    b,l2,co2=series(source(q,5),6,6+NS)
    b,vb=fix(q,5,b,log=l2,debug=debug)
    assert no(plus(calc(q,5,6,2),logder(scale(h22,l2*z**4),6,2)))
    vals=readout(q,3,l2)
    fp('direct normalized 22:',[str(deg0(w[2],2*i+5))for i,w in enumerate(vals)])
    if debug:
        for i,k in enumerate(vals):
            fp(i,2,k[2])
    return q,a,b,l2,vals
if __name__=='__main__':full(debug=True)
