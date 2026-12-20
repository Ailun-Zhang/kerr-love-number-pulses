"""Forced m=3 curvature. External H=G20, P=G22, Z is the applied g31
including B21. 'N' only in this subtree means Z* (not the -2 word elsewhere).
"""
from regular33 import *
def history(ty,pairs=None):
    # ordered tags 1,2,4: (H,P,Z) or (P,P,N)
    assert ty in ('HPZ','PPN')
    regulars={'PP':tensor.mulm(readmat(local/'pp_zero.json'),Rat(2)),'HP':readmat(local.parent/'resum/regular_pair.json')}
    if pairs is None:pairs={name:readmat(out/f'{name}_reg.json')for name in ('HZ','PN','PZ')}
    regulars.update(pairs)
    ds=inputs();stage={}
    for j in (1,2,4,3,5,6,7):
        key=''.join(a for n,a in enumerate(ty)if j&(1<<n))
        if j.bit_count()==1:stage[j]=ds[key]
        elif j.bit_count()==2:stage[j]=(regulars[key],sum(ds[k][1]for k in key),sum(ds[k][2]for k in key))
        else:stage[j]=(tensor.empty()[0],7,3)
    q={0:tensor.bg}
    for j,(h,d,m)in stage.items():
        tensor.extend(q,j,h,[zero]*4,d,m)
        res=tensor.calc(q,j,d,m)[0]
        if j!=7:assert not any(any(r)for r in res),(ty,j)
    return tensor.negm(res)
def run(ty,pairs=None,tag=''):
    w=history(ty,pairs)
    for t in [1,-1]:
        v=op.project(sourcebasis(w,7,t),3,t).norm()
        stamp(ty,t,'raw',v.k,v.p.degrees(),len(v.p.monoms()))
        (out/f'{tag}{ty}_src{t}.json').write_text(json.dumps(toobj(v),separators=(',',':')))
        try:
            V,P=invert(v,3,t,5)
            stamp('proper',V.k,V.p.degrees())
            W,o=full3(P,3,t,5,True)
            stamp('pol',o)
            packet={'V':toobj(V),'W':toobj(Rat(W)),'o':{k:toobj(Rat(q))for k,q in o.items()}}
            (out/f'{tag}{ty}_prop{t}.json').write_text(json.dumps(packet,separators=(',',':')))
        except (AssertionError,ArithmeticError)as err:stamp('ERROR',str(err)[:135])
if __name__=='__main__':
    initialize()
    for ty in sys.argv[1:]or ['HPZ','PPN']:run(ty)
