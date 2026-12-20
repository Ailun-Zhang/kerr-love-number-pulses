"""Horizon regular rational stationary H,22 pair. No mass or spin poles.
Aperture: exact ring reduction in M/r, i a/r (separation h1,h3 calibration below).
"""
from pure import *
def remove_spin(g):
    # At zero u the scaled negative residue is pure angular gauge, with the
    # leading derivative from g_ry and g_rw. Radial weight is six for g_AB.
    def invert(v):
        p=v.p.subs({2:0})
        assert not any(k[0]==6 for k in p.monoms())
        return Rat(ctx.from_dict({k:r/(6-k[0])for k,r in p.terms()}),(v.k[0],0,0)).norm()
    Yv=[zero,zero,(-invert(g[1][2])*s).norm(),(invert(g[1][3])/s).norm()]
    h=tensor.addm(g,tensor.negm(lie(Yv)))
    for row in h:
        for v in row:
            assert v.k[2]==0 and (not v or (powerG(v)>=0 and not v.p.subs({2:0})))
    return h,Yv
def release(h):
    def div(v):
        if not v:return zero
        p,r=divmod(v.p,U*Z**2)
        assert not r and powerG(v)>=0
        return Rat(p,v.k)
    return tensor.sym(lambda i,j:div(h[i][j]))
def smooth_y(h):
    def van(v,sign,q):
        v=v.norm()
        if not v:return
        assert v.k[2]==0
        rm=max(0,q-v.k[0])
        if rm:
            assert not v.p%((1-sign*Y)**rm),('axis',v.k,sign,q,str(v.p)[:180])
    for sign in (1,-1):
        for j in [0,1]:
            for k in [0,1]:van(h[j][k],sign,0)
            van(s*h[j][2]+sign*h[j][3],sign,1)
            van(s*h[j][2]-sign*h[j][3],sign,0)
        van(s*s*h[2][2]-h[3][3],sign,1)
        van(s*s*h[2][2]+h[3][3]+2*sign*s*h[2][3],sign,2)
        van(s*s*h[2][2]+h[3][3]-2*sign*s*h[2][3],sign,0)
    return True
def solution(write=False):
    initialize();tab=pair0()
    r,f=method(rm(tab['pair'],7,2))
    h,v=flatshift(r)
    w,ss=remove_spin(h)
    check_raw(w,tab)
    g=release(w)
    # Singular intermediate polar frame. Restore smoothness by a purely azimuthal
    # displacement before interpreting the metric: its angular trace cancels at
    # both poles. Test all spin and 1-form components, not just the trace.
    T0=((s*s*g[2][2]-g[3][3])*si/4).norm()
    g=tensor.addm(g,lie([zero,zero,zero,T0/s],4,2))
    check_raw(tensor.mulm(g,Rat(U*Z**2)),tab)
    assert all(all(j>=k for j,v,k,w in t.p.monoms())for row in g for t in row)
    print('smooth?',smooth_y(g))
    if write:
        (here/'regular_pair.json').write_text(json.dumps(data(g),separators=(',',':')))
    return g
if __name__=='__main__':
    p=solution(True)
    print('analytic in b, spin',[(i,j,len(x.p.monoms()),int(x.p.degrees()[0]),min(int(k[0]-k[2])for k in x.p.monoms()))for i,j,x in tensor.matop(lambda i,j:p[i][j])if x])
