"""Product P*N or P^2 at all subextremal spins. 
Complex field h_+ includes suppressed (1-y²) exp(2w), h_- its actual conjugate.
Q=v/r is a marker for advanced-time-linear spin drift in the source.
"""
from operators import *
from invert import reduced,getpart,series,toobj,fromobj
from contextlib import contextmanager
from functools import cache
Q=C.ctx.gens()[3]
def du(v):
    p=v.p.derivative(2)
    vv=Rat(p,v.k)
    for i in (1,2):
        if v.k[i]:
            vv+=v*Rat(fac(i,1).derivative(2)*v.k[i],tuple(-int(j==i)for j in range(3)))
    return vv.norm()
def rate0():
    return Rat(-R(512,45)*U*(1-3*U**2))
def drift(h,rate):
    return tensor.sym(lambda i,j:(du(h[i][j])*rate*Rat(Q*Z**3)).norm())
der0=tensor.der
def evolving(v,d,k,m,log=False):
    if not v:return zero
    assert not log
    if k==0:return Rat(v.p.derivative(3),v.k)
    if k==1:return v.dr(d)-Rat(Q*v.p.derivative(3),v.k)
    return der0(v,d,k,m)
@contextmanager
def timevar():
    tensor.der=evolving
    try:yield
    finally:tensor.der=der0
def reverse(h):
    return tensor.sym(lambda i,j:multS(Rat(ctx.from_dict({k:v*(-1)**int(k[2]+(i==3)+(j==3))for k,v in h[i][j].p.terms()}),h[i][j].k),2))
def vacancy(Ih,j,d,m,field):
    tensor.extend(Ih,j,field,[zero]*4,d,m)
    val=tensor.calc(Ih,j,d,m)[0]
    for row in val:
        for v in row:assert not v or v.p.degrees()[3]==0
    return val
def assemble(m,wrong=False):
    tab=pair0();P=rm(tab['h3'],3)
    n2=P if m==4 else reverse(P)
    pair=tensor.empty()[0] if (m==4 or wrong)else drift(tensor.g,rate0())
    h={0:tensor.bg}
    with timevar():
        for j,g,mm in [(1,P,2),(2,n2,m-2)]:
            res=vacancy(h,j,2,mm,g)
            assert not any(any(v)for v in res)
        src=tensor.negm(vacancy(h,3,4,m,pair))
    return src
def pp(v,m,sign,e,confirm=True):
    """Unprojected proper radial powers of normalized F. e=d_grade−2."""
    p,ns=reduced(v); n0=ns-2;bound=e+2*n0
    pol=series(p,ns,e)
    rem=(v-Rat(pol)).norm()
    pm=ctx.constant(0)
    wmax=max(q[0]-q[2]for q in p.monoms())
    for b in range(wmax-1,-16,-1):
        num,pwr=reduced(rem)
        assert max((int(n-k) for n,y,k,t in num.monoms()),default=-100)<=b+1
        if not num:break
        src=getpart(num,b+1)
        if not src:continue
        coef=series(src,pwr,bound+3)
        vals={}
        for (n,y,k,t),r in coef.terms():
            j=n-1
            if j==e+2 or j<=e:
                raise AssertionError(('L1 noninvertible residual',b,n,y,k,str(r)[:101]))
            vals[j,y,k,t]=-r/(2*(e-j)*(e+2-j))
        numerator=ctx.from_dict(vals)*SG**n0
        ob=ctx.from_dict({q:r for q,r in numerator.terms()if q[0]==bound+2})
        if ob:
            q,rr=divmod(ob,(-U*Z*Y)**(2*n0))
            assert not rr,('singular equator',b,str(rr)[:106])
            assert all(k0[0]==e+2 and k0[0]-k0[2]==b for k0 in q.monoms())
            numerator-=q*SG**n0
        assert not any(k[0]in (bound+1,bound+2)for k in numerator.monoms()),('r=0 pole',b)
        numerator=numerator%Z**(bound+1)
        vk=Rat(numerator,(0,-n0,0)).norm()
        pm+=numerator
        rem=(rem-L(vk,e,sign,m)).norm()
    assert not rem,('negative powers',str(rem)[:200])
    vs=Rat(pm,(0,-n0,0)).norm()
    assert not(v-Rat(pol)-L(vs,e,sign,m))
    return vs,pol
def run():
    initialize()
    for m in (4,0):
        q=assemble(m)
        for sign in [1,-1]:
            ss=multS(project(sourcebasis(q,4,sign),m,sign),m//2-1).norm()
            print('source m',m,sign,'k',ss.k,ss.p.degrees(),len(ss.p.monoms()))
            v,poly=pp(ss,m,sign,2)
            print('proper',v.k,v.p.degrees(),len(v.p.monoms()),'min b',min(n-j for n,y,j,t in v.p.monoms()))
            print('forcing polynomial',str(poly)[:180])
            obj={'V':toobj(v),'P':toobj(Rat(poly)),'raw':toobj(ss)}
            (local/f'pair_{m}_{sign}.json').write_text(json.dumps(obj))
if __name__=='__main__':run()
