"""Exact unprojected radial pole solution, all spins, angular m=2.
S(z,Y,U) r^4 = input. V is the part with n>=5, r^(4-n), so strictly
proper as R→infinity. No fit of Wilson coefficients or special functions.
z=b/r, U=i a/b. A weight is n−k for z^n U^k. The Δ−linear mass
part of the operator raises it by exactly one; all other terms preserve it.
"""
from cubic_source import *
@lru_cache(None)
def invseries(e,n):
    if e==0:return ctx.constant(1)
    import math
    return ctx.from_dict({(2*j,2*j,2*j,0):R(math.comb(e+j-1,j))for j in range(n//2+1)})
def getpart(p,k):return ctx.from_dict({i:q for i,q in p.terms()if i[0]-i[2]==k})
def series(p,e,n):return (p*invseries(e,n))%Z**(n+1)
def invert0(sign=1,show=True):
    v=fromobj(json.loads((here/f'source{sign}.json').read_text()))
    p,ns=reduced(v);np=ns-2;order=4+2*np
    assert np==14 and order==32
    # remove the polynomial at infinity n=0..4
    pol=series(p,ns,4)
    rem=(v-Rat(pol)).norm()
    pm=ctx.constant(0)
    for b in range(8,-3,-1):
        num,pwr=reduced(rem)
        assert max((int(n-k) for n,y,k,t in num.monoms()),default=-100)<=b+1
        if not num:break
        src=getpart(num,b+1)
        if not src:continue
        coef=series(src,pwr,order+3)
        vals={}
        for (n,y,k,t),r in coef.terms():
            j=n-1
            if j==6 or j<5:
                raise AssertionError(('L1 noninvertible residual',b,n,y,k,str(r)[:101]))
            vals[j,y,k,t]=-r/(2*(4-j)*(6-j))
        vn0=ctx.from_dict(vals)
        numerator=vn0*SG**np
        ob=ctx.from_dict({q:r for q,r in numerator.terms()if q[0]==order+2})
        if ob:
            q,rr=divmod(ob,(-U*Z*Y)**(2*np))
            assert not rr,('singular equator',b,str(rr)[:106])
            assert all(k0[0]==6 and k0[0]-k0[2]==b for k0 in q.monoms())
            numerator-=q*SG**np
        assert not any(k[0]in (order+1,order+2) for k in numerator.monoms()),('r=0 pole',b)
        numerator=numerator%Z**(order+1)
        vk=Rat(numerator,(0,-np,0)).norm()
        if show:print(b,'nTerms',len(numerator.monoms()),'max z,y,u',tuple(map(int,numerator.degrees())),'power',vk.k,flush=True)
        pm+=numerator
        rem=(rem-radialL(vk,4,sign)).norm()
    assert not rem,('negative powers',str(rem)[:200])
    vs=Rat(pm,(0,-np,0)).norm()
    assert not(v-Rat(pol)-radialL(vs,4,sign))
    stamp('PASS proper rational response',sign)
    return vs,pol
if __name__=='__main__':
    initialize()
    for sgn in (1,-1):
        partV,poly=invert0(sgn)
        data1=dict(V=toobj(partV),polynomial=toobj(Rat(poly)))
        (here/f'proper{sgn}.json').write_text(json.dumps(data1,separators=(',',':')))
