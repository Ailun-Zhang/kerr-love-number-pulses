"""Regge-Wheeler particular at odd degree d=5; satisfy both curvature
projections. The first unresolved polar dipole is the acceleration. 
The second is the translation completion, not a tidal Love coefficient.
"""
from pathlib import Path
import os,sys,json
r0=Path(__file__).resolve().parent
ds0=int(os.getenv('DEPTH3','20'))
os.environ['DK']=str(ds0)
os.environ['NS']=str(ds0+5)
sys.path.insert(0,str(r0.parent/'resum'))
from verify_weyl import *
from geom import W,der
from kerr_metric import support,signed_shape,solve as km_solve
from kerr_waves import H
from indicial import level
from sources import no
from functools import lru_cache
def step(row,cs,fix):
    h,lg,_,free=km_solve(row,cs,fix)
    assert no(lg)
    return h,free,zero
def summary(q):return dump(q[0])
def ord0(v,slot,k):
    rows={}
    for index,coeff in v.p.terms():
        if index[slot]==k:
            a=list(index);a[slot]=0;rows[tuple(a)]=coeff
    return F(ctx.from_dict(rows),v.b).norm()
def mg(g,fn):return sym(lambda i,j:fn(g[i][j]))
def fp(*a):print(*a,flush=True)
def read(name):
    table=json.loads((r0/(name+'.json')).read_bytes())
    def get(i,j):
        terms,(a,b,d)=table[4*i+j]
        assert not d
        t=F(ctx.from_dict({(n,y,k,0):R(x)for n,y,k,g,x in terms if n<=D}),a)
        return (t/g0.sig**(-b)).norm()
    return sym(get)
def ext(h,d,m,t):
    q={0:g0.bg}
    extend(q,1,h,[zero]*4,d,m)
    def dd(i,j,k,l):
        v=d+W[i]+W[j]
        return der(der(h[i][j],v,k,m),v+W[k]-1,l,m)
    r=1
    def R1(i,j):
        v=(dd(r,j,i,r)+dd(i,r,j,r)-dd(r,r,i,j)-dd(i,j,r,r))/2
        for a0,b0 in [(0,1),(1,0)]:
            a1=q[a0][3];b1=q[b0][4]
            for k in I:v+=a1[k][i][r]*b1[k][r][j]-a1[k][i][j]*b1[k][r][r]
        return v.norm()
    e=[-t*u*z*s,zero,-s,F(t)]
    return (sum((e[i]*e[j]*R1(i,j)for i in I for j in I if e[i]and e[j]),zero)/(1+t*u*z*c)**2/4).norm()
def target(ty,sign):
    d=json.loads((r0/f'{ty}_{sign}.json').read_bytes())
    def v(j):
        t=d[j]
        return F(ctx.from_dict({(n,y,k,0):R(x)for n,y,k,x in t['terms']if n<=D}))/g0.sig**t['power']
    return v('V')+v('W')
def prepare(ty):
    m1=0 if ty[0]=='H'else 2
    m2=1 if ty[1]=='Z'else -1
    q={0:g0.bg}
    for j,g,d,m in [(1,read(ty[0]),2,m1),(2,read(ty[1]),3,m2)]:
        extend(q,j,g,[zero]*4,d,m)
        assert no(calc(q,j,d,m))
    extend(q,3,*empty(),5,m1+m2)
    return calc(q,3,5,m1+m2),m1+m2
@lru_cache(None)
def flat0():
    h0=g0.g,g0.gi,g0.bg
    try:
        g0.g,g0.gi=mg(bk,lambda v:ord0(v,0,0)),mg(ik,lambda v:ord0(v,0,0))
        g0.bg=g0.field0()
        return g0.g,g0.gi,g0.bg
    finally:g0.g,g0.gi,g0.bg=h0
@lru_cache(None)
def flat_form(l,m,j):
    h0=g0.g,g0.gi,g0.bg
    try:
        g0.g,g0.gi,g0.bg=flat0()
        x=signed_shape(j,l,m)
        return x,*[level(g0.eq(x,k,m),0)for k in (0,1,-1)]
    finally:g0.g,g0.gi,g0.bg=h0
def col(l,m,j,k):
    p,v,a,b=flat_form(l,m,j)
    terms={t:v.get(t,0)*(1-k*k)+a.get(t,0)*(k*(k+1)//2)+b.get(t,0)*(k*(k-1)//2)for t in set(v)|set(a)|set(b)}
    return (l,j),p,{t:r for t,r in terms.items()if r}
def cs(m,top,k):
    return [col(l,m,j,k)for l in range(m,top+1)for j in ([4,5]if l%2==0 else [0,1,2,3])]
def solve_pair(ty,norm=True):
    res,m=prepare(ty)
    t0=target(ty,1)
    ans=empty()
    for n in range(D+1):
        k=5-n;top=5+n
        cols=cs(m,top,k);fix={}
        if m==1 and k in (1,-1):
            key,v=support(res,5,n,m,cols,cs(m,top+1,k-1),False)
            fix[key]=v
        if m==1 and k==-2:fix[1,0]=zero
        v,free,lg=step(level(res,n),cols,fix)
        assert not lg
        rad={key for key in free if key[0]>=2}
        if norm and rad:
            assert len(rad)==1,free
            ker=step({},cols,{next(iter(rad)):unit})[0]
            h0=ord0(ext(ker[0],k,m,1),0,0)
            rr=ord0(t0-ext(plus(ans,scale(v,z**n))[0],5,m,1),0,n)
            if rr:
                amp,rem=divmod(rr.p*g0.sp(max(0,rr.b-h0.b)),h0.p*g0.sp(max(0,h0.b-rr.b)))
                assert not rem,(n,free,str(rem)[:170])
                v=plus(v,scale(ker,F(amp)))
        ans=plus(ans,scale(v,z**n))
        res=plus(res,eq(scale(v,z**n),5,m))
        if (n<=8 or n%7==0):fp(ty,k,free,fix)
    assert no(res)
    for t in [1,-1]:
        err=ext(ans[0],5,m,t)-target(ty,t)
        assert not err,str(err)[:135]
    fp(ty,'verified')
    (r0/f'{ty}_rw{D}.json').write_text(json.dumps(summary(ans),separators=(',',':')))
if __name__=='__main__':
    for ty in sys.argv[1:] or ('HZ','PN','PZ'):solve_pair(ty)
