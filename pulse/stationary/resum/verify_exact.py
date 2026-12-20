"""Exact pair reconstruction in the Killing-coordinate gauge.
Algebra Q[z,c,u,(1-c²)^-1,(1-z²u²c²)^-1,(1-2z-z²u²)^-1].
No truncation, no numerical evaluation, all spin. Use previous Laurent jets ONLY
to propose the numerator, then verify independently of the depth.
"""
import os
os.environ['NS']='32';os.environ['DK']='30'
import canonical as C
import geom as tensor
from pathlib import Path
import json,sys,time
from functools import lru_cache
import flint as fl
here=Path(__file__).resolve().parent
start=time.time()
def stamp(*args):print(round(time.time()-start,2),*args,flush=True)
def suggest():
    I=range(4)
    f=json.loads((here.parent/'ing'/'pair10_36.json').read_bytes())
    inv=C.loadmat(json.loads((here/'invar_z30.json').read_bytes()))
    val={'pair':C.dump(C.mulm(inv,C.sg**7))}
    for tag,k in [('h1',2),('h3',3)]:
        wave=C.loadmat(f[tag])
        w=C.sym(lambda i,j:C.part(wave[i][j]*C.sg**k,0,0,10))
        val[tag]=C.dump(w)
    wf=C.loadmat(f['h4'])
    for sign in (1,-1):
        m=C.part(C.curv(wf,4,sign)*C.sg**4,0,0,10)
        val['weyl'+str(sign)]=C.dump([[m]])[0]
    (here/'closed.json').write_text(json.dumps(val,separators=(',',':')))
    return val
Z,Y,U,_=C.ctx.gens()
S=1-Y**2;DG=1-2*Z-U**2*Z**2;SG=1-U**2*Z**2*Y**2
ctx=C.ctx
@lru_cache(None)
def fac(i,k):return (S,SG,DG)[i]**k
ZERO=(0,0,0)
class Rat:
    __slots__=('p','k')
    def __init__(self,p,k=ZERO):
        self.p=p if isinstance(p,fl.fmpq_mpoly)else ctx.constant(p)
        self.k=k if p else ZERO
    def __repr__(self):return 'Rat'+str(self.k)+str(self.p)[:102]
    def __bool__(self):return bool(self.p)
    def __neg__(self):return Rat(-self.p,self.k)
    def __add__(self,v):
        if not isinstance(v,Rat):v=Rat(v)
        if not v:return self
        if not self:return v
        if self.k==v.k:return Rat(self.p+v.p,self.k)
        h=tuple(min(a,b) for a,b in zip(self.k,v.k))
        p=self.p;q=v.p
        for i,a in enumerate(h):
            if self.k[i]>a:p*=fac(i,self.k[i]-a)
            if v.k[i]>a:q*=fac(i,v.k[i]-a)
        return Rat(p+q,h)
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return (-self)+b
    def __mul__(self,v):
        if not self or not v:return zero
        if isinstance(v,Rat):return Rat(self.p*v.p,tuple(a+b for a,b in zip(self.k,v.k)))
        return Rat(self.p*v,self.k)
    __rmul__=__mul__
    def __truediv__(self,v):
        if isinstance(v,Rat):
            assert v.p.is_one()
            return Rat(self.p,tuple(a-b for a,b in zip(self.k,v.k)))
        return Rat(self.p/v,self.k)
    def dr(self,d):
        if not self:return zero
        ans=Rat(d*self.p-Z*self.p.derivative(0),self.k)
        for i in (1,2):
            if self.k[i]:ans+=self*Rat(-Z*fac(i,1).derivative(0)*self.k[i],tuple(-int(j==i)for j in range(3)))
        return ans
    def dy(self):
        if not self:return zero
        ans=Rat(self.p.derivative(1),self.k)
        for i in (0,1):
            if self.k[i]:ans+=self*Rat(fac(i,1).derivative(1)*self.k[i],tuple(-int(j==i) for j in range(3)))
        return ans
    def norm(self):
        # No factorization is used for identities, which hold with common denominators.
        if not self:return zero
        p=self.p;k=list(self.k)
        for i in (1,2,0):
            while k[i]<0:
                q,rem=divmod(p,fac(i,1))
                if rem:break
                k[i]+=1;p=q
        return Rat(p,tuple(k))
zero=Rat(0);one=Rat(1);s=Rat(1,(1,0,0));u=Rat(U);z=Rat(Z);a=Rat(U*Z)
ds=Rat(1,(0,0,1));si=Rat(1,(0,-1,0));sg=Rat(1,(0,1,0));c=Rat(Y)
I=range(4)
def read(d,ng=0,nd=0):
    return Rat(ctx.from_dict({(n,b,k,t):fl.fmpq(coeff)for n,b,k,t,coeff in d[:-1]}),(d[-1],-ng,-nd))
def rm(d,ng=0,nd=0):
    return tensor.mat(lambda i,j:read(d[4*i+j],ng,nd))
def initialize():
    tensor.z=z;tensor.s=s;tensor.c=c;tensor.zero=zero;tensor.unit=one
    tensor.A=[zero]*4
    tensor.g=[[1-2*z*si,-one,zero,-2*z*a*s*si],[-one,zero,zero,-a*s],[zero,zero,-sg/s,zero],[-2*z*a*s*si,-a*s,zero,(1-a*a-2*z*si*a*a*s)*s]]
    tensor.gi=[[a*a*s*si,-(1-a*a)*si,zero,-a*si],
              [-(1-a*a)*si,-ds*si,zero,-a*si],
              [zero,zero,-s*si,zero],[-a*si,-a*si,zero,si/s]]
    assert all(not (x-int(i==j)) for i,j,x in tensor.matop(lambda i,j:tensor.mm(tensor.g,tensor.gi)[i][j]))
    tensor.bg=tensor.field0()
def check(tab):
    initialize()
    def test0(q,tag,d,m):
        t=tensor.calc(q,tag,d,m)[0]
        for i in I:
            for j in I:
                if t[i][j]:raise AssertionError(('Nonzero',tag,i,j,t[i][j]))
        stamp('Ricci all zero',tag)
    g={0:tensor.bg}
    test0(g,0,0,0)
    pair=rm(tab['pair'],7,2)
    tests={1:(rm(tab['h1'],2),2,0),2:(tensor.mulm(rm(tab['h3'],3),Rat(U*Z**2)),4,2),3:(pair,6,2)}
    for j in tests:
        h,d,m=tests[j]
        tensor.extend(g,j,h,[zero]*4,d,m)
        test0(g,j,d,m)
    assert not (pair[0][0]or pair[0][3]or pair[3][3])
    stamp('Pair Einstein equations passed, untruncated in r,spin,angle.')
    # neutral extreme computed from the linear-in-pair piece only. This fixes the
    # horizon branch independently of a singularity in our algebraic gauge.
    for sg0 in (1,-1):
        r=1;d=6;W=tensor.W
        lin={0:tensor.bg};tensor.extend(lin,1,pair,[zero]*4,6,2)
        def dd(i,j,k,l):
            de=d+W[i]+W[j]
            return tensor.der(tensor.der(pair[i][j],de,k,2),de+W[k]-1,l,2)
        def row(i,j):
            v=(dd(r,j,i,r)+dd(i,r,j,r)-dd(r,r,i,j)-dd(i,j,r,r))/2
            for t1,t2 in ((0,1),(1,0)):
                G=lin[t1][3];h0=lin[t2][4]
                for q in I:v+=G[q][i][r]*h0[q][r][j]-G[q][i][j]*h0[q][r][r]
            return v.norm()
        e=[-sg0*a*s,zero,-s,Rat(sg0)]
        v=sum((e[i]*e[j]*row(i,j)for i in I for j in I if e[i]and e[j]),zero)
        w=read(tab['weyl'+str(sg0)],4)*Rat(4*U*Z**2*(1+sg0*U*Z*Y)**2)
        assert not(v-w),('projection',sg0,v-w)
        stamp('Weyl verified',sg0)
    bmin=min(n-k-1 for v in tab['pair']for n,y,k,t,w in v[:-1])
    print('min power in b after restoring weights and formal normalization',bmin,flush=True)
if __name__=='__main__':
    tab=suggest() if '--suggest' in sys.argv else json.loads((here/'closed.json').read_text())
    check(tab)
