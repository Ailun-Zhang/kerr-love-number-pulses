"""Direct Abel leading response from the raw four-dimensional nonlinear source.
No regular cubic solution, connection formula, fitted response or target table is read.
Convention x=r-1, u=i chi, leading curvature coefficient = unit ordinary mass
after dividing by 3. P^2 Z* has an additional 2! in polarized input.
Python-flint Acb interval arithmetic with an explicit complex-disc tail.
"""
from pathlib import Path
from flint import ctx,arb,acb,acb_poly,fmpq
from functools import lru_cache
import json,math,hashlib,time
ctx.prec=288
pkg=Path(__file__).resolve().parents[1]
pwd=pkg/'build'/'data'
pwd.mkdir(parents=True,exist_ok=True)
src=pkg/'inputs'
inputs={}
@lru_cache(None)
def packet(ty,key):
    path=src/(f'{ty}_force.json'if key=='force'else f'{ty}_actuator.json')
    raw=path.read_bytes();inputs[path.name]=hashlib.sha256(raw).hexdigest()
    o=json.loads(raw)
    if key=='trial':return o['trial'],o['moment']
    return o['power'],[(n,y,j,fmpq(t))for n,y,j,t in o['terms']]
def choose(alpha,z,K):
    # powers (1+z*x)^alpha
    v=[acb(1)]
    for j in range(1,K+1): v.append(v[-1]*z*(alpha+1-j)/j)
    return acb_poly(v)
def gammaF(k,p):
    # coefficient and finite part B(k, 3+p); k<=0, p purely imaginary nonzero
    j=-k;b=acb(1)
    harm=arb(0)
    for i in range(1,j+1):
        b*=((i-3)-p)/i;harm+=arb(1)/i
    return b,b*(harm-arb.const_euler()-(3+p+k).digamma())
def add_err(z,e):
    pad=arb(0,abs(e).upper())
    return z+acb(pad,pad)
def angular(u,rp,ty,N,rho):
    # S(r)=r^5 times an analytic function of z=r+/r.
    # Keep i chi and z analytic when bounding the radial Taylor tail.
    b=-(u*u).real/rp**2
    power,v=packet(ty,'force')
    norm=fmpq(21,64*(3 if ty=='HPZ'else 6))
    up=[u**i for i in range(41)]
    tab={}
    for n,y,j,t in v:
        k=n,y
        tab[k]=tab.get(k,acb())+t*up[j]
    denpow=[acb(1)]
    for j in range(1,N//2+1):denpow.append(-b*denpow[-1]*(power+j-1)/j)
    M=[arb(8)/((j+(1 if j%2==0 else 2))*(j+(5 if j%2==0 else 4))) for j in range(N+50)]
    # integral S(1+y)^2 y^j dy
    row=[acb()for k in range(N+1)]
    cabs=arb(0)
    for (n,y),val in tab.items():
        factor=val*norm/rp**n
        if n<=N:
            for k in range((N-n)//2+1):
                row[n+2*k]+=factor*denpow[k]*M[y+2*k]
        # positive angular measure has total 8/5; this bounds |y|^k too
        cabs+=abs(factor)*rho**n*8/5
    assert b*rho**2<1
    sup=cabs/(1-b*rho**2)**power
    return acb_poly(row),sup
def horizon(u,d,rp,ty,N):
    # W = r+^11 integral z^-12 (1-z)^(2+p) A(z) dz.
    b=(1-d)/rp;p=3*u/d;c=(u-1)/rp
    rho=arb(81)/100/b.sqrt() if b<arb('0.5') else arb(91)/100/b.sqrt()
    assert 1<rho and b*rho**2<1
    s,sup=angular(u,rp,ty,N,rho)
    A=(s*choose(2-p,-b,N))*acb_poly([1,c])
    sup*=(1+b*rho)**2*(abs(p)*arb.pi()/2).exp()*(1+abs(c)*rho)
    tail=rp**11*sup*rho**(-(N+1))/((1-1/rho)*(N-10))
    poles=acb();W0=acb()
    for n in range(12):
        ell,fp=gammaF(n-11,p)
        poles+=A[n]*ell
        # Lower limit r+/r gives −ln(r+/r)=ln r−ln r+.
        W0+=A[n]*(fp-ell*rp.log())
    beta=1/(3+p)
    for n in range(12,N+1):
        W0+=A[n]*beta
        beta*=acb(n-11)/(n-8+p)
    return add_err(W0*rp**11,tail),poles*rp**11,tail
def read_trial(ty,u,d,rp):
    # x=r−1; trial packet stores r-series in ∂r projection and x-moment at L=ln x.
    p=3*u/d; t,xi=packet(ty,'trial')
    assert not xi, 'the actuator must have zero assigned 33 moment'
    m=acb(0)
    w=choose(3+p,-rp,11)*choose(3-p,-(1-d),11)
    A=[acb(),acb()]
    for n,a,k,v in t:
        C=u**a*fmpq(v)
        H=w[11-n];G=H+(u-1)*w[10-n]if n<11 else H
        A[k]+=C*((5-n)*G-H)
        if k:A[0]+=C*G
    return m,A[0],A[1]
def calc(ty,chi,N):
    u=acb(0,chi);d=(1-chi**2).sqrt();rp=1+d
    wh,logh,tail=horizon(u,d,rp,ty,N)
    xi,wt,logt=read_trial(ty,u,d,rp)
    assert (logt-logh).contains(0),(logt-logh,logh,logt)
    return xi+(wt-wh)/7,tail,xi,wh,wt
def pack(z):return [z.real.str(56),z.imag.str(56)]
def run(c,N):
    a=calc('HPZ',c,N);b=calc('PPN',c,N)
    U,V=-2*a[0],b[0]
    C=(U+V).real; D=(U-V).real
    f=(4*C/15,4*D/15)
    print(c.str(9),'N',N,'radius',max(C.rad(),D.rad()).str(5),'tail',max(a[1],b[1]).str(6),'C',C.str(15),'D',D.str(15),'q',(C/D).str(12),flush=True)
    return dict(chi=c.str(60),N=N,p=pack(a[0]),m=pack(b[0]),C=C.str(60),D=D.str(60),Y0=f[0].str(56),Y90neg=f[1].str(56),q=(C/D).str(56),tail_bound=max(a[1],b[1]).str(15),W0=[pack(z[3]) for z in (a,b)],Wtrial=[pack(z[4])for z in (a,b)],trial=[pack(z[2])for z in (a,b)])
if __name__=='__main__':
    c=(arb(56)/179).sqrt()
    vals=[(arb('0.2'),94),(arb('0.525'),164),(c-arb('.01'),180),(c,180),(c+arb('.01'),180),(arb('0.6'),190),(arb('0.8'),330),(arb('0.9'),558)]
    records=[run(*v)for v in vals]
    (pwd/'measured.json').write_text(json.dumps(dict(precision=ctx.prec,inputs=inputs,records=records),indent=1,ensure_ascii=False)+'\n',encoding='utf8')