"""Independent compact-source moment of H^2 P: full-spin beta integral
before comparing against the closed response. Same regular radial conventions
as the angular ruler quadrupole in theory/resum. G=c=M=1.
"""
import sys,json,math
from pathlib import Path
here=Path(__file__).resolve().parents[1]
data=here/'build'/'data'
data.mkdir(parents=True,exist_ok=True)
from vacuum import acb,arb,acb_poly,ctx,choose,gammaF,add_err,fmpq
ctx.prec=288
force=json.loads((here/'inputs'/'source22.json').read_bytes())
trial=json.loads((here/'inputs'/'trial22.json').read_bytes())
def calc(chi,N):
    u=acb(0,chi);d=(1-chi**2).sqrt();rp=1+d
    p=2*u/d;b=(1-d)/rp
    # project on (1+y)^2; its norm squared is 32/5
    norm=arb(5)/32
    power=force['power'];v=force['terms']
    M=[norm*(arb(4)/(j+2) if j%2 else arb(2)/(j+1)+arb(2)/(j+3)) for j in range(N+54)]
    q=arb('.81')/b.sqrt() if b<arb('.50') else arb('.91')/b.sqrt()
    assert 1<q and b*q*q<1
    U=[u**j for j in range(50)]
    dct={}
    for n,y,k,t in v:dct[n,y]=dct.get((n,y),acb(0))+U[k]*fmpq(t)
    den=[acb(1)]
    for j in range(1,N//2+1):den.append(-b*den[-1]*(power+j-1)/j)
    coeff=[acb(0)for j in range(N+1)]
    sup=arb(0)
    for (n,y),t in dct.items():
        f=t/rp**n;sup+=abs(f)*q**n*M[0]
        for j in range((N-n)//2+1):coeff[n+2*j]+=f*den[j]*M[y+2*j]
    sup*=(1+b*q)**2*(abs(p)*arb.pi()/2).exp()/(1-b*q*q)**power
    tail=rp**9*sup*q**(-(N+1))/((1-1/q)*(N-8))
    A=acb_poly(coeff)*choose(2-p,-b,N)
    wh=lg=acb(0)
    for n in range(10):
        a,z=gammaF(n-9,p)
        wh+=A[n]*(z-a*rp.log());lg+=A[n]*a
    beta=1/(3+p)
    for n in range(10,N+1):
        wh+=A[n]*beta
        beta*=acb(n-9)/(n-6+p)
    wh=add_err(wh*rp**9,tail);lg*=rp**9
    # Δ³e^{4uI} F', F=r^4 sum c_n r^{-n}+...
    A=choose(3+p,-rp,9)*choose(3-p,-(1-d),9)
    T=[acb(0),acb(0)]
    for n,k,j,t in trial['trial']:
        a=fmpq(t)*u**k*A[9-n]
        T[j]+=(4-n)*a
        if j:T[0]+=a
    assert (T[1]-lg).contains(0),(T[1]-lg,lg)
    z=(T[0]-wh)/5
    read=lambda key:sum(fmpq(t)*u**int(n)for n,t in trial[key].items())
    return read('K'),read('HP'),z,tail
def target(chi):
    u=acb(0,chi);d=(1-chi**2).sqrt();s=chi**2
    k=-16*u*(1-3*u**2)/15
    R=-4096*s*(1+3*s)/1215*(2*arb.pi()*chi)/(2*arb.pi()*chi/d).tanh()
    ret=-arb(13492)/1323-38685676*s/1964655-1182148672*s*s/280945665-1024*s/81*((2*d).log()+(3+2*u/d).digamma().real-acb(3).digamma().real)
    return acb(R,ret*k.imag)
def check():
    records=[]
    for a,N in [('.1',80),('.2',100),('.4',128),('.5593292071858694',180),('.6',190),('.8',345),('.9',558),('-.8',345)]:
        c=arb(a)
        K,B,R,e=calc(c,N)
        diff=R-target(c)
        ratio=R.real/K.imag
        assert diff.contains(0) and abs(diff)<arb('1e-34'),(R,target(c),diff)
        exact=512*arb.pi()*c*c/(81*(2*arb.pi()*c/(1-c*c).sqrt()).tanh())
        assert (ratio-exact).contains(0)
        print(a,'R',R.str(9),'normalized',ratio.str(10),'error',abs(diff).upper().str(5))
        records.append(dict(chi=a,N=N,kappa=K.imag.str(58),quadratic=B.real.str(58),real=R.real.str(58),imag=R.imag.str(58),
                           norm=ratio.str(58),tail=e.upper().str(10),bound=abs(diff).upper().str(10)))
    (data/'finite22.json').write_text(json.dumps(records,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':check()