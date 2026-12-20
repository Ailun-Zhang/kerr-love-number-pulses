"""Check the compact Hertz shell and the signed moment for m=+/-3.
Use the general radial integrator with the m=3 angular matrix, compact radial
overlap and an independent normalization. All inputs use M=1.
"""
from pathlib import Path
import sys,os,json
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
sys.dont_write_bytecode=True
here=Path(__file__).resolve().parents[2]/'build'/'data'
import port
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import solve_ivp
from functools import lru_cache
C33=np.sqrt(21/(128*np.pi))
def angular(m,a,w,N):
    assert abs(m)==3
    l=np.arange(3.,3.+N)
    off=np.sqrt((l[1:]**2-m*m)*(l[1:]**2-4))/(l[1:]*np.sqrt(4*l[1:]**2-1))
    C=np.diag(2*m/(l*(l+1)))+np.diag(off,k=1)+np.diag(off,k=-1)
    A=np.diag(l*(l+1)-2)-4*a*w*C-(a*w)**2*C@C
    lam,Y=eigh(A)
    return lam+(a*w)**2-2*m*a*w,Y[0]
@lru_cache(None)
def bump(order):
    x,v=np.polynomial.legendre.leggauss(order)
    b=v*np.exp(-1/(1-x*x))
    return x,b/b.sum()
def radial(m,a,w,la,nterm,rtol,tgt):
    d,rp,rm,om,kap=port.geom(a)
    x=np.array(tgt)-rp
    x0=min(x);x1=max(x)
    p0=port.ingoing(a,w,m,[x0],la,N=nterm,rtol=rtol)[0]
    def fun(x,state):
        p,dp=state
        r=rp+x
        K=(r*r+a*a)*w-m*a
        return [dp,((2j*K-6*(r-1))*dp-(4-10j*w*r-la)*p)/(x*(x+2*d))]
    sol=solve_ivp(fun,(x0,x1),p0,method='DOP853',rtol=rtol,atol=rtol*1e-4,dense_output=True)
    assert sol.success
    return sol.sol(x)
def transfer(a,w,m=3,alt=False):
    # Source f(u) and b(r) with unit area, centered at u=2 and r=4.
    N,order,nterm,far,match,rtol,quad=(39,5,28,77.,4.86,3e-12,104)if alt else(25,4,24,70.,4.72,3e-11,72)
    x,v=bump(quad);r=4+.45*x
    lam,coeff=angular(m,a,w,N)
    mu=m*a;d,rp,rm,om,kap=port.geom(a)
    wave=r-1+1j*mu/3
    terms=[];wscale=[]
    for j in range(order):
        ell=3+j;la=lam[j]
        ps=radial(m,a,w,la,nterm,rtol,[*r,match])
        p,dp=ps[:,-1]
        q,dq=port.outgoing(a,w,m,match-rp,la,N=nterm,rtol=rtol,far=far)
        delta=(match-rp)*(match-rm);K=w*(match**2+a**2)-m*a
        # Q and dQ supplied at outgoing normalization scaled by w^4.
        weight=w*(delta*(p*dq-dp*q)+(2j*K-4*(match-1))*p*q)
        wscale.append(weight)
        amp=-7*np.dot(v,ps[0,:-1]/wave)/weight
        _,D=port.constants(la,m,a,w)
        stretch=((-1)**(ell+m)*D+12j*w)/120
        terms.append(coeff[j]**2*amp*stretch)
    # Real electric partner, with Condon-Shortley phase chosen so d4,+ = 1.
    pref=(1 if m==3 else -1)*np.exp(2j*w)*np.dot(v,np.cos(w*x))
    return pref*sum(terms),sum(abs(z)for z in terms[1:]),wscale[0]/(-315j/(2*(d+1j*mu/3)))
def encode(a):return [float(a.real),float(a.imag)]
def check(a,w):
    goal=-2j/45
    p,leak,wr=transfer(a,w)
    q,leak2,wr2=transfer(a,w,alt=True)
    n,_,_=transfer(a,-w,m=-3,alt=True)
    # Raw j_hat = w^5 * p. Its m=-3, -w partner must be -conjugate.
    assert abs(n-q.conjugate())<5e-10
    err=abs(q/goal-1);dev=abs(p-q)/abs(goal)
    assert dev<2e-8 and err<.05,(a,w,p,q)
    return dict(a=a,w=w,ratio=encode(q/goal),err=err,sensitivity=dev,
        mirror=abs(n-q.conjugate())/abs(goal),upper=leak2/abs(goal),wronskian=encode(wr2))
def main():
    cases=[(.8,w*s)for w in (1e-4,1e-6,1e-8,1e-10,1e-12)for s in (1,-1)]
    cases+=[(a,1e-8)for a in (0.,-.67,.98)]
    records=[]
    for a,w in cases:
        row=check(a,w);records.append(row)
        print(f'{a:+5.2f} {w:+.1e} err {row["err"]:.6g} cross {row["sensitivity"]:.4g} upper {row["upper"]:.3g} mirror {row["mirror"]:.3g}',flush=True)
    (here/'burst.json').write_text(json.dumps(records,indent=1)+'\n',encoding='ascii')
if __name__=='__main__':main()

