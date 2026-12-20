"""Frequency-domain projected Kerr source diagnostic, 1 CPU.

Finite real frequencies carry a single prescribed horizon-regular, spherical 33 source.
All separated spheroidal modes through truncation are retained. The output is the
dimensionless strain transfer divided by (-i M omega)^3 and the envelope spectrum.
No expected cubic moment enters the outgoing ODE, fit, or shell normalization.
"""
from frozen_source import *
from scipy.special import roots_legendre
from dataclasses import dataclass

@dataclass(frozen=True)
class Resolution:
    modes:int=5
    angular:int=14
    horizon:int=84
    far:float=46.
    tilt:float=.35
    asym:int=41
    step:float=.084
    degree:int=37

MAIN=Resolution()
FINE=Resolution(7,20,132,61.,.46,55,.061,43)
FAST=Resolution(4,11,64,40.,.32,34,.096,34)

def angular(a,w,res):
    n=res.angular;levels=np.arange(3,3+n,dtype=float);K=res.modes
    L=levels*(levels+1.)-2
    y=6./(levels*(levels+1.))
    t=levels[1:];b=np.sqrt((t*t-9.)*(t*t-4.))/(t*np.sqrt(4*t*t-1.))
    C=np.diag(y)+np.diag(b,1)+np.diag(b,-1)
    eq=np.ones(n)
    for j in range(n-1):
        eq[j+1]=-(y[j]*eq[j]+(b[j-1]*eq[j-1]if j else 0.))/b[j]
    c=(a*w)[:,None,None]
    V=-4*c*C-c*c*(C@C)
    E,U=np.linalg.eigh(np.diag(L)+V)
    U=U[:,:,:K]
    # Extract the small eigenvalue shift using the diagonal row, without subtracting
    # two nearly equal numbers at tiny real omega.
    dlam=np.diagonal(V@U,axis1=1,axis2=2)/np.diagonal(U,axis1=1,axis2=2)
    lam10=L[:K]-10+dlam+c[:,0,:]**2-6*c[:,0,:]
    assert np.max(abs(E[:,:K]-(L[:K]+dlam)))<1e-10
    fac=(eq@U)*U[:,0,:]
    return lam10,fac,U[:,0,0]**2

def horizon(a,s,shift,R,res):
    """Horizon-regular U, U' and coefficients of U - (x + i a)."""
    d=np.sqrt(1-a*a);rp=1+d;P=3j*a;c0=d+1j*a
    delt=(c0*(shift-10*rp*s)-4*rp*s)/(2*(3*d+P+2*rp*s))
    cor=np.empty((res.horizon,*shift.shape),complex)
    cor[0]=delt
    c1=1+delt;c2=c0
    for j in range(2,res.horizon+1):
        k=j-1
        b=((k-1)*(k+6)-shift+(4*k+10)*rp*s)*c1+2*s*(j+3)*c2
        c=-b/(2*j*(d*(j+2)+P+2*rp*s))
        cor[j-1]=c
        c2,c1=c1,c
    h=R-rp;j=np.arange(1,len(cor)+1)
    U=R-1+1j*a+np.einsum('i,inj->nj',h**j,cor)
    dU=1+np.einsum('i,inj->nj',j*h**(j-1),cor)
    return U,dU,cor

def outgoing(a,w,shift,R,res):
    """Outgoing Q=exp(Omega r_* + P I)R_up with unit infinity normalization.
    Taylor march on a tilted log-radius contour. Solves the outgoing-chart ODE,
    different from the ingoing F equation in the normalization proof.
    """
    s=-1j*w[:,None];P=3j*a;lam=10+shift
    logpath=np.log(res.far/(abs(w[:,None])*R))+1j*res.tilt*np.sign(w[:,None])
    z=s*R*np.exp(logpath)
    coef=[np.ones_like(lam,dtype=complex)]
    for j in range(1,res.asym+1):
        k=4-j
        b=(k*(k-3)-lam)*coef[-1]
        if j>=2:b-=2*s*(k+1)*(k-1+a*a*s+P)*coef[-2]
        if j>=3:b+=a*a*s*s*(k+2)*(k+1)*coef[-3]
        coef.append(-b/(2*j))
    terms=np.array(coef)*z[None,:,:]**(3-np.arange(len(coef))[:,None,None])
    power=np.arange(2,2+res.modes)[None,:]
    q=terms.sum(axis=0)*s**power
    qdot=np.einsum('i,inj->nj',3-np.arange(len(coef)),terms)*s**power
    # q=Omega^(ell+2) Q and qdot=r dq/dr.
    nstep=int(np.ceil(np.max(abs(logpath))/res.step))
    dx=np.expm1(-logpath/nstep)
    for step in range(nstep):
        z=s*R*np.exp(logpath*(1-step/nstep))
        t=s/z
        A=1-2*t+(a*t)**2;A1=2-2*t
        B=-2-2*z+2*t*(1-a*a*s-P)
        B1=-2-4*z;B2=-2*z;C=6*z-lam;C1=6*z
        cm2=0.;cm1=q;c0=qdot
        qnew=q+dx*qdot;dnew=qdot.copy()
        powx=dx.copy()
        for j in range(res.degree-1):
            c=-((j+1)*(j*A1+B)*c0+(j*(j-1+B1)+C)*cm1+
                ((j-1)*B2+C1)*cm2)/(A*(j+1)*(j+2))
            dnew+=(j+2)*powx*c
            powx*=dx
            qnew+=powx*c
            cm2,cm1,c0=cm1,c0,c
        q=qnew;qdot=(1+dx)*dnew
    return q,qdot

def solve(case,w,res=MAIN,diagnostics=False):
    w=np.asarray(w,float);assert np.all(w!=0)
    s=-1j*w[:,None];a=float(case.a)
    R=float(case.match)
    shift,angular_weight,v0=angular(a,w,res)
    U,Up,cor=horizon(a,s,shift,R,res)
    q,qdot=outgoing(a,w,shift,R,res)
    W=(R*R-2*R+a*a)*(U*qdot/R-Up*q)-(4*(R-1)+6j*a+2*s*(R*R+a*a))*U*q
    A0=case.y+float(case.d)+1j*a
    dPhase=np.expm1(2*s*case.rs[None,:])
    moments=case.y[:,None]**np.arange(1,len(cor)+1)[None,:]
    Js=[]
    for j in range(case.weights.shape[1]):
        p=case.weights[:,j]
        # Algebraic subtraction is solely the extended-precision direct quadrature
        # of the identical source grid, never an external or analytical response.
        J0=-7*case.dc[j]
        delta=((dPhase@(A0*p))[:,None]+np.einsum('inj,ni->nj',cor,
                ((1+dPhase)*p[None,:])@moments))
        Js.append(J0+delta)
    J=np.stack(Js,axis=-1)
    deg=np.arange(res.modes)[None,:]
    modes=(6*angular_weight*s**deg/W)[:,:,None]*J
    pair=(6*np.sqrt(v0)/W[:,0])[:,None]*J[:,0,:]
    full=modes.sum(axis=1)
    assert np.isfinite(full).all()
    if diagnostics:
        return full,pair,dict(J=J,W=W,modes=modes,shift=shift,v0=v0)
    return full,pair

def orientations(X):
    return np.stack([-2*X[...,0]+X[...,1],-2*X[...,0]-X[...,1],X[...,2]],axis=-1)
def paired(case,wpos,res=MAIN,diagnostics=False):
    wpos=np.atleast_1d(wpos)
    w=np.r_[wpos,-wpos]
    X,B,qa=solve(case,w,res,True)
    even=lambda T:sum(np.split(T,2))/2
    def mirror(T):
        p,m=np.split(T,2)
        return (p+m.conj())/2
    ray=mirror(orientations(X))
    Y=orientations(B)
    rat=Y[:,:2]/Y[:,2,None]
    H=even(rat)
    if diagnostics:return ray,H,rat,qa
    return ray,H

if __name__=='__main__':
    import time
    crit=(arb(56)/179).sqrt()
    c=Case(crit,True);c.freeze();c.response()
    L=2.**np.arange(7,23)
    start=time.perf_counter()
    ray,H,rat,qa=paired(c,1/L,MAIN,True)
    ray2,H2,rat2,qa2=paired(c,1/L,FINE,True)
    print('elapsed',time.perf_counter()-start)
    print('W3 last',qa['W'][len(L)-1,0])
    print('max alt differences',abs(ray2-ray).max(),abs(H-H2).max(),abs(qa['W'][:,0]-qa2['W'][:,0]).max())
    print('L,Re C,Im C,Re D,Im D,paired C,paired D,bias D')
    for l,r,h in zip(L,ray,H):print(l,*[float(z)for z in [r[0].real*15/4,r[0].imag*15/4,r[1].real*15/4,r[1].imag*15/4,h[0].real,h[1].real,h[1].real-orientations(c.dc)[1].real]])

