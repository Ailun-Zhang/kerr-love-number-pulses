"""Independent, positive real Laplace, spin -2 Teukolsky solver.
All radii r (not r-1) and times in M. No imported radial solutions or Kerr tables.
Only unit outgoing normalization at infinity is imposed. There is no DC target here.
"""
import os,sys
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
sys.dont_write_bytecode=True
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eig
from scipy.special import roots_legendre
from functools import lru_cache
@lru_cache(None)
def angular_matrices(m,N):
    assert abs(m)==3
    l=np.arange(3.,3.+N);diag=2*m/(l*(l+1))
    off=np.sqrt((l[1:]**2-m*m)*(l[1:]**2-4))/(l[1:]*np.sqrt(4*l[1:]**2-1))
    C=np.diag(diag)+np.diag(off,1)+np.diag(off,-1)
    eq=np.ones(N)
    for j in range(N-1):
        eq[j+1]=-(diag[j]*eq[j]+(off[j-1]*eq[j-1] if j else 0.))/off[j]
    assert np.max(abs((C@eq)[:-1]))<1e-12
    return l,C,eq
def angular(a,s,m,N):
    l,C,eq=angular_matrices(m,N);z=1j*a*s
    op=np.diag(l*(l+1)-2)-4*z*C-z*z*(C@C)
    la,V=eig(op)
    order=np.argsort(la.real)
    la=la[order]+z*z-2*m*z;V=V[:,order]
    assert np.max(abs(la-(l*(l+1)-2)))<1.2
    # Complex symmetric, not Hermitian. Keep the exact finite matrix inverse.
    inv=np.linalg.inv(V)
    return la,V,inv,eq
def geometry(a,r):
    d=np.sqrt((1-a)*(1+a));x=r-1
    assert abs(a)<1 and np.min(x)>d
    I=-np.arctanh(d/x)/d
    rs=r+np.log((x*x-d*d)/4)+2*I
    return x,x*x-d*d,I,rs
def series(a,s,mu,la,num=20):
    """Laurent series y=sum c_k/(s r)^k. All c0=1 from unit wave amplitude."""
    # dot= r d/dr. Multiply (D ddy + E dy + V y) by D:
    # A(t) ddy + B(t)/t dy + C(t)y = 0 with B(0)=-2 and t=(s r)^(-1).
    D=np.array([1.,-2*s,a*a*s*s])
    A=np.convolve(D,D)
    B=np.convolve(D,[-2.,3.,-8*s-2*a*a*s*s,5*a*a*s*s])
    H=np.convolve(D,[0.,-6*s-6*s*s*a*a,6*a*a*s*s]).astype(complex)
    H[:3]+=[-2j*mu*s,-4j*mu*s,mu*mu*s*s+4j*mu*s*s-2j*mu*a*a*s**3]
    C=np.tile(H,(len(la),1));C[:,:3]-=la[:,None]*D
    coeff=[np.ones(len(la),complex)]
    for n in range(1,num+1):
        residual=0.
        for h in range(min(n,5)):
            k=n-1-h
            residual+=(k*k*A[h]-k*B[h+1]+C[:,h])*coeff[k]
        coeff.append(-residual/(2*n))
    return np.array(coeff)
def integrate(a,s,mu,la,ell,radii,far=40.,terms=20,rtol=1.e-12):
    assert 0<s<=.1 and far/s>max(radii)
    N=len(la);n=ell+2
    co=series(a,s,mu,la,num=terms)
    j=np.arange(len(co))[:,None]
    partial=co*(1./far)**j
    y=np.sum(partial,axis=0);ydot=-np.sum(j*partial,axis=0)
    # v = ((sr)/(1+sr))^(ell+2) y removes all large near-zone powers.
    g=(far/(1+far))**n;al=n/(1+far)
    ini=np.r_[y*g,g*(ydot+al*y)]
    def rhs(t,state):
        r=np.exp(t);w=s*r;j=1/r;h=(a*j)**2
        D=1-2*j+h
        E=3-8*j+5*h-2*w*(1+h)
        V=-la-6*j+6*h-6*a*a*s*j+((mu*j)**2-2j*mu*(2*j*(1-j)+s*(1+h)))/D
        al=n/(1+w);dal=-n*w/(1+w)**2
        v,dv=state[:N],state[N:]
        ddv=-((E-2*D*al)*dv+(D*(al*al-dal)-E*al+V)*v)/D
        return np.concatenate([dv,ddv])
    radii=np.array(radii,dtype=float)
    x,De,I,rs=geometry(a,radii)
    sol=solve_ivp(rhs,(np.log(far/s),np.log(min(radii))),ini,method='DOP853',
                  rtol=rtol,atol=.05*rtol,dense_output=True)
    assert sol.success
    val=sol.sol(np.log(radii));v=val[:N];dv=val[N:]
    r=radii[None,:];D=De[None,:];ell=ell[:,None];n=ell+2
    fac=r**(1-ell)*(1+s*r)**n*np.exp(-s*rs-1j*mu*I)[None,:]/D**2
    scaled=fac*v
    deriv=fac*(dv/r+v*((3-n/(1+s*r))/r-(s*(r*r+a*a)+4*(r-1)+1j*mu)/D))
    return scaled,deriv,dict(tail=max(abs(partial[-1]/y)),nsteps=len(sol.t))
class Transfer:
    def __init__(self,a,s,radii=(4.,),m=3,N=19,L=9,**kwargs):
        assert 3<=L<N+3
        self.a=a;self.s=s;self.m=m;self.r=np.asarray(radii)
        self.n=N;self.L=L;self.ell=np.arange(3.,L+1)
        self.la,self.V,self.inv,self.eq=angular(a,s,m,N)
        self.up,self.dup,self.info=integrate(a,s,a*m,self.la[:L-2],self.ell,self.r,**kwargs)
    def input(self,f):
        v=np.asarray(f,complex)
        assert len(v)<=self.n
        return np.pad(v,(0,self.n-len(v)))
    def solve(self,f,k=0,wrong=False):
        """f is the vector s ∫e^(-s t) F_sph(R,t) dt on the chosen BL sphere.
        Returns s^(-4) j_hat at future null infinity, as a spherical vector.
        """
        v=self.input(f)
        basis=self.V.conj().T if wrong else self.inv
        inc=(basis@v)[:len(self.ell)]
        X=inc*self.s**(self.ell-3)/self.up[:,k]
        return self.V[:,:len(self.ell)]@X
    def transport(self,f,k=0,to=1):
        """Same finite-frequency, outgoing-only boundary input transported to another sphere."""
        v=self.input(f)
        inc=(self.inv@v)[:len(self.ell)]
        q=self.up[:,to]/self.up[:,k]
        return self.V[:,:len(self.ell)]@(inc*q)
    def normal(self,f,k=0):
        v=self.input(f);amp=(self.inv@v)[:len(self.ell)]
        return self.V[:,:len(self.ell)]@(amp*self.dup[:,k]/self.up[:,k])
