"""Differential Kerr transfer at fixed lower-order data for ell=2 and |m|=2.
The numerical inputs use G=c=M=1. The angular operator and radial integrating
factors are evaluated directly with NumPy and SciPy.
"""
import os,sys
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
sys.dont_write_bytecode=True
from pathlib import Path
import json, math
from functools import lru_cache
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigvalsh
C22=np.sqrt(5/(64*np.pi))
HERE=Path(__file__).resolve().parents[2]/'build'/'data'
def save(path,rows):
    def conv(v):
        if isinstance(v,(complex,np.complexfloating)):return [float(v.real),float(v.imag)]
        if isinstance(v,np.integer):return int(v)
        if isinstance(v,np.floating):return float(v)
        if isinstance(v,np.ndarray):return v.tolist()
        raise TypeError(type(v))
    (HERE/path).write_text(json.dumps(rows,default=conv,allow_nan=False,indent=2)+'\n',encoding='utf8')
def geom(a):
    if abs(a)>=1:raise ValueError('subextremal only')
    d=np.sqrt((1-a)*(1+a))
    rp=1+d;rm=1-d
    return d,rp,rm,a/(2*rp),d/(2*rp)
def phase(a,m=2):
    d,rp,rm,om,kap=geom(a)
    return m*om*(rp+2*np.log(d))
def Xi(r,a):
    d,rp,rm,om,kap=geom(a)
    return -np.log1p(2*d/(r-rp))/(2*d)
def star_radius(r,a):
    d,rp,rm,om,kap=geom(a)
    return r+2*np.log((r-rm)/2)+2*rp*Xi(r,a)
@lru_cache(None)
def matrix(m,N):
    l=np.arange(2,N+2,dtype=float)
    off=np.sqrt((l[1:]**2-m*m)*(l[1:]**2-4))/(l[1:]*np.sqrt(4*l[1:]**2-1))
    C=np.diag(2*m/(l*(l+1)))+np.diag(off,k=1)+np.diag(off,k=-1)
    return np.diag(l*(l+1)-2),C,C@C
def angular(m,a,w,N=28):
    if abs(m)!=2:raise ValueError('quadrupole m=+/-2')
    A,C,C2=matrix(m,N)
    z=a*w
    def L(z):return A-4*z*C-z*z*C2
    q=eigvalsh(L(np.real(z)),subset_by_index=(0,0))[0]
    if np.iscomplexobj(z):
        t=np.linalg.eigvals(L(z));q=t[np.argmin(abs(t-q))]
    return q+z*z-2*m*z
def constants(la,m,a,w):
    z=a*m*w;b=a*a*w*w
    B2=((la+2)**2+4*(z-b))*(la**2+36*(z-b))+(2*la+3)*(96*b-48*z)+144*w*w*(1-a*a)
    return np.sqrt(B2),np.sqrt(B2-144*w*w)
def _integrate(P,x1,x2,sgn,rp,d,w,K0,lam,rtol,atol):
    # x=r-r+ is used even in the throat, avoiding loss of precision near r+.
    x1=complex(x1);x2=complex(x2);s1=np.log(x1);span=np.log(x2)-s1
    def fun(t,y):
        x=np.exp(s1+t*span)
        r=x+rp;K=K0+w*x*(2*rp+x)
        if sgn>0: b=-2*(x+d)+2j*K;c=-6j*w*r-lam
        else: b=6*(x+d)-2j*K;c=4-10j*w*r-lam
        return np.array([span*y[1],span*(y[1]-(b*y[1]+c*x*y[0])/(x+2*d))])
    if abs(span)<1e-20:return P
    y0=np.array([P[0],x1*P[1]],dtype=complex)
    result=solve_ivp(fun,(0.,1.),y0,method='DOP853',rtol=rtol,atol=min(atol,1.e-25*rtol))
    if not result.success:raise RuntimeError(result.message)
    return np.array([result.y[0,-1],result.y[1,-1]/x2])
def ingoing(a,w,m,x_targets,lam,N=24,rtol=5.e-11,start=.05,scaled=None):
    """Return P and dP/dx where I=Delta^2 exp(i phi-i Xi_total) P."""
    if scaled is None:
        d,rp,rm,om,kap=geom(a); K0=2*rp*(w-m*om)
    else:
        d,v=scaled;rp=1+d;K0=d*v
    xs=np.asarray(x_targets)
    x0=min(start*d,float(np.min(xs)))
    if x0<=0:raise ValueError('positive r-r+ required')
    # b[n] is the TERM of the Frobenius series at x0.
    b=[1.+0j]
    for n in range(1,N+1):
        j=n-1
        v=x0*(j*(j-1)+(6-4j*w*rp)*j+4-10j*w*rp-lam)*b[-1]
        if n>=2:v-=x0*x0*2j*w*(n+3)*b[-2]
        b.append(-v/(n*((n+2)*2*d-2j*K0)))
    y=np.array([sum(b),sum(j*t for j,t in enumerate(b))/x0])
    res=np.empty((len(xs),2),complex);start_at=x0
    for i in np.argsort(xs):
        z=xs[i]
        y=_integrate(y,start_at,z,-1,rp,d,w,K0,lam,rtol,rtol*1.e-10)
        res[i]=y;start_at=z
    return res
def outgoing(a,w,m,x,lam,N=24,rtol=5.e-11,far=72.):
    # Factored solution U=e^(i Xi_total) Q. Series written in w*r for small w.
    d,rp,rm,om,kap=geom(a); K0=2*rp*(w-m*om)
    rout=far/abs(w)
    if np.real(w)>0:
        if abs(np.angle(w))>.45:raise ValueError('off local analytic chart')
        rout*=np.exp(1j*(.48-np.angle(w)))
    elif np.imag(w)==0:
        rout*=np.exp(-.48j)
    else:raise ValueError('restrict complex continuation to positive-frequency chart')
    c=a*a*w-a*m;z=1/(w*rout)
    y=[1.+0j]
    for n in range(1,N+1):
        k=4-n
        v=z*(k*(k-3)-lam)*y[-1]
        if n>=2:v+=z*z*w*(-2*(k+1)*k+(2+2j*c)*(k+1))*y[-2]
        if n>=3:v+=z**3*w*w*a*a*(k+2)*(k+1)*y[-3]
        y.append(v/(2j*n))
    # Scale both Cauchy data by w^4. This keeps the near-zone values regular.
    Q=np.array([w**4*rout**3*sum(y),w**4*rout**2*sum((3-i)*v for i,v in enumerate(y))])
    return _integrate(Q,rout-rp,x,+1,rp,d,w,K0,lam,rtol,rtol*1.e-4)
def radial_transfer(a,w,m=2,r_s=3.,match=4.5,rtol=5.e-11,N=28,far=72.,n_series=24,start=.05,jet=False):
    """T=-15 e^(i phi)/(2 w^4 W), ratio I_s(w)/I_s(0), with no division by p."""
    d,rp,rm,om,kap=geom(a)
    if abs(m)!=2 or r_s<=rp or match<=rp:raise ValueError('domain')
    if w==0:return dict(a=a,w=0,m=m,r_s=r_s,T=1.+0j,Iratio=1.+0j,Ipratio=1.+0j,D=24.,B=24.,w4W=-7.5*np.exp(1j*phase(a,m)),P_in=1.+0j)
    if abs(w)*max(r_s,match)>=far/2:raise ValueError('increase far')
    lam=angular(m,a,w,N);B,D=constants(lam,m,a,w)
    x=match-rp
    pq=ingoing(a,w,m,[x,r_s-rp],lam,N=n_series,rtol=rtol,start=start)
    P,Pp=pq[0];Ps=pq[1,0]
    Q,Qp=outgoing(a,w,m,x,lam,N=n_series,rtol=rtol,far=far)
    # Both exponential phases cancel and the horizon convention is then restored.
    K=w*(match**2+a*a)-a*m;Delta=x*(x+2*d)
    reduced=Delta*(P*Qp-Pp*Q)+(2j*K-4*(match-1))*P*Q
    T=-7.5/reduced
    Is=np.exp(-1j*w*star_radius(r_s,a))*Ps
    Ks=w*(r_s*r_s+a*a)-m*a;Ds=(r_s-rp)*(r_s-rm);f0=4*(r_s-1)
    Ips=np.exp(-1j*w*star_radius(r_s,a))*((f0-1j*Ks)*Ps+Ds*pq[1,1])/(f0+1j*m*a)
    v=dict(a=a,w=w,m=m,r_s=r_s,T=T,Iratio=Is,Ipratio=Ips,B=B,D=D,lam=lam,
               w4W=reduced*np.exp(1j*phase(a,m)),P_in=Ps)
    if jet:
        e=np.exp(1j*(w*star_radius(match,a)-m*a*Xi(match,a)))
        ci=Delta**2*np.exp(1j*phase(a,m))/e
        v.update(match=match,I=ci*P,Ip=ci*(Pp+(4*(match-1)-1j*K)*P/Delta),
                 U=e*Q/w**4,Up=e*(Qp+1j*K*Q/Delta)/w**4)
    return v
def moment_to_wave(g,delta_d=1.,response=1.,shell=False):
    """delta_d is the stationary MONIC potential decay coefficient in M=1 units.
    shell=True uses a calibrated Wronskian jump at r_s. No incoming leg here.
    h is lim (r/M) delta(h+ - i h_cross) in the unit-normalized outgoing mode."""
    w=g['w'];x=response*g['T']*(g['Iratio'] if shell else 1.)
    Z=w**4*delta_d*x/(3*C22)
    return dict(Z=Z,h=-2*w*w*delta_d*x/(3*C22),news=2j*w**3*delta_d*x/(3*C22))
def scattering(g,delta_R=1.,G20=1.,response=1.,shell=False):
    """Pure electric m=+/-2. delta_R is the *difference* in R2.
    deltaS=4 delta Z_out/Y_in for the same incoming complex wave.
    A shell driven by the local incoming wave gets TWO Iratio factors."""
    w=g['w'];eta=G20**2*delta_R
    y=g['T']*(g['Iratio'] if shell else 1.)
    return -1j*(g['D']+12j*w)*w**5*y*y*eta*response/90
def real_delays(a,r_s,m=2):
    """Real retarded pulses carried by a Carter worldline on the shell.
    For a real delta_R and both angular signs the calibration is identical."""
    om=a/(r_s**2+a*a)
    if a==0:return (0.,1.)
    period=2*np.pi/abs(m*om)
    t0=(2*a*Xi(r_s,a)/om)%period
    return t0,t0+period
def delay_kernel(g,frac=.0):
    w=g['w'];u,v=real_delays(g['a'],g['r_s'],g['m'])
    if not 0<=frac<=1:raise ValueError('0<=frac<=1 required')
    return (1-frac)*np.exp(1j*w*u)+frac*np.exp(1j*w*v)
def derivative_kernel(g):
    w,a,m,r_s=g['w'],g['a'],g['m'],g['r_s'];om=a/(r_s*r_s+a*a)
    if a==0:return 1.
    ph=2*m*a*Xi(r_s,a)+2*np.angle(4*(r_s-1)+1j*m*a)
    return np.exp(1j*w*((ph/(m*om))%(2*np.pi/abs(m*om))))
def derivative_sheet(g,delta_R=1.,G20=1.):
    return scattering(g,delta_R,G20,response=derivative_kernel(g)*g['Ipratio']**2)
def signed_absorption(g):
    # 1-|S_K|^2, evaluated with no near-unity subtraction.
    a,w,m=g['a'],g['w'],g['m'];d,rp,rm,om,k=geom(a)
    p=w-m*om
    return 16/225*(2*rp)**5*p*(p*p+k*k)*(p*p+4*k*k)*w**5*abs(g['T'])**2
def linear_K(a,m=2):
    if abs(m)!=2:raise ValueError('m=+/-2 only')
    return -1j*(m/2)*16*a*(1+3*a*a)/15
def radial_L(g):
    a,w,m=g['a'],g['w'],g['m']
    d,rp,rm,om,k=geom(a)
    p=w-m*om
    return 32j*(2*rp)**5*p*(p*p+k*k)*(p*p+4*k*k)/g['B']
def screen_phase(a,p):
    k=geom(a)[4]
    return ((p+1j*k)/(p-1j*k))*((p+2j*k)/(p-2j*k))
def throat_pulse(a,delta_R=1.,m=2,Dmin=150.):
    """Positive real calibrated cubic shear pulse. Its strength multiplies G20^2.
    Opposite m should be given the conjugate of delta_R. No linear return."""
    om=geom(a)[3]
    if abs(om)<1e-12:raise ValueError('nonzero spin required for the static throat channel')
    p0=-m*om
    r0=-np.exp(2j*phase(a,m))*delta_R/(2*linear_K(a,m))
    amp=r0/screen_phase(a,p0)
    delay=Dmin+(np.angle(amp*np.exp(-1j*p0*Dmin))/p0)%(2*np.pi/abs(p0))
    assert abs(abs(amp)*np.exp(1j*p0*delay)*screen_phase(a,p0)-r0)<1e-10*max(1,abs(r0))
    return abs(amp),delay
def cubic_throat(g,delta_R=1.,G20=1.,Dmin=150.,frac=0.):
    a,w,m=g['a'],g['w'],g['m'];om=geom(a)[3]
    if not 0<=frac<=1:raise ValueError('0<=frac<=1')
    p=w-m*om
    amp,delay=throat_pulse(a,delta_R,m,Dmin)
    period=2*np.pi/abs(m*om)
    gamma=(g['D']+12j*w)/g['B']
    f=amp*((1-frac)*np.exp(1j*p*delay)+frac*np.exp(1j*p*(delay+period)))
    dr=G20**2*np.conj(gamma)*screen_phase(a,p)*f
    # The source is proportional to the applied probe and to two pump factors.
    ds=-signed_absorption(g)*gamma*g['w4W'].conjugate()/g['w4W']*dr
    if w!=0:
        independent=1j*(g['D']+12j*w)*radial_L(g)*dr*w**5/(8*g['w4W']**2)
        assert abs(ds-independent)<1.e-11*max(1.,abs(ds))
    return dict(r=dr,dS=ds,amp=amp,delay=delay,period=period)

