"""Neutral Kerr, W sign convention and mass-octupole calibration of Paper I.
Raw extreme omits S^(m/2−1), S=1−y², for all m=1,2,3,4.
All variables and rational kernels in the parent's exact ring.
"""
import os,sys,json
from pathlib import Path
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'pairs'))
from above import *
import operators as op
def rawL(v,e,sign,m):
    # S^(-q) L S^q with q=m/2−1
    pot=(4-m)+((m-2)**2*c*c-(m-2*sign*c)*(m-2*sign*c))/s
    return (ds*v.dr(e).dr(e-1)+(6*(1-z)+2*m*a)*v.dr(e)+s*v.dy().dy()-2*(m-1)*c*v.dy()+pot*v).norm()
op.L=rawL;op.multS=lambda val,n:val
op.local=out
def h31(ell,m,eps):
    assert ell>=m>=1
    n=ell-m;h=Y**n;v=R(1)
    for j in range(n-2,-1,-2):
        v=-v*R((j+1)*(j+2),(n-j)*(n+j+2*m+1))
        h+=v*Y**j
    hh=Rat(h)
    ang=(s*hh.dy()+(eps*m-m*c)*hh).norm()
    lam=ell*(ell+1)
    G=2*(c+eps*m)*ang-lam*s*hh
    # W, divided by r^e (ingoing Hertz)
    e=ell+2;h=one;t=zero;q=one
    for n in range(1,e+1):
        k=e-n
        step=(u*u*(k+2)*(k+1)*t-2*(k+1)*(1-k+u*m)*h)/((k-ell-2)*(k+ell-1))
        q+=Rat(Z**n)*step
        h,t=step,h
    d1=q.dr(e);d2=d1.dr(e-1)
    assert not ds*d2+(2*(1+u*m)*z-2)*d1-(ell+2)*(ell-1)*q
    norm=lam*(lam-2)
    k=eps*a;iz=(1+k*c)*si;iw=(1-k*c)*si
    nn=q*(norm*hh-2*k*(lam-2)*ang*iz)
    nb=(lam-2)*ang*(d1-q*(iz+iw))-k*G*d1*(iz-iw)
    bt=(d2-2*d1*iz)*G
    v=[one,zero,zero,a*s];w0=[-k,zero,sg/s,eps*(1-a*a)]
    return tensor.sym(lambda i,j:(-iw*iw*(nn*v[i]*v[j]+nb*(v[i]*w0[j]+w0[i]*v[j])+bt*w0[i]*w0[j])/norm).norm())
def inputs():
    p=pair0()
    h=rm(p['h1'],2);x=rm(p['h3'],3)
    m=tensor.addm(h31(3,1,1),h31(3,1,-1))
    b=tensor.addm(h31(2,1,1),tensor.negm(h31(2,1,-1)))
    t=tensor.addm(m,tensor.mulm(b,Rat(R(16,15)*Z*U)))
    rev=reverse(t)
    n=tensor.sym(lambda i,j:multS(rev[i][j],-1))
    return dict(H=(h,2,0),P=(x,2,2),Z=(t,3,1),N=(n,3,-1))
def check():
    initialize()
    tab=inputs()
    for name,(h,d,m)in tab.items():
        res=tensor.calc({0:tensor.bg},0,0,0)
        q={0:tensor.bg}
        tensor.extend(q,1,h,[zero]*4,d,m)
        assert not any(any(v)for v in tensor.calc(q,1,d,m)[0]),name
        for sign in [1,-1]:
            f=op.Flinear(h,d,sign,m)[0]
            assert not rawL(f,d-2,sign,m)
        print(name,d,m,'extreme',str(f)[:150])
        (out/f'{name}.json').write_text(json.dumps(data(h),separators=(',',':')))
if __name__=='__main__':
    check()
    for m in [1,3]:op.exact(m)