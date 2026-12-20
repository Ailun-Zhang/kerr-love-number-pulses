"""Exact radial Green identity for the differentiated Hertz shell.
No extra assumptions about the known lower-order source. Compare
direct and weak quadrature of the additional control at finite frequencies.
"""
from richardson import *

def profile(c):
    assert c.basis=='hertz'
    lo,hi=c.ha,c.hb;tarr=gl(c.horder,ctx.prec)
    width=hi-lo
    bump=lambda t:(c.kappa*(4-1/(t*(1-t)))).exp()
    mass=sum(w*bump(v)for v,w in tarr)
    def project(r,v):
        a,b,ap,bp=c.green(r)
        Y=[x*a+y*b for x,y in c.select];Yp=[x*ap+y*bp for x,y in c.select]
        Y=[sum(a*b for a,b in zip(row,Y))for row in c.coef]
        Yp=[sum(a*b for a,b in zip(row,Yp))for row in c.coef]
        return [(-2*Y[0]+s*Y[1],-2*Yp[0]+s*Yp[1])for s in (1,-1)]+[(Y[2],Yp[2])]
    top=project(hi,arb(1))
    out=[]
    for ix,(v,w)in enumerate(tarr):
        r=lo+width*v;de,I,mu=c.geom(r);x=r-1;p=3*c.u
        theta=v*sum(w0*bump(v*v0)for v0,w0 in gl(156,ctx.prec))/mass
        dtheta=bump(v)/(mass*width)
        ddtheta=dtheta*c.kappa*(v**-2-(1-v)**-2)/width
        A=c.angular_pt(r)[0]
        P=[]
        for Y,dY in project(r,v):
            w3=(de*dY+(4*x+2*p)*Y)/10
            w2=(de*Y+2*(x+p)*w3)/12
            w1=(de*w3+2*p*w2)/12
            P.append(theta*Y+2*dtheta*(w3-A*w2)+ddtheta*(w2-2*A*w1))
        g=c.pairs[-len(tarr)+ix];assert (g[0]-r).contains(0)
        F0=g[3]
        F=[-2*F0[0]+s*F0[1]for s in (1,-1)]+[F0[2]]
        out.append((r,w*width,mu,F,P))
    return top,out
def weak(c,pre,L):
    top,rows=pre
    s=acb(0)if not L else acb(0,-arb(1)/L)
    d=c.d;rp=c.rp;p=3*c.u
    lam=arb(10)if not L else eig(c.a.mid().str(66,radius=False),L,16)
    co=[d+c.u]
    for n in range(1,246):
        k=n-1
        val=(k*(k+5+4*s*rp)+4-lam+10*s*rp)*co[-1]
        if n>=2:val+=2*s*(n+3)*co[-2]
        co.append(-val/(2*n*(d*(n+2)+p+2*rp*s)))
    U=acb_poly(co);Up=U.derivative()
    def evalZ(r):
        x=r-1;de,I,mu=c.geom(r)
        T=r*r+c.a**2
        A=U(r-rp);Ap=Up(r-rp)
        ph=(2*s*(x+de.log()+2*I)).exp()
        return (ph*A,ph*(Ap+2*s*T*A/de),
          ph*(2*s*T*Ap+(lam-10-6*s*r+4*s*T/de*(2*x+p+s*T))*A))
    Zh,Zph,_=evalZ(c.hb)
    de,_,mu=c.geom(c.hb)
    boundary=[de*mu*(Zh*dY-Zph*Y)for Y,dY in top]
    direct=[acb(0) for _ in range(3)]
    volume=direct[:];ad=[arb(0)for z in top];av=ad[:]
    for r,w,mu,F,P in rows:
        Z,_,LZ=evalZ(r)
        for i in range(3):
            a=w*mu*Z*F[i];b=w*mu*LZ*P[i]
            direct[i]+=a;volume[i]+=b;ad[i]+=abs(a);av[i]+=abs(b)
    result=[]
    for i,tag in enumerate(('C','D','ref')):
        W=boundary[i]+volume[i]
        err=float(abs(direct[i]-W).upper())
        assert err<1e-21,err
        result.append(dict(L=L,channel=tag,abs_integral_direct=float(ad[i]/7),
          abs_integral_weak=float((av[i]+abs(boundary[i]))/7),
          gain=float(ad[i]/(av[i]+abs(boundary[i]))),volume_abs=float(abs(volume[i])/7),
          shell_readout_re=float(-W.real/7),shell_readout_im=float(-W.imag/7),absolute_J_difference=err))
    return result
def run():
    c=setup(0);assert c.freeze()==frozen()[1][case_key(0,'broad')]
    pre=profile(c)
    rep=[]
    for L in [0,128,-128,512,-512,4096,-4096,65536,-65536]:
        items=weak(c,pre,L)
        rep+=items
        print(items[0],flush=True)
    export(ROOT/'weak_form.csv',rep)
if __name__=='__main__':run()
