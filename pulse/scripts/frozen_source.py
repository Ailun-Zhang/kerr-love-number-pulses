"""Frozen 33 projection from Kerr lower-order forcing and zero-moment exterior jets.

No stationary cubic response, expected moment, or waveform is an input.
Use mass units, x=r-1, regular ingoing scalar and m=+3,
Y_33 degree-three spherical *source* coefficient. Angular phases and
time clock are stationary ingoing on all of the support.
"""
from pathlib import Path
import os,sys,json,hashlib
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
sys.dont_write_bytecode=True
from functools import lru_cache
from flint import acb,arb,acb_poly,ctx,fmpq
import numpy as np
CODE=Path(__file__).resolve().parent
ROOT=CODE.parent/'build'/'data'
ROOT.mkdir(parents=True,exist_ok=True)
SOURCE=CODE.parent/'inputs'
TAGS=('HPZ','PPN')
ctx.threads=1
ctx.prec=384

def digest(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()

def cmplx(c):
    return complex(float(c.real),float(c.imag))

def precstr(z,d=38):
    return [z.real.mid().str(d,radius=False),z.imag.mid().str(d,radius=False)]

@lru_cache(None)
def payload(tag,kind):
    assert tag in TAGS and kind in ('force','actuator')
    p=SOURCE/f'{tag}_{kind}.json'
    return json.loads(p.read_bytes()),digest(p)

def inputs():
    return {f'{t}_{k}.json':payload(t,k)[1] for t in TAGS for k in ('force','actuator')}

def ag(j):
    # Integral of (1-y^2)(1+y)^2 y^j on [-1,1].
    return fmpq(8,(j+1)*(j+5) if j%2==0 else (j+2)*(j+4))

def sourcepoly(tag,a,N):
    # S(r)=r^5 sum_n c_n r^-n. Exact rational angular moments after
    # expanding (1+a^2 y^2/r^2)^(-power). PPN requires division by 2!.
    ob,_=payload(tag,'force')
    norm=fmpq(21,64*(3 if tag=='HPZ' else 6))
    u=acb(0,a)
    powers=[u**k for k in range(42)]
    data={}
    for n,y,j,f in ob['terms']:
        data[n,y]=data.get((n,y),acb(0))+norm*fmpq(f)*powers[j]
    den=[acb(1)]
    for j in range(1,N//2+1):
        den.append(den[-1]*(-a*a)*(ob['power']+j-1)/j)
    tab=[ag(j) for j in range(N+49)]
    ret=[acb(0) for j in range(N+1)]
    for (n,y),v in data.items():
        for j in range((N-n)//2+1):
            ret[n+2*j]+=v*den[j]*tab[y+2*j]
    return ret

def trial(tag,a):
    ob,_=payload(tag,'actuator')
    assert ob['moment']==[]
    C=[[acb(0) for j in range(12)] for k in (0,1)]
    for n,j,k,q in ob['trial']:
        C[k][n]+=fmpq(q)*acb(0,a)**j
    return C

def residual(S,T,a):
    # Remove L T analytically **before** evaluating near 1/r=0.
    # Each r^p term gives A r^p+B r^(p-1)+C r^(p-2).
    # A log r term is the p derivative. R(r)=r^(-7) [P(1/r)+Q(1/r) log r].
    u=acb(0,a)
    ret=[S[:],[acb(0) for z in S]]
    for n in range(12):
        p=5-n
        act=[p*(p+5)-6,-2*p*(p+2-3*u),a*a*p*(p-1)]
        diff=[2*p+5,-4*p-4+6*u,a*a*(2*p-1)]
        for k in range(3):
            ret[0][n+k]-=act[k]*T[0][n]+diff[k]*T[1][n]
            ret[1][n+k]-=act[k]*T[1][n]
    for row in ret:
        for n,z in enumerate(row[:12]):
            assert z.contains(0) and abs(z)<arb('1e-36'),(n,z)
    return [acb_poly(row[12:]) for row in ret]

def trial_pt(T,r):
    v=acb(0);dv=acb(0)
    for n in range(12):
        p=5-n; C=T[0][n]+T[1][n]*r.log()
        v+=r**p*C
        dv+=r**(p-1)*(p*C+T[1][n])
    return v,dv

@lru_cache(None)
def gl(n,precision):
    assert precision==ctx.prec
    return [((1+x)/2,w/2) for x,w in
            [arb.legendre_p_root(n,k,True) for k in range(n)]]

class Case:
    def __init__(self,a,qa=False,variant=0,window=None,basis="linear",shell=None,kappa=".55"):
        self.a=a; self.u=acb(0,a); self.d=(1-a*a).sqrt(); self.rp=1+self.d
        self.qa=qa; self.variant=variant
        self.r0=arb('2.12')
        self.r1,self.r2=(arb('2.16'),arb('2.62')) if variant==0 else (arb('2.27'),arb('2.86'))
        if window is not None:
            self.r0,self.r1,self.r2=(arb(str(v)) for v in window)
        assert 2<self.r0<self.r1<self.r2<=3
        self.basis=basis
        self.ha,self.hb=(self.r1,self.r2) if shell is None else (arb(str(q))for q in shell)
        self.match=max(self.hb,self.r2)
        assert self.ha>self.r0 and self.hb>self.ha and self.match<=3
        self.kappa=arb(kappa)
        self.N=280 if qa else 208
        self.ns=360 if qa else 228
        self.nt=128 if qa else 84
        self.nd=510 if qa else 340
        self.nh=180 if qa else 112
        self.horder=480 if qa else 288
        self.S=[sourcepoly(t,a,self.N) for t in TAGS]
        self.T=[trial(t,a) for t in TAGS]
        self.R=[residual(S,T,a) for S,T in zip(self.S,self.T)]
        self.Sp=[acb_poly(row)for row in self.S]
        self.decaypoly=self.primitive()
        self.meanA=self.angular_mean()
        self.g0=self.green(self.r0)
        self.select=self.cauchy()
        self.basis_tag='Z1,Z2 exterior Cauchy data (1,0),(0,1) at r0'
        self.exterior()
    def primitive(self):
        # Purely exterior fundamental pair. Build the primitive of the
        # reduction-of-order integrand by its logarithmic derivative in t=1/(r-1).
        # g(t)=(1-d^2 t^2)^(-3) exp(-6ia I)/(1+ia t)^2.
        h2=self.d**2; u=self.u
        p=[1,u,-h2,-u*h2]
        q=[4*u,6*h2+6*u*u,8*u*h2]
        c=[acb(1)]
        for k in range(self.nd):
            c.append(sum((q[i]-(k-i)*p[i+1])*c[k-i]for i in range(min(2,k)+1))/(k+1))
        return acb_poly([7*c[j]/(7+j)for j in range(self.nd+1)])
    def decay_ratio(self,r):
        t=1/(r-1)
        return t**7*self.decaypoly(t)
    def geom(self,r):
        x=r-1
        delta=(r-self.rp)*(x+self.d)
        I=((r-self.rp)/(x+self.d)).log()/(2*self.d)
        return delta,I,delta**2*(6*self.u*I).exp()
    def green(self,r):
        delta,I,mu=self.geom(r); U=r-1+self.u
        R=self.decay_ratio(r)
        return U, U*R, acb(1), R-7/(delta*mu*U)
    def cauchy(self):
        A,B,C,D=self.g0
        det=A*D-B*C
        return ((D/det,-C/det),(-B/det,A/det))
    def z(self,r):
        U=r-1+self.u
        D=U*self.decay_ratio(r)
        return [h*U+k*D for h,k in self.select]
    def source(self,r):
        return [r**5*f(1/r) for f in self.Sp]
    def angular_mean(self):
        # A=<1/(r+i a y)> in the unperturbed spin -2 (ell,m)=(3,3) harmonic.
        # This shape has density 21/64*(1-y^2)(1+y)^4.
        v=[[],[],[]]
        for j in range(150):
            f=lambda k:fmpq(k[0],k[1])
            s=(fmpq(2,j+1)+fmpq(10,j+3)-fmpq(10,j+5)-fmpq(2,j+7)) if j%2==0 else (fmpq(8,j+2)-fmpq(8,j+6))
            z=fmpq(21,64)*s*(-self.u)**j
            v[0].append(z);v[1].append(-(j+1)*z);v[2].append((j+1)*(j+2)*z)
        return [acb_poly(p)for p in v]
    def angular_pt(self,r):
        return [P(1/r)/r**(j+1) for j,P in enumerate(self.meanA)]
    def hertz(self,r,Y,dY,th,mean):
        # Wtilde = W/[ell(ell+1)(ell-1)(ell+2)], Wtilde''''=Y.
        p=3*self.u;x=r-1;delta=x*x-self.d**2;g=6*x+2*p
        L=12
        w3=(delta*dY+(4*x+2*p)*Y)/(L-2)
        w2=(delta*Y+2*(x+p)*w3)/L
        w1=(delta*w3+2*p*w2)/L
        A,Ap,App=mean
        B=w3-A*w2;Bp=Y-Ap*w2-A*w3;Bpp=dY-App*w2-2*Ap*w3-A*Y
        C=w2-2*A*w1;Cp=w3-2*Ap*w1-2*A*w2;Cpp=Y-2*App*w1-4*Ap*w2-2*A*w3
        # C33(theta h_Y)=theta Y+2 theta' B+theta'' C.
        # Apply L and use L Y=0 analytically, without differencing grids.
        return (th[0]*(2*delta*dY+g*Y+2*(delta*Bpp+g*Bp-6*B))+
                th[1]*(delta*Y+4*delta*Bp+2*g*B+delta*Cpp+g*Cp-6*C)+
                th[2]*(2*delta*B+2*delta*Cp+g*C)+th[3]*delta*C)
    def shapes(self,s,r,bump,mass):
        if self.basis=='linear':return [bump,bump*(2*s-1)]
        if self.basis in ('flat','weighted'):
            mu=self.geom(r)[2]
            scale=1 if self.basis=='flat' else abs(mu)**2*((r-1)**2+self.a**2)
            return [bump*(mu*z).conjugate()/scale for z in self.z(r)]
        assert self.basis=='hertz'
        # theta'(r)=normalized positive bump. Higher derivatives analytic.
        k=self.kappa; h=self.hb-self.ha
        g1=k*(s**-2-(1-s)**-2)
        g2=-2*k*(s**-3+(1-s)**-3)
        g3=6*k*(s**-4-(1-s)**-4)
        deriv=[bump/(mass*h)*z for z in
               (1,g1/h,(g1*g1+g2)/h**2,(g1**3+3*g1*g2+g3)/h**3)]
        ang=self.angular_pt(r)
        U,D,P,Q=self.green(r)
        return [self.hertz(r,a*U+b*D,a*P+b*Q,deriv,ang)for a,b in self.select]
    def exterior(self):
        # Everything in this method is evaluated at r >= r0.
        # No horizon integrals, output moment, or target coefficient.
        delta,I,mu=self.geom(self.r0)
        T=[trial_pt(t,self.r0)for t in self.T]
        b=[[delta*mu*pair[1]for pair in T],[-delta*mu*pair[0]for pair in T]]
        # Add one independent exterior unit-decay reference as an extra column.
        for i in range(2):b[i].append(7*self.select[i][0])
        self.base=[]
        M=[[acb(),acb()],[acb(),acb()]]
        for mode,order in ((0,40),(1,self.ns)):
            lo,hi=(self.r0,self.r1) if not mode else (self.r1,self.r2)
            for s,w in gl(order,ctx.prec):
                r=lo+(hi-lo)*s; w=w*(hi-lo)
                c=1/(1+(1/(1-s)-1/s).exp()) if mode else arb(1)
                mu_s=self.geom(r)[2];Z=self.z(r)
                raw=[c*q for q in self.source(r)]+[acb(0)]
                for i in range(2):
                    weight=w*mu_s*Z[i]
                    for j in range(2): b[i][j]+=weight*raw[j]
                self.base.append((r,w,raw,[arb(0),arb(0)]))
        order=self.horder if self.basis=='hertz' else self.ns
        bump=lambda t:(self.kappa*(4-1/(t*(1-t)))).exp()
        mass=sum(w*bump(s) for s,w in gl(order,ctx.prec))
        for s,w in gl(order,ctx.prec):
            r=self.ha+(self.hb-self.ha)*s;w=w*(self.hb-self.ha)
            basis=self.shapes(s,r,bump(s),mass)
            mu_s=self.geom(r)[2];Z=self.z(r)
            for i in range(2):
                for j in range(2):M[i][j]-=w*mu_s*Z[i]*basis[j]
            self.base.append((r,w,[acb(0)]*3,basis))
        self.shell_integrals=M
        if self.basis=='hertz':
            # The analytic transfer for the compact tensor commutator follows from
            # -W_Z[Y] independently of the pointwise shell projection.
            M=[[acb(0),-delta*mu],[delta*mu,acb(0)]]
        self.matrix_error=max(float(abs(M[i][j]-self.shell_integrals[i][j]).upper())
                              for i in range(2)for j in range(2))
        for s,w in gl(self.nt,ctx.prec):
            # t=1/r=s^12/r0 controls the logarithms at infinity.
            t=s**12/self.r0;r=1/t
            delta,I,muv=self.geom(r)
            weight=w*12*s**11/self.r0*t**5*muv
            # t^7*(dr/dt)=-t^5, reverse the integration endpoints.
            Z=self.z(r)
            for i in range(2):
                for j,(P,Q) in enumerate(self.R):
                    b[i][j]-=weight*Z[i]*(P(t)-Q(t)*t.log())
        det=M[0][0]*M[1][1]-M[1][0]*M[0][1]
        assert not det.contains(0)
        self.M=M; self.b=b
        self.coef=[[(M[1][1]*b[0][j]-M[0][1]*b[1][j])/det,
                   (M[0][0]*b[1][j]-M[1][0]*b[0][j])/det]for j in range(3)]
        self.pairs=[]
        self.contrib=np.zeros((3,2),complex)
        self.gain=np.zeros((3,2))
        self.sensC=[];self.sensD=[];self.sensMode=[]
        self.peak=np.zeros(3)
        for r,w,raw,basis in self.base:
            total=[raw[j]+sum(c*f for c,f in zip(self.coef[j],basis)) for j in range(3)]
            self.pairs.append((r,w,raw,total))
            inf=-w*self.geom(r)[2]*(r-1+self.u)/7
            v=cmplx(inf)
            fields=np.array([[cmplx(c*f)for c,f in zip(row,basis)]for row in self.coef])
            self.contrib+=fields*v
            self.gain+=abs(fields*v)
            hp,pp,unit=fields.sum(axis=1)
            self.sensMode.append((float(r),float(w),hp,pp,v))
            self.sensC.append((float(r),float(w),-2*hp+pp,v))
            self.sensD.append((float(r),float(w),-2*hp-pp,v))
            self.peak=np.maximum(self.peak,abs(fields.sum(axis=1)))
        self.match_residuals=[]
        for i in range(2):
            for j in range(3):
                z=sum(M[i][k]*self.coef[j][k]for k in range(2))-b[i][j]
                assert z.contains(0) and abs(z)<arb('1e-30'),(i,j,z)
                self.match_residuals.append(float(abs(z).upper()))
    def freeze(self):
        # Store the blind control in high precision before accessing interior drive.
        convert=lambda mat:[[precstr(z)for z in row]for row in mat]
        return dict(chi=self.a.mid().str(42,radius=False),variant=self.variant,shape=self.basis,
                    r0=float(self.r0),r1=float(self.r1),r2=float(self.r2),ha=float(self.ha),hb=float(self.hb),kappa=float(self.kappa),
                    controls=convert(self.coef),M=convert(self.M),b=convert(self.b),
                    residual=max(self.match_residuals),basis=self.basis_tag)
    def response(self):
        # Integrate the complete compact force from the horizon after freezing.
        row=[]
        for v,w in gl(self.nh,ctx.prec):
            h=(self.r0-self.rp)*v**8
            r=self.rp+h
            raw=self.source(r)+[acb(0)]
            row.append((r,w*8*h/v,raw,raw))
        row+=self.pairs
        raw=[acb(0)for _ in range(2)]
        corr=[acb(0)for _ in range(3)]
        hz=[];rs=[];coeff=[];items=[]
        for r,w,src,cal in row:
            delta,I,mu=self.geom(r); U=r-1+self.u
            for j in range(2):raw[j]-=w*mu*U*src[j]/7
            for j in range(3):corr[j]-=w*mu*U*cal[j]/7
            hz.append(float(r-self.rp))
            rs.append(float(r-1+delta.log()+2*I))
            coeff.append([cmplx(w*mu*z)for z in cal])
            items.append([float(r),float(w)]+[cmplx(z)for z in src+cal])
        self.raw=raw;self.dcal=corr
        self.y=np.array(hz);self.rs=np.array(rs)
        self.weights=np.array(coeff)
        self.grid=np.array(items)
        self.dc=np.array([cmplx(z)for z in corr])
        self.direct=-((self.y+float(self.d)+1j*float(self.a))@self.weights)/7
        assert abs(self.dcal[2]-1)<arb('1e-11'),self.dcal[2]
        return self

if __name__=='__main__':
    import time
    for hi in [False,True]:
        t=time.perf_counter()
        a=(arb(56)/179).sqrt()
        c=Case(a,hi);c.freeze();c.response()
        print('qa',hi,'runtime',time.perf_counter()-t,'raw',list(map(cmplx,c.raw)))
        print('calibrated',c.dcal,'C',(-2*c.dcal[0]+c.dcal[1]).real,'D',(-2*c.dcal[0]-c.dcal[1]).real)
        print('float discrepancy',c.direct-c.dc)
        print('controls',np.array([[cmplx(x)for x in row]for row in c.coef]))

