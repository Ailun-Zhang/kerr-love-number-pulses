"""Signed real, Laplace and oblique tests of the complex branch and cusp.
No low-frequency matching formulas as ODE input. Use outgoing-factor Q,
opposite to the analytic proof. All arithmetic is mpmath with M=1.
The large-radius initialization is asymptotic, not interval certified.
"""
import os,sys
for n in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[n]='1'
sys.dont_write_bytecode=True
from pathlib import Path
import mpmath as mp
from math import factorial
import json
here=Path(__file__).resolve().parent
def spectral(l,m,a,o,n):
    c=1j*a*o # a omega, with omega=i Omega
    X=mp.matrix(n)
    D=mp.matrix(n)
    for j in range(n):
        k=l+j
        D[j,j]=k*(k+1)-2
        X[j,j]=mp.mpf(2*m)/(k*(k+1))
        if j:
            X[j,j-1]=X[j-1,j]=mp.sqrt((k*k-m*m)*(k*k-4))/(k*mp.sqrt(4*k*k-1))
    L=D-4*c*X-c*c*(X*X)
    ev=mp.eig(L,left=False,right=False)
    return min(ev,key=lambda t:abs(t-D[0,0]))+c*c-2*m*c
def infinity(z,o,a,P,lam,terms):
    # Q_out = exp(Omega r_* + P I) R_up. q=Omega^3 Q_out.
    s=[mp.mpf(1)]
    for j in range(1,terms+1):
        k=4-j
        b=(k*(k-3)-lam)*s[j-1]
        if j>=2:b-=2*o*(k+1)*(k-1+a*a*o+P)*s[j-2]
        if j>=3:b+=a*a*o*o*(k+2)*(k+1)*s[j-3]
        s.append(-b/(2*j))
    v=[s[j]*z**(3-j) for j in range(len(s))]
    return mp.fsum(v),mp.fsum((3-j)*t for j,t in enumerate(v))
def advance(z,step,q,zqp,o,a,P,lam,order):
    # Local variable xi=(z'-z)/z. Taylor expand q through xi^order.
    A=1-2*o/z+(a*o/z)**2; A1=2-2*o/z
    B=-2-2*z+2*o*(1-a*a*o-P)/z
    B1=-2-4*z;B2=-2*z;C=6*z-lam;C1=6*z
    c=[q,zqp]
    for n in range(order-1):
        v=(n+1)*(n*A1+B)*c[n+1]+(n*(n-1+B1)+C)*c[n]
        if n:v+=((n-1)*B2+C1)*c[n-1]
        c.append(-v/(A*(n+1)*(n+2)))
    y=dy=0
    for u in c[::-1]:
        dy=y+step*dy
        y=u+step*y
    return y,(1+step)*dy
def data(l,m,a,r):
    # Exact static decay normalization from static reduction of order.
    P=1j*m*a
    d=mp.sqrt(1-a*a);x=r-1;delta=x*x-d*d
    def phi(x):return mp.log((x-d)/(x+d))/(2*d)
    def U(x):return 1 if l==2 else x+P/3
    D=(2*l+1)*U(x)*mp.quad(lambda s:mp.exp(-2*P*phi(s))/((s*s-d*d)**3*U(s)**2),[x,mp.inf])
    A=mp.mpf(factorial(2*l))/(factorial(l-2)*2**(l+2))
    rs=x+mp.log(delta)+2*phi(x)
    return A*D*delta**2*mp.exp(2*P*phi(x)),rs
def run_one(l,a,r,tau,k,hi=False):
    mp.mp.dps=66 if hi else 49
    a=mp.mpf(a);r=mp.mpf(r);m=l
    tau=mp.mpc(*tau)
    tau/=abs(tau)
    rho=mp.power(10,-k);o=tau*rho;P=1j*m*a
    norm,rs=data(l,m,a,r)
    lam=spectral(l,m,a,o,10 if hi else 7)
    x=mp.mpf(63 if hi else 47)
    q,dq=infinity(tau*x,o,a,P,lam,100 if hi else 72)
    while x>rho*r:
        u=max(x*mp.mpf(7)/8,rho*r)
        q,dq=advance(tau*x,u/x-1,q,dq,o,a,P,lam,66 if hi else 50)
        x=u
    ratio=q*o**(l-1)*mp.exp(-2*o*rs)/norm
    return ratio,(ratio-1)/o-2*mp.log(o)
def small(z):
    return [mp.nstr(z.real,30),mp.nstr(z.imag,30)]
def compute(subset=False):
    rows=[]
    for l,a,r in [(3,'0.8',4),(2,'-0.6',5),(3,'0.996',3)]:
        num={}
        for k in ([4] if subset else ([5,10] if r==3 else [4,7,10])):
            d={}
            for t in [(1,0),(0,1),(0,-1),(3,4)]:
                v,b=run_one(l,a,r,t,k)
                d[t]=v,b
                if subset or (k==10 and (t==(0,-1) or (r==4 and t==(1,0)))):
                    v2,b2=run_one(l,a,r,t,k,True)
                    err=abs(v-v2)
                    print('independent resolution',l,a,k,t,'abs delta',mp.nstr(err,6),flush=True)
                    assert err<mp.mpf('1e-21')
            c=(1/d[0,1][0]+1/d[0,-1][0]-2)*10**k/2
            spread=max(abs(b-d[1,0][1])for v,b in d.values())
            print('l,a,r,k', l,a,r,k,'cusp',mp.nstr(c,10),'slope spread',mp.nstr(spread,6),flush=True)
            assert abs(c-mp.pi)+spread < mp.mpf(150)*(1+k*k)/10**k
            item=dict(l=l,a=a,r=r,k=k,cusp=small(c),err_cusp=mp.nstr(abs(c-mp.pi),14),
                slope_spread=mp.nstr(spread,14),values={str(t):[small(v),small(b)] for t,(v,b) in d.items()})
            if num:
                j=max(num)
                lograte=((d[1,0][0]-1)*10**k-(num[j][1,0][0]-1)*10**j)/((j-k)*mp.log(10))
                item['raw_log_coefficient']=small(lograte)
                print('raw log coefficient',mp.nstr(lograte,12),flush=True)
            num[k]=d
            rows.append(item)
        if subset:break
    if not subset:(here/'radial.json').write_text(json.dumps(rows,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':compute('--quick' in sys.argv)

