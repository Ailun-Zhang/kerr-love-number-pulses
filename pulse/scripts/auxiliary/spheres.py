"""Static comparator, regular inner companion, Wronskians, finite-radius inverses."""
from solver import *
import csv,json,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]/'build'/'data'
C3=np.sqrt(21/(128*np.pi))
RADS=np.array([2.2,4.,6.,12.])
def table(name,rows):
    with (ROOT/(name+'.csv')).open('w',encoding='utf8',newline='')as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader()
        for row in rows:
            assert list(row)==list(rows[0])
            w.writerow({k:format(v,'.16g') if isinstance(v,(float,np.floating))else v for k,v in row.items()})
def save(name,obj):
    def conv(z):
        if isinstance(z,np.ndarray):return z.tolist()
        if isinstance(z,complex):return [z.real,z.imag]
        if isinstance(z,np.generic):return z.item()
        raise ValueError(type(z))
    (ROOT/(name+'.json')).write_text(json.dumps(obj,default=conv,allow_nan=False,indent=2)+'\n',encoding='utf8')
def static(a,r,m=3,order=100):
    x,D,I,rs=geometry(a,np.asarray(r))
    mu=m*a;d=np.sqrt(1-a*a)
    far=1j*mu/3
    # Reciprocal radius transform. No wave propagation or DC transfer used here.
    t,b=roots_legendre(order);t=(1+t)/2;b=b/2
    h=x[...,None]
    sq=h*h-d*d*t*t
    z=x+far
    F=7*z*np.sum(b*h*t**6*np.exp(2j*mu*np.arctanh(d*t/h)/d)/(sq**3*(h+t*far)**2),axis=-1)
    dF=F/z-7*np.exp(-2j*mu*I)/(D**3*z)
    return F,dF
def horizon(T,rtol=1.e-12):
    """Independent inward-regular branch at the same s. Orientation chosen 
    so the zero-frequency F_in is the unit growing solution x+i mu/3."""
    a,s,m=T.a,T.s,T.m
    lam=T.la[0]
    mu=m*a;d=np.sqrt(1.-a*a);rp=1+d
    # Seed from horizon-regular Taylor solution of the independently factored equation.
    z=.006*d
    b=[d+1j*mu/3]
    for n in range(1,18):
        j=n-1
        t=z*(j*(j-1)+(6+4*s*rp)*j+4+10*s*rp-lam)*b[-1]
        if n>1:t+=z*z*(2*s*(n-2)+10*s)*b[-2]
        b.append(-t/(n*((n+2)*2*d+4*s*rp+2j*mu)))
    ini=np.array([sum(b),sum(k*f/z for k,f in enumerate(b))])
    def rhs(x,y):
        r=x+rp
        return np.array([y[1],-((6*(r-1)+2*s*(r*r+a*a)+2j*mu)*y[1]+(4+10*s*r-lam)*y[0])/(x*(x+2*d))])
    sol=solve_ivp(rhs,(z,max(T.r)-rp),ini,dense_output=True,rtol=rtol,atol=rtol*.001,method='DOP853')
    assert sol.success
    u,du=sol.sol(T.r-rp)
    x,de,ii,rs=geometry(a,T.r)
    return np.exp(s*rs)*u,np.exp(s*rs)*(du+s*(T.r*T.r+a*a)/de*u)
def measure_W(T):
    x,de,ii,rs=geometry(T.a,T.r)
    mu=T.a*T.m;z=x+1j*mu/3
    v=-de**3*np.exp(2j*mu*ii)/7
    U,DU=horizon(T)
    bare=v*(z*T.dup[0]-T.up[0])
    dyn=v*(U*T.dup[0]-DU*T.up[0])
    return bare,dyn,U,DU
def leading():
    rows=[];fine=[];qa=[]
    for a in (0.,np.sqrt(56/179),.8,-.8,.998):
        d,dd=static(a,RADS)
        d2,dd2=static(a,RADS,order=190)
        sa=max(abs(d/d2-1))
        for s in (1.e-2,3.e-3,1.e-3,1.e-4,1.e-5,1.e-6,1.e-7,1.e-8,1.e-9,1.e-10):
            T=Transfer(a,s,RADS)
            bare,W,U,DU=measure_W(T)
            err=max(abs(W/W[1]-1))
            assert err<2e-9
            ratio=T.up[0]/d
            for i,r in enumerate(RADS):
                rows.append(dict(a=a,s=s,R=r,F_D_re=ratio[i].real,F_D_im=ratio[i].imag,
                    F_relative=abs(ratio[i]/22.5-1),jet_relative=abs(T.dup[0,i]/dd[i]/22.5-1),
                    Wstat_re=bare[i].real,Wstat_im=bare[i].imag,Wdyn_re=W[i].real,Wdyn_im=W[i].imag,
                    W_relative=abs(W[i]/22.5-1),W_spread=err,static_change=sa,
                    remove_tail=abs(ratio[i]/22.5/(2*s)**(2*s)-1),
                    empirical_log=(ratio[i].real/22.5-1)/s-2*np.log(2*s),
                    last_term=T.info['tail'],nsteps=T.info['nsteps']))
            if a==.8:
                for i,r in enumerate(RADS):
                    fine.append(dict(s=s,R=r,Dreal=d[i].real,Dimag=d[i].imag,
                        s5Freal=T.up[0,i].real,s5Fimag=T.up[0,i].imag,real=ratio[i].real,imag=ratio[i].imag))
            if a in (.8,.998)and s in (.01,1e-6,1e-10):
                alt=Transfer(a,s,RADS,N=30,L=12,far=66,terms=28,rtol=1.e-13)
                alt2=Transfer(a,s,RADS,N=16,L=7,far=26,terms=16,rtol=3.e-12)
                W2=measure_W(alt)[1]
                qa.append(dict(a=a,s=s,error_F=max(abs(alt.up[0]/T.up[0]-1)),
                    error_deriv=max(abs(alt.dup[0]/T.dup[0]-1)),error_W=max(abs(W2/W-1)),
                    start26=max(abs(alt2.up[0]/T.up[0]-1)),angular=abs(alt.la[0]-T.la[0])))
            if s==1.e-10:
                print('spin',a,'s=1e-10 error',max(abs(ratio/22.5-1)),'W',err,flush=True)
    table('radial',rows);table('sample08',fine);table('convergence',qa)
if __name__=='__main__':leading()
