"""Signed real-frequency Teukolsky propagation of a controlled finite-sphere Dirichlet trace.
The input is calibrated by the static radial integral alone. The outgoing branch is normalized
by unit curvature amplitude at null infinity. No expected waveform is used to normalize a result.
"""
import os,sys,hashlib,json,csv,time
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
sys.dont_write_bytecode=True
import numpy as np
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.interpolate import make_interp_spline
from scipy.special import expit
from functools import lru_cache
ROOT=Path(__file__).resolve().parents[2]/'build'/'data'
ROOT.mkdir(parents=True,exist_ok=True)
from solver import geometry,series,angular_matrices
from spheres import static
C3=np.sqrt(21/(128*np.pi))
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(name,data):
    def conv(z):
        if isinstance(z,np.ndarray):return z.tolist()
        if isinstance(z,complex):return [z.real,z.imag]
        if isinstance(z,np.generic):return z.item()
        raise ValueError(type(z))
    (ROOT/(name+'.json')).write_text(json.dumps(data,default=conv,indent=2,allow_nan=False)+'\n',encoding='utf8')
def table(name,rows):
    with (ROOT/(name+'.csv')).open('w',encoding='utf8',newline='')as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader()
        for row in rows:
            assert list(row)==list(rows[0])
            w.writerow({k:format(v,'.16g')if isinstance(v,(float,np.floating))else v for k,v in row.items()})
@lru_cache(64)
def boundary(a,R,m):
    x,D,I,rs=geometry(a,R)
    f=-3*static(a,R,m)[0]/(2*C3)
    # Negative-m input is minus the complex conjugate, including the radial phase.
    return f if m==3 else -f
def angles(a,m,w,N,K):
    L,C,y=angular_matrices(m,N)
    z=(a*w)[:,None,None]
    lam,V=np.linalg.eigh(np.diag(L*(L+1)-2)-4*z*C-z*z*(C@C))
    lam=lam+(a*w[:,None])**2-2*m*a*w[:,None]
    return lam[:,:K],V[:,:,:K],y
def radial(a,m,w,lam,R=4.,angle=.44,far=55.,M=24,tol=3e-11):
    # s=-i omega; preserve the complex frequency sign. Rotate r on a ray where 
    # exp(i omega r_*) decays and march on a log-r contour to real R.
    s=-1j*w[:,None];mu=m*a;N,K=lam.shape;n=np.arange(5,5+K)[None,:]
    assert np.all(w!=0) and max(abs(w))*R<far/2
    start=np.log(far/abs(w))[:,None]+1j*angle*np.sign(w[:,None])
    span=np.log(R)-start
    coef=np.stack([series(a,t[0],mu,la,M)for t,la in zip(s,lam)],axis=0)
    W=s*np.exp(start)
    j=np.arange(M+1)[None,:,None]
    terms=coef*W[:,None,:]**(-j)
    y=np.sum(terms,axis=1);ydot=-np.sum(j*terms,axis=1)
    f=(W/(1+W))**n;al=n/(1+W)
    initial=np.stack([y*f,f*(ydot+al*y)]).ravel()
    def ode(t,state):
        r=np.exp(start+span*t);w=s*r;u=1/r;h=(a*u)**2
        D=1-2*u+h
        E=3-8*u+5*h-2*w*(1+h)
        V=-lam-6*u+6*h-6*a*a*s*u+((mu*u)**2-2j*mu*(2*u*(1-u)+s*(1+h)))/D
        al=n/(1+w);dal=-n*w/(1+w)**2
        v,dv=state.reshape(2,N,K)
        ddv=-((E-2*D*al)*dv+(D*(al*al-dal)-E*al+V)*v)/D
        return np.stack([span*dv,span*ddv]).ravel()
    sol=solve_ivp(ode,(0,1),initial,method='DOP853',rtol=tol,atol=tol*.05,t_eval=[1.])
    assert sol.success
    v,dv=sol.y[:,0].reshape(2,N,K)
    x,delta,I,rs=geometry(a,R)
    U=v*R**(3-n)*(1+s*R)**n*np.exp(-s*rs-1j*mu*I)/delta**2
    return U,dict(n=sol.nfev,far=max(abs(terms[:,-1]/y).ravel()))
def response(a,w,m=3,R=4.,N=26,L=12,**kw):
    # Yield X/s^3 in two channels. For +3: X=-2 C3 sum_l y_l H_l3 is the
    # complex representative whose real part is the paired equatorial plus strain.
    # For -3: its coefficient at -omega is the conjugate.
    w=np.atleast_1d(w).astype(float)
    K=L-2
    la,V,y=angles(a,m,w,N,K)
    U,log=radial(a,m,w,la,R=R,**kw)
    v=V[:,0,:]*boundary(a,R,m)*(-1j*w[:,None])**np.arange(K)[None,:]/U
    h=2*np.einsum('ijk,ik->ij',V,v)
    factor=-2*C3*(1 if m==3 else -1)
    ray=factor*(h@y);sphere=h[:,0]
    assert np.isfinite(h).all()
    more=np.abs(2*factor*np.einsum('ijk,j,ik->ik',V,y,v))
    return np.column_stack((ray,sphere)),dict(log,max_upper=np.max(np.sum(more[:,1:],axis=1)/abs(ray)),
                last=np.max(more[:,-1]/abs(ray)),min_up=np.min(abs(U[:,0])))
def grid():
    # Positive side, dense enough around the barrier and the cusp at zero.
    return np.r_[.3*(np.arange(1,121)/120)**3,.3+np.arange(1,241)*.005,1.5+np.arange(1,121)*.015]
def solve_grid(a):
    start=time.perf_counter()
    pos=grid()
    outcomes=[]
    for sg in [1.,-1.]:
        res=[];log=[]
        for j in range(0,len(pos),32):
            cells,q=response(a,sg*pos[j:j+32])
            res.append(cells);log.append(q)
            if j%128==0:print(a,sg,j,round(time.perf_counter()-start,1),flush=True)
        outcomes.append(np.vstack(res))
        print('completed',a,sg,len(pos),'highest l contribution',max(r['last']for r in log),flush=True)
    savepath=ROOT/('K%.3f.npz'%a)
    np.savez_compressed(savepath,w=pos,out=np.asarray(outcomes),a=a)
    print(savepath.name,round(time.perf_counter()-start,1),flush=True)
if __name__=='__main__':
    for k in sys.argv[1:]or ['.8','.525']:solve_grid(float(k))
