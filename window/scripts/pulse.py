"""One-sided inverse Fourier quadrature of the frozen spherical-source experiment."""
from radial_transfer import *
import time,csv
from math import pi
from pathlib import Path

def export(path,rows):
    with Path(path).open('w',encoding='utf8',newline='')as file:
        w=csv.DictWriter(file,fieldnames=list(rows[0]))
        w.writeheader()
        for row in rows:
            w.writerow({k:(f'{v:.16g}' if isinstance(v,(float,np.floating)) else v)for k,v in row.items()})

def f(v,j=0):
    z=np.clip(v,-1+1e-9,1-1e-9)
    x=z*z;g=np.exp(-4*x/(1-x))
    if j==0:return g
    if j==3:return 32*z*(3-x-15*x*x-3*x**3)*g/(1-x)**6
    if j==4:return 32*(3+3*x-106*x*x+78*x**3+135*x**4+15*x**5)*g/(1-x)**8
    raise ValueError

@lru_cache(None)
def grid(qa):
    nfreq,nv,cut=(540,400,520)if qa else (390,325,390)
    # Avoid contamination by roundoff in the small high-frequency envelope spectrum.
    saved=ctx.prec;ctx.prec=134
    g=gl(nv,ctx.prec)
    gy=[(v,2*w*(-4*v*v/(1-v*v)).exp())for v,w in g]
    klist=[];flist=[];wlist=[]
    for t,w in gl(nfreq,ctx.prec):
        k=t*cut
        hk=sum(vw*(k*v).cos()for v,vw in gy)
        klist.append(float(k));wlist.append(cut*float(w));flist.append(float(hk))
    ctx.prec=saved
    k,w,hk=map(np.array,(klist,wlist,flist))
    v=np.linspace(-1.15,1.15,1179)
    inverse=np.exp(-1j*np.outer(v,k))*(w*(-1j*k)**3*hk/pi)[None,:]
    weight=w*hk**2*k**6
    wt=weight/weight.sum()
    audit=dict(nfreq=nfreq,nv=nv,cut=cut,norm=weight.sum()/pi,
               pi_kbar=pi*(wt@k),max_derivative_error=np.max(abs(inverse.sum(axis=1).real-f(v,3))))
    return k,v,inverse,wt,audit

def get_pulse(case,L,qa=False):
    k,v,inverse,wt,audit=grid(qa)
    ray,pr,rat,q=paired(case,k/L,FINE if qa else MAIN,True)
    H=(inverse@ray).real
    D=(wt@ray.real)*(15/4)
    leadf=f(v,3)
    d=orientations(case.dc).real
    target=(4/15)*leadf[:,None]*d[None,:]
    err=np.max(abs(H-target),axis=0)
    directcheck=np.trapezoid(leadf[:,None]*H,v,axis=0)*15/(4*np.trapezoid(leadf**2,v))
    ctrl=orientations(q['modes'][:,-1,:])
    row=dict(L=L,
             peak_C=np.max(abs(H[:,0])),peak_D=np.max(abs(H[:,1])),
             match_C=D[0],match_D=D[1],match_unit=D[2],
             C_ref=D[0]/D[2],D_ref=D[1]/D[2],
             CD=D[0]/D[1],
             C_ratio_error=D[0]/D[1]-d[0]/d[1],
             C_unit_error=D[0]/D[2]-d[0],
             D_unit_error=D[1]/D[2]-d[1],
             peak_C_error=err[0],peak_D_error=err[1],
             window_check=np.max(abs(directcheck-D)),
             last_degree_bound=np.max((abs(inverse[0])@abs(ctrl[:len(k)]))+
                                      (abs(inverse[0])@abs(ctrl[len(k):])))/2)
    return row,v,H,target

if __name__=='__main__':
    t=time.perf_counter()
    crit=(arb(56)/179).sqrt()
    for qa in [False,True]:
        c=Case(crit,qa=qa,window=(2.01,2.02,2.2),shell=(2.02,2.90),basis='hertz',kappa='1')
        c.freeze();c.response()
        print('grid',grid(qa)[-1],time.perf_counter()-t,flush=True)
        for L in [4096,65536,262144]:
            row,v,H,T=get_pulse(c,L,qa);print(row,time.perf_counter()-t,flush=True)

