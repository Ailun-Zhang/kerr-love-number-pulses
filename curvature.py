"""Compare a curvature receiver at null infinity with the strain receiver.
Use the same calibrated source for both. Run python -B curvature.py for one
duration or add --full for the full sweep. Keep Python assertions active.
"""
from pathlib import Path
import argparse,sys,json,os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
import numpy as np
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--full',action='store_true')
p.add_argument('--window',type=Path,default=Path(__file__).resolve().parent/'window')
args=p.parse_args()
sys.path.insert(0,str(args.window.resolve()/'scripts'))
from generate import grids,angular,setup,solve,orientations,CONFIG,ANGLES,Y,SCREEN,screenpoly
from finite import reduced_record,basis,finite,write
def receiver(spectrum,T):
    # Imaginary parts are minus cross strain, or the same convention for curvature.
    # The scale common to the two filters cancels in the estimate.
    signal=(T@spectrum.reshape(len(spectrum),-1)).reshape(len(T),*spectrum.shape[1:])
    plus=.5*SCREEN[None,:,None]*signal*np.array([1,-1j,1])[None,None,:]
    ph=np.exp(-3j*ANGLES)[None,None,:,None]
    data=ph*plus[:,1::2,None,:]+ph.conj()*plus[:,::2,None,:].conj()
    assert data.shape==(len(T),2,6,3)
    return reduced_record('sky',{'receivers':data})
def read(h,proj,var,chi,L,v,w,shift):
    # On strain (shift=0) test f^(3+j), on 2 M j/lambda^5 (shift=2) test f^(1+j).
    f=basis(tuple(v))
    col=np.arange(6)
    coeff=proj*(-1j*chi/L)**col[:,None]
    filters=np.einsum('jl,ijn->inl',coeff,f[np.arange(3-shift,14-shift)[:,None]+col[None,:]],optimize=True)
    T=np.einsum('inl,n,nlc->ic',filters,w,h,optimize=True)
    Q=T[col[:,None]+col[None,:],2]*(-1.)**col[None,:]
    scale=np.sqrt((f[3:9]**2)@w)
    estimate=np.linalg.solve(Q/scale[:,None]/scale[None,:],T[:6,:2]/scale[:,None])
    return estimate[0]/scale[0]
def run(tag,offset,ls):
    case=setup(offset,'broad',CONFIG[tag][-1]);case.freeze();case.response()
    chi=float(case.a)
    k,v,w,inv=grids(tag)
    signed=np.r_[k,-k]
    assert np.max(abs(v))<1
    conf=CONFIG[tag][4]
    for L in ls:
        omega=signed/L
        _,_,z=solve(case,omega,conf,True)
        U=angular(chi,omega,conf)
        # Form the two-latitude outgoing angular coefficients from W, J. No input time series.
        fac=6*(-1j*omega[:,None])**np.arange(conf.modes)[None,:]/z['W']
        partial=orientations((fac*U[:,0,:])[:,:,None]*z['J'])
        angular_map=np.einsum('yl,flb->fyb',screenpoly(Y,conf.angular),U,optimize=True)
        modes=np.einsum('fyb,fbc->fyc',angular_map,partial,optimize=True)
        # k=L omega. inv already carries (-i k)^3 and the envelope transform.
        # Curvature has two further powers in frequency, with no division by k.
        jdata=receiver(modes,inv*(-signed**2)[None,:])
        dj=read(*jdata,chi,L,v,w,2)
        # Only now compute an ordinary strain stream for the comparison.
        strain=receiver(modes,inv)
        dh=finite(*strain,chi,L,v,w)[0]
        dhnew=read(*strain,chi,L,v,w,0)
        # Distinct additive integration constants in all recovered components.
        rng=np.random.default_rng(751)
        drift=rng.normal(size=(2,4,3))+1j*rng.normal(size=(2,4,3))
        drift=drift[0]+v[:,None,None]*drift[1]
        extra=strain[0]+np.max(abs(strain[0]))*drift
        dd=read(extra,*strain[1:],chi,L,v,w,0)
        goal=orientations(case.dc)[:2]
        row=dict(tag=tag,offset=offset,L=L,chi=chi,
                 curvature_C_error=abs(dj[0]-goal[0]),curvature_D_error=abs(dj[1]-goal[1]),
                 strain_C_error=abs(dh[0]-goal[0]),strain_D_error=abs(dh[1]-goal[1]),
                 curvature_vs_strain_C=abs(dj[0]-dh[0]),curvature_vs_strain_D=abs(dj[1]-dh[1]),
                 direct_vs_whitened=max(abs(dhnew-dh)),drift_error=max(abs(dd-dh)))
        print(tag,offset,L,*['%.4g'%x for x in list(row.values())[4:]],flush=True)
        assert np.isfinite(dj).all()
        assert max(abs(dh-dj))<2e-7 and max(abs(dd-dh))<2e-7
        yield row
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep Python assertions enabled.')
    records=[]
    for mode in (['main','fine'] if args.full else ['main']):
        for off in ([0,-1,1] if args.full else [0]):
            times=([512,1024,2048,4096,8192] if off==0 else [512,2048,4096]) if args.full else [512]
            records.extend(run(mode,off,times))
    name='curvature.csv' if args.full else 'curvature_pilot.csv'
    write(name,records)
    print('Maximum readout change', max(max(r['curvature_vs_strain_C'],r['curvature_vs_strain_D']) for r in records))
    print('Maximum drift test',max(r['drift_error'] for r in records))
