"""Produce actual Kerr strain records only on the open pulse interval.

No estimate or expected cubic moment is used in the outgoing transfer.
The exact-branch time series is saved as a diagnostic for comparison.
"""
from experiment import setup, spin, gl, ctx, solve, orientations, FINE, MAIN, cmplx, digest, inputs
from radial_transfer import Resolution
from window_common import *
import sys,json,time
from scipy.special import roots_legendre
from dataclasses import asdict

REFINE=Resolution(9,24,174,71.,.44,65,.053,47)
CONFIG={'quick':(390,325,390,410,MAIN,False),
        'main':(540,400,520,560,FINE,True),
        'fine':(720,535,700,700,REFINE,True)}
CONFIG['pilot']=CONFIG['main']
@lru_cache(None)
def grids(tag):
    nf,ne,kcut,nt,res,_=CONFIG[tag]
    old=ctx.prec
    try:
        ctx.prec=152
        g=gl(ne,ctx.prec)
        terms=[(v,2*w*(-4*v*v/(1-v*v)).exp())for v,w in g]
        klist=[];flist=[];wlist=[]
        for t,w in gl(nf,ctx.prec):
            k=t*kcut
            hk=sum(z*(k*x).cos()for x,z in terms)
            klist.append(float(k));wlist.append(kcut*float(w));flist.append(float(hk))
    finally:ctx.prec=old
    k,w,hk=map(np.array,(klist,wlist,flist))
    v,qw=roots_legendre(nt)
    inv=np.exp(-1j*np.outer(v,k))*(w*(-1j*k)**3*hk/(2*np.pi))[None,:]
    assert np.all(np.abs(v)<1)
    return k,v,qw,np.column_stack((inv,inv.conj()))
def angular(a,w,res):
    n=res.angular;levels=np.arange(3,3+n,dtype=float);K=res.modes
    D=cosmatrix(n);c=(a*w)[:,None,None]
    A=np.diag(levels*(levels+1.)-2)-4*c*D-c*c*(D@D)
    _,U=np.linalg.eigh(A)
    U=U[:,:,:K]
    U[:,:,0]*=np.sign(U[:,0,0])[:,None]
    assert np.min(U[:,0,0])>0
    return U
def generate(c,L,tag,offset):
    k,v,qw,inv=grids(tag)
    res=CONFIG[tag][4];a=float(c.a)
    omega=np.r_[k/L,-k/L]
    ray,fixed,z=solve(c,omega,res,True)
    U=angular(a,omega,res)
    fact=6*(-1j*omega[:,None])**np.arange(res.modes)[None,:]/z['W']
    # The coefficients carry a common factor -2*C3 relative to the actual
    # spheroidal/spherical strain coefficients. It cancels in the receiver.
    sph=orientations((fact*U[:,0,:])[:,:,None]*z['J'])
    spherical=np.einsum('flb,fbc->flc',U,sph,optimize=True)
    d0=np.max(abs(orientations(fixed)-sph[:,0,:]))
    q0=screenpoly(np.r_[0,Y],res.angular)
    directional=np.einsum('yl,flc->fyc',q0,spherical,optimize=True)
    d1=np.max(abs(orientations(ray)-directional[:,0,:]))
    scale0=1+np.max(abs(sph[:,0,:]));scale1=1+np.max(abs(directional[:,0,:]))
    assert d0/scale0<1e-11 and d1/scale1<1e-10,(d0,d1,scale0,scale1)
    def time_trace(S):
        return (inv@S.reshape(len(omega),-1)).reshape(len(v),*S.shape[1:])
    branch=time_trace(sph[:,0,:])
    sky=time_trace(spherical[:,:6,:])
    direct=time_trace(directional[:,1:,:])
    # The positive-m trace at psi=pi/2 carries -i D at alpha=0.
    # Its negative-m partner follows from equatorial reflection.
    plus=.5*SCREEN[None,:,None]*direct*np.array([1,-1j,1])[None,None,:]
    ap=np.exp(-3j*ANGLES)[None,None,:,None]
    measured=ap*plus[:,1::2,None,:]+ap.conj()*plus[:,::2,None,:].conj()
    assert measured.shape==(len(v),2,6,3)
    np.savez_compressed(location(tag,offset,L),v=v,w=qw,branch=branch,spherical=sky,receivers=measured,
                        chi=a,L=L,offset=offset)
    return dict(resolution=tag,offset=offset,L=L,receiver_min_v=v.min(),receiver_max_v=v.max(),
                max_abs_record=np.max(abs(measured)),angular_branch_consistency=d0/scale0,
                equator_consistency=d1/scale1,
                max_omitted_spherical=np.max(abs(time_trace(spherical[:,6:,:]))),
                eigenvector_zero_overlap=np.min(U[:,0,0]))
def run(tag,offset,lengths):
    started=time.perf_counter()
    qa=CONFIG[tag][-1]
    c=setup(offset,'broad',qa)
    control=c.freeze()
    path=DATA/f'control_{int(qa)}_{offset:+d}.json'
    if path.exists():assert json.loads(path.read_bytes())==control
    else:path.write_text(json.dumps(control,indent=1)+'\n',encoding='ascii')
    c.response()
    info=[]
    for L in lengths:
        q=generate(c,L,tag,offset)
        info.append(q)
        print(tag,offset,L,round(time.perf_counter()-started,2),q,flush=True)
    z=orientations(c.dc)
    manifest=dict(spin=float(c.a),tag=tag,offset=offset,control_hash=digest(path),inputs=inputs(),
            grid=list(CONFIG[tag][:4]),radial=asdict(CONFIG[tag][4]),checks=info,
            stationary=[[v.real,v.imag]for v in z])
    (DATA/f'propagation_{tag}_{offset:+d}.json').write_text(json.dumps(manifest,indent=1)+'\n',encoding='ascii')
if __name__=='__main__':
    run(sys.argv[1],int(sys.argv[2]),[int(t)for t in sys.argv[3:]])

