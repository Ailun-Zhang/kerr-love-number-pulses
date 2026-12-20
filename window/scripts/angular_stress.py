"""Auxiliary angular tests with the same Kerr solver and a deliberately changed scalar input."""
from generate import *
from finite import finite,reduced_record,write
from copy import copy

def solve_modes(c,w,res,add=False):
    a=float(c.a)
    raw,branch,diag=solve(c,w,res,True)
    U=angular(a,w,res)
    fact=6*(-1j*w[:,None])**np.arange(res.modes)[None,:]/diag['W']
    J=orientations(diag['J'])
    x=U[:,0,:,None]*J
    if add:
        # Extra pure 43 forcing with the unit reference's radial profile.
        # Its 33 static overlap is exactly zero. There is no change to the reference.
        x[:,:,0]+=(3+4j)*U[:,1,:]*J[:,:,2]
    z=fact[:,:,None]*x
    sky=np.einsum('flb,fbc->flc',U,z,optimize=True)
    return z,sky
def trace(q,inv):
    return (inv@q.reshape(len(inv.T),-1)).reshape(len(inv),*q.shape[1:])
def doppler(tag,L,c):
    k,v,w,inv=grids(tag); om=np.r_[k,-k]/L; res=CONFIG[tag][4]
    z,sky=solve_modes(c,om,res,True)
    basis=screenpoly(Y,res.angular)
    branch=trace(z[:,0,:],inv)
    skytime=trace(sky,inv)
    actual=np.einsum('yl,nlc->nyc',basis,skytime,optimize=True)
    B=.5*SCREEN[None,:,None]*actual*np.array([1,-1j,1])[None,None,:]
    ap=np.exp(-3j*ANGLES)[None,None,:,None]
    measured=ap*B[:,1::2,None,:]+ap.conj()*B[:,::2,None,:].conj()
    records={'receivers':measured,'branch':branch,'spherical':skytime[:,:6,:]}
    def read(mode,d=records):
        q=reduced_record(mode,d)
        return finite(*q,float(c.a),L,v,w)[0][0]
    b=read('mode');full=read('sphere');y=read('sky');cut=read('sky0')
    # Add independent smooth nuisance degrees at m=±1,±5, preserving equatorial reflection.
    ff=np.exp(-4*v*v/(1-v*v))
    nuisance=np.zeros_like(measured)
    for m in (1,5):
        phi=np.exp(-1j*m*ANGLES)[None,None,:,None]
        val=(1+v[:,None,None]*1j)*ff[:,None,None]*(1+Y[None,:,None])**2
        val=val*((1-Y[None,:,None]**2)**(abs(m-2)/2))*np.array([2+1j,1+3j,0.1])[None,None,:]
        nuisance+=val[:,1::2,None,:]*phi+val[:,::2,None,:].conj()*phi.conj()
    defect=abs(read('sky',{'receivers':measured+nuisance})-y)
    goal=orientations(c.dc)[0]
    print('angular stress',L,abs(y-goal),abs(y-b),abs(cut-b),defect,flush=True)
    return dict(tag=tag,L=L,sky_C_re=y.real,sky_C_im=y.imag,sky_error=abs(y-goal),
                exact_branch_error=abs(b-goal),spherical_vs_mode=abs(full-b),
                sky_vs_mode=abs(y-b),sky_vs_spherical=abs(y-full),static_sky_vs_mode=abs(cut-b),
                nuisance_peak=np.max(abs(nuisance)),nuisance_defect=defect)
def mirror(c):
    # At fixed positive m, reversing spin and conjugating the stationary drive gives
    # the radial and angular equations at negative m and reflected latitude.
    # The new case recomputes the exterior controls and the horizon integrals.
    from frozen_source import Case
    d=Case(-c.a,qa=True,window=(2.01,2.02,2.20),shell=(2.02,2.90),basis='hertz',kappa='1')
    d.freeze();d.response()
    w=np.array([-0.075,-1/256,-1/1024,1/2048,1/128,.145])
    z,p=solve_modes(c,-w,FINE)
    zn,n=solve_modes(d,w,FINE)
    e=np.max(abs(n-p.conj())/(1+abs(p)))
    h=np.max(abs(zn[:,0,:]-z[:,0,:].conj())/(1+abs(z[:,0,:])))
    print('mirror',e,h,flush=True)
    assert max(e,h)<1e-8
    return dict(max_normalized_mirror_defect=float(e),branch_defect=float(h),
                signed_omega=w.tolist(),symmetric_nodes=Y.tolist(),
                weights=WEIGHT.tolist(),screen=SCREEN.tolist())
def run():
    c=setup(0,'broad',True)
    assert c.freeze()==json.loads((DATA/'control_1_+0.json').read_bytes())
    c.response()
    (DATA/'mirror.json').write_text(json.dumps(mirror(c),indent=2)+'\n',encoding='ascii')
    rows=[]
    for L in (128,256,512,1024,2048,4096):
        rows.append(doppler('main',L,c))
    write('angular_stress.csv',rows)
if __name__=='__main__':run()

