"""Two different localized Hertz sources at fixed (ell,m,omega).
Outputs are raw physical complex amplitudes at infinity, with no transfer division.
The near-zone-only check and true complex label are stored separately.
"""
from transfer import *

import burst as br
import port
from scipy.special import roots_legendre
truth=.73-.41j
def histories(w):
    # Positive delays and normalized stable Gamma filters, no fitted coefficients.
    c=np.exp(5.4j*w)/(1-.8j*w)
    t=.63*np.exp(3.75j*w)/(1-1.15j*w)**2+.37*np.exp(15j*w)/(1-2.4j*w)
    return np.array([1.,truth])*np.array([c,t])
def incident(k):
    x,b=roots_legendre(196)
    return np.sum(b*np.exp(-4*x*x/(1-x*x))*np.cos(k*x))
def shell(w,a=.8,R=(6.6,4.2),alt=False):
    # Source weight for a unit electric d: same static operation as burst.py,
    # but the primary readout below is the spheroidal coefficient itself.
    m=3
    count,N,nterms,far,match,tol,quad=(8,40,30,79.,8.2,3e-12,104) if alt else (6,26,24,69.,8.,3e-11,66)
    x,v=br.bump(quad);r=np.array([R[0]+.41*x,R[1]+.32*x])
    la,V,eq=angles(a,m,np.array([w]),N,count)
    la=la[0];V=V[0]*np.sign(np.diag(V[0][:count,:]))[None,:]
    mu=m*a;d,rp,rm,_,_=port.geom(a)
    K=w*(match*match+a*a)-mu
    delta=(match-rp)*(match-rm)
    A=[];B=[]
    for j in range(count):
        p=br.radial(m,a,w,la[j],nterms,tol,[*r.ravel(),match])
        u,du=p[:,-1]
        q,dq=port.outgoing(a,w,m,match-rp,la[j],N=nterms,rtol=tol,far=far)
        W5=w*(delta*(u*dq-du*q)+(2j*K-4*(match-1))*u*q)
        # Normalized curvature source d4=−3 d/(2 C3).
        overlap=-7*((p[0,:-1].reshape(r.shape)/(r-1+1j*mu/3))@v)
        _,D=port.constants(la[j],m,a,w)
        stretch=((-1)**(j+6)*D+12j*w)/120
        # j_hat = omega^5 * d4 * stretch * overlap/W5.
        # H_hat = -2 j_hat/omega². Pulse spectrum is L*f_hat(omega L).
        signal=-2*w**3*(-3/(2*C3))*stretch*overlap/W5
        A.append(signal);B.append(overlap)
    return V,eq,np.array(A),np.array(B)
def raw(w,L,cal,mode='ordinary'):
    V,eq,T,B=cal
    inp=histories(w)
    mix=0.
    if mode=='long':inp[1]*=np.exp(2048j*w)
    if mode=='angular':mix=5+2j
    if mode=='registration':inp[1]*=np.exp(.018j)
    if mode in ('finite_mean','infinite_mean'):
        x=np.sqrt(-1j*w*8.)
        inp[1]*=np.exp(-x)*(1+x if mode=='finite_mean' else 1.)
    # The additional spherical 43 shape has zero static projection onto spherical 33.
    projection=V[0,:,None]+V[1,:,None]*np.array([0.,mix])
    U=T*projection*(inp*L*incident(w*L))[None,:]
    Z=(-2*C3)*(eq@V)@U
    # Algebraic control with no outgoing propagation, not passed to receiver.
    q=B[0]*projection[0]*inp
    return dict(sph=U[0],ray=Z,near=q[1]/q[0],extra=abs(Z[1]+2*C3*(eq@V)[0]*U[0,1])/abs(Z[1]))
def split(z,tag,rec):
    rec[tag+'r']=z.real;rec[tag+'i']=z.imag
def emit():
    a=.8;records=[];qa=[]
    laws=['ordinary','angular','long','registration','finite_mean','infinite_mean']
    for L in [64,128,256,512,1024,2048,4096,8192,16384,32768,65536,131072,262144]:
        full={sg:shell(sg/L,a)for sg in (1,-1)}
        alt={sg:shell(sg/L,a,alt=True)for sg in (1,-1)} if L in (128,2048,65536) else {}
        for run,law in enumerate(laws):
            r={sg:raw(sg/L,L,full[sg],law)for sg in (1,-1)}
            record=dict(run=run,L=L)
            for sg in (1,-1):
                key='p' if sg>0 else 'n'
                g=r[sg];v=r[-sg]
                for j,tag in enumerate(('cal','tgt')):
                    # Equatorial real plus at alpha=0 and pi/6, in Fourier space.
                    # X(+w) = H_0(+w)+i H_pi/6(+w) requires both angular tags.
                    z=g['ray'][j];b=v['ray'][j].conjugate()
                    split(g['sph'][j],tag+key+'S',record)
                    split(.5*(z+b),tag+key+'A',record)
                    split(.5j*(-z+b),tag+key+'B',record)
                err=''
                if alt:
                    yy=raw(sg/L,L,alt[sg],law)
                    err=max(abs(yy['sph']/g['sph']-1))
                qa.append(dict(run=run,law=law,L=L,w=sg/L,near_re=g['near'].real,near_im=g['near'].imag,
                    residual=abs(g['near']-g['sph'][1]/g['sph'][0]),ray_fraction=g['extra'],alt=err))
            records.append(record)
        print('pair L',L,flush=True)
    table('signals',records)
    table('emission_check',qa)
    save('truth',dict(labels=laws,target=truth,cal=1.,spin=a,
                      r_cal=6.6,r_target=4.2,signal_hash=digest(ROOT/'signals.csv')))
if __name__=='__main__':emit()
