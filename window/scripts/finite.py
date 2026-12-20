"""Finite-window receivers from time records alone. All test functions vanish to every order at ±1."""
from window_common import *
import csv,json,sys
import mpmath as mp

A=4./15
NORMAL=tuple(range(3,9))
EXTRA=NORMAL+(0,1,2,9)
NOUT=6
def polys(n):
    # f^(n)=P_n(v)*f(v)/(1-v²)^(2n).
    p=[1];out=[p]
    for j in range(n):
        nxt=[0]*(len(p)+3)
        for k,b in enumerate(p):
            if k:nxt[k-1]+=k*b
            nxt[k+1]+=(-2*k+4*j-8)*b
            nxt[k+3]+=(k-4*j)*b
        p=nxt;out.append(p)
    return out
@lru_cache(None)
def basis(vt,maxder=20):
    top=polys(maxder)
    res=np.zeros((maxder+1,len(vt)))
    with mp.workdps(70):
        for i,x in enumerate(vt):
            v=mp.mpf(float(x));r=1-v*v
            g=mp.exp(-4*v*v/r)
            for j,p in enumerate(top):
                res[j,i]=float(mp.polyval(p[::-1],v)*g)
                g/=r*r
    assert np.all(np.isfinite(res))
    return res
def reduced_record(stream,rec):
    '''The latitude route reads only two complex polarization records per rotation.'''
    if stream=='mode':
        return rec['branch'][:,None,:],np.ones((1,1)),np.ones(1)
    if stream=='sphere':
        return rec['spherical'],angular_series(),np.ones(6)
    assert stream in ('sky','sky0')
    h=rec['receivers']
    recovered=np.zeros((len(h),4,3),complex)
    for j,sign in enumerate((1,-1)):
        z=np.einsum('tyac,a->tyc',h,np.exp(sign*3j*ANGLES)/6,optimize=True)
        recovered[:,(1-j)::2,:]=z if j==0 else z.conj()
    recovered*=np.array([1,1j,1])[None,None,:]
    recovered*=2/SCREEN[None,:,None]
    # Each complex directional record has identical, independent circular white noise.
    covariance=4/(6*SCREEN**2)
    if stream=='sky0':return recovered,WEIGHT[None,:],covariance
    proj=angular_series()@screenpoly(Y,6).T
    return recovered,proj*WEIGHT[None,:],covariance
def finite(h,proj,var,chi,L,v,w,indices=NORMAL,order=6):
    assert 2<=order<=6 and len(indices)>=order
    f=basis(tuple(v))
    # Derivatives are transferred to the compact template *before* any fit.
    # Real c=chi omega, exp(+i omega u) Fourier convention means c <-> i chi lambda d_v.
    # W contains unweighted time-domain filters for each angular channel.
    norms=np.sqrt((f*f)@w)
    G=((f[3:9]/norms[3:9,None])*w)@(f[3:9]/norms[3:9,None]).T
    G=G[:order,:order]
    eg,E=np.linalg.eigh(G)
    whitening=(E/np.sqrt(eg))@E.T
    maxj=max(indices)+order-1
    C=proj*(-1j*chi/L)**np.arange(len(proj))[:,None]
    W=np.einsum('jl,ijn->inl',C,f[np.arange(maxj+1)[:,None]+np.arange(len(proj))[None,:]],optimize=True)
    T=np.einsum('inl,n,nlc->ic',W,w,h,optimize=True)/A
    ii=np.array(indices)
    B=W[ii,:,:]/norms[ii,None,None]
    noise=np.einsum('inl,jnl,n,l->ij',B,B.conj(),w,var,optimize=True)
    chol=np.linalg.cholesky(noise)
    M=np.column_stack([(-1)**j*T[ii+j,2]/(norms[ii]*norms[j+3]) for j in range(order)])
    b=T[ii,:2]/norms[ii,None]
    X=np.linalg.solve(chol,M)@whitening
    rhs=np.linalg.solve(chol,b)
    D=whitening@np.linalg.pinv(X,rcond=1e-13)
    x=D@rhs
    d=x[0]/norms[3]
    # Direct physical weights and variance cross-check.
    idx=np.linalg.solve(chol.T,D[0].T)
    kernel=np.einsum('i,inl->nl',idx,B)
    direct=np.einsum('nl,n,nlc->c',kernel,w,h[:,:,:2])/(A*norms[3])
    sd=np.sqrt(np.einsum('nl,n,l->',abs(kernel)**2,w,var))
    baseline=np.sqrt(np.dot(proj[0]**2,var))
    assert abs(sd-np.linalg.norm(D[0]))<2e-9*max(1,sd)
    assert np.max(abs(direct-d))<1e-8*max(1,np.max(abs(d)))
    return d,dict(cond=np.linalg.cond(M),whitened_cond=np.linalg.cond(X),
              white_sd_ratio=sd/baseline,white_sd_absolute=sd/(A*norms[3]),
              max_kernel_check=np.max(abs(direct-d)),base_sd=baseline/(A*norms[3]),
              limiting_gram_cond=np.linalg.cond(G),limiting_sd_ratio=np.sqrt(np.linalg.inv(G)[0,0]),
              ordinary_only_re=(T[3,0]/T[3,2]).real,ordinary_only_im=(T[3,0]/T[3,2]).imag,
              target_lin_first=(x[1,0]*L/norms[4]).real),kernel/(A*norms[3])
def load_record(path,stream):
    with np.load(path,allow_pickle=False)as rec:
        out={k:rec[k]for k in ('v','w','L','chi','offset')}
        assert np.all(np.abs(out['v'])<1)
        h,proj,var=reduced_record(stream,rec)
    return h,proj,var,float(out['chi']),int(out['L']),out['v'],out['w']
def windowed_branch(h,proj,var,chi,L,v,w):
    est=[]
    for k in (1,2,4):
        raw=np.exp(1j*k*np.outer([-1,1],v))@(w[:,None]*h[:,0])
        est.append(np.mean(raw[:,:2]/raw[:,2,None],axis=0))
    return (64*est[0]-20*est[1]+est[2])/45
def estimate(path,stream,indices=NORMAL):
    return finite(*load_record(path,stream),indices=indices)
def experiment(tag,off,L,verbose=False):
    path=location(tag,off,L)
    out={}
    for name,stream,index in [('mode','mode',NORMAL),('sphere','sphere',NORMAL),('sky','sky',NORMAL),
                               ('extra','sky',EXTRA),('sky0','sky0',NORMAL)]:
        d,stat,kernel=estimate(path,stream,index)
        out[name]=(d,stat)
    raw=windowed_branch(*load_record(path,'mode'))
    # Look up the stationary answer only after computing all estimates.
    info=json.loads((DATA/f'propagation_{tag}_{off:+d}.json').read_bytes())
    goal=np.array([complex(*x) for x in info['stationary'][:2]])
    for name,(d,stat) in out.items():
        if verbose:print(tag,off,L,name,'d',d,'error',d-goal,'stats',stat,flush=True)
        yield dict(tag=tag,offset=off,L=L,method=name,C_re=d[0].real,C_im=d[0].imag,
            D_re=d[1].real,D_im=d[1].imag,C_abs=abs(d[0]-goal[0]),D_abs=abs(d[1]-goal[1]),
            C_vs_branch=abs(d[0]-out['mode'][0][0]),D_vs_branch=abs(d[1]-out['mode'][0][1]),
            C_vs_spherical=abs(d[0]-out['sphere'][0][0]),D_vs_spherical=abs(d[1]-out['sphere'][0][1]),
            truncated_C_abs=abs(raw[0]-goal[0]),truncated_D_abs=abs(raw[1]-goal[1]),**stat)
def write(name,rows):
    with (DATA/name).open('w',encoding='utf8',newline='')as f:
        z=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        z.writeheader();z.writerows(rows)
if __name__=='__main__':
    if len(sys.argv)>1:
        print(list(experiment(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),True))[0])
    else:
        rows=[]
        for path in sorted(DATA.glob('propagation_*.json')):
            info=json.loads(path.read_bytes())
            if info['tag']=='pilot': continue
            for q in info['checks']:
                tag=info['tag'];off=info['offset'];L=q['L']
                row=list(experiment(tag,off,L))
                print(tag,off,L,*[r['C_abs']for r in row],row[2]['white_sd_ratio'],flush=True)
                rows+=row
        write('readings.csv',rows)

