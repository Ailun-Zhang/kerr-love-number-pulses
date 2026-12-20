"""Independent checks and compact tables for the Kerr finite-window experiment."""
from finite import *

def coeff(row,component):
    return complex(float(row[component+'_re']),float(row[component+'_im']))
def load(tag,offset=0):
    return json.loads((DATA/f'propagation_{tag}_{offset:+d}.json').read_bytes())
def ice(a):
    return np.array([complex(*v) for v in a['stationary'][:2]])
def mc_noise(stream='main',L=512):
    path=location(stream,0,L)
    h,proj,var,chi,L,v,w=load_record(path,'sky')
    est,s,kernel=finite(h,proj,var,chi,L,v,w)
    rng=np.random.default_rng(20261220)
    samples=[]
    a=np.exp(3j*ANGLES)/6
    # Each physical receiver/rotation has independent unit circular white noise.
    # Dividing by sqrt(w) realizes its GL weak covariance on the chosen samples.
    for _ in range(128):
        shape=(32,len(w),2,6)
        q=(rng.normal(size=shape)+1j*rng.normal(size=shape))/np.sqrt(2*w[None,:,None,None])
        t=np.zeros((32,len(w),4),complex)
        t[:,:,1::2]=q@a
        t[:,:,::2]=(q@a.conj()).conj()
        t*=2/SCREEN[None,None,:]
        samples.extend(np.einsum('btn,tn,t->b',t,kernel,w,optimize=True))
    z=np.array(samples)
    ratio=np.sqrt(np.mean(abs(z)**2))/s['white_sd_absolute']
    assert .96<ratio<1.04,(ratio,s)
    return dict(L=L,replicates=len(z),theory=s['white_sd_absolute'],
                rms=np.sqrt(np.mean(abs(z)**2)),ratio=ratio,
                Re_sd=np.std(z.real),Im_sd=np.std(z.imag),seed=20261220)
def algebra():
    # Use arbitrary precision quadrature on the compressed pulse for an independent Gram matrix.
    with mp.workdps(55):
        polys0=polys(8)
        norms=[]
        for n in range(3,9):
            p=polys0[n]
            def fn(u):
                y=1+u*u
                return mp.polyval(p[::-1],u/mp.sqrt(y))**2*y**(4*n-mp.mpf('1.5'))*mp.exp(-8*u*u)
            norms.append(float(mp.sqrt(2*mp.quad(fn,[0,1,2,4,8]))))
    R=np.zeros((6,6))
    for i in range(6):
        for j in range(i%2,6,2):
            R[i,j]=(-1)**((i-j)//2)*norms[(i+j)//2]**2/(norms[i]*norms[j])
    k=np.linalg.inv(R)
    penalty=np.sqrt(k[0,0])
    assert abs(penalty-1.3209283070524019)<1e-12
    assert abs(np.linalg.cond(R)-16.22504217394549)<1e-11
    cr=cosmatrix(14)
    ell=np.arange(3,17)
    coeff=angular_series()
    tee=[]
    for c in (-.1,-.05,-.025,.025,.05,.1):
        ev,V=np.linalg.eigh(np.diag(ell*(ell+1)-2)-4*c*cr-c*c*cr@cr)
        ex=V[:,0]*np.sign(V[0,0])
        approx=np.pad(c**np.arange(6)@coeff,(0,len(ell)-6))
        tee.append(float(np.linalg.norm(ex-approx)))
    assert min(tee)>0 and 60<tee[0]/tee[1]<68 and 60<tee[-1]/tee[-2]<68
    angles=np.exp(1j*np.outer(ANGLES,np.array([-5,-3,-1,1,3,5])))
    ph=np.max(abs(angles.conj().T@angles/6-np.eye(6)))
    assert ph<1e-14
    angular_noise=4./6*sum((WEIGHT/SCREEN)**2)
    assert abs(angular_noise-515115/4691456)<1e-14
    return dict(derivative_norms=norms,normalized_gram=R.tolist(),condition=np.linalg.cond(R),
          white_noise_limit=penalty,minimum_variance_dual=k[0].tolist(),
          angular_white_variance=angular_noise,angle_deg=np.degrees(np.arccos(LAT)).tolist(),
          orthogonal_phases_defect=ph,angles_radians=ANGLES.tolist(),
          Taylor_coefficients=coeff.tolist(),angular_vector_residuals=tee,
          angular_test_points=[-.1,-.05,-.025,.025,.05,.1])
def main():
    with (DATA/'readings.csv').open(encoding='utf8')as f:
        raw=list(csv.DictReader(f))
    keyed={(r['tag'],int(r['offset']),int(r['L']),r['method']):r for r in raw}
    def row(tag,L,off=0,kind='sky'):
        return keyed[tag,off,L,kind]
    rows=[];differences=[];checks={}
    for off in (0,-1,1):
        ref=load('main',off)
        answer=ice(ref)
        assert np.max(abs(answer-ice(load('fine',off))))<1e-12
        for q in ref['checks']:
            L=q['L']; a=row('main',L,off); b=row('fine',L,off)
            diffs=[abs(coeff(a,k)-coeff(b,k))for k in 'CD']
            differences.append(dict(spin_offset=off,L=L,main_fine_C=diffs[0],main_fine_D=diffs[1],
                            C_vs_branch=a['C_vs_branch'],D_vs_branch=a['D_vs_branch'],
                            C_vs_spherical=a['C_vs_spherical'],D_vs_spherical=a['D_vs_spherical']))
            if off:continue
            t=load_record(location('main',off,L),'sky')
            r=dict(L=L,C_re=a['C_re'],C_im=a['C_im'],D_re=a['D_re'],D_im=a['D_im'])
            for m in (2,4,6):
                y,s,_=finite(*t,indices=NORMAL[:m],order=m)
                for j,tag in enumerate('CD'):
                    r[f'err{m}_{tag}']=abs(y[j]-answer[j])
                r[f'noise{m}']=s['white_sd_ratio']
                if m==6:assert abs(y[0]-coeff(a,'C'))<2e-13
            for field in ('truncated_C_abs','truncated_D_abs','cond','whitened_cond','white_sd_ratio','white_sd_absolute','C_vs_branch','D_vs_branch','C_vs_spherical','D_vs_spherical'):
                r[field]=float(a[field])
            r['extra_noise']=float(row('main',L,off,'extra')['white_sd_ratio'])
            r['extra_C_abs']=float(row('main',L,off,'extra')['C_abs'])
            assert r['extra_noise']<=r['noise6']+1e-10
            r['change_C']=diffs[0];r['change_D']=diffs[1]
            r['change_quick_C']=abs(coeff(a,'C')-coeff(row('quick',L),'C'))
            r['change_quick_D']=abs(coeff(a,'D')-coeff(row('quick',L),'D'))
            rows.append(r)
    write('headline.csv',rows);write('refinements.csv',differences)
    dk={r['L']:r for r in rows}
    sel=[r for r in differences if r['L']>=512]
    assert len(sel)==17
    checks['n_cases_512_or_larger']=len(sel)
    checks['max_main_fine']=max(float(r[k])for r in sel for k in ('main_fine_C','main_fine_D'))
    checks['max_sky_vs_ideal_branch']=max(float(r[k])for r in sel for k in ('C_vs_branch','D_vs_branch'))
    checks['max_sky_vs_spherical']=max(float(r[k])for r in sel for k in ('C_vs_spherical','D_vs_spherical'))
    assert max(checks[k]for k in checks if k.startswith('max_'))<5e-10
    checks['observed_orders']={k:[np.log2(dk[L][k]/dk[2*L][k])for L in (512,1024,2048,4096,8192)]
            for k in ('err2_C','err4_C','err6_C','err6_D','truncated_C_abs','truncated_D_abs')}
    assert 5.9<checks['observed_orders']['err6_C'][3]<6.15
    assert 1.85<checks['observed_orders']['truncated_C_abs'][3]<2.1
    checks['angular_and_Gram']=algebra()
    checks['noise_MC']=mc_noise()
    with (DATA/'angular_stress.csv').open(encoding='utf8')as f:
        stress=list(csv.DictReader(f))
    checks['max_nuisance_defect']=max(float(r['nuisance_defect'])for r in stress)
    assert checks['max_nuisance_defect']<1e-9
    print('noise',checks['noise_MC'],flush=True)
    print('observed',checks['observed_orders'],flush=True)
    checks['stationary_at_critical']=load('main')['stationary']
    (DATA/'window_checks.json').write_text(json.dumps(checks,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':main()

