"""Actual lower-field 33 source. Freeze exterior controllers, then measure.

This file neither opens a reference result nor evaluates a Kerr response formula.
All propagated three-component arrays are HPZ, PPN, external unit reference.
"""
from pulse import *
from dataclasses import asdict

MAIN_PROFILE=('hertz',(2.01,2.02,2.20),(2.02,2.90),'1')
PROFILES={
 'broad':MAIN_PROFILE,
 'narrow':('hertz',(2.01,2.02,2.20),(2.02,2.20),'1'),
 'broad_soft':('hertz',(2.01,2.02,2.20),(2.02,2.90),'.55'),
 'outer':('hertz',(2.01,2.16,2.62),(2.16,2.62),'1'),
 'inner':('hertz',(2.005,2.01,2.16),(2.01,2.90),'1'),
 'weighted':('weighted',(2.01,2.02,2.20),(2.02,2.20),'1'),
}
PROD=('broad','weighted')
PULSES=[4096,16384,65536,262144,1048576]
FREQ=2.**np.arange(7,21)
def spin(tag):
    return (arb(56)/179).sqrt()+arb(tag)/100
def setup(tag,name='broad',qa=True):
    mode,window,shell,kappa=PROFILES[name]
    return Case(spin(tag),qa=qa,window=window,basis=mode,shell=shell,kappa=kappa)
def testset():
    return [(j,p)for p in PROFILES for j in ((-1,0,1) if p in PROD else (0,))]
def key(tag,name):
    return f'{name}_{tag:+d}'

def before():
    configs={}
    for j,p in testset():
        case=setup(j,p)
        configs[key(j,p)]=case.freeze()
    filename=ROOT/'controllers.json'
    filename.write_text(json.dumps(dict(units='M=1',inputs=inputs(),
          description='Only exterior data r>=r0 used in this phase; moment unknown.',
          columns=['HPZ','PPN','unit calibration'],controls=configs),indent=1)+'\n')
    print('Frozen exterior controls before any horizon-to-shell measurement',digest(filename),flush=True)

def frozen():
    fp=ROOT/'controllers.json'
    dat=json.loads(fp.read_bytes())
    assert dat['inputs']==inputs()
    return fp,dat['controls']

def static_values(case,j,p):
    cp,cm,ref=case.dcal
    hp,pp=case.raw
    C=-2*cp+cm;D=-2*cp-cm;Cr=-2*hp+pp;Dr=-2*hp-pp
    vals=dict(profile=p,spin_offset=j,chi=float(case.a))
    names=['HPZ','PPN','C','D','raw_HPZ','raw_PPN','raw_C','raw_D','cal_C','cal_D','unit']
    for name,z in zip(names,[cp,cm,C,D,hp,pp,Cr,Dr,C-Cr,D-Dr,ref]):
        vals[name+'_re']=float(z.real);vals[name+'_im']=float(z.imag)
    return dict(vals,matrix_check=case.matrix_error,
               roundoff_DC=np.max(abs(case.direct-case.dc)),
               cond_cauchy=np.linalg.cond(np.array([[cmplx(v)for v in row]for row in case.M])))

def freq_values(case,j,p,res):
    order=[];raw=[]
    for k in [1.,4.]:
        ray,H,rat,qa=paired(case,k/FREQ,res,True)
        ang=orientations(case.dc)
        for i,L in enumerate(FREQ):
            row=dict(profile=p,spin_offset=j,chi=float(case.a),L=int(L),k=int(k))
            for n,lab in enumerate(('C','D')):
                r=15*ray[i,n]/4
                h=H[i,n]
                row.update({lab+'_equator_re':r.real,lab+'_equator_im':r.imag,lab+'_pair_re':h.real,
                    lab+'_pair_im':h.imag,lab+'_single_re':rat[i,n].real,lab+'_single_im':rat[i,n].imag,
                    lab+'_real_bias':h.real-ang[n].real,lab+'_complex_bias':abs(h-ang[n]),
                    lab+'_single_bias':abs(rat[i,n]-ang[n])})
            row.update(signed_real_ratio=H[i,0].real/H[i,1].real)
            order.append(row)
            for sg,ix in [(1,i),(-1,i+len(FREQ))]:
                # True spheroidal branch strain divided by L fhat(k)(-i omega)^3.
                C3=np.sqrt(21/(128*np.pi))
                vals=(-3/C3)*np.sqrt(qa['v0'][ix])*qa['J'][ix,0]/qa['W'][ix,0]
                record=dict(profile=p,spin_offset=j,chi=float(case.a),L=int(L),k=int(k),sign=sg)
                for lab,z in zip(('HPZ','PPN','ref'),vals):
                    record[lab+'_re']=z.real;record[lab+'_im']=z.imag
                raw.append(record)
    return order,raw

def collect():
    t0=time.perf_counter()
    fp,controls=frozen()
    stat=[];raw=[];spec=[];pulses=[];qa=[];waves=[]
    for j,p in testset():
        case=setup(j,p)
        assert case.freeze()==controls[key(j,p)]
        case.response()
        st=static_values(case,j,p);stat.append(st)
        ev,ob=freq_values(case,j,p,FINE)
        spec.extend(ev);raw.extend(ob)
        if p in PROD:
            co=setup(j,p,False);co.response()
            ec,_=freq_values(co,j,p,MAIN)
            err_eq=max(abs(a[key]-b[key])for a,b in zip(ev,ec)for key in
                    ('C_equator_re','C_equator_im','D_equator_re','D_equator_im'))
            err_pa=max(abs(a[key]-b[key])for a,b in zip(ev,ec)for key in
                    ('C_pair_re','D_pair_re','C_pair_im','D_pair_im'))
            print('Spin',j,'profile',p,'DC',st['C_re'],st['D_re'],'freq errors',err_eq,err_pa,flush=True)
            for L in PULSES:
                row,v,H,T=get_pulse(case,L,True)
                record=dict(profile=p,spin_offset=j,chi=float(case.a),**row)
                pulses.append(record)
                if L in PULSES:
                    rv,vc,Hc,Tc=get_pulse(co,L,False)
                    qa.append(dict(profile=p,spin_offset=j,chi=float(case.a),L=L,
                        dc_diff=max(abs(case.dc-co.dc)),max_equator_diff=err_eq,max_pair_diff=err_pa,
                        max_wave_C=np.max(abs(H[:,0]-Hc[:,0])),max_wave_D=np.max(abs(H[:,1]-Hc[:,1])),
                        max_window_diff=max(abs(row[k]-rv[k])for k in ('C_ref','D_ref','CD'))))
                for vi,vals,ref in zip(v,H,T):
                    waves.append(dict(profile=p,spin_offset=j,chi=float(case.a),L=L,v=vi,
                       C=vals[0],D=vals[1],unit=vals[2],leading_C=ref[0],leading_D=ref[1]))
                print('pulse',p,j,L,'peak',row['peak_C'],row['peak_D'],
                      'matched',row['C_ref'],row['D_ref'],'elapsed',time.perf_counter()-t0,flush=True)
        export(ROOT/'stationary.csv',stat)
        export(ROOT/'signed.csv',spec)
        export(ROOT/'branches.csv',raw)
        if pulses:export(ROOT/'pulse.csv',pulses)
        if qa:export(ROOT/'convergence.csv',qa)
        if waves:export(ROOT/'waveforms.csv',waves)
    manifest=dict(controller_sha256=digest(fp),inputs=inputs(),
         primary=asdict(FINE),comparison=asdict(MAIN),grid_fine=grid(True)[-1],grid_coarse=grid(False)[-1],
         data={p.name:digest(p)for p in [ROOT/q for q in ('stationary.csv','signed.csv','branches.csv','pulse.csv','convergence.csv','waveforms.csv')]},
         scripts={p.name:digest(p)for p in [CODE/q for q in ('frozen_source.py','radial_transfer.py','pulse.py','experiment.py')]},
         python=sys.version,numpy=np.__version__)
    (ROOT/'manifest.json').write_text(json.dumps(manifest,indent=1)+'\n')
if __name__=='__main__':
    if '--measure' not in sys.argv:before()
    if '--freeze' not in sys.argv:collect()
