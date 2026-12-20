"""Independent consistency tests of generated records. No data are fitted here."""
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad

root=Path(__file__).resolve().parents[1]
data=root/'build'/'data'
ref=root/'snapshots'
report={}
def rows(name,base=data):
    with (base/(name+'.csv')).open(encoding='utf8') as f:
        return list(csv.DictReader(f))
def load(name):
    return json.loads((data/(name+'.json')).read_bytes())
def numeric(name,val,lo,hi):
    val=float(val)
    if not lo<=val<=hi:
        raise AssertionError((name,val,lo,hi))
    report[name]=val
def save():
    report['snapshot_byte_matches']={f.name:(data/f.name).read_bytes()==f.read_bytes()
        for f in sorted(ref.iterdir()) if f.name not in ('convergence.csv','convergence_all.csv') and (data/f.name).is_file()}
    report['snapshot_byte_matches']['convergence_all.csv']=(data/'convergence.csv').read_bytes()==(ref/'convergence_all.csv').read_bytes()
    out=json.dumps(report,indent=2,allow_nan=False)
    (root/'build'/'checks.json').write_text(out+'\n',encoding='ascii')
    print(out)
def sample(name,**fields):
    r=[t for t in rows(name) if all(t[k]==str(v) for k,v in fields.items())]
    if len(r)!=1: raise ValueError((name,fields,len(r)))
    return r[0]
def cplx(r,name):
    return complex(float(r[name+'_re']),float(r[name+'_im']))
def mid(s):
    v=s.strip('[] ').split()[0]
    return 0. if v=='+/-' else float(v)
def stationary():
    vals=load('measured')['records']
    assert len(vals)==8
    numeric('max_static_complex_bound',max(max(t) for t in load('checked')['eight_pair_errors']),0,2e-39)
    numeric('stationary_D_star',mid(vals[3]['D']),14.01153699,14.01153700)
    numeric('stationary_C_star',mid(vals[3]['C']),-1.6e-54,1.6e-54)
    p,m=[complex(*map(mid,vals[3][k])) for k in ('p','m')]
    numeric('complex_winding_test',4*abs(p)**2-abs(m)**2,-154,-152)
    q22=load('finite22')
    assert len(q22)==8
    deltas=[]
    for r in q22:
        a=float(r['chi']);z=a*a
        value=512*math.pi*z/(81*math.tanh(2*math.pi*a/math.sqrt(1-z)))
        deltas.append(abs(value-mid(r['real'])/mid(r['kappa'])))
    numeric('max_quad_ratio_error',max(deltas),0,3e-13)
    r=q22[3]
    numeric('quad_threshold',mid(r['norm']),6.21513072,6.21513075)
    numeric('gain_free_quad_ratio',mid(r['real'])*mid(r['kappa'])/mid(r['quadratic'])**2,.183602,.183604)
    broad=sample('stationary',profile='broad',spin_offset=0)
    numeric('real_raw_aligned',float(broad['raw_C_re']),-5.03889,-5.03887)
    numeric('real_raw_orthogonal',float(broad['raw_D_re']),37.6084,37.6086)
    numeric('max_DC_closure',max(abs(cplx(t,j)-cplx(t,'raw_'+j)-cplx(t,'cal_'+j)) for t in rows('stationary') for j in ('C','D')),0,1e-9)
    numeric('max_complex_cutoff_spread',max(abs(cplx(t,j)-cplx(broad,j)) for t in rows('stationary') if t['spin_offset']=='0' for j in ('C','D')),0,5e-12)
    shifts=load('hidden')['changes']
    assert len(shifts)==2 and all(t['identity_of_exterior_control'] for t in shifts)
    numeric('max_hidden_source_defect',max(t['defect'] for t in shifts),0,6e-29)
    w=sample('weak_form',channel='C',L=512)
    numeric('direct_integral_budget',w['abs_integral_direct'],226000,227000)
    numeric('weak_integral_budget',w['abs_integral_weak'],89.30,89.40)
    numeric('weak_strong_max_difference',max(float(t['absolute_J_difference']) for t in rows('weak_form')),0,1e-21)
    numeric('outer_aligned_control',sample('conditioning',profile='outer')['calibration_C_re'],914.48,914.50)
def records():
    dr=rows('pulse')
    broad=[r for r in dr if r['profile']=='broad']
    qa=[r for r in rows('convergence') if r['profile']=='broad']
    expected={(i,L) for i in (-1,0,1) for L in (4096,16384,65536,262144,1048576)}
    for table in (broad,qa):
        assert len(table)==15 and {(int(r['spin_offset']),int(r['L'])) for r in table}==expected
    report['broad_resolution_cases']=len(qa)
    numeric('max_scaled_wave_change',max(float(t[k]) for t in qa for k in ('max_wave_C','max_wave_D')),0,3e-6)
    numeric('max_matched_change',max(float(t['max_window_diff']) for t in qa),0,1e-10)
    x=[row for row in rows('pulse',ref) if row['profile']=='broad']
    numeric('max_archive_readout_difference',max(abs(float(i[k])-float(j[k])) for i,j in zip(broad,x,strict=True) for k in ('C_ref','D_ref','CD')),0,1e-10)
    numeric('short_C_below',sample('pulse',profile='broad',spin_offset=-1,L=4096)['C_ref'],-.010025,-.010024)
    numeric('long_C_below',sample('pulse',profile='broad',spin_offset=-1,L=262144)['C_ref'],.10572,.10574)
    t,y,u=np.loadtxt(data/'nullwave.csv',delimiter=',',skiprows=1).T
    reftrace=np.loadtxt(ref/'nullwave.csv',delimiter=',',skiprows=1).T
    numeric('max_trace_difference',np.max(np.abs(np.vstack((t,y,u))-reftrace)),0,1e-6)
    ok=np.abs(t)<1
    x=t[ok]; y=y[ok];u=u[ok]; a=x*x; f=np.exp(-4*a/(1-a))
    f3=32*x*(3-a-15*a*a-3*a**3)*f/(1-a)**6
    f4=32*(3+3*a-106*a*a+78*a**3+135*a**4+15*a**5)*f/(1-a)**8
    def corr(v):return np.dot(y,v)/np.linalg.norm(y)/np.linalg.norm(v)
    numeric('critical_peak',np.max(abs(y)),.4719,.4721)
    numeric('correlation_f3',corr(f3),-.01717,-.01714)
    numeric('correlation_f4',corr(f4),-.99954,-.99952)
    numeric('critical_matched_independent',np.dot(y,f3)/np.dot(u,f3),-.00042092,-.00042089)
    numeric('noise_prefactor',15/(4*np.sqrt(np.trapezoid(f3*f3,x))),.08953,.08955)
    for order in (2,3):
        z=np.linspace(-1,1,2**16,endpoint=False)
        pad=np.zeros(len(z)*16)
        mask=np.abs(z)<1; zz=z[mask]**2
        pad[:len(z)][mask]=np.exp(-4*zz/(1-zz))
        k=np.fft.rfftfreq(len(pad),2/len(z))*2*np.pi
        power=np.abs(np.fft.rfft(pad))**2
        sel=k<500
        weights=power[sel]*k[sel]**(2*order)
        q=np.pi*np.dot(weights,k[sel])/sum(weights)
        numeric('pi_kbar_'+str(order),q,*((16.3109,16.3111) if order==2 else (25.8360,25.8362)))
def signs():
    def ft(k):return quad(lambda x: 2*math.cos(k*x)*math.exp(-4*x*x/(1-x*x)),0,1,epsabs=1e-13,epsrel=1e-13)[0]
    def raw(i,L,sg):
        return sample('branches',profile='broad',spin_offset=i,L=L,k=1,sign=sg)
    def pair(i,L,a):
        return sum((-2*cplx(r,'HPZ')+a*cplx(r,'PPN'))/cplx(r,'ref') for r in (raw(i,L,1),raw(i,L,-1)))/2
    def price(k):
        return sum((k**3*ft(k)*abs(cplx(raw(0,int(512/k),sg),'ref')))**-2 for sg in (-1,1))
    def sd(ks,ws):
        return math.sqrt(sum(v*v*price(k) for k,v in zip(ks,ws,strict=True))/price(1))
    numeric('noise_half_one',sd([.5,1],[4/3,-1/3]),10.39,10.41)
    numeric('noise_one_two',sd([1,2],[4/3,-1/3]),1.33,1.34)
    numeric('noise_three',sd([1,2,4],[64/45,-20/45,1/45]),1.42,1.43)
    errs=[]; ode=[]
    for i in (-1,0,1):
        for a,label in ((1,'C'),(-1,'D')):
            y,z,w=(pair(i,L,a) for L in (512,256,128))
            for n,x in enumerate((y,(4*y-z)/3,(64*y-20*z+w)/45),1):
                row=sample('stencils',spin_offset=i,L=512,key=label,n=n)
                errs.append(abs(x.real-float(row['real'])))
                ode.append(float(row['direct_ode_abs_error']))
                if i==0 and label=='C':
                    numeric('bias_'+str(n),row['abs_bias'],*[None,(.0422,.0423),(2.10e-6,2.12e-6),(8.28e-10,8.30e-10)][n])
    numeric('max_raw_recovered_real_difference',max(errs),0,1e-10)
    numeric('max_ode_complex_difference_512',max(ode),0,1e-10)
    numeric('held_out_768',abs(float(sample('held_out',spin_offset=0,channel='C',L=768)['residual_re'])),5.68e-8,5.70e-8)
    r=sample('ratio',run=0,L=8192,mode='sph')
    numeric('two_emitter_one',r['one_error'],7.99e-5,8e-5)
    numeric('two_emitter_paired',r['both_error'],1.71e-7,1.73e-7)
    for L,lo,hi in ((128,.3232,.3234),(8192,.01193,.01195),(32768,.00374,.00376)):
        numeric('sphere_L2_'+str(L),sample('errors',a='0.8',L=L)['L2_real'],lo,hi)
if __name__=='__main__':
    stationary();records();signs();save()

