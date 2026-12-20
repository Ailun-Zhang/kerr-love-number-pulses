"""Conditioning and altered-input controls. Run after experiment.py. One thread."""
from experiment import *
from copy import copy
rho=1e-3

def two(x):
    a,b=x
    return -2*a+b,-2*a-b

def fmtgain(z):
    return [z.real,z.imag]

def conds(case,key):
    dc=orientations(case.dc)
    p,m=case.dc[:2]-np.array(list(map(cmplx,case.raw)))
    c,d=two((p,m))
    out=dict(profile=key,r1=float(case.r1),r2=float(case.r2),shell_a=float(case.ha),shell_b=float(case.hb),
             kappa=float(case.kappa),C_static=dc[0].real,D_static=dc[1].real,
             calibration_HPZ_re=p.real,calibration_HPZ_im=p.imag,
             calibration_PPN_re=m.real,calibration_PPN_im=m.imag,
             calibration_C_re=c.real,calibration_C_im=c.imag,
             calibration_D_re=d.real,calibration_D_im=d.imag)
    # Each entry provides |bias C| <= eta BC, |bias D| <= eta BD. These are sufficient bounds.
    def budget(name,bc,bd):
        available=rho*abs(dc[1].real)-abs(dc[0].real)
        out[name+'_BC']=bc;out[name+'_BD']=bd;out[name+'_eta']=max(0,available)/(bc+rho*bd)
    budget('common_real',abs(c.real),abs(d.real))
    budget('common_complex',abs(c),abs(d))
    budget('leg_real',*(2*[2*abs(p.real)+abs(m.real)]))
    budget('leg_complex',*(2*[2*abs(p)+abs(m)]))
    # Independent distortions of the two basis coefficients, before their radial summation.
    budget('basis_complex',*(2*[2*abs(case.contrib[0]).sum()+abs(case.contrib[1]).sum()]))
    # Independent pointwise relative errors applied after differentiation to the raw radial control.
    for kind,op in [('radial_real',lambda z:abs(z.real)),('radial_complex',abs)]:
        b=[sum(op(row[2]*row[3]) for row in seq)for seq in (case.sensC,case.sensD)]
        budget(kind,*b)
    budget('leg_radial_complex',*(2*[sum(abs(w)*(2*abs(h)+abs(j))for _,_,h,j,w in case.sensMode)]))
    out['peak_control_C']=max(abs(z)for _,_,z,_ in case.sensC)
    out['peak_control_D']=max(abs(z)for _,_,z,_ in case.sensD)
    out['peak_HPZ'],out['peak_PPN']=case.peak[:2]
    out['max_W_defect']=case.matrix_error
    return out

def finite_gain(c,L,tag):
    # Preserve the exact same outgoing wave computation but split off the raw
    # contributions, which occupy distinct quadrature blocks.
    ce=copy(c)
    n=c.nh+40+c.ns
    raw=np.zeros_like(c.weights[:,:2])
    raw[:n,:]=c.weights[:n,:2]
    ce.weights=np.column_stack((c.weights,raw))
    ce.dc=np.r_[c.dc, np.array(list(map(cmplx,c.raw)))]
    k,v,iv,wt,qa=grid(True)
    X,_=solve(ce,np.r_[k/L,-k/L],FINE)
    p,m=np.split(X,2)
    M=(15./4)*(wt@((p+m)/2))
    # Re M equals the measured template before reference division.
    # Multiplying the +m input by z changes the real reading by Re(z M).
    C,D=two(M[:2])
    hp,pp=M[:2]-M[3:]
    c0,d0=two((hp,pp))
    remaining=rho*abs(D.real)-abs(C.real)
    bound=lambda bc,bd:max(0.,remaining)/(bc+rho*bd)
    leg=2*abs(hp)+abs(pp)
    R=dict(profile=tag,L=L,C_ref=C.real/M[2].real,D_ref=D.real/M[2].real,
           calibrated_ratio=C.real/D.real,shell_gain_C=c0.real,shell_gain_D=d0.real,
           raw_C=(C-c0).real,raw_D=(D-d0).real,
           allowable_common_real=bound(abs(c0.real),abs(d0.real)),
           allowable_independent_complex=bound(leg,leg))
    for eta in [1e-3,1e-4,1e-5,1e-6]:
        z=C+eta*c0;u=D+eta*d0
        R['ratio_gain_1e'+str(int(np.log10(eta)))]=z.real/u.real
    return R

def hidden(c,eps):
    # Add a regular static Hertz shell of known unit exterior decay entirely inside
    # r0, after fixing all controls. The seed and coefficients at r>=r0 remain untouched.
    lo=arb('1.96');hi=arb('2.0')
    assert c.rp<lo<hi<c.r0 and c.basis=='hertz'
    tmp=copy(c);tmp.ha,tmp.hb=lo,hi
    gls=gl(c.horder,ctx.prec)
    amp=lambda s:(c.kappa*(4-1/(s*(1-s)))).exp()
    mass=sum(w*amp(s)for s,w in gls)
    v=acb(0);u=acb(0);ref=c.coef[2]
    for s,w in gls:
        r=lo+(hi-lo)*s
        y=tmp.shapes(s,r,amp(s),mass)
        a=sum(e*f for e,f in zip(y,ref))
        v-=eps*w*(hi-lo)*c.geom(r)[2]*(r-1+c.u)*a/7
    return v

def run():
    path,records=frozen()
    a=[];b=[];jumps=[]
    for name in PROFILES:
        c=setup(0,name,True)
        ctrl=c.freeze();assert ctrl==records[key(0,name)]
        c.response()
        a.append(conds(c,name))
        if name=='broad':
            for eps in [acb(arb('0.1')),acb(arb('-0.125'),arb('0.0625'))]:
                inj=hidden(c,eps)
                assert c.freeze()==ctrl
                delta=float(abs(inj-eps).upper())
                assert delta<1e-13,delta
                jumps.append(dict(requested=precstr(eps),measured=precstr(inj),defect=delta,identity_of_exterior_control=True))
            (ROOT/'hidden.json').write_text(json.dumps(dict(controller_sha256=digest(path),
                  radius=[1.96,2.00],changes=jumps),indent=1)+'\n')
        print(name,'coherent, channel, pointwise',*[a[-1][k] for k in
              ('common_real_eta','leg_complex_eta','radial_complex_eta')],flush=True)
        export(ROOT/'conditioning.csv',a)
        if name in PROD:
            for L in PULSES:
                b.append(finite_gain(c,L,name));export(ROOT/'finite_gain.csv',b)
                print('gain',name,L,b[-1]['allowable_common_real'],b[-1]['allowable_independent_complex'],flush=True)
if __name__=='__main__':run()
