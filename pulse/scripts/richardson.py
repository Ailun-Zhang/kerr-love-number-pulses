"""High precision fixed-source signed branch check with held-out pulse length.
The outgoing factor, angular overlap and known envelope all cancel on each
individual sign. Only this frozen-control experiment has a common analytic
horizon pairing after cancellation. No full source fourth-order claim.
"""
from experiment import *
from experiment import key as case_key
import mpmath as mp
from fractions import Fraction
mp.mp.dps=67

def to_mp(x):
    return mp.mpf(x.mid().str(66,radius=False))

@lru_cache(None)
def eig(a_text,L,n):
    m=3;a=mp.mpf(a_text);w=mp.mpf(1)/L
    v=a*w;C=mp.matrix(n);D=mp.matrix(n)
    for i in range(n):
        k=i+m;D[i,i]=k*(k+1)-2;C[i,i]=mp.mpf(2*m)/(k*(k+1))
        if i:
            C[i,i-1]=C[i-1,i]=mp.sqrt(mp.mpf((k*k-m*m)*(k*k-4)))/(k*mp.sqrt(4*k*k-1))
    A=D-4*v*C-v*v*(C*C)
    return arb(mp.nstr(mp.eigsy(A,eigvals_only=True)[0]+v*v-2*m*v,65))

def nodes(c):
    # Rebuild without any zero-frequency subtraction. Direct arbitrary-precision
    # integral of the full force, including the horizon and the annular stress.
    rows=[]
    for v,w in gl(c.nh,ctx.prec):
        h=(c.r0-c.rp)*v**8
        r=c.rp+h; raw=c.source(r)+[acb(0)]
        rows.append((r,w*8*h/v,raw))
    rows.extend((r,w,total)for r,w,_,total in c.pairs)
    out=[]
    for r,w,f in rows:
        de,I,mu=c.geom(r);rs=r-1+de.log()+2*I
        out.append((r-c.rp,rs,[w*mu*z for z in f]))
    return out

def direct(c,row,L,modes=15,terms=196):
    s=acb(0,-arb(1)/L)
    d=c.d;rp=c.rp;P=3*c.u
    lam=eig(c.a.mid().str(66,radius=False),L,modes)
    cc=[d+c.u]
    for n in range(1,terms+1):
        k=n-1
        v=(k*(k+5+4*s*rp)+4-lam+10*s*rp)*cc[-1]
        if n>=2:v+=2*s*(n+3)*cc[-2]
        cc.append(-v/(2*n*(d*(n+2)+P+2*rp*s)))
    U=acb_poly(cc)
    J=[acb()for _ in range(3)]
    for y,rs,z in row:
        v=(2*s*rs).exp()*U(y)
        for k in range(3):J[k]+=z[k]*v
    return [(-2*J[0]+sign*J[1])/J[2]for sign in (1,-1)],J,lam

def averaged(c,row,L,**kw):
    plus=direct(c,row,L,**kw)[0];minus=direct(c,row,-L,**kw)[0]
    return [(x+y)/2 for x,y in zip(plus,minus)]

def number(x):
    return float(x.mid())if isinstance(x,arb)else float(x)
def signedrun():
    _,rec=frozen()
    high=[];held=[];ver=[]
    for j in (-1,0,1):
        c=setup(j,'broad');assert c.freeze()==rec[case_key(j,'broad')]
        c.response()
        row=nodes(c)
        dc=[(-2*c.dcal[0]+z*c.dcal[1])/c.dcal[2]for z in (1,-1)]
        # Stage one uses dyadic values only.
        lengths=[2**k for k in range(6,19)]
        vals={L:averaged(c,row,L)for L in lengths}
        for L in lengths[:-2]:
            a,b,d=vals[L],vals[2*L],vals[4*L]
            out=dict(spin_offset=j,chi=float(c.a),L=L)
            for key,k in [('C',0),('D',1)]:
                est=(4*b[k]-a[k])/3
                second=(4*d[k]-b[k])/3
                odd=abs(a[k]-dc[k]);ev=abs(est-dc[k])
                out.update({key+'_pair_1':number(a[k].real),key+'_pair_half':number(b[k].real),
                            key+'_R4':number(est.real),key+'_bias_1':number((a[k]-dc[k]).real),
                            key+'_bias_half':number((b[k]-dc[k]).real),
                            key+'_bias_R4':number((est-dc[k]).real),key+'_complex_R4_error':number(ev),
                            key+'_real_gain':number(abs((a[k]-dc[k]).real/(est-dc[k]).real)),
                            key+'_complex_gain':number(odd/ev),
                            key+'_ratio_diff':number(abs((a[k]-b[k])/(b[k]-d[k]))),
                            key+'_posterior_1':number(4*abs((a[k]-b[k]).real)/3),
                            key+'_posterior_R4':number(16*abs((est-second).real)/15)})
            high.append(out)
        # Freeze an independent interpolation prediction before evaluating L=768.
        # The weights follow solely from the nodes 1/L^2.
        h0=768;low=512;up=1024
        pred=[(7*vals[low][i]+20*vals[up][i])/27 for i in (0,1)]
        directheld=averaged(c,row,h0)
        Y,Z=paired(c,[1./h0],FINE)
        for i,key in enumerate(('C','D')):
            held.append(dict(spin_offset=j,chi=float(c.a),channel=key,L=h0,
                    predicted_re=number(pred[i].real),measured_re=number(directheld[i].real),
                    full_ode_re=Z[0,i].real,residual_re=number((directheld[i]-pred[i]).real),
                    complex_residual=number(abs(directheld[i]-pred[i])),
                    paired_bias_re=number((directheld[i]-dc[i]).real),
                    ode_complex_error=abs(Z[0,i]-cmplx(directheld[i]))))
        for L in [128,1024,4096,32768,131072]:
            Y,Z=paired(c,[1./L],FINE)
            alt=averaged(c,row,L,modes=10,terms=144)
            ver.append(dict(spin_offset=j,L=L,
                full_ode_complex_difference=max(abs(Z[0,i]-cmplx(vals[L][i]))for i in (0,1)),
                angular_horizon_complex_difference=max(number(abs(alt[i]-vals[L][i]))for i in (0,1))))
        print('Richardson',j,'held',held[-2],flush=True)
        export(ROOT/'richardson.csv',high);export(ROOT/'held_out.csv',held);export(ROOT/'richardson_qa.csv',ver)
if __name__=='__main__':signedrun()
