"""Check the angular integral, radial propagation and receiver noise.
Compare with the separate stationary horizon integral after propagation.
"""
from experiment import *
import mpmath as mp
import scipy
from flint import __version__ as flint_version
from richardson import to_mp, direct,nodes
import importlib.util

def parse_csv(name):
    with (ROOT/name).open(encoding='utf8')as f: return list(csv.DictReader(f))

def angular_integral(tag,a,r,n=96):
    # Independent check of radial force extraction: direct rational angular integral
    # on a finite sphere, without the analytic moment expansion or denominator series.
    data,_=payload(tag,'force')
    u=acb(0,a);P=[u**i for i in range(42)]
    X=[acb(r)**(-i) for i in range(41)]
    tab=[acb()for i in range(44)]
    for i,j,k,q in data['terms']:
        tab[j]+=fmpq(q)*X[i]*P[k]
    f=acb_poly(tab);v=acb(0)
    for t,w in gl(n,ctx.prec):
        y=2*t-1
        v+=2*w*(1-y*y)*(1+y)**2*f(y)/(1+(a*y/r)**2)**data['power']
    return r**5*fmpq(21,64*(3 if tag=='HPZ' else 6))*v

def independent_D(c):
    # Integrate reduction of order directly using a completely separate backend.
    a=to_mp(c.a);d=mp.sqrt(1-a*a)
    es=[]
    for rad in [c.r0,arb('2.32'),arb('2.85')]:
        x=to_mp(rad)-1
        D=7*(x+1j*a)*mp.quad(lambda t:
           mp.exp((-3j*a/d)*mp.log((t-d)/(t+d)))/((t*t-d*d)**3*(t+1j*a)**2),
           [x,x+mp.mpf('.5'),mp.inf])
        check=acb(arb(mp.nstr(D.real,60)),arb(mp.nstr(D.imag,60)))
        es.append(float(abs(check-c.green(rad)[1]).upper()))
    return max(es)

def independent_W(c,j,Ls=(128,768,4096)):
    # Independent multiple-precision, real-radius marching implementation, original
    # sibling code's main() is never invoked. No tables or precomputed data read.
    modpath=CODE/'radial.py'
    spec=importlib.util.spec_from_file_location('independent_radial_check',modpath)
    md=importlib.util.module_from_spec(spec);spec.loader.exec_module(md)
    rows=[]
    pnodes=nodes(c)
    a=to_mp(c.a);d=mp.sqrt(1-a*a);rp=1+d;P=3j*a;r=to_mp(c.match)
    for LL in Ls:
        for sg in (1,-1):
            L=LL*sg;O=-1j/mp.mpf(L);tau=O/abs(O)
            lam=md.spectral(3,3,a,O,11)
            xr=mp.mpf(56)
            q,qp=md.infinity(tau*xr,O,a,P,lam,88)
            while xr>abs(O)*r:
                xx=max(xr*mp.mpf(7)/8,xr-(xr-abs(O)*rp)/6,abs(O)*r)
                q,qp=md.advance(tau*xr,xx/xr-1,q,qp,O,a,P,lam,70)
                xr=xx
            h=r-rp
            f=[d+1j*a]
            for nn in range(1,200):
                k=nn-1
                v=(k*(k+5+4*O*rp)+4-lam+10*O*rp)*f[-1]
                if nn>=2:v+=2*O*(nn+3)*f[-2]
                f.append(-v/(2*nn*(d*(nn+2)+P+2*rp*O)))
            U=mp.polyval(f[::-1],h)
            dU=mp.polyval([i*f[i] for i in range(199,0,-1)],h)
            W=O**2*((r*r-2*r+a*a)*(U*qp/r-dU*q)-(4*(r-1)+2*P+2*O*(r*r+a*a))*U*q)
            _,J,_=direct(c,pnodes,L)
            full,B,qa=solve(c,[1/L],FINE,True)
            Werr=abs(1-qa['W'][0,0]/complex(W))
            Jerr=max(abs(qa['J'][0,0,k]-cmplx(J[k])) for k in range(3))
            rows.append(dict(j=j,L=L,W_relative=Werr,J_absolute=Jerr))
    return rows,digest(modpath)

def signal_cost(ref_length):
    def env(k):
        return sum(2*w*(-4*t*t/(1-t*t)).exp()*(t*k).cos()for t,w in gl(128,ctx.prec))
    tab=parse_csv('branches.csv')
    values={}
    for k in [.5,1.,2.]:
        values[k]=[]
        for sg in [1,-1]:
            L=int(ref_length/k)
            r=next(r for r in tab if r['profile']=='broad'and int(r['spin_offset'])==0 and int(r['k'])==1 and int(r['sign'])==sg and int(r['L'])==L)
            values[k].append(abs(complex(float(r['ref_re']),float(r['ref_im'])))*k**3*float(env(k)))
    s2=lambda k:sum(x**-2 for x in values[k])
    # Independent equal additive noise on the raw target spectrum in each signed sample.
    # The reference values are taken as known for this idealized comparison only.
    return dict(L=ref_length,
        ref_half_over_one=[x/y for x,y in zip(values[.5],values[1.])],
        ref_two_over_one=[x/y for x,y in zip(values[2.],values[1.])],
        idealized_target_sd_ratio_half_one=np.sqrt((16*s2(.5)/s2(1.)+1)/9),
        idealized_target_sd_ratio_one_two=np.sqrt((16+s2(2.)/s2(1.))/9))

def run():
    m=json.loads((ROOT/'manifest.json').read_bytes())
    for keygroup in ('scripts','data'):
        assert all(digest((CODE if keygroup=='scripts' else ROOT)/path)==sig for path,sig in m[keygroup].items())
    fp,rec=frozen()
    assert digest(fp)==m['controller_sha256']
    assert all(rec[key(j,p)]['controls']==setup(j,p).freeze()['controls']for j,p in testset())
    A=[];D=[];W=[]
    for j in (-1,0,1):
        c=setup(j);c.response()
        for r in [c.rp,arb('2.08'),arb('3.4'),arb(7)]:
            for k,tag in enumerate(TAGS):
                actual=angular_integral(tag,c.a,r)
                e=abs(actual-c.source(r)[k])/max(1,abs(actual))
                A.append(float(e.upper()))
        D.append(independent_D(c))
        if j==0:
            rows,sig=independent_W(c,j)
            W.extend(rows)
    export(ROOT/'ode_crosscheck.csv',W)
    assert max(A)<1e-38 and max(D)<1e-30
    assert max(row['W_relative'] for row in W)<1e-10
    assert max(row['J_absolute']for row in W)<1e-8
    metrics=dict(max_relative_direct_angular=max(A),max_absolute_direct_D=max(D),
        max_W_relative=max(row['W_relative']for row in W),
        max_J_absolute=max(row['J_absolute']for row in W),
        independent_outgoing_code_sha256=sig,
        cost=signal_cost(512),scipy=scipy.__version__,flint=flint_version,
        mpmath=mp.__version__,production_integrity=True)
    # Read separate stationary quadrature only here, after all generated data have been sealed.
    old=json.loads((ROOT/'measured.json').read_bytes())
    st=parse_csv('stationary.csv')
    dr=[]
    for j in (-1,0,1):
        keyrow=next(row for row in st if row['profile']=='broad'and int(row['spin_offset'])==j)
        compare=next(row for row in old['records']if abs(float(arb(row['chi']))-float(keyrow['chi']))<1e-14)
        for name,k in [('HPZ','p'),('PPN','m')]:
            target=complex(float(arb(compare[k][0])),float(arb(compare[k][1])))
            val=complex(float(keyrow[name+'_re']),float(keyrow[name+'_im']))
            dr.append(abs(target-val))
    metrics['posthoc_max_complex_dc_difference_at_csv_precision']=max(dr)
    assert max(dr)<2e-13
    (ROOT/'verification.json').write_text(json.dumps(metrics,indent=2)+'\n')
    print(json.dumps(metrics,indent=1))
if __name__=='__main__':run()
