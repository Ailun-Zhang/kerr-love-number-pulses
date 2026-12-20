"""Test paired signed frequency stencils on a fixed, calibrated Kerr radial source.
All orders and frequency ratios are chosen before reading the outputs. No frequency fit.
"""
import os,sys,json,csv,math
from pathlib import Path
from fractions import Fraction
import itertools,numpy as np
here=Path(__file__).resolve().parents[1]

from richardson import frozen,setup,case_key,nodes,averaged,number,cmplx,paired,FINE,arb,ctx
def weights(xs):
    a=[math.prod([Fraction(y*y,y*y-x*x)for y in xs if y!=x]) for x in xs]
    assert sum(a)==1 and all(not sum(c*x**(2*n)for c,x in zip(a,xs))for n in range(1,len(xs)))
    return a
def ft(k):
    from scipy.integrate import quad
    def integrand(u):
        v=1+u*u
        return 2*np.cos(k*u/np.sqrt(v))*np.exp(-4*u*u)/v**1.5
    return quad(integrand,0,6,epsabs=1e-14,epsrel=1e-13)[0]
def gain(xs,ws):return np.linalg.norm([ft(1)*float(w)/(k**3*ft(k)) for k,w in zip(xs,ws)])
def evaluate(setup_name,spin_offset,lengths,check=True):
    _,rec=frozen()
    c=setup(spin_offset,setup_name)
    assert c.freeze()==rec[case_key(spin_offset,setup_name)]
    # Only exterior data determine the two control coefficients.
    r=nodes(c)
    original={L:averaged(c,r,L)for L in lengths}
    series=[]
    for ks in [[1],[1,2],[1,2,4],[1,2,4,8]]:
        ww=weights(ks)
        for L in lengths:
            if not all(L%k==0 and L//k in original for k in ks):continue
            P=[sum(original[L//k][j]*w.numerator/w.denominator for k,w in zip(ks,ww))for j in (0,1)]
            series.append((L,ks,ww,P))
    # Independent validation against both the direct radial solver and the DC limit.
    c.response()
    if check:
        omega=np.array([1/L for L in lengths])
        _,ref=paired(c,omega,FINE)
    dc=[(-2*c.dcal[0]+z*c.dcal[1])/c.dcal[2]for z in (1,-1)]
    for L,ks,ww,P in series:
        for j,key in enumerate(('C','D')):
            V,stat=P[j],dc[j]
            num=sum(float(w)*ref[lengths.index(L//k),j]for k,w in zip(ks,ww))if check else 0j
            err=abs(V-stat); rerr=abs(V.real-stat.real)
            oga=abs(num-cmplx(V))if check else 0
            yield dict(profile=setup_name,spin_offset=spin_offset,key=key,L=L,n=len(ks),terms='+'.join(map(str,ks)),noise_ratio=gain(ks,ww),real=number(V.real),
                       abs_bias=number(rerr),complex_bias=number(err),direct_ode_real=float(num.real),direct_ode_abs_error=float(oga))
if __name__=='__main__':
    target=here/'build'/'data'/'stencils.csv'
    lines=[]
    for i in [0,-1,1]:
        rows=list(evaluate('broad',i,[32,64,96,128,192,256,384,512,768,1024,1536,2048,3072,4096]))
        lines+=rows
        print(i,'max ODE difference',max(t['direct_ode_abs_error']for t in rows),flush=True)
        for d in rows:
            if d['key']=='C' and d['L']==512:print(d['n'],d['real'],d['abs_bias'],d['noise_ratio'],d['direct_ode_abs_error'],flush=True)
    with target.open('w',newline='',encoding='ascii')as o:
        k=csv.DictWriter(o,fieldnames=list(rows[0]),lineterminator='\n');k.writeheader();k.writerows(lines)
