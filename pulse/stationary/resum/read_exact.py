"""Final all-spin ordinary x^-3 readout. No spin expansion used. Only the first
nine radial steps are needed because the proper radial particular is known.
No dependence on the higher-spin check except upstream conjecture construction,
whose solution has separately been verified as a full polynomial identity.
"""
from pathlib import Path
import os,sys,json
here0=Path(__file__).resolve().parent
sys.path.insert(0,str(here0.parent/'ing'))
os.environ['NS']='16';os.environ['DK']='9';os.environ['NG']='9'
from high import *
import geometric as geo
sg=g0.sig
# This computation is formal in radius only; at fixed z^n no spin deficit is discarded.
assert D==9
orig_trim=g0.trim
def onlyrad(v):
    a=v%g0.M if v and v.degrees()[0]>D else v
    assert not a or a.degrees()[2]<=D, a.degrees()
    return a
g0.trim=onlyrad
def scalar(v):
    assert not v.b and all(a==y==j==0 for a,y,k,j in v.p.monoms())
    d={int(k):str(w) for (a,y,k,j),w in v.p.terms()}
    return d
def proper(sgn):
    d=json.loads((here0/('proper'+str(sgn)+'.json')).read_bytes())['V']
    v=F(ctx.from_dict({(i,y,t,0):R(w)for i,y,t,w in d['terms']if i<=D}))/sg**d['power']
    # no extra S factor: the suppressed m=+2 product canceled the angular denominators
    def avg(v):
        assert v.b==0
        return sum((r*F(ctx.from_dict({(i,0,t,0):R(2,y+1)}))for(i,y,t,n),r in v.p.terms() if not y%2),zero)
    ang=(1+sgn*c)**2
    q=avg(ang*v)/avg(ang*ang)
    assert all(k<=i for i,y,k,n in q.p.monoms())
    assert not any(deg0(q,j)for j in range(5))
    return q
def pair_read():
    vals=json.loads((here0/'regular_pair.json').read_bytes())
    def one(i,j):
        ds,p=vals[4*i+j]
        assert not p[2] and p[1]<=0
        assert all(k<=n for n,y,k,b,q in ds)
        v=F(ctx.from_dict({(n,y,k,b):R(q)for n,y,k,b,q in ds if n<=D}),p[0])
        return v/sg**(-p[1])
    pair=(sym(one),[zero]*4)
    # Leading coefficients and normalization are exact on the full ruler.
    q={0:g0.bg}
    for i,v,d,m in [(1,h20,2,0),(2,h2020,4,0),(3,h22,2,2),(4,pair,4,2)]:
        extend(q,i,*v,d,m)
        assert no(calc(q,i,d,m)),i
    v=geo.readout(q,2)[1]
    for l in range(2,5):assert not deg0(v.get(l,zero),4-l)
    return pair
def shift5(F0):
    # F0 normalized with r^4; r=x+1. Q^1 denotes ln r. Return x^-5 at L=ln x =0.
    a=geo.shifted(ord0(F0,3,0),4); b=geo.shifted(ord0(F0,3,1),4)
    lr=sum((R((-1)**(j+1),j)*z**j for j in range(1,10)),zero)
    return deg0(a+b*lr,9)
def build(force=zero):
    pair=pair_read()
    import high
    def background_jet():
        q={0:g0.bg}
        for i,field,d,m in [(1,h20,2,0),(2,h2020,4,0),(3,h22,2,2)]:
            extend(q,i,*field,d,m)
            assert no(calc(q,i,d,m))
        return q
    high.check0=background_jet
    q,h,out,lg=formal(pair,offset=force)
    meter,cal=measure_candidate(q,out,lg)
    tab=geo.readout(q,3,512*u*u/81)
    assert not any(deg0(tab[2].get(l,zero),6-l)for l in range(3,7))
    assert not deg0(tab[2][2],4)  # log was stored separately
    f=plus(cal,scale(lg,F(Q)))
    c0=projection(f,6,sg=1)/4
    assert not c0-projection(f,6,sg=-1)/4
    v=proper(1);assert not(v-proper(-1))
    alpha=512*u*u/81; K=-16*u*(1-3*u*u)/15
    ps=L2(c0-v,6)
    assert not (ps.p.degrees()[0]>4 or ps.p.degrees()[3]),str(ps)
    # Subtract the polynomial particular by triangular inversion, leaving r^0 free.
    pol=zero
    for i in range(4):
        k=4-i
        step=deg0(ps-L2(pol,6),i)*z**i/(k*(k+5))
        pol+=step
    assert not (ps-L2(pol,6)-5*alpha*z**4),str(ps-L2(pol,6))
    assert not shift5(pol)
    assert not deg0(ord0(c0,3,1),4)-alpha
    assert not deg0(ord0(c0,3,1),9)+2*K*alpha
    # In the x basis at order x^-5, the continued *growing* wave contributes c'_5.
    # K multiplies [2(log(2d)+gamma+Re ψ(3+2u/d)−3/2)−73/20] in the odd part of R'.
    c5prime=-u*(9*u**4-58*u**2+13)/3
    delta0=shift5(v)-shift5(c0)
    P=meter+delta0+alpha*c5prime
    P0=P-K*alpha*R(73,20)
    assert all(k%2 for (n,y,k,t)in P.p.monoms()),str(P)
    pol=-F(R(13492,1323))+R(38685676,1964655)*u*u-R(1182148672,280945665)*u**4
    assert not(P0-K*pol),str(P0-K*pol)
    print('complete polynomial',P0)
    for f0 in (c0,v,tab[2][2]):
        assert all(k<=i and k<=D for i,y,k,t in f0.p.monoms())
    return dict(physicalTrial=scalar(meter),projectedTrial=scalar(shift5(c0)),V=scalar(shift5(v)),regularAdjustment=scalar(delta0),tail=scalar(c5prime),
                difference=scalar(P),oddNumerator=scalar(P0),kinetic=scalar(K),oddRatio=scalar(pol),alpha=scalar(alpha))
if __name__=='__main__':
    v=build()
    shifted=build(u+2*u**3)
    assert shifted['physicalTrial']!=v['physicalTrial']
    assert shifted['difference']==v['difference']
    (here0/'readout.json').write_text(json.dumps(dict(reference=v,changed=shifted),indent=1))
