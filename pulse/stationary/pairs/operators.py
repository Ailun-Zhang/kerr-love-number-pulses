"""All-spin stationary vacuum radiative operator for even signed azimuths m.
Recover an unprojected Teukolsky forcing from the *linear* Ricci residual in the
same coordinates. Rational interpolation suggests a candidate operator only.
300 polynomial identities per m are the actual certificate, including m=0.
"""
import sys,os
from pathlib import Path
local=Path(__file__).resolve().parent
sys.path.insert(0,str(local.parent/'resum'))
from forcing import *
from cubic_source import pieces
def multS(x,n):return Rat(x.p,(x.k[0]+n,*x.k[1:]))
def L(v,e,sign,m):
    return (ds*v.dr(e).dr(e-1)+(6*(1-z)+2*m*a)*v.dr(e)+(s*v.dy()).dy()+2*v-(m-2*sign*c)*(m-2*sign*c)*v/s).norm()
def Flinear(h,d,sign,m):
    ell={0:tensor.bg}
    tensor.extend(ell,1,h,[zero]*4,d,m)
    y=tensor.calc(ell,1,d,m)[0]
    r=1;W=tensor.W
    def dd(i,j,k,l):
        de=d+W[i]+W[j]
        return tensor.der(tensor.der(h[i][j],de,k,m),de+W[k]-1,l,m)
    def row(i,j):
        v=(dd(r,j,i,r)+dd(i,r,j,r)-dd(r,r,i,j)-dd(i,j,r,r))/2
        for s1,s2 in ((0,1),(1,0)):
            G=ell[s1][3];h0=ell[s2][4]
            for k in I:v+=G[k][i][r]*h0[k][r][j]-G[k][i][j]*h0[k][r][r]
        return v.norm()
    e=[-sign*a*s,zero,-s,Rat(sign)]
    f=((one-sign*a*c)*(one-sign*a*c)*si*si/4*sum((e[i]*e[j]*row(i,j)for i in I for j in I if e[i]and e[j]),zero)).norm()
    return multS(f,m//2-1),y
def sample(i,j,power,lat,sign,m):
    h=tensor.sym(lambda b,t:Rat(Y**lat) if (b,t)==(i,j)else zero)
    f,y=Flinear(h,power,sign,m)
    return sourcebasis(y,power,sign)+[multS(L(f,power-2,sign,m),1-m//2)]
def candidates(m,sign):
    rows=[];data0=[];labels=[]
    def vv(a,c):return samples((R(1,10),c,10*a))
    for power in range(5):
        for i in I:
            for j in range(i,4):
                values=sample(i,j,power,0,sign,m)
                val=[vv(R(1,7),R(2,9))(k) for k in values[:-1]]
                if fl.fmpq_mat(data0+[val]).rank()<=len(data0):continue
                rows.append(values);data0.append(val);labels.append((i,j,power))
        if len(rows)==10:break
    print(m,sign,'selected',labels,flush=True)
    assert len(rows)==10
    xx=[R(1,n)for n in range(3,12)]
    yy=[R(1,n)for n in range(5,16)]
    xinv=fl.fmpq_mat([[v**k for k in range(len(xx))]for v in xx]).inv()
    yinv=fl.fmpq_mat([[v**k for k in range(len(yy))]for v in yy]).inv()
    def solve(a,c):
        ev=vv(a,c)
        mat=fl.fmpq_mat([[ev(t)for t in row]for row in rows])
        v,r=mat.rref();assert r==10
        return [v[j,10]*(1+sign*a*c)**3*4 for j in range(10)]
    table=[[solve(a,c)for c in yy]for a in xx]
    vals=[]
    for i in range(10):
        mat=fl.fmpq_mat([[t[i]for t in v]for v in table])
        tab=xinv*mat*yinv.transpose()
        poly=ctx.from_dict({(k,l,k,0):tab[k,l]for k in range(len(xx))for l in range(len(yy))if tab[k,l]})
        assert poly.degrees()[0]<8 and poly.degrees()[1]<10,(i,poly.degrees())
        vals.append([[int(k),int(y),str(t)]for(k,y,_,_),t in poly.terms()])
    (local/f'op_{m}_{sign}.json').write_text(json.dumps(vals))
@lru_cache(None)
def tab(m,sign):
    return [Rat(ctx.from_dict({(k,h,k,0):R(c)for k,h,c in row})*(1-sign*U*Y*Z)**3,(0,-3,0))/4
        for row in json.loads((local/f'op_{m}_{sign}.json').read_text())]
def project(raw,m,sign):return sum((v*e for v,e in zip(tab(m,sign),raw)),zero).norm()
def exact(m):
    n=0
    for sign in (1,-1):
        candidates(m,sign)
        for i in I:
            for j in range(i,4):
                for p in range(5):
                    for q in range(5-p):
                        a0=sample(i,j,p,q,sign,m)
                        v=project(a0,m,sign)-a0[-1]
                        assert not v,(m,i,j,p,q,sign,v)
                        n+=1
    stamp('operator exact on all jets',m,n)
if __name__=='__main__':
    initialize()
    for m in [0,4,2]:exact(m)
