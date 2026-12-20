"""Build and verify the differential syzygy of the linearized stationary Ricci
tensor and the ingoing Weyl projection on the Kerr background. Entirely rational.
x=r−M, M=1. Only m=2 here. Amplitude factors r^d, plus angular-index weights.
"""
from regular import *
from functools import lru_cache
R=fl.fmpq
def radialL(v,e,sign=1):
    # F has r^e factored (e=d-2). S^(m/2) was canceled in curv.
    return (ds*v.dr(e).dr(e-1)+(6*(1-z)+4*a)*v.dr(e)+(s*v.dy()).dy()+2*v-4*(1-sign*c)*(1-sign*c)*v/s).norm()
def linear(h,d,sign=1):
    ell={0:tensor.bg}
    tensor.extend(ell,1,h,[zero]*4,d,2)
    y=tensor.calc(ell,1,d,2)[0]
    r=1;W=tensor.W
    def dd(i,j,k,l):
        de=d+W[i]+W[j]
        return tensor.der(tensor.der(h[i][j],de,k,2),de+W[k]-1,l,2)
    def row(i,j):
        v=(dd(r,j,i,r)+dd(i,r,j,r)-dd(r,r,i,j)-dd(i,j,r,r))/2
        for s1,s2 in ((0,1),(1,0)):
            G=ell[s1][3];h0=ell[s2][4]
            for k in I:v+=G[k][i][r]*h0[k][r][j]-G[k][i][j]*h0[k][r][r]
        return v.norm()
    e=[-sign*a*s,zero,-s,Rat(sign)]
    f=((one-sign*a*c)*(one-sign*a*c)*si*si/4*sum((e[i]*e[j]*row(i,j)for i in I for j in I if e[i]and e[j]),zero)).norm()
    return f,y
def sourcebasis(y,d,sign=1):
    e=[-sign*a*s,zero,-s,Rat(sign)]
    x0=y[1][1]
    y0=sum((e[i]*y[i][1]for i in I),zero).norm()
    z0=sum((e[i]*e[j]*y[i][j]for i in I for j in I),zero).norm()
    return [k.norm() for k in (x0,y0,z0,x0.dy(),y0.dy(),y0.dr(d-2),z0.dr(d-2),x0.dy().dy(),y0.dr(d-2).dy(),z0.dr(d-2).dr(d-3))]
def trial(i,j,power,lat,sign=1):
    h=tensor.sym(lambda b,t:Rat(Y**lat) if (b,t)==(i,j)else zero)
    f,y=linear(h,power,sign)
    return sourcebasis(y,power,sign)+[radialL(f,power-2,sign)]
def samples(values):
    # generic deterministic algebra tests. q is a spare input, always power 0.
    def ev(v):
        z,c,u=map(R,values)
        return v.p(z,c,u,R(0))*(1-c*c)**v.k[0]*(1-u*u*z*z*c*c)**v.k[1]*(1-2*z-u*u*z*z)**v.k[2]
    return ev
def selectrows():
    ev=samples(('1/5','2/9','1/3'))
    hs=[(i,j) for i in I for j in range(i,4)]
    tests=[(i,j,kk,ll) for h in range(5)for kk in range(h+1)for ll in (h-kk,)for i,j in hs]
    ans=[];R0=[]
    for sub in tests:
        raw=trial(*sub)
        row=[ev(t)for t in raw]
        if fl.fmpq_mat(R0+[row[:10]]).rank()>len(ans):
            ans.append(sub);R0.append(row[:10]);print(sub)
        if len(ans)==10:break
    print('rank',len(ans))
    assert len(ans)==10
    def sv(vals):
        e=samples(vals)
        tb=fl.fmpq_mat([[e(t)for t in trial(*line)]for line in ans])
        ar,r=tb.rref()
        assert r==10
        print(vals,[ar[j,10]for j in range(10)])
    for v in [('1/5','2/9','1/3'),('1/6','2/9','2/5')]:sv(v)
    (here/'jets.json').write_text(json.dumps(ans))
if __name__=='__main__' and '--sample' in sys.argv:
    initialize()
    selectrows()


@lru_cache(None)
def op(sign):
    return [Rat(ctx.from_dict({(k,h,k,0):R(c)for k,h,c in row})*(1-sign*U*Y*Z)**3,(0,-3,0))/4
        for row in json.loads((here/f'operator{sign}.json').read_text())]
def combo(raw,sign):return sum((v*e for v,e in zip(op(sign),raw)),zero).norm()
def proof():
    initialize();n=0
    # Independent trial functions r^p y^q in each symmetric component with S^1 e^{2ψ}.
    # Around a generic point this spans the arbitrary order-4 jet (total order <=4).
    for i in I:
        for j in range(i,4):
            for p in range(5):
                for q in range(5-p):
                    for sign in [1,-1]:
                        a0=trial(i,j,p,q,sign)
                        v=combo(a0,sign)-a0[-1]
                        assert not v,(i,j,p,q,sign,v)
                        n+=1
    stamp('operator exact on all jets',n)

