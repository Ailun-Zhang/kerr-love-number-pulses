"""Reconstruct a rational representative of the calibrated H*P field from
its ingoing expansion using the four ingoing-ray coordinate conditions.
M=1, z=1/r, u=ia. q is a formal ln r during radial antiderivatives only.
"""
from pathlib import Path
import os,sys,json
here=Path(__file__).resolve().parent
num=int(os.environ.get('NS','8'))
depth=int(os.environ.get('DK','32'))
orig=here.parent/'ing'/'original'
sys.path.insert(0,str(orig))
sys.dont_write_bytecode=True
os.environ['KN_RADIAL_DEPTH']=str(depth)
os.environ['USE_Q']='0'
os.environ.pop('USE_U',None)
from geom import *
import geom as g0
ucut=U**(num+1)
def tr(p):
    if not p:return p
    d=p.degrees()
    if d[2]>num:p=p%ucut
    if d[0]>depth:p=p%M
    return p
g0.trim=tr
def part(w,slot,lower,upper):
    return F(ctx.from_dict({t:v for t,v in w.p.terms() if lower<=t[slot]<=upper}),w.b).norm()
R=f.fmpq
def loadmat(row):
    def elem(i,j):
        a=row[4*i+j]
        return F(ctx.from_dict({tuple(t[:4]):R(t[4]) for t in a[:-1]}),a[-1])
    return sym(elem)
def dump(w):
    return [[[int(k),int(y),int(j),int(b),str(c0)] for(k,y,j,b),c0 in v.p.terms()]+[int(v.b)]for row in w for v in row]
def pack(v):return sum((1 for a in v.p.terms()),0),tuple(v.p.degrees())
def primitive(v,k):
    d={}
    for (n,y,t,l),fac in v.p.terms():
        assert l<=1
        den=k-n
        if not den:
            assert not l
            terms=[(1,fac)]
        elif not l:terms=[(0,fac/den)]
        else:terms=[(1,fac/den),(0,-fac/(den*den))]
        for lg,val in terms:
            key=(n,y,t,lg)
            d[key]=d.get(key,0)+val
    return F(ctx.from_dict(d),v.b).norm()
def dr(a,k):return a.dr(k)+F(a.p.derivative(3),a.b)
def adv(a,k,i):
    if i==1:return dr(a,k)
    return der(a,k,i,2)
sg=1-u*u*z*z*c*c;aa=u*z;den=1/sg
bk=[[1-2*z*den,-unit,zero,-2*z*aa*s*den],[-unit,zero,zero,-aa*s],[zero,zero,-sg/s,zero],
    [-2*z*aa*s*den,-aa*s,zero,(1-aa**2-2*z*den*aa*aa*s)*s]]
def lie(Y):
    def elem(i,j):
        return sum((Y[t]*der(bk[i][j],W[i]+W[j],t,0)+adv(Y[t],5-W[t],i)*bk[t][j]+
                    adv(Y[t],5-W[t],j)*bk[t][i] for t in I),zero)
    return sym(elem)
def solve(H):
    db=H[1][1]/2; b=primitive(db,5)
    yv=p=zero
    for i in range(num+1):
        ey=((H[1][2]-der(b,5,2,2)-2*aa*c*p)*s/sg).norm()
        ep=((2*b-H[1][3]-2*aa*c*yv+aa*s*(H[1][0]+db))/sg/s).norm()
        yv,p=primitive(ey,4),primitive(ep,4)
    rr=primitive(H[1][0]+bk[0][0]*db-aa*s*ep,5)
    Y=[b-aa*s*p,rr,yv,p]
    h1=addm(H,lie(Y))
    for j in I:assert not h1[1][j],(j,str(h1[1][j])[:100])
    return h1,Y
def inspect(h):
    for i in I:
        for j in range(i,4):
            v=h[i][j]
            if not v:continue
            u0=part(v,3,0,0)
            best=[((u0*sg**k).p.degrees()[0],k)for k in range(9)]
            print(10*i+j,pack(v),'log',pack(part(v,3,1,1)), 'ordinary: best',min(best),'all', [int(a)for a,b in best])
def get(data=''):
    if not data:
        data=here.parent/'ing'/f'pair{num}_{depth}.json'
    f=json.loads(Path(data).read_bytes())
    H=loadmat(f['h4'])
    return H,solve(H)
if __name__=='__main__':
    H,(h,Y)=get(sys.argv[1]if len(sys.argv)>1 else '')
    print('generators',[(pack(a),pack(part(a,3,1,1)))for a in Y])
    inspect(h)
    out=addm(H,lie([part(v,3,0,0)for v in Y]))
    print('unlogged');inspect(out)
