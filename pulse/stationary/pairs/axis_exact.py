"""Exact stationary part of the spin-evolving product P*conjugate(P).
Use two invariant Killing shift curvatures and complete them by rational primitives.
All candidate numerators are certified after discarding the original jets.
"""
from pair_source import *
from collections import Counter
axispath=local/'axis_invariants.json'
def readv(nom):
    val=nom['v']
    return Rat(ctx.from_dict({tuple(t[:4]):R(t[4])for t in val}),(nom['sp'],-nom['k'],0)).norm()
def writev(v):
    return dict(v=[[int(n),int(y),int(j),int(k),str(r)]for (n,y,j,k),r in v.p.terms()],k=-v.k[1],sp=v.k[0])
def loadbase():
    d=json.loads(axispath.read_bytes())
    return [readv(x) for x in d]
def direction(P):
    return [((1-a*a)*si*P).norm(),(a*si*P).norm()]
def residual(terms):
    vv,vw,ww,yy,hrr,hry,fv,fw=terms
    cr,cy=direction(hrr/2),direction(hry)
    def dG(n,G):
        yv=cy[n]
        dd=(ds*yv.dr(6-n)-yv*ds.dr(0)-ds*cr[n].dy()).norm()
        return ((G-dd)/ds/ds).norm()
    return dG(0,fv),dG(1,fw)
def inspect(v,n):
    print('k',v.k,'deg',v.p.degrees(),'resonant')
    q=ctx.from_dict({q:x for q,x in v.p.terms()if q[0]-q[1]==n+1})
    print(str(q)[:380])
    print('n-U range',min(k[0]-k[2]for k in v.p.monoms()),max(k[0]-k[2]for k in v.p.monoms()))
if __name__=='__main__':
    initialize()
    t=loadbase()
    print('invariants',[(v.k,v.p.degrees())for v in t])
    for j,v in enumerate(residual(t)):
        inspect(v,6-j)


def primitives(v,d):
    # Solve G=(d-z∂z)A_y−∂_y A_r. SG invariant under a simultaneous dilation of y,z^-1.
    assert v.k[0]==v.k[2]==0
    q0={};q1={}
    for (z0,y0,uu,j),w in v.p.terms():
        div=d+1-z0+y0
        if div:q0[z0,y0,uu,j]=w/div
        else:
            q1.setdefault(int(y0),{})[(z0,0,uu,j)]=w
    cy=Rat(ctx.from_dict(q0),v.k)
    cr=-c*cy
    # Resonant balance: (SG ∂y+2(p−1)y(uz)^2) W=P.
    p=-v.k[1];R0=ctx.constant(0);qprev=ctx.constant(0)
    for j in range(1,max(q1)+3,2):
        val=ctx.from_dict(q1.get(j,{}))
        tt=(val-(2*p-1-j)*(U*Z)**2*qprev)/(j+1)
        R0+=Y**(j+1)*tt
        qprev=tt
    assert not qprev,str(qprev)[:180]
    cr-=Rat(R0,(0,-p+1,0))
    assert not (cy.dr(d)-cr.dy()-v)
    return cr.norm(),cy.norm()
def raw(t):
    vv,vw,ww,yy,hrr,hry,fv,fw=t
    slots={(0,0):vv,(0,3):vw,(3,3):ww,(2,2):yy}
    (rv,yv),(rw,yw)=[primitives(v,6-i)for i,v in enumerate(residual(t))]
    g=tensor.g
    for j,Xv,Xw,p in [(1,rv,rw,hrr/2),(2,yv,yw,hry)]:
        slots[0,j]=(p*si+g[0][0]*Xv+g[0][3]*Xw).norm()
        slots[j,3]=(p*a*s*si+g[3][0]*Xv+g[3][3]*Xw).norm()
        slots[1,j]=((g[1][0]*Xv+g[1][3]*Xw)*(2 if j==1 else 1)).norm()
    return tensor.sym(lambda i,j:slots[i,j])
def check(v):
    dic={0:tensor.bg}
    # Test d=5 by multiplying one input by z.
    g=pair0()
    P=rm(g['h3'],3)
    N=tensor.mulm(reverse(P),z)
    sec=tensor.mulm(drift(tensor.g,rate0()),z)
    with timevar():
        for tag,h,d,m in [(1,P,2,2),(2,N,3,-2),(3,tensor.addm(v,sec),5,0)]:
            w=vacancy(dic,tag,d,m,h)
            for i in I:
                for j in I:
                    if w[i][j]:raise AssertionError((tag,i,j,w[i][j]))
    print('Four-dimensional time-dependent equation passed exactly.')
if __name__=='__main__':
    axis=raw(t)
    check(axis)
    for i,j,v in tensor.matop(lambda i,j:axis[i][j]):
        print(i,j,v.k,v.p.degrees(),min((p[0]-p[2]for p in v.p.monoms()),default=0))



def clean_axis(table=None,write=False):
    if table is None:table=loadbase()
    h=raw(table)
    # Leading r^5 is pure gauge. Invert in the asymptotic flat EF metric.
    def base0(v):return Rat(v.p.subs({0:0}),(v.k[0],0,0))
    a0=-base0(h[1][1])/12; r0=a0-base0(h[0][1])/6
    b0=-s*(base0(h[1][2])+a0.dy())/5
    h=tensor.addm(h,tensor.negm(lie([a0,r0,b0,zero],5,0)))
    def div(v):
        q,rem=divmod(v.p,Z)
        assert not rem and v.k[2]==0
        return Rat(q,v.k)
    h=tensor.sym(lambda i,j:div(h[i][j]))
    for sg in [1,-1]:
        for i in I:
            for j in I:
                v=h[i][j]
                if not v:continue
                if (i,j)==(2,2):assert v.k[0]>=-1
                elif (i,j)==(3,3):assert v.k[0]>=1
                elif i==3 or j==3:assert v.k[0]>=1
                else:assert v.k[0]>=0
        v=(h[2][2]*s+h[3][3]/s).norm()
        assert not v.p.subs({1:sg})or v.k[0]>=1
    check(tensor.mulm(h,z))
    if write:(local/'pn_regular.json').write_text(json.dumps(data(h),separators=(',',':')))
    return h
if __name__=='__main__':
    h=clean_axis(write=True)
    print('regular P*N')

