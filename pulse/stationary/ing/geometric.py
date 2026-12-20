"""Mass observable at fixed circular background. Linear in P=G22, nonlinear in G20.
For each background coordinate sphere, use all three components of its quotient
two-metric to identify it after adding the m=2 probe. This fixes all spatial
coordinates to the order of the probe, since there are no conformal Killing fields
with m=2. Derive the Ernst potential from the time Killing field and its twist,
then take powers in x=r-1, keeping the background Boyer-Lindquist angle.
"""
from solve import *
from kerr_waves import H
from geom import der
from math import comb
nx=int(os.environ.get('NG','9'))
cut=Z**(nx+1)
def chop(v):return F(v.p%cut,v.b).norm()
def deg0(v,k=0):return ord0(v,0,k)
def prod(a,b):return [sum((a[j]*b[k-j]for j in range(k+1)),zero).norm()for k in range(len(a))]
def adds(a,b):return [(m+n).norm()for m,n in zip(a,b)]
def inverse(a):
    v=[1/a[0]]
    for i in range(1,len(a)):
        v.append((-v[0]*sum((a[j]*v[i-j]for j in range(1,i+1)),zero)).norm())
    return v
def base(n=3):
    # Entries divided by r^2i. h=-2G20/3. q1/r, L/d after dividing the common r.
    d2=1+u*u;xx=1-z;L0=2*xx*z*s; T0=2*delta*c
    W=(xx*xx*(3*c*c-1)-d2*z*z*(1+c*c))/2
    p=[unit,-L0,d2*L0**2/2]
    q=[unit,-d2*L0,d2*L0**2/2]
    ct=[unit,zero,T0*T0/2];st=[zero,T0,zero]
    pw=[unit,2*W,2*W*W]
    v=[(xx*v1+u*z*c*v3) for v1,v3 in zip(p,ct)]
    w=[(z*v2+u*z*v4) for v2,v4 in zip(q,st)]
    ef=prod(pw,prod(adds(v,[-p for p in w]),inverse(adds(v,w))))
    ef=[v*R(-2,3)**i for i,v in enumerate(ef)][:n]
    a1=ef.copy();a1[0]+=1
    zeta=[-v for v in ef];zeta[0]+=1
    inv=inverse(a1)
    xi=prod(zeta,inv)
    return ef,xi,[(-2*v).norm()for v in prod(inv,inv)]
def ku(q,j):
    # (d g_t)^{r y}, multiplied by r^2. determinant omitted; w=i phi_in
    # Orientation dt dr dtheta dphi>0, g has signature +---.
    def slot(i):
        g=q[i][0];d=2*(i%3+i//3);m=2*(i//3)
        return mat(lambda a,b:der(g[0][b],d+g0.W[b],a,m)-der(g[0][a],d+g0.W[a],b,m))
    return sum((mm(mm(q[a][2],slot(b)),q[k][2])[1][2]for a,i in tags(j)for b,k in tags(i)),zero).norm()
def logcurl(q,lh):
    # Time Killing twist correction from the derivative of the radial logarithm; weight d=6
    dg=mat(lambda i,j:(lh[0][0][j] if i==1 else zero)-(lh[0][0][i] if j==1 else zero))
    return (mm(mm(q[0][2],dg),q[0][2])[1][2]).norm()
def gam(q,j):
    def ij(i,k):
        return sum((-q[a][0][0][0]*q[b][0][i][k]+q[a][0][0][i]*q[b][0][0][k] for a,b in tags(j)),zero).norm()
    return [ij(2,2),ij(2,3),ij(3,3)]
def fields(q,n=3,log=zero):
    ef,xi,dcoef=base(n)
    # sqrt(|g|)/r^2 for the axisymmetric background
    vol=[-q[j][0][2][2]*s for j in range(n)]
    tw=prod(vol,[ku(q,j+3)/2 for j in range(n)])
    if log:
        assert n==3
        tw[2]+=vol[0]*logcurl(q,scale(h22,log*z**4))/2
    eta=[(tw[j]+q[j+3][0][0][0]).norm()for j in range(n)]
    zz=prod(dcoef,eta)
    for j in range(n):
        def reverse(v):
            return F(ctx.from_dict({(k,y,a,b):x*(-1)**a for (k,y,a,b),x in v.p.terms()}),v.b)
        assert not (ef[j]+reverse(ef[j])-2*q[j][0][0][0]),j
        assert not ku(q,j)
    return [gam(q,j)for j in range(n)], [gam(q,j+3)for j in range(n)],xi,zz
def lie(g,d,yv):
    a,b,p=yv;g1,off,g2=g
    assert not off
    def advt(f):return a*f.dr(d+2)+b*f.dy()
    return [(advt(g1)+2*g1*der(b,0,2,2)).norm(),
            (2*g1*b+g2*der(p,0,2,2)).norm(), (advt(g2)+4*g2*p).norm()]
def liexi(xi,d,yv):
    return (yv[0]*xi.dr(d)+yv[1]*xi.dy()).norm()
def makevec(l,t):
    hm=H(l,2)
    if t==0:return [hm,zero,zero]
    if t==1:return [zero,s*der(hm,0,2,2),-2*hm/s]
    return [zero,2*hm,-der(hm,0,2,2)]
flat=[unit/s,zero,-s]
def pack(v):
    return ((v[0]*s-v[2]/s).norm(),(v[0]*s+v[2]/s).norm(),v[1].norm())
def row(v):
    ret={}
    for j,p0 in enumerate(pack(v)):
        assert p0.b>=-2 or not p0,p0
        for (a,y,k,t),x in (p0.p*g0.sp(2+p0.b)).terms():
            assert not a and not t
            ret[j,y,k]=x
    return ret
@lru_cache(None)
def lov(lmax):
    modes=[makevec(l,t) for l in range(2,lmax+1) for t in ([0,1] if l%2==0 else [2])]
    cols=[row(lie(flat,0,m))for m in modes]
    keys=sorted({(j,y)for w in cols for j,y,k in w})
    tab=fl.fmpq_mat([[w.get((j,y,0),0) for w in cols]for j,y in keys])
    assert tab.rank()==len(cols)
    left=(tab.transpose()*tab).inv()*tab.transpose()
    return modes,keys,left
def vecstep(v,top):
    modes,keys,left=lov(top)
    target=row(v)
    tab=fl.fmpq_mat([[target.get((j,y,k),0)for k in range(NS+1)]for j,y in keys])
    sol=left*tab
    sf=[F(ctx.from_dict({(0,0,k,0):sol[i,k]for k in range(NS+1)if sol[i,k]}))for i in range(len(modes))]
    ans=[sum((d*q[j]for d,q in zip(sf,modes)),zero).norm()for j in range(3)]
    if any(k-a for k,a in zip(v,lie(flat,0,ans))):raise ArithmeticError(('check polar gauge',str(v)[:430]))
    return ans
def vec(g,p,top=10):
    b=[zero]*3
    for k in range(nx+1):
        v=[deg0(chop(x-y),k)for x,y in zip(p,lie(g,0,b))]
        if not any(v):continue
        step=vecstep(v,top)
        b=[(x+y*z**k).norm()for x,y in zip(b,step)]
    assert not any(chop(x-y) for x,y in zip(p,lie(g,0,b)))
    return b
def gauge(q,n=3,log=zero):
    gg,gp,xi,zz=fields(q,n,log); vv=[]; out=[]
    for i in range(n):
        v=gp[i]
        for j in range(1,i+1):
            v=[(x-y).norm() for x,y in zip(v,lie(gg[j],2*j,vv[i-j]))]
        vv.append(vec(gg[0],v,6+NS))
        out.append(chop(phase(2)*(zz[i]-sum((liexi(xi[j],2*j,vv[i-j])for j in range(i+1)),zero))))
    return out
def shifted(f,d):
    # r=x+1; (x+1)^d -> x^d (1+z)^d
    f=f.norm()
    if f.b<0:raise ArithmeticError(f.b)
    items={}
    for (k,y,a,b),w in (f.p*g0.sp(f.b)).terms():
        n=d-k;fac=R(1)
        for t in range(nx+1-k):
            if not fac:break
            key=(k+t,y,a,b)
            items[key]=items.get(key,0)+fac*w
            fac*=R(n-t,t+1)
    return F(ctx.from_dict(items))
def parts(v):
    # m=2, monic expansion with angular factors S stripped
    bas={};ans={}
    for i,j,a,b in v.p.monoms():
        bas[int(j)]=F(ctx.from_dict({(k,0,h,t):x for (k,y,h,t),x in v.p.terms() if y==j}))
    if not bas:return {}
    for k in reversed(range(max(bas)+1)):
        w=bas.get(k)
        if not w:continue
        ans[k+2]=w
        for (a,y,j,b),v0 in H(k+2,2).p.terms():
            bas[int(y)]=bas.get(int(y),zero)-v0*w
    assert not any(bas.values())
    return ans
def readout(q,n,log=zero):
    gs=gauge(q,n,log)
    result=[]
    for j,o in enumerate(gs):
        d=2*j+2; v=shifted(o,d)
        if j==2 and log:
            lx=sum((R((-1)**(i+1),i)*z**i for i in range(1,nx+1)),zero)
            v+=chop(shifted(gs[0],2)*lx*log*z**4)
        result.append(parts(v))
    return result
def prints(vals):
    for i,tab in enumerate(vals):
        for l,f in sorted(tab.items()):
            d=2*i+2
            fp('read',i,l,'grow',deg0(f,d-l)if d>=l else 0, 'at moment',deg0(f,d+l+1) if d+l+1<=nx else '-')
if __name__=='__main__':
    q,a,b,lg=run()
    g,p,xi,w=fields(q)
    fp('xi',chop(xi[0]),'raw delta xi',chop(w[0]))
    vv=readout(q,3,lg)
    prints(vv)
