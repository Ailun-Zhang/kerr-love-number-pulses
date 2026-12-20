"""Direct all-spin certification of the polar m=1,3 intermediate waves.
Horizon and polar-coordinate gauge poles are tested separately from
the form of the projected curvature. No continuation to negative r.
"""
from rad import *
def certify(ty,h,scaled=False):
    tab=inputs()
    x,dx,mx=tab[ty[0]];y,dy,my=tab[ty[1]]
    m=mx+my
    if scaled:y=tensor.mulm(y,Rat(U*Z**2));dy+=2
    q={0:tensor.bg}
    for j,v,di,mi in [(1,x,dx,mx),(2,y,dy,my),(3,h,dx+dy,m)]:
        tensor.extend(q,j,v,[zero]*4,di,mi)
        res=tensor.calc(q,j,di,mi)[0]
        for i in I:
            for b in I:
                if res[i][b]:
                    w=res[i][b].norm()
                    raise AssertionError((ty,j,i,b,w.k,w.p.degrees(),min(k[0]for k in w.p.monoms()),str(w.p)[:70]))
    for t in (1,-1):
        rec=json.loads((out/f'{ty}_{t}.json').read_bytes())
        V=fromobj(rec['V']);W=fromobj(rec['W'])
        fac=Rat(U*Z**2)if scaled else one
        err=op.Flinear(h,dx+dy,t,m)[0]-(V+W)*fac
        assert not err,str(err)[:135]
    stamp('proved',ty,scaled)
def horizon(h,m):
    n=h[1][1].norm()
    print('rr',n.k)
    assert not n.k[0] and n.k[2]==-2
    b0,rem=divmod(-n.p.subs({0:1}),1+U**2)
    assert not rem
    bQ=ctx.from_dict({(t[2],t[1],t[2],0):q for t,q in b0.terms()})
    A,rem=divmod(n.p-DG*bQ,1-Z)
    assert not rem
    v=Rat(A/4,(0,n.k[1]-1,-1))
    vertices=[(1-a*a)*v,zero,zero,a*v]
    g=tensor.addm(h,tensor.negm(lie(vertices,7,m)))
    assert all(v.k[2]>=0 for row in g for v in row)
    return g
def freespin(h,m):
    def invert(v):
        p=v.p.subs({2:0})
        assert not any(k[0]==7 for k in p.monoms()), str(p)
        return Rat(ctx.from_dict({k:r/(7-k[0])for k,r in p.terms()}),(v.k[0],0,0)).norm()
    y=[zero,zero,(-invert(h[1][2])*s).norm(),(invert(h[1][3])/s).norm()]
    b=tensor.addm(h,tensor.negm(lie(y,7,m)))
    for i in I:
        for j in I:
            v=b[i][j]
            assert not v.p.subs({2:0}),(i,j,str(v.p.subs({2:0}))[:109])
    return tensor.sym(lambda i,j:Rat(b[i][j].p//U,b[i][j].k))
def lower(h,grade,m):
    def pre(v):return Rat(v.p.subs({0:0}),(v.k[0],0,0))
    t=-pre(h[1][1])/(2*(grade+1))
    r=t-pre(h[0][1])/(grade+1)
    y=-s*(pre(h[1][2])+tensor.der(t,grade+1,2,m))/grade
    w=(pre(h[1][3])+t*m)/s/grade
    v=tensor.addm(h,tensor.negm(lie([t,r,y,w],grade,m)))
    def div(a):
        q,rem=divmod(a.p,Z)
        assert not rem, str(rem)[:105]
        return Rat(q,a.k).norm()
    return tensor.sym(lambda i,j:div(v[i][j]))
def prep(ty):
    h=readmat(out/f'{ty}_inv.json')
    certify(ty,h,True)
    m=3 if ty=='PZ'else 1
    w=horizon(h,m)
    print('smooth1',[(i,j,v.k)for i,j,v in tensor.matop(lambda i,j:w[i][j])if i<=j and v])
    w=freespin(w,m)
    w=lower(lower(w,7,m),6,m)
    certify(ty,w)
    for i in I:
        for j in range(i,4):
            v=w[i][j]
            if v:print(i,j,v.k,v.p.degrees(),len(v.p.monoms()),min(k[0]-k[2]for k in v.p.monoms()))
    return w
if __name__=='__main__':
    initialize()
    for ty in sys.argv[1:]or ['HZ','PN','PZ']:prep(ty)


def axis_test(h,m,show=False):
    errors=[]
    for t in [1,-1]:
        def chk(v,j,k):
            v=v.norm()
            if not v:return
            if v.k[0]<j and v.p%(1-t*Y)**(j-v.k[0]):
                errors.append((t,k,v.k[0],j))
        for i in [0,1]:
            for j in [0,1]:chk(h[i][j],0,(i,j))
            chk(s*h[i][2]+t*h[i][3],1,(i,'+'))
            chk(s*h[i][2]-t*h[i][3],0,(i,'-'))
        chk(s*s*h[2][2]-h[3][3],1,'trace')
        chk(s*s*h[2][2]+h[3][3]+2*t*s*h[2][3],2,'++')
        chk(s*s*h[2][2]+h[3][3]-2*t*s*h[2][3],int(m==1),'--')
    if show:print('polar errors',m,errors)
    return errors
def regular(ty):
    m=3 if ty=='PZ'else 1
    h=prep(ty)
    if axis_test(h,m,True):
        T=((s*s*h[2][2]-h[3][3])*si/(2*m)).norm()
        h=tensor.addm(h,lie([zero,zero,zero,T/s],5,m))
        assert not axis_test(h,m,True)
    certify(ty,h)
    (out/f'{ty}_reg.json').write_text(json.dumps(data(h),separators=(',',':')))
    return h
