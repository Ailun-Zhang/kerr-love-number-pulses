"""Off-shell Weyl projection of an arbitrary current-order metric, ingoing.
Compute the forced radial numerator without assuming any connection rule.
At the terminal order w=0 (stationary) here Q^1 encodes ln r.
"""
from calibrate import *
from contextlib import contextmanager
def dx(v,d):
    return v.dr(d)+F(v.p.derivative(3),v.b)
orig=g0.der
def derc(v,d,i,m,log=False):
    assert not log
    return dx(v,d) if i==1 else orig(v,d,i,m)
@contextmanager
def logs():
    try:
        g0.der=derc
        yield
    finally:g0.der=orig
def projection(h,d,m=2,sg=1,verbose=False):
    assert m==2
    with logs():
        dic={0:g0.bg}
        extend(dic,1,*h,d,m)
    mat0=h[0]
    wh=g0.W
    r=1
    def dd(i,j,k,l):
        v=d+wh[i]+wh[j]
        return derc(derc(mat0[i][j],v,k,m),v+wh[k]-1,l,m)
    def R1(i,j):
        # δR_{r i r j}. No trace terms in the null contraction.
        vv=(dd(r,j,i,r)+dd(i,r,j,r)-dd(r,r,i,j)-dd(i,j,r,r))/2
        for t1,t2 in ((0,1),(1,0)):
            G=dic[t1][3];H0=dic[t2][4]
            for k in I:
                vv+=G[k][i][r]*H0[k][r][j]-G[k][i][j]*H0[k][r][r]
        return vv.norm()
    e=[-sg*u*z*s,zero,-s,F(sg)]
    w=(sum((e[i]*e[j]*R1(i,j)for i in I for j in I if e[i]and e[j]),zero)/(1+sg*u*z*c)**2).norm()
    if verbose:print('angular',gf0(w))
    ang=(1+sg*c)**2
    val=(w*ang).norm()
    assert val.b>=0,val.b
    def integ(q):
        tt={}
        for (a,y,b,t),e0 in (q.p*g0.sp(q.b)).terms():
            if not y%2:
                key=(a,0,b,t);tt[key]=tt.get(key,R(0))+e0*R(2,y+1)
        return F(ctx.from_dict(tt))
    norm=integ(ang*ang)
    return integ(val)/norm
def gf0(w):return ord0(w,0,0)
def L2(y,d):
    # normalized to r^{d-2}, u=ia
    return (delta*dx(dx(y,d-2),d-3)+(6*(1-z)+4*u*z)*dx(y,d-2)).norm()
if __name__=='__main__':
    for sg in (-1,1):
        h0=projection(h22,2,sg=sg,verbose=True)
        print(sg,'22',str(h0)[:170],'wave residual',not L2(h0,2))
        h1=projection(hdec,-3,sg=sg,verbose=True)
        print(sg,'D22',str(h1)[:110],'wave residual',not L2(h1,-3))
        for l in range(3,7):
            x=projection(incoming[l],l,sg=sg)
            print('proj',l,str(x)[:50])


def formal(pair,depth0=D,offset=zero):
    q=check0();extend(q,4,*pair,4,2)
    d=6;m=2
    src=source(q,5)
    out=empty();res=src; logarithm=empty()
    for n in range(depth0+1):
        k=d-n;fs=columns(k,m,d+NS,0,False).copy()
        if k in (2,-3):
            w0=h22 if k==2 else hdec
            fs.append(((2,'log'),w0,level(logder(w0,k,m),0)))
        st={(2,3):offset}if k==-3 else {}
        row,free,p=step(level(res,n),fs,st)
        if p:
            lg=scale(w0,p*z**n)
            logarithm=plus(logarithm,lg)
            res=plus(res,logder(lg,d,m))
            fp('log',k,p)
        row=scale(row,z**n)
        res=plus(res,eq(row,d,m));out=plus(out,row)
    if depth0==D:assert no(res)
    logh=plus(out,scale(logarithm,F(Q)))
    return q,logh,out,logarithm
def measure_candidate(q,out,lh):
    """Linear orbital metric perturbation l=2 measured force if arbitrary h were physical.
       At the output order ln r has its derivative terms in twist. Set incoming c's to 0.
    """
    import geometric as gp
    orig=gp.logcurl
    gp.logcurl=lambda q,h:orig(q,lh)
    try:
        out,v=fix(q,5,out,log=512*u*u/81)
        return deg0(v[2],9),out
    finally:
        gp.logcurl=orig
def highset(verbose=False,offset=zero):
    assert NS<=10
    q=check0()
    pair,l0,_=series(source(q,4),4,4+NS,False)
    assert not l0
    p,a=fix(q,4,pair)
    q,h,v,lg=formal(p,offset=offset)
    for sg in (1,-1):
        F0=projection(h,6,sg=sg)/4
        S0=L2(F0,6)
        assert not S0.p.degrees()[3]
        if sg==1:ref=F0
        else:assert not(F0-ref)
    fp('projected S through',dep(([[S0]],[])), 'spin degrees', [ord0(S0,2,j).p.degrees()[0] for j in range(NS+1)])
    assert S0.p.degrees()[0]+3<D
    return q,h,v,lg,F0,S0


def serialize_metric(f):
    from check import summary
    return summary(f)
def highrun():
    q,h,v,lg,F0,S0=highset()
    moment,adj=measure_candidate(q,v,lg)
    test=projection(plus(adj,scale(lg,F(Q))),6)/4
    assert not(L2(test,6)-S0)
    def data0(x):
        assert not x.b
        return [[int(n),int(k),int(b),str(c)]for (n,y,k,b),c in x.p.terms()]
    fp('readout before connecting',moment)
    out=dict(NS=NS,D=D,trial=data0(test),source=data0(S0),moment=data0(moment))
    (here/f'high{NS}_{D}.json').write_text(json.dumps(out))
    pair={f'h{i}':serialize_metric((q[i][0],[zero]*4))for i in range(1,5)}
    (here/f'pair{NS}_{D}.json').write_text(json.dumps(pair))
if __name__=='__main__' and '--connect' in sys.argv:
    highrun()
