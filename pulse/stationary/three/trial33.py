"""Compute the ordinary metric through x^-4 at 33 using every growing
and decaying resonance and the full lower ruler. A trial decay is arbitrary.
"""
from cal33 import *
from sources import logder
import jet33
def decay3():
    def chir(e):
        ang=(s*der(unit,0,2,3)+3*e).norm()
        nn=120*unit
        nb=-40*ang
        bb=10*(2*(c+3*e)*ang-12*s)
        v=[unit,zero,zero,zero]
        b=[zero,zero,unit/s,F(e)]
        return sym(lambda i,j:-(nn*v[i]*v[j]+nb*(v[i]*b[j]+b[i]*v[j])+bb*b[i]*b[j])/120)
    h=addm(chir(1),chir(-1))
    assert not ord0(ext(h,-4,3,1),0,0)-3*(1+c)**2
    return h
def compute(ty,q,off=zero):
    f,d,m=q
    assert m[7]==3 and d[7]==7 and D==11
    h={0:g0.bg}
    for j in range(1,8):
        extend(h,j,f[j],[zero]*4,d[j],m[j])
        res=calc(h,j,d[j],m[j])
        if j<7:assert no(res),(ty,j)
    ans=empty();lg=empty()
    logs={}
    for n in range(12):
        k=7-n;l=max(k,-k-1)
        bc=cs(3,11+n,k);fix={}
        if l>=3:
            hh=hcol(l,3)if k>0 else decay3()
            bc.append(((l,'log'),(hh,[zero]*4),level(logder((hh,[zero]*4),k,3),0)))
        if n==11:fix[(3,3)]=off
        v,lw,coeff,free=km_solve(level(res,n),bc,fix)
        hz=scale(v,z**n)
        res=plus(res,eq(hz,7,3))
        ans=plus(ans,hz)
        if not no(lw):
            v2=scale(lw,z**n)
            res=plus(res,logder(v2,7,3))
            lg=plus(lg,v2)
            logs[k]=coeff[l,'log']
            fp(ty,'log',k,str(logs[k]))
    assert no(res)
    assert no(eq(lg,7,3))
    f[7]=addm(ans[0],mulm(lg[0],F(Q)))
    return logs
def curv(h,t):
    before=g0.der,jet33.der
    try:
        g0.der=dr0
        jet33.der=dr0
        v=ext(h,7,3,t)
    finally:g0.der,jet33.der=before
    def integ(v):
        d={}
        for (n,y,k,l),r in clean(v).p.terms():
            if y%2:continue
            key=n,0,k,l
            d[key]=d.get(key,0)+r*R(2,y+1)
        return F(ctx.from_dict(d))
    q=(1+t*c)**2
    return integ(v*q*s)/(3*integ(q*q*s))
def regular(ty,sgn,k):
    b=json.loads((r0/f'fix{ty}_prop{sgn}.json').read_bytes())
    t=b['V']
    v=F(ctx.from_dict({(n,y,k,0):R(a0)for n,y,k,a0 in t['terms']if n<=D}))/g0.sig**t['power']
    ang=(1+sgn*c)**2
    def intc(q):
        return sum((R(2,y+1)*F(ctx.from_dict({(n,0,b,t):w}))for (n,y,b,t),w in clean(q).p.terms()if not y%2),zero)
    return intc(v*s*ang)/(3*intc(s*ang*ang))
def gauge(ty,off=zero,export=False):
    q=fromco(ty)
    f,d,m=q
    logs=compute(ty,q,off)
    raw=observe(f,d,m)
    for w in (3,5,6):
        if w in raw:
            assert all(not grow(raw[w],d[w],l)for l in range(max(2,m[w]),d[w]+1)),w
    adj,amp=normalize(raw[7],7,3)
    f[7]=addm(f[7],adj)
    tab=observe(f,d,m)[7]
    assert all(not grow(tab,7,l)for l in range(3,8))
    t=curv(f[7],1);assert not t-curv(f[7],-1)
    v=regular(ty,1,0);assert not v-regular(ty,-1,0)
    def Df(x,p):return x.dr(p)+F(x.p.derivative(3),x.b)
    def L3(x):return delta*Df(Df(x,5),4)+(6*(1-z)+6*u*z)*Df(x,5)-6*x
    deltaV=L3(t-v).norm()
    assert not deltaV.p.degrees()[0]>5 and deltaV.p.degrees()[3]<=0,str(deltaV)[:135]
    pol=zero
    for n in range(4):
        k=5-n
        step=ord0(deltaV-L3(pol),0,n)*z**n/(k*(k+5)-6)
        pol+=step
    P=deltaV-L3(pol)
    aa=ord0(P,0,4)/7
    pol+=ord0(P-7*aa*z**4*(1+(u-1)*z),0,5)*z**5/(-6)
    assert not deltaV-L3(pol)-7*aa*z**4*(1+(u-1)*z)
    assert not aa-logs[3]
    def get(x,e):
        v0=ord0(shifts(x,e),0,11)
        return ord0(v0,3,0)
    mult=2 if ty=='PPN'else 1
    xi=ord0(ord0(tab[3],0,11),3,0)
    if export:
        tr=[[int(n),int(k),int(l),str(a/mult)]for(n,y,k,l),a in t.p.terms()]
        return {'trial':tr,'moment':[[0,k,0,x]for k,x in scalar(xi/mult).items()]}
    ans=(xi+get(v,5)-get(t,5))/mult
    real0=F(ctx.from_dict({p:w for p,w in ans.p.terms()if not p[2]%2}))
    fp('answer',ty,'even',real0,'alpha',aa/mult,'odd',str(ans-real0)[:180])
    return dict(xi=scalar(xi/mult),alpha=scalar(aa/mult),proper=scalar(get(v,5)/mult),trial=scalar(get(t,5)/mult),difference=scalar(ans),even=scalar(real0))
if __name__=='__main__':
    for ty in sys.argv[1:]or ['HPZ','PPN']:
        val=gauge(ty)
        (r0/f'{ty}_meter.json').write_text(json.dumps(val,indent=2))
