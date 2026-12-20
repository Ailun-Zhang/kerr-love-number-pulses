from base33 import *
def invert(v,m,sign,e=4,detail=False):
    p,ns=reduced(v); n0=ns-2;bound=max(e+2*n0,int(p.degrees()[0])-6)
    pol=series(p,ns,e)
    rem=(v-Rat(pol)).norm()
    pm=ctx.constant(0)
    ss=series(p,ns,e+2)
    pick=lambda n:ctx.from_dict({k:r for k,r in ss.terms() if k[0]==n})
    v5=angular_inverse(pick(e+1),m,sign,-1)
    v6=angular_inverse(pick(e+2)+2*(m*U-1)*Z*v5,m,sign,-2)
    wmax=max(k[0]-k[2]for k in p.monoms())
    for b in range(wmax-1,-21,-1):
        num,pwr=reduced(rem)
        assert max((int(n-k) for n,y,k,t in num.monoms()),default=-100)<=b+1
        if not num:break
        src=getpart(num,b+1)
        if not src and not getpart(v6,b):continue
        coef=series(src,pwr,bound+3)
        vals={}
        for (n,y,k,t),r in coef.terms():
            j=n-1
            if j==e+2 or j<=e:
                raise AssertionError(('L1 noninvertible residual',b,n,y,k,str(r)[:101]))
            vals[j,y,k,t]=-r/(2*(e-j)*(e+2-j))
        nucleus=(ctx.from_dict(vals)+getpart(v6,b))*SG**n0
        if detail:print('b',b,'tail',[i for i in [bound+1,bound+2] if any(k[0]==i for k in nucleus.monoms())],len(nucleus.monoms()),flush=True)
        assert not any(k[0]in (bound+1,bound+2)for k in nucleus.monoms()),('r=0 pole',b)
        numerator=nucleus%Z**(bound+1)
        vk=Rat(numerator,(0,-n0,0)).norm()
        pm+=numerator
        rem=(rem-rawL(vk,e,sign,m)).norm()
    assert not rem,('negative residue',str(rem)[:200])
    vs=Rat(pm,(0,-n0,0)).norm()
    assert not(v-Rat(pol)-rawL(vs,e,sign,m))
    return vs,pol


def ground(m,t):
    if m==1:return S*(1+t*Y)
    if m==3:return (1+t*Y)**2
    raise ValueError(m)
def angular_step(g,m,t,k,strict=True):
    w=ground(m,t);p,r=divmod(g,w)
    assert not r,(m,t,k,str(r)[:116])
    ans=ctx.constant(0);pole=ctx.constant(0)
    while p:
        n=int(p.degrees()[1])
        l=n+int(m==3)
        a=k*(k+5)-l*(l+5)
        q=ctx.from_dict({key:v for key,v in p.terms()if key[1]==n})
        if not a:
            if strict:raise ArithmeticError(('resonance',m,t,k,str(q)))
            pole=q;p-=q;continue
        y=q/a
        p-=q+((2 if m==1 else 4)*t)*y.derivative(1)+y.derivative(1).derivative(1)
        ans+=y
    return w*ans,pole
def angular_inverse(src,m,sign,k):return angular_step(src,m,sign,k)[0]
def polynomial(F,m,t,e,forced=False):
    pol=ctx.constant(0);rem=F
    ob={};rot=ctx.constant(0)
    for n in range(e+1):
        k=e-n
        row=ctx.from_dict({q:r for q,r in rem.terms()if q[0]==n})
        p,pole=angular_step(row,m,t,k,False)
        if pole:
            assert forced and k==1,(m,t,k,str(pole)[:150])
            # resonant source 7 alpha Y33 (x + m u/3) for m=3
            assert m==3 and not pole.degrees()[1],str(pole)
            rot=ground(m,t)*pole*(1+(U-1)*Z)
            ob[k]=pole//Z**n
            rem-=rot
        pol+=p
        G=rawL(Rat(p),e,t,m).norm();assert G.k==ZERO
        rem-=G.p
    assert not rem,str(rem)[:140]
    assert not rawL(Rat(pol),e,t,m)+Rat(rot)-Rat(F)
    return pol,ob
def make(letters):
    ds=inputs()
    A,a0,ma=ds[letters[0]];B,b0,mb=ds[letters[1]]
    m=ma+mb;d=a0+b0
    g={0:tensor.bg}
    for j,q,di,mi in [(1,A,a0,ma),(2,B,b0,mb),(3,tensor.empty()[0],d,m)]:
        tensor.extend(g,j,q,[zero]*4,di,mi)
        w=tensor.calc(g,j,di,mi)[0]
        if j!=3:assert not any(any(r)for r in w)
    q=tensor.negm(w)
    for t in [1,-1]:
        v=op.project(sourcebasis(q,d,t),m,t).norm()
        stamp(letters,t,v.k,v.p.degrees())
        V,P=invert(v,m,t,d-2)
        W,ob=polynomial(P,m,t,d-2)
        assert not ob
        rec=dict(V=toobj(V),W=toobj(Rat(W)),P=toobj(Rat(P)),raw=toobj(v))
        stamp('pair solution',letters,t,V.k,V.p.degrees(),W.degrees())
        (out/f'{letters}_{t}.json').write_text(json.dumps(rec,separators=(',',':')))
if __name__=='__main__':
    initialize()
    for ty in ('HZ','PN','PZ'):make(ty)


def future3(k,t):
    h=Y**(k-1)
    for j in range(k-2,-1,-1):
        e=S*h.derivative(1).derivative(1)+(4*t-8*Y)*h.derivative(1)+(k-1)*(k+6)*h
        residual=ctx.from_dict({a:r for a,r in e.terms()if a[1]==j})
        h-=residual/((k-1)*(k+6)-j*(j+7))
    assert not S*h.derivative(1).derivative(1)-(8*Y-4*t)*h.derivative(1)+(k-1)*(k+6)*h
    h=h*ground(3,t)
    prev=ctx.constant(0);now=ctx.constant(1);tot=now
    for n in range(1,k+1):
        p=k+1-n
        a=(2*p*(p+2-3*U)*now+p*(p+1)*U**2*prev)/((p-1)*(p+4)-k*(k+5))
        tot+=Z**n*a
        prev,now=now,a
    assert not rawL(Rat(h*tot),k,t,3)
    return h*tot
def full3(poly0,m,t,e,forced):
    assert m==3 and e==5
    pol=ctx.constant(0);rem=poly0;ob={}
    for n in range(e+1):
        k=e-n
        def at0(v):return ctx.from_dict({idx:x for idx,x in v.terms()if idx[0]==n})
        a,r=angular_step(at0(rem),m,t,k,False)
        if r:
            assert k>=1
            fac,rest=divmod(r,Z**n*Y**(k-1));assert not rest
            ob[k]=fac/(2*k+5)
            rem-=Z**n*fac*future3(k,t)
            a=angular_inverse(at0(rem),m,t,k)
        pol+=a
        q=rawL(Rat(a),e,t,3).norm()
        assert q.k==ZERO
        rem-=q.p
    assert not rem
    return pol,ob

