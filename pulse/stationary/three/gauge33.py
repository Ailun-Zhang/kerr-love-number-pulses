"""Geometric monopole/translation frame for the 2+2+3 experiment.
All except the prescribed aligned H are pulled back simultaneously.
For m=1 impose the radial-polar condition except at k=-1, then
fix the remaining translation by xi_{11}'s x^-2 ordinary coefficient.
"""
from jet33 import *
from kerr_waves import phase
import itertools,math,flint as fl
u=F(U)
def cut(h):return F(h.p%g0.M,h.b).norm()
def clean(h):
    t=cut(h)
    assert t.b>=0 or not t,str(t)[:105]
    return F(t.p*g0.sp(t.b))
def dr0(x,d0,i,m,log=False):
    assert not log
    if i==1:return x.dr(d0)+F(x.p.derivative(3),x.b)
    return der(x,d0,i,m)
def parts(j):return [(a,j^a)for a in range(j+1)if a&j==a]
def conv(a,b):return {k:cut(sum((a[i]*b[j]for i,j in parts(k)),zero))for k in a}
def transpose(g):return mat(lambda i,j:g[j][i])
def shifts(v,d):
    v=clean(v)
    p={}
    for (n,y,k,t),val in v.p.terms():
        b=R(1)
        for i in range(D+1-n):
            if not b:break
            key=n+i,y,k,t
            p[key]=p.get(key,0)+val*b
            b*=R(d-n-i,i+1)
    q=F(ctx.from_dict(p))
    assert not q or q.p.degrees()[3]<=1
    lr=sum((R((-1)**(i+1),i)*z**i for i in range(1,D+1)),zero)
    return q+ord0(q,3,1)*lr
def harmonic(v,m):
    v=clean(v);out={}
    for j in range(int(v.p.degrees()[1]),-1,-1):
        a=ord0(v,1,j)
        if not a:continue
        out[m+j]=a
        v=clean(v-a*H(m+j,m))
    assert not v
    return out
def raw(f,d,m):
    q={0:g0.bg}
    for j in sorted(f):extend(q,j,f[j],[zero]*4,d[j],m[j])
    det={0:g0.sig}
    for j in sorted(f):
        bit=j&-j
        det[j]=sum((det[a]*g0.tr(q[b][2],q[c0|bit][0]) for a,n in parts(j^bit)for b,c0 in parts(n)),zero)/2
    def curl(j):
        def val(a,b):return dr0(q[j][0][0][b],d[j]+W[b],a,m[j])
        return mat(lambda a,b:val(a,b)-val(b,a))
    c0={j:curl(j)for j in q}
    mid={j:g0.addm(*(mm(q[a][2],c0[b])for a,b in parts(j)))for j in q}
    hi={j:g0.addm(*(mm(mid[a],q[b][2])for a,b in parts(j)))for j in q}
    dy=conv(det,{j:-hi[j][1][3] for j in q})
    dr=conv(det,{j:hi[j][2][3] for j in q})
    dw=conv(det,{j:hi[j][1][2] for j in q})
    tau={}
    for j in q:
        if m[j]:tau[j]=dw[j]/m[j]
        else:
            v=clean(dy[j])
            tau[j]=F(ctx.from_dict({(n,y+1,k,t):r/(y+1) for(n,y,k,t),r in v.p.terms()}))
        for i,v in [(1,dr),(2,dy),(3,dw)]:
            assert not dr0(tau[j],d[j],i,m[j])-v[j],(j,i,str(dr0(tau[j],d[j],i,m[j])-v[j])[:135])
    a={j:q[j][0][0][0]+tau[j]for j in q}
    a[0]+=1
    inv={0:1/a[0]}
    for j in sorted(f):
        inv[j]=(-inv[0]*sum((a[k]*inv[l]for k,l in parts(j)if k),zero)).norm()
    v={j:cut(2*inv[j]*phase(m[j]))for j in q}
    v[0]-=1
    assert not v[0]-z/(1-z+u*z*c)
    tr=mat(lambda i,j:F(int(i==j))+(aa/delta if i==3 and j==1 else zero))
    def gm(j):
        def comp(k,l):
            return sum((q[a][0][k][0]*q[b][0][0][l]-q[a][0][0][0]*q[b][0][k][l]for a,b in parts(j)),zero).norm()
        return mg(mm(mm(transpose(tr),sym(comp)),tr),lambda x:cut(x*phase(m[j])))
    g={j:gm(j) for j in q}
    return g,v

def lieg(g,d,m,V,h,l):
    w=[zero]+V
    def elem(i,j):
        if not i or not j:return zero
        return cut(sum((w[k]*dr0(g[i][j],d+W[i]+W[j],k,m)+g[k][j]*dr0(w[k],h+1-W[k],i,l)
                        +g[k][i]*dr0(w[k],h+1-W[k],j,l) for k in [1,2,3]),zero))
    return sym(elem)
def liev(x,d,m,V):
    return cut(sum((V[k-1]*dr0(x,d,k,m)for k in range(1,4)),zero))
def angular(g):return [g[2][2],g[2][3],g[3][3]]
def flat():
    g=empty()[0]
    g[1][1]=unit;g[2][2]=unit/s;g[3][3]=-s
    return g
def power(g,i):return mg(g,lambda v:ord0(v,0,i))
def vector(l,m,j):
    h=H(l,m);p=der(h,0,2,m)
    if j==0:return [h,zero,zero]
    if j==1:return [zero,s*p,-m*h/s]
    return [zero,m*h,-p]
def overlap(v,m):
    # m=1 polar gradient of sqrt(S) e^w has components (-y/S,1).
    # Contract without conjugating w itself (w=i phi) and with m=-1 in the test.
    assert m==1
    g=clean(v[1][3]-c*s*v[1][2])
    return sum((F(ctx.from_dict({(n,0,k,t):w*R(2,y+1)}))for(n,y,k,t),w in g.p.terms()if not y%2),zero)*R(3,8)
def row(g):
    yy,yw,ww=angular(g)
    vals=[s*yy-ww/s,s*yy+ww/s,yw]
    a={}
    for j,v in enumerate(vals):
        assert v.b>=-2 or not v
        for(n,y,k,t),q in (v.p*g0.sp(2+v.b)).terms():
            assert n==0
            a[j,y,k,t]=q
    return a
@lru_cache(None)
def primal(m,cap=21):
    vs=[vector(l,m,j)for l in range(m,cap+1)for j in ([2]if (l-m)%2 else [0]if l==1 else [0,1])]
    table=[row(lieg(flat(),0,0,v,0,m))for v in vs]
    keys=sorted({(a,y)for t in table for a,y,k,r in t})
    M=fl.fmpq_mat([[t.get((a,y,0,0),0)for t in table]for a,y in keys])
    assert M.rank()==len(vs)
    return vs,keys,(M.transpose()*M).inv()*M.transpose()
def match_step(g,m):
    vs,keys,inv=primal(m)
    p=row(g)
    if not p:return [zero]*3
    cols=sorted({(k,t)for a,y,k,t in p})
    coeff=inv*fl.fmpq_mat([[p.get((a,y,k,t),0)for k,t in cols]for a,y in keys])
    co=[F(ctx.from_dict({(0,0,k,t):coeff[i,j]for j,(k,t) in enumerate(cols)if coeff[i,j]}))for i in range(len(vs))]
    return [sum((x[i]*a for x,a in zip(vs,co)),zero).norm()for i in range(3)]


def negvec(v,m):
    return [F(ctx.from_dict({p:t*(-1)**(p[2]+(i==2))for p,t in a.p.terms()}),a.b+m).norm() for i,a in enumerate(v)]
def solvev(g,x,f,v,d,m):
    if m<0:
        # conjugate under u->-u, i phi -> -i phi. For xi transform both helicities.
        def neg(h,j):
            return F(ctx.from_dict({(n,y,k,t):q*(-1)**(k+j)for(n,y,k,t),q in h.p.terms()}),h.b+m).norm()
        a=sym(lambda i,j:neg(f[i][j],int(i==3)+int(j==3)))
        # xi conjugation flips the twist. Undo via y reflection.
        z0=neg(v,0);z0=F(ctx.from_dict({p:q*(-1)**p[1]for p,q in z0.p.terms()}),z0.b)
        return negvec(solvev(g,x,a,z0,d,-m),-m)
    b=[zero]*3
    for i in range(D+1):
        rem=g0.addm(f,g0.negm(lieg(g,0,0,b,d,m)))
        r=power(rem,i);inc=match_step(r,m)
        diff=g0.addm(r,g0.negm(lieg(flat(),0,0,inc,d-i,m)))
        assert not any(angular(diff)),(i,d,m,str(angular(diff))[:128])
        b=[cut(a+z**i*h)for a,h in zip(b,inc)]
        if m==1:
            trans=[a+c0 for a,c0 in zip(vector(1,1,0),vector(1,1,1))]
            if i!=d+1:
                fac=overlap(diff,m)/(1+d-i)
            else:
                e=shifts(v-liev(x,0,0,b),d)
                fac=-ord0(harmonic(e,1).get(1,zero),0,d+2)
            b=[cut(a+fac*z**i*h)for a,h in zip(b,trans)]
    res=g0.addm(f,g0.negm(lieg(g,0,0,b,d,m)))
    assert not any(angular(res))
    if m==1:
        q=overlap(res,m)
        assert all(n==d+1 for n,y,k,t in q.p.monoms()),str(q)
        assert not ord0(harmonic(shifts(v-liev(x,0,0,b),d),1).get(1,zero),0,d+2)
    return b
def flow(g,x,d,m,steps):
    gg={};xx={}
    for tag in g:
        vals=[g[tag]];z0=x[tag]
        keys=[j for j in steps if j&tag==j]
        for n in range(1,min(3,len(keys))+1):
            for js in itertools.permutations(keys,n):
                t=tag
                for j in js:
                    if t&j!=j:break
                    t^=j
                else:
                    a,b=g[t],x[t]
                    for j in js:
                        b=liev(b,d[t],m[t],steps[j])
                        a=lieg(a,d[t],m[t],steps[j],d[j],m[j])
                        t|=j
                    w=R((-1)**n,math.factorial(n))
                    vals.append(g0.mulm(a,w));z0+=w*b
        gg[tag]=mg(g0.addm(*vals),cut);xx[tag]=cut(z0)
    g.update(gg);x.update(xx)
def observe(f,d,m,show=False):
    g,x=raw(f,d,m)
    for a in (1,2,3):
        steps={}
        for j in sorted(f):
            if not m[j] or j.bit_count()!=a:continue
            steps[j]=solvev(g[0],x[0],g[j],x[j],d[j],m[j])
        if not steps:continue
        flow(g,x,d,m,steps)
        assert all(not any(angular(g[j])) for j in steps)
    tt={j:harmonic(shifts(x[j],d[j]),m[j])for j in f if m[j]>0}
    if show:
        for j,r in tt.items():
            for l,v in sorted(r.items()):
                grow=ord0(v,0,d[j]-l)
                dec=ord0(v,0,d[j]+l+1)
                if grow or dec and l<=d[j]:
                    fp(j,l,'growth',str(grow)[:145],'decay',str(dec)[:92])
    return tt
def setup(ty):
    lab={'H':(2,0),'P':(2,2),'Z':(3,1),'N':(3,-1)}
    d={0:0};m={0:0};f={}
    for j in range(1,2**len(ty)):
        s0=''.join(t for a,t in enumerate(ty) if j&(1<<a))
        d[j]=sum(lab[t][0]for t in s0);m[j]=sum(lab[t][1]for t in s0)
        if len(s0)==1:v=read(s0)
        elif len(s0)==2:
            if s0=='HP':v=read('../resum/regular_pair')
            elif s0=='PP':v=mulm(read('../pairs/pp_zero'),2)
            else:v=read(s0+'_reg')
        else:v=empty()[0]
        f[j]=v
    return f,d,m
if __name__=='__main__':
    for ty in sys.argv[1:] or ['HZ','PN','PZ','HP','PP']:
        q=setup(ty);print('case',ty);observe(*q,True)

