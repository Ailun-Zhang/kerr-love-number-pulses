"""New ingoing Laurent closure. No Kerr finite coefficient supplied.
At each degree solve all ten equations and keep an independent homogeneous decay.
Determine it afterwards from absence of an infinite tail, then substitute back.
"""
from model import *
import json
def step(src,cols,fixed):
    names=[item[0]for item in cols]
    pairs=sorted({(0,0)} | {(a,b) for _,_,a,b in src} | {(a,b) for v in fixed.values()for (_,_,a,b),_ in v.p.terms()})
    pw={v:i for i,v in enumerate(pairs)}
    rows=sorted({(i,j) for _,_,tab in cols for i,j,_,_ in tab}|{(i,j) for i,j,a,b in src})
    ix={v:i for i,v in enumerate(rows)}
    n=len(cols)
    tab=fl.fmpq_mat(len(rows)+len(fixed),n+len(pw))
    for j,(_,_,row)in enumerate(cols):
        for (i,h,a,b),v in row.items():
            assert not(a or b)
            tab[ix[i,h],j]=v
    for (i,h,a,b),v in src.items():tab[ix[i,h],n+pw[(a,b)]]=-v
    for k,(key,v)in enumerate(fixed.items()):
        tab[len(rows)+k,names.index(key)]=1
        for (j,h,a,b),x in v.p.terms():
            assert not(j or h or v.b)
            tab[len(rows)+k,n+pw[a,b]]=x
    rr,rank=tab.rref()
    out=empty();free=set(names);lg=zero
    for i in range(rank):
        j=next(j for j in range(n+len(pw)) if rr[i,j])
        if j>=n:raise ValueError(('incompatible',pairs[j-n],names))
        key,val,_=cols[j]
        free.remove(key)
        fac=F(ctx.from_dict({(0,0,a,b):rr[i,n+h] for (a,b),h in pw.items()if rr[i,n+h]}))
        if not fac:continue
        if key[1]=='log':lg=fac
        else:out=plus(out,scale(val,fac))
    return out,free,lg
def fit(v,ceiling,n0,degree):
    keys=[(q,i)for q in range(1,ceiling)for i in range(NS+1-max(0,q+1-degree))]
    n=len(keys);rows=[]
    for w in blank(v):
        tab={}
        for (j,k,a,t),val in w.p.terms():
            if j<n0:continue
            for q0 in range(0,NS+1-a if t else 1):
                row=tab.setdefault((int(j),int(k),int(a+q0)),[R(0)]*(n+1))
                if t:row[keys.index((int(t),q0))]+=val
                else:row[-1]-=val
        rows.extend(tab.values())
    rr,rk=fl.fmpq_mat(rows).rref()
    if rk!=n:raise RuntimeError(('tail rank',rk,n,'incompatible' if rk>n else 'missing constraints',n0))
    assert all(rr[i,i]==1 for i in range(n))
    return {k:rr[i,n]for i,k in enumerate(keys)if rr[i,n]}
def apply(v,co):
    def cvt(p):
        t={}
        for (j,k,a,b),x in p.p.terms():
            for da in range(0,NS+1-a if b else 1):
                ky=(j,k,a+da,0)
                t[ky]=t.get(ky,0)+x*(1 if not b else co.get((int(b),da),0))
        return F(ctx.from_dict(t),p.b).norm()
    return map0(v,cvt)
def series(src,d,lmax,verbose=False,grow=None,fitstart=None):
    res=src;val=empty();lg=zero
    for n in range(D+1):
        k=d-n
        row=level(res,n)
        if not row and not(2<=max(k,-k-1)<=lmax):continue
        cols=columns(k,2,lmax,0,False).copy()
        if d==6 and k==2:cols.append(((2,'log'),h22,level(logder(h22,2,2),0)))
        fix={}
        if 2<=-1-k<=lmax:
            l=-1-k
            fix[l,4 if l%2 else 3]=F(Q**(l-1))*u**max(0,l-d)
        if 2<=k<=lmax and grow and k in grow:fix[k,4 if k%2 else 3]=grow[k]
        try:part,free,p=step(row,cols,fix)
        except ValueError:
            fp('error',d,k,n)
            raise
        if verbose and (p or free or fix):fp('level',n,k,'free',free,'log',p)
        ins=scale(part,z**n);val=plus(val,ins)
        res=plus(res,eq(ins,d,2))
        if p:
            lg=p
            res=plus(res,logder(scale(h22,p*z**n),d,2))
    assert no(res)
    if D<=d+lmax+1:return val,lg,{}
    co=fit(val,lmax,D-3 if fitstart is None else fitstart,d)
    finite=apply(val,co)
    assert dep(finite)<D-5,deg(finite)
    rhs=plus(src,eq(finite,d,2))
    if lg:rhs=plus(rhs,logder(scale(h22,lg*z**(d-2)),d,2))
    assert no(rhs)
    fp('solved',d,'degree',deg(finite),'log',lg,'horizon constants',co)
    return finite,lg,co
def run(cubic=True,grow=None,verbose=False):
    q=check0()
    a,l1,co=series(source(q,4),4,4+NS,verbose,grow)
    assert not l1
    extend(q,4,*a,4,2)
    assert no(calc(q,4,4,2))
    if not cubic:return q,a
    b,l2,co2=series(source(q,5),6,6+NS,verbose)
    extend(q,5,*b,6,2)
    assert no(plus(calc(q,5,6,2),logder(scale(h22,l2*z**4),6,2)))
    return q,a,b,l2
if __name__=='__main__':
    q0=run('--pair' not in sys.argv,verbose=True)
    fp('complete')
