"""Calibrate the nonaxisymmetric incident waves directly on ordinary xi.
At m=1 only fit l>=2. The l=1 acceleration is fixed by the vacuum constraints;
the center was set in gauge33.solvev()."""
from gauge33 import *
@lru_cache(None)
def hcol(l,m):
    f=read(f'w{l}_{m}')
    assert no(eq((f,[zero]*4),l,m))
    return f
@lru_cache(None)
def rowcol(l,m):
    return observe({1:hcol(l,m)},{0:0,1:l},{0:0,1:m})[1]
def grow(q,d,l):
    return ord0(ord0(q.get(l,zero),0,d-l),3,0)
def normalize(q,d,m):
    amps={};trial=dict(q);dx=empty()[0]
    for l in range(d,max(2,m)-1,-1):
        a0=grow(trial,d,l)
        if not a0:continue
        r=rowcol(l,m)
        b=grow(r,l,l)
        assert b.p.is_constant() and b
        a0=-a0/b
        amps[l]=a0
        dx=addm(dx,mulm(hcol(l,m),a0*z**(d-l)))
        for j,v in r.items():trial[j]=cut(trial.get(j,zero)+a0*z**(d-l)*v)
        assert not grow(trial,d,l)
    assert all(not grow(trial,d,l)for l in range(max(2,m),d+1))
    return dx,amps
def fromco(ty):
    fields,d,m=setup(ty)
    c0=json.loads((r0/'columns.json').read_bytes())
    for j,h in fields.items():
        if j.bit_count()!=2:continue
        tag=''.join(t for k,t in enumerate(ty)if j&(1<<k))
        if tag not in c0:continue
        for l,p in c0[tag].items():
            b=F(ctx.from_dict({(0,0,int(k),0):R(q)for k,q in p.items()}))
            fields[j]=addm(fields[j],mulm(hcol(int(l),m[j]),b*z**(d[j]-int(l))))
    return fields,d,m
def scalar(v):
    assert not v.b and not any(i or y or a for i,y,k,a in v.p.monoms())
    return {int(k):str(w)for(i,y,k,t),w in v.p.terms()}
def calibrate():
    ans={}
    for ty in ['HZ','PN','PZ']:
        f,d,m=setup(ty)
        q=observe(f,d,m)[3]
        dx,a=normalize(q,d[3],m[3])
        f[3]=addm(f[3],dx)
        q=observe(f,d,m)[3]
        assert all(not grow(q,d[3],l)for l in range(max(2,m[3]),d[3]+1))
        fp(ty,'applied',[(l,str(p))for l,p in a.items()],'accel',grow(q,d[3],1))
        ans[ty]={k:scalar(v)for k,v in a.items()}
    (r0/'columns.json').write_text(json.dumps(ans,indent=1))
if __name__=='__main__':calibrate()