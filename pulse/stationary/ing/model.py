"""Horizon-regular Kerr vacuum 4-metric solver. H=G20, P=G22, m=2 probe.
Geometric M=1 u=i a, spherical y, w=i phi. Use inherited MIT tensor contractions
and Shoom background from Zhang 25248655; solve NEW equations in advanced gauge.
Retain every power of 1/r needed to verify the answer at slow spin.
"""
from pathlib import Path
import sys,os,time
os.environ['USE_Q']='0';os.environ.pop('USE_U',None)
os.environ['KN_RADIAL_DEPTH']=os.getenv('DK','24')
sys.dont_write_bytecode=True
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'original'))
import geom as g0
import flint as fl
start=time.monotonic()
NS=int(os.getenv('NS','2'))
UC=g0.U**(NS+1)
def trim(p):
    if not p:return p
    a=p.degrees()
    if a[0]>g0.D:p=p%g0.M
    if a[2]>NS:p=p%UC
    return p
g0.trim=trim
F=g0.F
def trv(x):return F(trim(x.p),x.b)
for v in ('si','delinv','w','a','delta','sig','h'):setattr(g0,v,trv(getattr(g0,v)))
g0.g=[[trv(v) for v in row] for row in g0.g]
g0.gi=[[trv(v) for v in row] for row in g0.gi]
g0.bg=g0.field0()
from geom import F,z,c,s,u,unit,zero,ctx,sym,mat,mm,eq,addm,scale,empty,plus,calc,extend,I,D,Z,U,Y,Q
from kerr_waves import phase,incident,mode
from shoom import aligned
from indicial import level
from kerr_metric import columns,ordinary,signed_shape
from sources import no,logder
from functools import lru_cache
R=fl.fmpq
def fp(*args):
    print(f"{time.monotonic()-start:.2f}",*args,flush=True)
def mg(a,f):
    return sym(lambda i,j:f(a[i][j]))
def map0(h,f):return mg(h[0],f),[zero]*4
def ord0(v,axis,j):
    d={}
    for inds,x in v.p.terms():
        if inds[axis]!=j:continue
        k=list(inds);k[axis]=0;d[tuple(k)]=x
    return F(ctx.from_dict(d),v.b).norm()
def ow(h,j):return map0(h,lambda v:ord0(v,2,j))
def blank(h):return [v for row in h[0] for v in row if v]
def dep(h):return max([v.p.degrees()[0] for v in blank(h)]+[-1])
def deg(h):
    return [dep(ow(h,j)) for j in range(NS+1)]
def transpose(h):return mat(lambda i,j:h[j][i])
def ident(i,j):return unit if i==j else zero
h,delta,a=g0.h,g0.delta,g0.a
S0=lambda k:mat(lambda i,j:ident(i,j)+(k*(h if i==0 else a if i==3 else zero)/delta if j==1 else zero))
T=S0(-1)
bk=mm(mm(transpose(T),g0.g),T)
ik=mm(mm(S0(1),g0.gi),transpose(S0(1)))
assert all(not (mm(bk,ik)[i][j]-ident(i,j)) for i in I for j in I)
def ing(h,m):
    return scale((mm(mm(transpose(T),h[0]),T),[zero]*4),phase(-m))
h20,h2020=aligned()
h20=ing(h20,0);h2020=scale(ing(h2020,0),R(1,2))
h22=ing(mode(2,2),2)
hneg=ing(mode(2,-2),-2)
h21=ing(mode(2,1),1)
dec21=ing(mode(2,1,decay=True),1)
h44=ing(mode(4,4),4)
hdec=ing(mode(2,2,decay=True),2)
incoming={l:ing(mode(l,2,magnetic=bool(l%2)),2) for l in range(2,7)}
def tags(tag):
    j=tag%3;k=tag//3
    return [(i+3*l,j-i+3*(k-l))for i in range(j+1)for l in range(k+1)]
g0.g=bk;g0.gi=ik
g0.bg=g0.field0()
g0.part=tags
def check0():
    fp('Kerr base',dep((bk,[])),dep((ik,[])),'H20 H2020 H22',*[deg(v)for v in (h20,h2020,h22)])
    q={0:g0.bg}
    assert no(calc(q,0,0,0))
    for i,v,d,m in [(1,h20,2,0),(2,h2020,4,0),(3,h22,2,2)]:
        extend(q,i,*v,d,m)
        res=calc(q,i,d,m)
        assert no(res),(i,str(blank(res)[0])[:400])
        assert dep(v)<D-2
    fp('background and linear fields pass')
    return q
def source(q,tag):
    d=2*(tag%3+tag//3)
    extend(q,tag,*empty(),d,2)
    return calc(q,tag,d,2)
if __name__=='__main__':
    q=check0()
    fp('pair forcing',deg(source(q,4)))
