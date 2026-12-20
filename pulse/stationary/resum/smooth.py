"""Remove the Δ-coordinate poles of the invariant pair exactly.
All expressions are in normalized (r^weight, S^(m/2)) weights. Do not impose
ingoing regularity on the singular algebraic representative itself.
"""
from verify_exact import *
def pair0():
    return json.loads((here/'closed.json').read_text())
def data(h):return [[ [list(map(int,k))+[str(v)]for k,v in a0.p.terms()],list(a0.k)]for row in h for a0 in row]
def lie(Yv,d=6,m=2):
    b=tensor.g
    def comp(i,j):
        return sum((Yv[k]*tensor.der(b[i][j],tensor.W[i]+tensor.W[j],k,0)+
          tensor.der(Yv[k],d+1-tensor.W[k],i,m)*b[k][j]+tensor.der(Yv[k],d+1-tensor.W[k],j,m)*b[k][i]for k in I),zero).norm()
    return tensor.sym(comp)
def powerG(v):
    return min([int(k[0]-k[2]-1) for k,t in v.p.terms()]+[100])
def method(pr):
    n=pr[1][1]
    assert n.k==(0,-7,-2)
    b0,rem=divmod(-n.p.subs({0:1}),1+U**2)
    assert not rem
    bQ=ctx.from_dict({(t[2],t[1],t[2],0):q for t,q in b0.terms()})
    A,rem=divmod(n.p-DG*bQ,1-Z)
    assert not rem
    val=Rat(A/4,(0,-8,-1))
    verts=[(1-a*a)*val,zero,zero,a*val]
    out=tensor.addm(pr,tensor.negm(lie(verts)))
    return out,verts
def check_raw(out,tab):
    g={0:tensor.bg}
    tests={1:(rm(tab['h1'],2),2,0),2:(tensor.mulm(rm(tab['h3'],3),Rat(U*Z**2)),4,2),3:(out,6,2)}
    for j in tests:
        h,d,m=tests[j];tensor.extend(g,j,h,[zero]*4,d,m)
        if j==3:
            rr=tensor.calc(g,j,d,m)
            assert all(not x for row in rr[0]for x in row)
            stamp('Ricci exact')
def information(out):
    for i in I:
        for j in range(i,4):
            f0=out[i][j]
            if f0:
                print(10*i+j,f0.k,f0.p.degrees(),powerG(f0),len(f0.p.monoms()),flush=True)
if __name__=='__main__':
    initialize()
    tab=pair0()
    out,verts=method(rm(tab['pair'],7,2))
    information(out);check_raw(out,tab)
    assert all(f0.k[2]>=0 for row in out for f0 in row)
    (here/'smooth_pair.json').write_text(json.dumps(data(out),separators=(',',':')))
