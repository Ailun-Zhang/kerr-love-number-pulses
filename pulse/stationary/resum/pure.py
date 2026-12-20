"""Remove the apparent b^-1 radial orbit term with a flat Killing transport, algebraically."""
from smooth import *
def weight(p,d=0):
    if p.k[2]>0:p=Rat(p.p*DG**p.k[2],(p.k[0],p.k[1],0))
    assert p.k[2]==0
    return Rat(ctx.from_dict({q:v for q,v in p.p.terms() if q[0]-q[2]==d}),p.k).norm()
def ct(mat,d=0):return tensor.mat(lambda i,j:weight(mat[i][j],d))
def applyinv(v,action,m=2):
    # inverse of m-P for P^3=P
    w=action(v);s0=action(w)
    if isinstance(v[0],list):
        s1=action(s0);assert not any(any(z)for z in tensor.addm(s1,tensor.negm(w)))
        return tensor.mat(lambda i,j:v[i][j]/m+w[i][j]/(m*m-1)+s0[i][j]/(m*(m*m-1)))
    else:
        s1=action(s0);assert not any(x-y for x,y in zip(s1,w))
        return [(x/m+y/(m*m-1)+z0/(m*(m*m-1))).norm()for x,y,z0 in zip(v,w,s0)]
def flatshift(h,d=6,m=2):
    # Leading m=2 piece with j=k; reinsert flat oblate coordinates and
    # the rotation generator tangent omega^mu=δ^mu_w.
    h0=ct(h);g=ct(tensor.g);gi=ct(tensor.gi)
    W=tensor.W
    G=tensor.cg(gi,tensor.christ(g,0,0))
    def nab(i,j,k):
        return tensor.der(h0[j][k],d+W[j]+W[k],i,m)-sum((
           G[l][i][j]*h0[l][k]+G[l][i][k]*h0[l][j]for l in I),zero)
    hx=tensor.mat(lambda i,j:G[j][i][3])
    def action2(v):
        q=tensor.mm(hx,v)
        return tensor.mat(lambda i,j:q[i][j]-q[j][i])
    def action1(v):return [sum((hx[i][j]*v[j] for j in I),zero).norm()for i in I]
    p=tensor.mat(lambda i,j:(nab(i,j,3)-nab(j,i,3)).norm())
    a0=applyinv(p,action2,m)
    q=applyinv([(h0[3][j]+a0[3][j])/2 for j in I],action1,m)
    disp=[sum((gi[i][k]*q[k]for k in I),zero).norm()for i in I]
    v0=tensor.addm(h,tensor.negm(lie(disp)))
    assert all(not weight(v) for row in v0 for v in row)
    return v0,disp
def digest0(out):
    return [(10*i+j,v.k,min([int(t[0])for t in v.p.monoms()]+[200]),min([int(t[2])for t in v.p.monoms()]+[200]),powerG(v))
           for i in I for j in range(i,4)for v in (out[i][j],)if v]
if __name__=='__main__':
    initialize()
    tab=pair0()
    r,_=method(rm(tab['pair'],7,2))
    print('initial',digest0(r))
    st,v=flatshift(r)
    print('after',digest0(st))
    check_raw(st,tab)
    print('motion',[(y.k,len(y.p.monoms()))for y in v])
    (here/'noflatpole.json').write_text(json.dumps(data(st)))
