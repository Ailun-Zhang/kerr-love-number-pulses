"""Unprojected linear extreme, ingoing H x 22 experiment. Rational resummation tests."""
from optical import *
ik=[[aa*aa*s*den,-(1-aa*aa)*den,zero,-aa*den],
    [-(1-aa*aa)*den,-(1-2*z-aa*aa)*den,zero,-aa*den],
    [zero,zero,-s*den,zero],[-aa*den,-aa*den,zero,den/s]]
g0.g=bk;g0.gi=ik
g0.bg=g0.field0()
class safeunit:
    pass
def curv(h,d,sg=1):
    dic={0:g0.bg};m=2
    extend(dic,1,h,[zero]*4,d,m)
    r=1
    def dd(i,j,k,l):
        v=d+W[i]+W[j]
        return der(der(h[i][j],v,k,m),v+W[k]-1,l,m)
    def row(i,j):
        v=(dd(r,j,i,r)+dd(i,r,j,r)-dd(r,r,i,j)-dd(i,j,r,r))/2
        for t1,t2 in ((0,1),(1,0)):
            G=dic[t1][3];F0=dic[t2][4]
            for a0 in I:v+=G[a0][i][r]*F0[a0][r][j]-G[a0][i][j]*F0[a0][r][r]
        return v.norm()
    e=[-sg*u*z*s,zero,-s,F(sg)]
    return (sum((e[i]*e[j]*row(i,j)for i in I for j in I if e[i]and e[j]),zero)/(1+sg*u*z*c)**2/4).norm()
def cost(w):
    if not w:return []
    return sorted(((sum(1 for x in v.p.terms()),v.p.degrees()[2],i,j)for i in range(9)for j in range(9) for v in [w*(1-u*z*c)**i*(1+u*z*c)**j]))[:4]
def spin(w):
    if not w:return []
    return [(j,sum(1 for a,b,k,d in w.p.monoms()if int(k)==j))for j in range(num+1)]
if __name__=='__main__':
    H,(h,Y)=get(sys.argv[1]if len(sys.argv)>1 else '')
    out=addm(H,lie([part(v,3,0,0)for v in Y]))
    for sg0 in [1,-1]:
        v=curv(H,4,sg0)
        assert not (v-curv(out,4,sg0))
        print('Weyl',sg0,len(v.p.monoms()),cost(v),spin(v))
        q,h0,i,j=cost(v)[0]
        w=v*(1-u*z*c)**i*(1+u*z*c)**j
        print(str(w)[:720])
