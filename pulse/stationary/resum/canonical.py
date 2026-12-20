"""Algebraic (static Killing data) gauge for a pair and a triple.
Use the background shifts of X=x−u y, Xbar=x+u y and h_vw h_ww. 
Data owned by the older solver, never modified.
"""
from verify_weyl import *
import functools
def divu(v):
    p,e=divmod(v.p,U);assert not e,str(e)[:124]
    return F(p,v.b)
def divz(v,n):
    p,e=divmod(v.p,Z**n);assert not e
    return F(p,v.b)
def circ(h,d):
    # angular φ component of i_T *d g_v; background displacement is a pure gradient
    def slot(H,k,m):
        return mat(lambda i,l:der(H[0][l],k+W[l],i,m)-der(H[0][i],k+W[i],l,m))
    cur=slot(bk,0,0)
    ix=negm(mm(mm(ik,h),ik))
    return ((mm(mm(ik,slot(h,d,2)),ik)[1][2]+mm(mm(ix,cur),ik)[1][2]+mm(mm(ik,cur),ix)[1][2])*sg/2).norm()
def change(H,d=4):
    # Store r^(d+2), so expressions can contain 1/z^2. θ changes must be known at one higher spin, drop last order.
    h=mulm(H,u*z**2); f0=H[0][0];tt=circ(H,d)
    rr=(u*z*((1+aa**2*c*c)*f0+2*aa*c*tt)/2).norm()
    yy=(((1+aa**2*c*c)*tt+2*aa*c*f0)/2).norm()
    v1=(h[0][3]-rr*bk[0][3].dr(1)-yy*bk[0][3].dy()-2*bk[0][1]*rr)/2
    v2=(h[3][3]-rr*bk[3][3].dr(2)-yy*bk[3][3].dy()-4*bk[3][1]*rr)/4
    vv=(bk[3][3]*v1-bk[0][3]*v2)/s
    ww=(bk[0][0]*v2-bk[0][3]*v1)/s
    Yv=[v.norm()for v in [vv,rr*delta,yy*delta,ww]]
    # Apply with an extra factor delta^2. h−L_{Y/delta}g.
    def component(i,j):
        r=h[i][j]*delta**2
        for k in I:
            r-=Yv[k]*der(bk[i][j],W[i]+W[j],k,0)*delta
            r-=(der(Yv[k],d+3-W[k],i,2)*delta-Yv[k]*der(delta,0,i,0))*bk[k][j]
            r-=(der(Yv[k],d+3-W[k],j,2)*delta-Yv[k]*der(delta,0,j,0))*bk[k][i]
        return part(r,2,0,num-1)
    hc=sym(component)
    for v in [hc[0][0],hc[0][3],hc[3][3]]:assert not v,str(v)[:123]
    return hc,Yv
def inspect1(h):
    for i in I:
        for j in range(i,4):
            v=h[i][j]
            if not v:continue
            print(10*i+j,'range m',min(int(a)-int(b)for a,y,b,t in v.p.monoms()),max(int(a)-int(b)for a,y,b,t in v.p.monoms()),'best',min((int(w.p.degrees()[0]),len(w.p.monoms()),k)for k in range(8)for w in [part(v*sg**k,2,0,num-1)]),'total degree',[(int(w.p.degrees()[0]))for k in range(8)for w in [part(v*sg**k,2,0,num-1)]])
if __name__=='__main__':
    H,(h,Y)=get(sys.argv[1]if len(sys.argv)>1 else '')
    ref,q=change(H)
    inspect1(ref)
    out=addm(H,lie([part(v,3,0,0)for v in Y]))
    w,v=change(out)
    assert not any(any(row)for row in addm(ref,negm(w)))
    print('PASS optical gauge invariance')
