"""Common angular coordinates, recurrence, and conventions for the finite experiment."""
from pathlib import Path
from functools import lru_cache
import numpy as np

BASE=Path(__file__).resolve().parents[1]
BUILD=BASE/'build'
DATA=BUILD/'results'
TRACE=BUILD/'traces'
for d in (DATA,TRACE):d.mkdir(parents=True,exist_ok=True)
ANGLES=np.pi*np.arange(6)/6.
C3=np.sqrt(21/(128*np.pi))
LAT=np.sqrt((120+np.array([-1.,1.])*np.sqrt(120**2-4*165*11))/(2*165))
Y=np.array([-LAT[0],LAT[0],-LAT[1],LAT[1]])
MU=np.array([1,.5,1/3,7/30,29/165,3/22,47/429])
WEIGHT=np.linalg.solve(np.vstack([Y**i for i in range(4)]),MU[:4])
SCREEN=(1+Y)**2*np.sqrt(1-Y**2)
assert max(abs(WEIGHT@Y**j-MU[j])for j in range(6))<1e-14
assert abs(WEIGHT@Y**6-MU[6]+56/14157)<1e-14
def cosmatrix(n):
    l=np.arange(3,n+3,dtype=float)
    m=l[1:]
    q=np.sqrt((m*m-9)*(m*m-4))/(m*np.sqrt(4*m*m-1))
    return np.diag(6/(l*(l+1)))+np.diag(q,1)+np.diag(q,-1)
def screenpoly(y,n):
    """Stripped spherical harmonics p_l(y), starting at l=3."""
    y=np.atleast_1d(y)
    D=cosmatrix(n)
    out=[np.ones_like(y)]
    for j in range(n-1):
        z=(y-D[j,j])*out[-1]
        if j:z=z-D[j,j-1]*out[-2]
        out.append(z/D[j,j+1])
    return np.column_stack(out)
def angular_series(order=5):
    """Real normalized spin −2 eigenvector in c=chi*omega, m=3, monic at zero."""
    n=order+3; D=cosmatrix(n)
    ell=3+np.arange(n)
    diag=ell*(ell+1)-12
    v=np.zeros((order+1,n));v[0,0]=1
    u=np.zeros(order+1)
    for j in range(1,order+1):
        rhs=-4*D@v[j-1]-(D@(D@v[j-2]) if j>1 else 0)
        u[j]=rhs[0]
        for r in range(1,j):
            rhs=rhs-u[r]*v[j-r]
        v[j,1:]=-rhs[1:]/diag[1:]
    norm=np.array([sum(v[t]@v[k-t] for t in range(k+1)) for k in range(order+1)])
    g=np.zeros(order+1);g[0]=1
    for j in range(1,order+1):
        g[j]=-sum(g[a]*g[b]*norm[j-a-b] for a in range(j) for b in range(min(j,j-a+1)))/2
    a=np.array([sum(g[t]*v[k-t] for t in range(k+1))for k in range(order+1)])
    assert all(np.all(r[j+1:]==0)for j,r in enumerate(a))
    assert max(abs(sum(a[j]@a[k-j]for j in range(k+1)))for k in range(1,order+1))<1e-13
    return a[:,:order+1]
def location(tag,off,L):
    return TRACE/f'{tag}_{off:+d}_{L}.npz'

