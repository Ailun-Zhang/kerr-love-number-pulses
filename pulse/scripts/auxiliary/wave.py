"""Inverse transform at fixed v=u/L of dimensionless equatorial outgoing response."""
from transfer import *
from scipy.optimize import minimize_scalar,brentq
from scipy.interpolate import CubicSpline
from numpy.linalg import norm
def pulse(v,j=0):
    z=np.clip(v,-1.+1e-8,1.-1e-8)
    x=z*z;y=1-x
    g=np.exp(-4*x/y)
    if j==0:return g
    if j==3:return -32*z*(-3+x+15*x*x+3*x**3)/y**6*g
    if j==4:return 32*(3+3*x-106*x*x+78*x**3+135*x**4+15*x**5)/y**8*g
    raise ValueError(j)
def taper(x):
    y=np.clip(x,.0001,.9999)
    return expit(1/y-1/(1-y))
def raw(a):
    with np.load(ROOT/('K%.3f.npz'%a),allow_pickle=False)as f:
        assert abs(f['a']-a)<1e-12
        return f['w'],f['out']
class Band:
    def __init__(self,a,step=1,mode='raw',table0=None):
        self.a=a
        w,y=raw(a)if table0 is None else table0
        ids=np.unique(np.r_[np.arange(0,len(w),step),len(w)-1])
        self.w=w[ids];self.y=y[:,ids];self.mode=mode
        self.splines=[]
        for sg,values in zip([1.,-1.],self.y):
            # Never insert a value at zero, whose Fourier weight is zero.
            profile=values/self.phase(sg*self.w)[:,None]
            self.splines.append(make_interp_spline(np.cbrt(self.w),profile,k=5))
    def phase(self,w):
        if self.mode=='raw':return np.ones_like(w)
        if self.mode=='log':return np.exp(2j*w*np.log(2*abs(w)))
        raise ValueError(self.mode)
    def sample(self,w):
        assert max(abs(w))<=self.w[-1]+1e-12
        vals=np.zeros((len(w),2),complex)
        for positive,spline in zip([True,False],self.splines):
            active=w>0 if positive else w<0
            t=w[active]
            if len(t):
                assert min(abs(t))>=self.w[0]*.99999
                vals[active]=spline(np.cbrt(abs(t)))*self.phase(t)[:,None]
        return vals
class Trial:
    def __init__(self,P=64,per=1024,xcut=398.,soft=315.):
        self.P=P;self.per=per;self.n=P*per
        self.v=(np.arange(self.n)-self.n//2)/per
        self.xi=np.fft.fftfreq(self.n,d=1/per)*2*np.pi
        self.f=pulse(self.v)
        self.cut=taper((abs(self.xi)-soft)/(xcut-soft))
        self.m=(self.xi!=0)&(self.cut>0)
        self.x=self.xi[self.m]
        # Numerator from prescribed input pulse. +i frequency sign uses ifft.
        self.D=(-1j*self.xi)**3*np.fft.ifft(self.f)*self.cut
        self.goal=4/15*pulse(self.v,3);self.der=4/15*pulse(self.v,4)
        self.goalhat=np.fft.ifft(self.goal)
        self.base_error=norm(np.fft.fft(4/15*self.D)-self.goal)/norm(self.goal)
    def make(self,band,L):
        B=band.sample(self.x/L)
        Y=np.zeros((2,self.n),complex)
        Y[:,self.m]=self.D[self.m][None,:]*B.T
        return Y,np.fft.fft(Y,axis=1)
    def optimal(self,Y,L):
        # Exact best translation in the periodic comparison, no amplitude fit.
        use=Y[self.m]*self.goalhat[self.m].conj()
        def grad(t):
            return (use*(-1j*self.x)*np.exp(-1j*self.x*t/L)).real.sum()
        opt=minimize_scalar(lambda d:-(use*np.exp(-1j*self.x*d/L)).real.sum(),bounds=(-.10*L,.10*L),
                method='bounded',options=dict(xatol=1e-10)).x
        x0=brentq(grad,opt-.0001,opt+.0001)
        return x0
    def analyze(self,band,L):
        Y,wave=self.make(band,L);z=wave[0];g=self.goal
        sphere=-2*C3*wave[1]
        shift=self.optimal(Y[0],L)
        A=max(abs(g));N=norm(g)
        t=self.v
        def vmax(y):
            p=np.argmax(y.real)
            r=slice(p-5,p+6)
            f=CubicSpline(t[r],y[r].real)
            top=brentq(lambda u:f(u,1),t[p-1],t[p+1])
            return top,f(top)
        u0,A0=vmax(g)
        up,Ap=vmax(z.real)
        un,An=vmax(-z.real)
        gl=4/15*pulse(t-shift/L,3)
        g0=4/15*pulse(t+2*np.log(L)/L,3)
        ray=norm(z-g)/N
        return dict(a=band.a,L=L,peak_v=up,peak_value=Ap,trough_v=un,trough_value=-An,
            peak_rel=Ap/A0-1,peak_shift_M=(up-u0)*L,
            sup=max(abs(z-g))/A0,sup_real=max(abs(z.real-g))/A0,sup_im=max(abs(z.imag))/A0,
            L2=ray,L2_real=norm(z.real-g)/N,L2_im=norm(z.imag)/N,
            shift=shift,shift_removed=shift+2*np.log(L),linear_shift=-L*np.dot(z.real,self.der)/norm(self.der)**2,
            L2_aligned=norm(z-gl)/N,L2_logonly=norm(z-g0)/N,
            ray_sphere=norm(z-sphere)/N,L2_sph=norm(sphere-g)/N,
            prior1=max(abs(z[t< -1.5]))/A0,late1=max(abs(z[t>1.5]))/A0,
            template_peak=A0,template_v=u0,scaled_L2=ray*L,scaled_aligned=norm(z-gl)*L/N)
def run():
    t=Trial();rows=[];trace=[]
    for a in [.8,.525]:
        B=Band(a)
        for L in [128,192,256,384,512,768,1024,1536,2048,3072,4096,6144,8192,12288,16384,24576,32768]:
            z=t.analyze(B,L);rows.append(z)
            print(a,L,*['%.5g'%z[k]for k in ['L2','L2_real','L2_im','shift','shift_removed','L2_aligned','sup','prior1']],flush=True)
        if a==.8:
            x=t.make(B,128)[1][0];y=t.make(B,8192)[1][0]
            for k in np.where((abs(t.v)<=1.25)&(np.arange(t.n)%4==0))[0]:
                trace.append(dict(v=t.v[k],analytic=t.goal[k],
                     L128_re=x[k].real,L128_im=x[k].imag,L8192_re=y[k].real,L8192_im=y[k].imag))
            table('chart',trace)
    table('errors',rows)
    print('template FFT error',t.base_error,flush=True)
if __name__=='__main__':run()
