"""Joint test of pulse symmetry, polarity, and a multi-frequency readout."""
from draw import *
from scipy.integrate import quad
def pulse_ft(k):
    return quad(lambda v:2*np.cos(k*v)*np.exp(-4*v*v/(1-v*v)),0,1,epsabs=5e-14,epsrel=5e-14)[0]
def source(name):
    with open(dat/(name+'.csv'))as f:return list(csv.DictReader(f))
def norm(x,t):return np.sqrt(np.trapezoid(x*x,t))
def gain():
    ds=source('branches')
    P={(int(r['L']),int(r['sign'])):np.hypot(float(r['ref_re']),float(r['ref_im'])) for r in ds if int(r['spin_offset'])==0 and r['profile']=='broad' and float(r['k'])==1.}
    def var(k):return sum((k**3*pulse_ft(k)*P[round(512/k),s])**-2 for s in (-1,1))
    weights=[([1],[1]),([1/2,1],[4/3,-1/3]),([1,2],[4/3,-1/3]),([1,2,4],[64/45,-20/45,1/45])]
    out=[np.sqrt(sum(v*v*var(k) for k,v in zip(a,b))/var(1))for a,b in weights]
    print('unit response noise SD ratio (512)',out)
    return out
if __name__=='__main__':gain()
