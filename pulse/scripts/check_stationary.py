"""Unseal the comparison *after* solving. Verify both complex coefficients including odd parts,
the time-moment conversion, a shifted exterior trial, and convergence with chosen disc tails."""
from vacuum import *
root=src
h=json.loads((pwd/'measured.json').read_bytes())
for f,sig in h['inputs'].items(): assert hashlib.sha256((src/f).read_bytes()).hexdigest()==sig
def power(ty,u):
    p=json.loads((root/f'{ty}_comparison.json').read_bytes())
    return sum(fmpq(q)*u**int(k)for k,q in p['difference'].items())
def amplitudes(c):
    s=c**2;d=(1-s).sqrt();u=acb(0,c)
    pi=arb.pi()
    f=fmpq(8,105)*(1+8*s)*(1+5*s/4)*3*pi*c/(3*pi*c/d).tanh()
    a=-(128*(7+44*s))/1485;b=128*(14-443*s)/4455
    k=-2*u*(4-5*u**2)*(1-8*u**2)/35
    g=(2*d).log()+(4+3*u/d).digamma().real-acb(4).digamma().real
    z=f+k*(2*g-fmpq(439,140))+u*(-122+1556*u**2-2390*u**4+225*u**6)/150
    return power('HPZ',u)+a*z,power('PPN',u)+b*z
def checked(k,row):
    c=arb(row['chi']);a,b=amplitudes(c)
    read=lambda z:acb(arb(z[0]),arb(z[1]))
    err=[abs(read(row[tag])-val)for tag,val in zip(('p','m'),(a,b))]
    assert max(e.upper()for e in err)<arb('1e-36')
    assert all(e.contains(0)for e in err)
    C,D=(-2*a+b).real,(-2*a-b).real
    assert (arb(row['Y0'])-4*C/15).contains(0) and (arb(row['Y90neg'])-4*D/15).contains(0)
    assert (arb(row['q'])-(56-179*c*c)/(28+707*c*c)).contains(0)
    assert D>0
    assert k!=3 or arb(row['C']).contains(0) and arb(row['C']).rad()<arb('1.56e-54')
    assert k==3 or (arb(row['C'])>0)==(k<3)
    return [float(e.upper()) for e in err]
def fault():
    # In the linear exterior a deliberately imposed trial moment c adds
    # c to its x^-6 coefficient, no growth. Read the induced change, not an error.
    c=arb('.55');u=acb(0,c);d=(1-c*c).sqrt()
    rows,m=packet('HPZ','trial')
    w=read_trial('HPZ',u,d,1+d)[1]
    rows.append([11,0,0,'2/7']);rows.append([11,1,0,'3/4'])
    w1=read_trial('HPZ',u,d,1+d)[1]
    rows.pop();rows.pop()
    e=(w1-w)/7+fmpq(2,7)+u*fmpq(3,4)
    assert e.contains(0)and abs(e)<arb('1e-65')
    return pack((w1-w)/7)
def convergence():
    crit=(arb(56)/179).sqrt()
    result=[]
    for c in [crit,arb('0.8')]:
        for ty in ['HPZ','PPN']:
            n=180 if c<arb('.6')else 330
            p=calc(ty,c,n)[0]
            ctx.prec=360
            q=calc(ty,c,n+65)[0]
            ctx.prec=288
            assert p.overlaps(q)
            assert q.real.rad()<p.real.rad()
            result.append([float(c),ty,str(p.real.rad().upper()),str(q.real.rad().upper())])
    for ty in ['HPZ','PPN']:
        a=calc(ty,arb('-.6'),190)[0]
        b=calc(ty,arb('.6'),190)[0]
        assert (a-b.conjugate()).contains(0)
    return result
def main():
    errors=[checked(j,r)for j,r in enumerate(h['records'])]
    out=dict(eight_pair_errors=errors,trial_change=fault(),precision_tests=convergence())
    print('eight pairs OK, worst complex enclosure difference',max(max(x)for x in errors),'shift',out['trial_change'])
    (pwd/'checked.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':main()