"""Replay the finite octupole matching with exact rational arithmetic.

Run from pulse/ as python -B scripts/ordinary33.py, optionally --fields.
The default path requires only the Python standard library.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import json
from math import comb
import os
from pathlib import Path
import sys

TAGS = {"HPZ": 1, "PPN": 2}


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def add(d, key, value):
    """Accumulate an exact coefficient and keep sparse dictionaries canonical."""
    if value:
        v = d.get(key, 0) + value
        if v:
            d[key] = v
        else:
            del d[key]


def row_add(d, row, j, value):
    if value:
        a = d.setdefault(row, {})
        add(a, j, value)
        if not a:
            del d[row]


def as_strings(d):
    return {str(k): str(d[k]) for k in sorted(d) if d[k]}


def load(path):
    return json.loads(path.read_bytes())


def force_data(packet, mult):
    # Rows (n,k) carry z^n u^k. Entries j are powers of y.
    # Remove the + helicity ground state (1+y)^2 and the double-curvature
    # convention's factor 3. The force still has labelled P,P legs.
    divided = {}
    for n, j, k, value in packet["terms"]:
        row_add(divided, (n, k), j, F(value)/(3*mult))
    for row, a in divided.items():
        for _ in range(2):
            quotient = {}
            while a:
                top = max(a)
                require(top >= 1, f"Missing (1+y)^2 factor at {row}")
                c = a.pop(top)
                add(quotient, top-1, c)
                add(a, top-1, -c)
            a = quotient
        divided[row] = a
    return divided


def times_g(series, power, last=None):
    """Multiply by (1-z^2 u^2 y^2)^power, including finite inverse series."""
    require(power >= 0 or last is not None, "Unbounded inverse requested")
    out = {}
    for (n,k), row in series.items():
        stop = power if last is None else (last-n)//2
        if power >= 0:
            stop = min(stop, power)
        for h in range(stop+1):
            fac = (-1)**h * comb(power,h) if power >= 0 else comb(h-power-1,h)
            for j, a in row.items():
                row_add(out, (n+2*h,k+2*h), j+2*h, fac*a)
    return out


@lru_cache(None)
def images(n, j, q):
    """Image of one numerator monomial after clearing the denominator.

    Apply D=r*d/dr and d/dy to r^(5-n) y^j / G^q.
    Each tuple contains coefficients in 1, eta, eta^2 where eta=1-G.
    The differences of exponents are relative to the input monomial.
    """
    p = 5-n
    g2 = (1,-2,1)
    dg = (p,-2*(p+q),p+2*q)      # G^(q+2) D(G^(-q) r^p)/r^p
    dd = (p*(p-1), -p*(p+2*q+1)-(p+2*q)*(p-3), (p+2*q)*(p+2*q-1))
    yg = (j,2*(q-j),j-2*q)
    yy = (j*(j-1), j*(2*q+3-j)+(2*q-j)*(j+1), (2*q-j)*(2*q+1-j))
    shifts = {}

    def emit(dn, dk, dj, poly, a):
        for h, item in enumerate(poly):
            if item:
                add(shifts, (dn+2*h,dk+2*h,dj+2*h), a*item)

    # (1-2z-u^2 z^2)D(D-1) + 6(1-z+u z)D - 6
    emit(0,0,0,dd,1)
    emit(1,0,0,dd,-2)
    emit(2,2,0,dd,-1)
    emit(0,0,0,dg,6)
    emit(1,0,0,dg,-6)
    emit(1,1,0,dg,6)
    emit(0,0,0,g2,-6)
    # (1-y^2)d_y^2 + (4-8y)d_y
    emit(0,0,-2,yy,1)
    emit(0,0,0,yy,-1)
    emit(0,0,-1,yg,4)
    emit(0,0,0,yg,-8)
    return tuple(shifts.items())


def subtract_image(rem, n, k, j, q, a):
    for (dn,dk,dj), factor in images(n,j,q):
        require(j+dj >= 0, "Negative angular power")
        row_add(rem, (n+dn,k+dk), j+dj, -factor*a)


def proper(force, power):
    """Solve for the strict proper part, then verify the full polynomial identity."""
    q = power-2
    polynomial = times_g(force,-power,5)
    rem = {row: a.copy() for row,a in force.items()}
    for row, terms in times_g(polynomial,power).items():
        for j,a in terms.items():
            row_add(rem,row,j,-a)
    require(min(n for n,k in rem) >= 6, "Polynomial subtraction failed")
    numer = {}

    # At n=6,7 the indicial operator is invertible on all angular polynomials.
    for n in (6,7):
        p = 5-n
        for k in sorted(k for nr,k in rem if nr == n):
            while (n,k) in rem:
                row = rem[n,k]
                j = max(row)
                den = (p-1)*(p+6)-j*(j+7)
                a = row[j]/den
                row_add(numer,(n,k),j,a)
                subtract_image(rem,n,k,j,q,a)

    # Only -2z D(D+2) raises n-k. A descending weight solve therefore
    # determines the free n=11 coefficient without a boundary fit.
    # The search bounds need not be postulated as a theorem. Any missing
    # terms would survive the final untruncated cleared-denominator test.
    low = min(n-k for n,k in rem)
    high = max(n-k for n,k in rem)-1
    for weight in range(high,low-1,-1):
        for n in range(8,6+2*q):
            k = n-weight
            if k < 0:
                continue
            p = 5-n
            for j, v in list(rem.get((n+1,k),{}).items()):
                a = v/(-2*p*(p+2))
                row_add(numer,(n,k),j,a)
                subtract_image(rem,n,k,j,q,a)

    require(not rem, f"Nonzero proper residual, first rows {list(rem)[:3]}")
    return numer, q, polynomial


@lru_cache(None)
def moment(j):
    # Integral against 21/64 (1-y)(1+y)^5 dy.
    return F(21,64)*sum((comb(5,i)- (comb(5,i-1) if i else 0))*F(2,j+i+1)
        for i in range(6) if not (i+j)%2) - (F(21,64)*F(2,j+7) if not j%2 else 0)


def projected(series):
    out = {}
    for (n,k), row in series.items():
        add(out, (n,k,0),sum((moment(j)*a for j,a in row.items()),F(0)))
    return out


@lru_cache(None)
def binom(p,h):
    # binomial(p,h) and d/dp binomial(p,h), also at negative integral p.
    a, b = F(1), F(0)
    for i in range(h):
        a,b = (p-i)*a/(i+1), ((p-i)*b+a)/(i+1)
    return a,b


def shifted(series, grade=11):
    # r^(5-n) log(r)^l -> x^(5-grade) log(x)^0 with x=r-1.
    out = {}
    for (n,k,l), a in series.items():
        require(l in (0,1), "Unexpected logarithm power")
        if n <= grade:
            add(out,k,a*binom(5-n,grade-n)[l])
    return out


def trial_rows(packet):
    require(packet["moment"] == [], "Expected a zero ordinary potential moment")
    out = {}
    for n,k,l,a in packet["trial"]:
        require(0 <= n <= 11 and l in (0,1), "Trial outside the prescribed jet")
        add(out,(n,k,l),F(a))
    return out


def radial_test(trial, rhs):
    # Compare the complete radial jet, including derivatives of log r.
    rem = rhs.copy()
    for (n,k,l), a in trial.items():
        p = 5-n
        for dn, dk, value, derivative in (
            (0,0,(p-1)*(p+6),2*p+5),
            (1,0,-2*p*(p+2),-4*(p+1)),
            (1,1,6*p,6),
            (2,2,-p*(p-1),1-2*p),
        ):
            if n+dn <= 11:
                add(rem,(n+dn,k+dk,l),-a*value)
                if l:
                    add(rem,(n+dn,k+dk,0),-a*derivative)
    require(not rem, f"Radial trial mismatch at {list(rem)[:4]}")


def poly_sum(*pairs):
    out = {}
    for weight, poly in pairs:
        for k, a in poly.items():
            add(out, k, weight*a)
    return out


def cleared_check(force, power, numer, q, polynomial):
    """Re-evaluate the rational equation using first derivatives only.

    This does not use the inversion stencil in images(). Both sides are
    polynomials, with no cuts in radius, latitude or spin.
    """
    rem = {row:a.copy() for row,a in force.items()}

    def subtract(data, c=1, dn=0, dk=0, dj=0):
        for (n,k), row in data.items():
            for j, a in row.items():
                row_add(rem,(n+dn,k+dk),j+dj,-c*a)

    def derivative(data, den, y_axis=False, offset=0):
        out = {}
        for (n,k),row in data.items():
            for j,a in row.items():
                if y_axis:
                    if j:
                        row_add(out,(n,k),j-1,j*a)
                    row_add(out,(n+2,k+2),j+1,(2*den-j)*a)
                else:
                    p = 5-n+offset
                    row_add(out,(n,k),j,p*a)
                    row_add(out,(n+2,k+2),j+2,-(p+2*den)*a)
        return out

    d = derivative(numer,q)
    dd = derivative(d,q+1,offset=-1)
    y = derivative(numer,q,True)
    yy = derivative(y,q+1,True)
    d, y = times_g(d,1), times_g(y,1)
    subtract(times_g(polynomial,power))
    subtract(dd)
    subtract(dd,-2,dn=1)
    subtract(dd,-1,dn=2,dk=2)
    subtract(d,6)
    subtract(d,-6,dn=1)
    subtract(d,6,dn=1,dk=1)
    subtract(times_g(numer,2),-6)
    subtract(yy)
    subtract(yy,-1,dj=2)
    subtract(y,4)
    subtract(y,-8,dj=1)
    require(not rem, f"Full differential identity failed at {list(rem)[:3]}")


@lru_cache(None)
def angular_mode(j):
    """Monic eigenpolynomial of (1-y^2) d_y^2 + (4-8y)d_y."""
    h = {j:F(1)}
    for i in range(j-1,-1,-1):
        h[i] = -(i+1)*(4*h[i+1]+(i+2)*h.get(i+2,0))/(j*(j+7)-i*(i+7))
    return h


def resonances(polynomial):
    # Angular degree ell=3+j. After dividing the input by 3, the signed
    # monic gravity multiplier is (-1)^j ell(ell-1)/6 for these legs.
    modes = {}
    for (n,k), row in polynomial.items():
        rem = row.copy()
        while rem:
            j = max(rem)
            coeff = rem[j]
            add(modes.setdefault(j,{}),(n,k,0),coeff)
            for i, b in angular_mode(j).items():
                add(rem,i,-coeff*b)

    alpha = {}
    for j, data in sorted(modes.items()):
        ell = 3+j
        a = {}
        poly = {p:shifted(data,5-p) for p in range(6)}
        for p in range(5,-1,-1):
            den = (p-1-j)*(p+6+j)
            if den == 0:
                fac = F(6*(-1)**j,ell*(ell-1)*(2*ell+1))
                a = {k:b*fac for k,b in poly[p].items()}
                break
            for k, val in poly[p].items():
                x = val/den
                if p:
                    add(poly[p-1],k+1,-6*p*x)
                if p>=2:
                    add(poly[p-2],k,p*(p-1)*x)
                    add(poly[p-2],k+2,p*(p-1)*x)
        if a:
            alpha[ell]=a
    return alpha


def source_check(pulse):
    """Fresh process for the exact tensor ring. Reads the supplied positive kernel."""
    sys.path.insert(0,str(pulse/"stationary"/"three"))
    import waves as w
    w.initialize()
    checked = 0
    for i in range(4):
        for j in range(i,4):
            for a in range(5):
                for b in range(5-a):
                    sample = w.op.sample(i,j,a,b,1,3)
                    require(not w.op.project(sample[:-1],3,1)-sample[-1],
                            f"Positive projection failed at {(i,j,a,b)}")
                    checked += 1
    require(checked==150, "Jet count changed")
    for ell in (3,4,5):
        wave = w.wave(ell,3)
        curv = w.op.Flinear(wave,ell,1,3)[0].norm()
        factor = (-1)**(ell-3)*ell*(ell-1)//2
        require(not curv-w.Rat(factor*w.future3(ell-2,1)), "Mode normalization")
    for tag, (h,d,m) in w.inputs().items():
        supplied = w.readmat(w.out/(tag+".json"))
        require(all(not (supplied[i][j]-h[i][j]).norm() for i in range(4)
                    for j in range(4)), f"Linear field mismatch for {tag}")
    pairs = {pair:w.readmat(w.out/(pair+"_fixed.json")) for pair in ("HZ","PN","PZ")}
    for name,m in (("P",2),("Z",1),("HZ_fixed",1),("PN_fixed",1),("PZ_fixed",3),
                   ("../pairs/pp_zero",4),("../resum/regular_pair",2)):
        h = w.readmat(w.out/(name+".json"))
        require(all(v.norm().k[2]>=0 for row in h for v in row if v), "Horizon pole")
        require(not w.axis_test(h,m), f"Axis test for {name}")
    for tag in TAGS:
        ric = w.history(tag,pairs)
        value = w.op.project(w.sourcebasis(ric,7,1),3,1).norm()
        packet = w.fromobj(load(pulse/"inputs"/(tag+"_force.json")))
        require(not (value-packet).norm(), f"Force differs for {tag}")
    print("Positive-helicity kernel, mode factors and two exact metric forces passed.",
          file=sys.stderr)


def field_check(pulse):
    """Recompute the two common-gauge trial fields, truncating in 1/r only."""
    import subprocess
    sys.dont_write_bytecode=True
    for key in ("DK","NG","NS","KN_RADIAL_DEPTH","PYTHONPATH","USE_U","USE_Q"):
        os.environ.pop(key,None)
    os.environ["DEPTH3"]="11"
    os.environ["PYTHONDONTWRITEBYTECODE"]="1"
    subprocess.run([sys.executable,"-B",str(Path(__file__).resolve()),"--pulse",
                    str(pulse),"--source-check"],check=True,stdout=sys.stderr)
    sys.path.insert(0,str(pulse/"stationary"/"three"))
    import trial33 as t
    require(t.D==11, "Unexpected radial depth")

    # The inherited optical module sets a spin cap for other calculations.
    # Its background depends on u only via uz at these radial grades.
    # Remove the cap in memory, check the inverses and rebuild all background
    # derivative data before reading or using any tidal field.
    def radial_trim(p):
        return p % t.g0.M if p and p.degrees()[0]>t.D else p

    t.g0.trim=radial_trim
    require(not t.sg*t.den-1, "Background inverse")
    require(not t.delta*t.g0.delinv-1, "Radial inverse")
    require(all(not (t.mm(t.bk,t.ik)[i][j]-int(i==j))
                for i in range(4) for j in range(4)), "Metric inverse")
    t.g0.bg=t.g0.field0()
    require((t.u**37*t.z**11).p.degrees()[2] == 37, "Unexpected spin truncation")

    from contextlib import redirect_stdout
    result={}
    for tag,mult in TAGS.items():
        fields,d,m = t.fromco(tag)
        for ix in (3,5,6):
            pair = "".join(letter for i,letter in enumerate(tag) if ix & (1<<i))
            if pair in ("HZ","PZ","PN"):
                fixed=t.read(pair+"_fixed")
                require(all(not (fields[ix][i][j]-fixed[i][j])
                            for i in range(4) for j in range(4)), "Pair column mismatch")
        with redirect_stdout(sys.stderr):
            logs=t.compute(tag,(fields,d,m))
        initial=t.observe(fields,d,m)
        for ix in (3,5,6):
            if ix in initial:
                require(all(not t.grow(initial[ix],d[ix],ell)
                            for ell in range(max(2,m[ix]),d[ix]+1)), "Unwanted pair growth")
        adj,_=t.normalize(initial[7],7,3)
        fields[7]=t.addm(fields[7],adj)

        def readout():
            obs=t.observe(fields,d,m)[7]
            require(all(not t.grow(obs,7,ell) for ell in range(3,8)), "Unwanted growth")
            moment=t.ord0(t.ord0(obs[3],0,11),3,0)
            pos=t.curv(fields[7],1)
            require(not pos-t.curv(fields[7],-1), "Helicities disagree")
            require(not pos.b and all(j==0 for n,j,k,l in pos.p.monoms()), "Projection")
            rows={(int(n),int(k),int(l)):F(str(a/mult)) for (n,j,k,l),a in pos.p.terms()}
            return moment,rows

        xi, raw=readout()
        fields[7]=t.addm(fields[7],t.mulm(t.decay3(),-xi*t.z**11))
        zero, normalized=readout()
        require(not zero, "Trial has nonzero ordinary potential moment")
        require(normalized==trial_rows(load(pulse/"inputs"/(tag+"_actuator.json"))),
                f"Trial packet mismatch for {tag}")
        def convert(value):
            return {int(k):F(v) for k,v in t.scalar(value/mult).items()}
        ordinary=convert(xi)
        check=raw.copy()
        for k,value in ordinary.items():
            add(check,(11,k,0),-value)
        require(check==normalized, "Free-decay shift did not cancel")
        result[tag]=(ordinary,shifted(raw),
                     {j:convert(value) for j,value in logs.items() if j>=3})
    return result


def evaluate(pulse,fields=None):
    require(moment(0)==1,"Angular normalization")
    result={}
    for tag,mult in TAGS.items():
        data=pulse/"inputs"
        source=load(data/(tag+"_force.json"))
        trial=trial_rows(load(data/(tag+"_actuator.json")))
        power=source["power"]
        force=force_data(source,mult)
        numer,q,pol=proper(force,power)
        cleared_check(force,power,numer,q,pol)
        alpha=resonances(pol)
        require(set(alpha)=={3,4,5}, "Unexpected resonant degrees")
        require(alpha[3]=={k:v for (n,k,l),v in trial.items() if n==4 and l==1},
                "The resonant source and trial logarithm disagree")
        radial_test(trial,projected(times_g(force,-power,11)))
        v=shifted(projected(times_g(numer,-q,11)))
        t0=shifted(trial)
        diff=poly_sum((1,v),(-1,t0))
        require(not any(k%2==0 for k in diff), f"{tag}: even remainder is nonzero")
        require(set(diff)=={1,3,5,7,9}, f"{tag}: unexpected odd powers")
        require(max(v)==max(t0)==12, f"{tag}: degree changed")
        require(as_strings(diff)==load(data/(tag+"_comparison.json"))["difference"],
                f"{tag}: mismatch with the published odd coefficients")
        out={
            "labels_divisor":mult, "proper_denominator_power":q,
            "numerator_n_min_max":[min(n for n,k in numer),max(n for n,k in numer)],
            "numerator_k_max":max(k for n,k in numer),
            "numerator_weight_min_max":[min(n-k for n,k in numer),max(n-k for n,k in numer)],
            "separated_alpha":{str(j):as_strings(a) for j,a in alpha.items()},
            "proper_x_minus6":as_strings(v), "trial_zero_x_minus6":as_strings(t0),
            "even_difference":as_strings({k:a for k,a in diff.items() if k%2==0}),
            "Q":as_strings(diff)
        }
        if fields is not None:
            xi,raw,growth=fields[tag]
            require(alpha==growth, f"{tag}: angular and metric resonances disagree")
            require(diff==poly_sum((1,xi),(1,v),(-1,raw)), f"{tag}: trial dependence")
            out["free_xi_x_minus4"]=as_strings(xi)
            out["free_trial_x_minus6"]=as_strings(raw)
        result[tag]=out
    return result


def main():
    if not __debug__:
        raise SystemExit("Run without -O, so all field checks remain active.")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pulse",type=Path,default=Path(__file__).resolve().parents[1],
                        help="directory containing inputs/ and stationary/")
    parser.add_argument("--fields",action="store_true",
                        help="also rebuild the metric force and both trial choices with python-flint")
    parser.add_argument("--source-check",action="store_true",help=argparse.SUPPRESS)
    args=parser.parse_args()
    pulse=args.pulse.resolve()
    if args.source_check:
        return source_check(pulse)
    fields=field_check(pulse) if args.fields else None
    values=evaluate(pulse,fields)
    print(json.dumps(values,indent=2,sort_keys=False))


if __name__=="__main__":
    main()
