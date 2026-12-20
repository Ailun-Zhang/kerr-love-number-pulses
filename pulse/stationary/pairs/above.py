"""Assemble cubic sources of the real tide P N P and H P N.
H=G20, P=G22, N=G2,-2; all symbols monomial coefficients.
"""
from axis_exact import *
def readmat(fn):
    d=json.loads(Path(fn).read_bytes())
    def one(k):
        p,ex=d[k]
        return Rat(ctx.from_dict({tuple(row[:4]):R(row[4])for row in p}),tuple(ex))
    return tensor.sym(lambda i,j:one(4*i+j))
def sec(ty,shift=None,pair=None):
    p=pair0()
    hp=rm(p['h3'],3)
    hn=reverse(hp)
    hh=rm(p['h1'],2)
    hpn=readmat(local/'pn_regular.json')if pair is None else pair
    if shift is not None:hpn=tensor.addm(hpn,shift)
    hpn=tensor.addm(hpn,drift(tensor.g,rate0()))
    h={0:tensor.bg}
    if ty=='self':
        hpp=readmat(local/'pp_regular.json')
        tensor.part=pieces
        stages=[(1,2,2,hp),(2,4,4,hpp),(3,2,-2,hn),(4,4,0,hpn),(5,6,2,drift(hp,rate0()))]
    elif ty=='reverse':
        hap=readmat(local.parent/'resum/regular_pair.json')
        han=reverse(hap)
        tensor.part=lambda i:[(q,i^q)for q in range(i+1)if q&i==q]
        stages=[(1,2,0,hh),(2,2,2,hp),(4,2,-2,hn),(3,4,2,hap),(5,4,-2,han),(6,4,0,hpn),(7,6,0,drift(hh,rate0()))]
    else:raise ValueError(ty)
    with timevar():
        for tag,d,m,H in stages:
            w=vacancy(h,tag,d,m,H)
            if d<6:
                assert not any(any(row)for row in w),(tag,d,m)
    return tensor.negm(w),m
def azimuth(ty,shift=None,pair=None,save=True):
    q,m=sec(ty,shift,pair)
    for sign in (1,-1):
        v=multS(project(sourcebasis(q,6,sign),m,sign),m//2-1).norm()
        p,n=reduced(v)
        stamp('src',ty,sign,v.k,p.degrees(),len(p.monoms()),min(i-k for i,j,k,l in p.monoms()),max(i-k for i,j,k,l in p.monoms()))
        if save:(local/f'{ty}_raw{sign}.json').write_text(json.dumps(toobj(v),separators=(',',':')))
        try:
            part,pol=pp(v,m,sign,4)
            if save:(local/f'{ty}_proper{sign}.json').write_text(json.dumps({'V':toobj(part),'P':toobj(Rat(pol))},separators=(',',':')))
            stamp('OK',part.k,part.p.degrees(),len(part.p.monoms()),min(i-k for i,j,k,l in part.p.monoms()))
        except AssertionError as err:stamp('obstruction',str(err)[:144])
if __name__=='__main__':
    initialize()
    for ty in sys.argv[1:]or ('reverse','self'):azimuth(ty)
