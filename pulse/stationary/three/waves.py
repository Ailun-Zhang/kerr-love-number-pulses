from cubic import *
def wave(l,m):
    a0=h31(l,m,1);b0=h31(l,m,-1)
    h=tensor.addm(a0,b0 if l%2 else tensor.negm(b0))
    q={0:tensor.bg}
    tensor.extend(q,1,h,[zero]*4,l,m)
    assert not any(any(r) for r in tensor.calc(q,1,l,m)[0])
    return h
def prepare0():
    initialize()
    rates={}
    for m in [1,3]:
        for l in range(max(m,2),8):
            q=wave(l,m)
            (out/f'w{l}_{m}.json').write_text(json.dumps(data(q),separators=(',',':')))
            f=op.Flinear(q,l,1,m)[0].norm()
            g=op.Flinear(q,l,-1,m)[0].norm()
            if m==3:
                ratio,r=divmod(f.p*S**f.k[0],future3(l-2,1))
                assert not r and not f.k[1]
                assert not g-Rat(ratio*future3(l-2,-1)*(-1)**(l-3))
                print(l,m,ratio)
                rates[str(l)]=str(ratio)
    (out/'ratio.json').write_text(json.dumps(rates))
if __name__=='__main__':prepare0()