"""Full spin source of the H² B metric projected on the extreme Weyl scalar."""
from forcing import *
def geth2():
    tab=json.loads((here.parent/'ing'/'pair12_36.json').read_bytes())
    ls=[]
    for v in tab['h2']:
        p=ctx.from_dict({(n,y,t,k):R(val)for n,y,t,k,val in v[:-1]})
        p=p*SG**3
        for (n,y,t,k),v0 in p.terms():
            assert n<=12 or n>12 and t>12, (n,y,t,k)
        tr=ctx.from_dict({k:v0 for k,v0 in p.terms()if k[0]<=12})
        ls.append(Rat(tr,(v[-1],-3,0)))
    return tensor.sym(lambda i,j:ls[4*i+j])
def pieces(j):
    n=j%3;m=j//3
    return [(x+3*y,j-x-3*y) for x in range(n+1)for y in range(m+1)]
def prepare():
    initialize()
    dat=pair0()
    g={0:tensor.bg}
    p=solution()
    tensor.part=pieces
    for tag,h in [(1,rm(dat['h1'],2)),(2,geth2()),(3,rm(dat['h3'],3)),(4,p),(5,tensor.empty()[0])]:
        d=2*(tag%3+tag//3);m=2*(tag//3)
        tensor.extend(g,tag,h,[zero]*4,d,m)
        res=tensor.calc(g,tag,d,m)[0]
        if tag<5:assert not any(any(row)for row in res)
        stamp('metric',tag)
    return g,tensor.negm(res)
def reduced(v):
    p=v.p; k=v.k
    assert k[0]>=0 and k[1]<=0 and not k[2]
    return p*S**k[0],-k[1]
def toobj(v):
    n,e=reduced(v)
    return {'power':e,'terms':[[int(i),int(y),int(b),str(w)]for(i,y,b,t),w in n.terms()]}
def fromobj(v):
    return Rat(ctx.from_dict({(i,y,b,0):R(w)for i,y,b,w in v['terms']}),(0,-v['power'],0))
if __name__=='__main__':
    g,res=prepare()
    for sign in [1,-1]:
        v=combo(sourcebasis(res,6,sign),sign)
        print(sign,v.k,v.p.degrees(),len(v.p.monoms()))
        n,e=reduced(v)
        dct=toobj(v)
        print('weight',min(row[0]-row[2]for row in dct['terms']),max(row[0]-row[2]for row in dct['terms']))
        (here/f'source{sign}.json').write_text(json.dumps(dct,separators=(',',':')))
