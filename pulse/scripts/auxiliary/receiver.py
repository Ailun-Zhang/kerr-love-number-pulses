"""No spin, source, clock, material, pulse, or radial model in this receiver.
A coefficient is measured in units of the calibration body's coefficient.
Scoring labels are opened only after the estimates are written.
"""
from pathlib import Path
import csv,json,hashlib,math
root=Path(__file__).resolve().parents[2]/'build'/'data'
def write(name,r):
    with (root/name).open('w',encoding='utf8',newline='')as f:
        q=csv.DictWriter(f,list(r[0]));q.writeheader();q.writerows(r)
def field(record,name):return complex(float(record[name+'r']),float(record[name+'i']))
def estimate(z,mode):
    def h(tag):
        if mode=='sph':return field(z,tag+'S')
        x=field(z,tag+'A')
        if mode=='one_ray':return x
        return x+1j*field(z,tag+'B')
    p=h('tgtp')/h('calp');n=h('tgtn')/h('caln')
    v=.5*(p+n)
    return dict(run=int(z['run']),L=int(z['L']),mode=mode,plus_re=p.real,plus_im=p.imag,minus_re=n.real,minus_im=n.imag,
        estimate_re=v.real,estimate_im=v.imag,weakest_cal=min(abs(h('calp')),abs(h('caln'))))
def run():
    observations=root/'signals.csv'
    with observations.open(encoding='utf8')as f:
        answers=[estimate(y,k) for y in csv.DictReader(f) for k in ('sph','one_ray','two_orientations')]
    write('estimates.csv',answers)
    truth=json.loads((root/'truth.json').read_bytes())
    assert hashlib.sha256(observations.read_bytes()).hexdigest()==truth['signal_hash']
    target=complex(*truth['target'])
    scores=[];last={};sph={};amp={}
    for z in answers:
        k=z['run'],z['mode'];L=z['L'];a=complex(z['estimate_re'],z['estimate_im'])
        one=complex(z['plus_re'],z['plus_im'])
        plus=abs(one-target);both=abs(a-target)
        p=q='';higher=''
        if k in last:
            p=math.log2(last[k][0]/plus);q=math.log2(last[k][1]/both)
            higher=abs((4*a-amp[k])/3-target)
        amp[k]=a
        last[k]=plus,both
        if z['mode']=='sph':sph[z['run'],L]=a
        scores.append(dict(**z,law=truth['labels'][z['run']],one_error=plus,both_error=both,
            real_bias=a.real-target.real,imag_bias=a.imag-target.imag,
            single_magnitude=abs(abs(one)-abs(target)),double_magnitude=abs(abs(a)-abs(target)),
            gain=plus/both,order1=p,order2=q,across_L_error=higher,
            L_one=L*plus,L2_both=L**2*both,offmode=abs(a-sph[z['run'],L])))
    write('ratio.csv',scores)
    for v in scores:
        if v['L'] in (128,8192,65536):print(v['law'],v['mode'],v['L'],*[f'{v[k]:.6g}'for k in ('one_error','both_error','order1','order2','offmode')])
if __name__=='__main__':run()
