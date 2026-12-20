"""Kerr pulse geometry, controlled annulus and sign test. Recomputed at print dimensions.
There are no raster inputs. Supply data/ and execute from a source checkout.
"""
import csv,json
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Wedge, FancyArrowPatch, Arc, Polygon, Rectangle
from matplotlib import patheffects as pe
from matplotlib.ticker import FuncFormatter,NullLocator
import sys
root=Path(__file__).resolve().parents[1]
snapshots='--snapshots' in sys.argv
out=root/'build'/('snapshot_figures' if snapshots else 'figures')
dat=root/'snapshots' if snapshots else root/'build'/'data'
windata=root.parent/'window'/('data' if snapshots else 'build/results')
out.mkdir(exist_ok=True,parents=True)
ink='#192639';navy='#214781';teal='#007974';ochre='#ae6103';red='#bf4725';ghost='#8d9ba7'
dim='#4d6271';fade='#c2ccd1'
plt.rcParams.update({'font.family':'STIXGeneral','mathtext.fontset':'stix','pdf.fonttype':42,'font.size':9.,
    'axes.edgecolor':ink,'text.color':ink,'axes.labelcolor':ink,'axes.linewidth':.62,
    'xtick.color':ink,'ytick.color':ink,'xtick.labelsize':8.6,'ytick.labelsize':8.6,
    'xtick.major.size':3,'ytick.major.size':3,'xtick.major.width':.64,'ytick.major.width':.64,
    'xtick.major.pad':2.8,'ytick.major.pad':2.4,'lines.solid_capstyle':'round','path.simplify':False,
    'axes.spines.top':False,'axes.spines.right':False,'savefig.facecolor':'white'})
def save(f,name):
    f.savefig(out/(name+'.pdf'),bbox_inches='tight',pad_inches=.025,metadata={'Creator':'Matplotlib','CreationDate':None,'ModDate':None})
    plt.close(f)
def text(a,x,y,txt,**kwargs):
    st=dict(fontsize=8.7,ha='center',va='center',color=ink)
    st.update(kwargs)
    return a.text(x,y,txt,**st)
def line(a,x,y,X,Y,c=ink,lw=.82,**opts):
    return a.plot([x,X],[y,Y],lw=lw,c=c,**opts)
def arrow(a,x,y,X,Y,c=ink,lw=.95,size=7,style='-|>',**opts):
    a.add_patch(FancyArrowPatch((x,y),(X,Y),arrowstyle=style,mutation_scale=size,shrinkA=0,shrinkB=0,
                                linewidth=lw,color=c,**opts))
def figaxes(f,left,bottom,width,height):
    w,h=f.get_size_inches()
    return f.add_axes([left/w,bottom/h,width/w,height/h])
def third(v):
    z=np.zeros_like(v);inside=abs(v)<1.
    t=v[inside];x=t*t
    z[inside]=np.exp(-4*x/(1-x))*32*t*(3-x-15*x*x-3*x**3)/(1-x)**6
    return z
chi0=np.sqrt(56/179)
def cd(x):
    s=x*x; M=(8/105)*(128/4455)*(1+8*s)*(1+1.25*s)*3*np.pi*x/np.tanh(3*np.pi*x/np.sqrt(1-s))
    return (M*(56-179*s),M*(28+707*s))
def drawn_axes(f,off,bottom,w,h):
    q=figaxes(f,off,bottom,w,h)
    q.set(xlim=(0,w),ylim=(0,h));q.set_aspect('equal');q.axis('off')
    return q
def pulse():
    f=plt.figure(figsize=(7.03,3.34))
    v=np.linspace(-1.,1.,1601);F=4*third(v)/15
    for j in (0,1):
        x0=[.44,4.02][j];width=2.95
        a=figaxes(f,x0,.382,width,1.61)
        g=drawn_axes(f,x0-.34,2.19,width+.40,1.12)
        gamma,psi=[(0.,0.),(np.pi/6,np.pi/2)][j]
        text(g,.01,1.02,['(a)  Aligned','(b)  Rotated'][j],ha='left',weight='bold',fontsize=9.7)
        text(g,.045,.67,[r'$\alpha=0^\circ$',r'$\alpha=30^\circ$'][j],ha='left',fontsize=9.3,color=teal)
        text(g,.045,.45,[r'$\psi=0^\circ$',r'$\psi=90^\circ$'][j],ha='left',fontsize=9.3,color=ochre)
        x=1.66;y=.515
        th=np.linspace(0,2*np.pi,460)
        r=.305*(1+.25*np.cos(2*(th-gamma)))
        g.fill(x+r*np.cos(th),y+r*np.sin(th),fc='#dff1ee',ec=teal,lw=.74)
        line(g,x,y,3.13,y,dim,.59,ls=(0,(1.7,2.5)))
        dx,dy=.56*np.cos(gamma),.56*np.sin(gamma)
        arrow(g,x-dx,y-dy,x+dx,y+dy,teal,.9,5.8,'<->')
        b=gamma+psi;arrow(g,x,y,x+.504*np.cos(b),y+.504*np.sin(b),ochre,1.75,8)
        if j:
            g.add_patch(Arc((x,y),.94,.94,theta1=30,theta2=120,lw=.53,color=ochre))
            text(g,x+.19,y+.512,r'$\psi$',color=ochre,fontsize=9.4)
            g.add_patch(Arc((x,y),1.31,1.31,theta1=0,theta2=30,lw=.56,color=teal))
            text(g,x+.735,y+.178,r'$\alpha$',color=teal,fontsize=9.4)
        for rr,col in ((.106,ink),(.047,'white'),(.029,ink),(.008,'white')):
            g.add_patch(Circle((x,y),rr,color=col,zorder=5,lw=0))
        if not j:
            text(g,1.59,.928,'quadrupole axis',fontsize=8.4,color=teal)
            text(g,2.07,.117,'octupole pulse',fontsize=8.45,color=ochre)
            line(g,2.04,.19,2.04,.455,ochre,.48)
        ex=3.012
        g.add_patch(Circle((ex,y),.04,ec=ink,fc='white',lw=.75,zorder=4))
        g.add_patch(Circle((ex,y),.014,ec='none',fc=ink,zorder=5))
        text(g,ex,y+.159,r'$+x$',fontsize=8.8)
        text(g,ex,y-.182,'observer',fontsize=8.3)
        scale=100**j
        a.set(xlim=(-1,1),ylim=(-2.38*scale,2.38*scale))
        line(a,-1,0,1,0,ghost,.6)
        a.set_xticks([-1,-.5,0,.5,1],labels=['−1','−0.5','0','0.5','1'])
        a.set_yticks(np.array([-2.,-1.,0.,1.,2.])*scale)
        a.set_xlabel(r'Retarded time $u/L$',fontsize=9.2,labelpad=1.3)
        if j==0:
            a.set_ylabel(r'$(L/M)^3\,\mathcal{H}_+$',fontsize=10.2,labelpad=2)
            for d,c,ls in [(-.01,navy,'-'),(.01,red,(0,(4,1.8)))]:
                C,D=cd(chi0+d)
                a.plot(v,C*F,lw=1.35,c=c,ls=ls,zorder=3)
            a.plot(v,0*v,c=ink,lw=1.12)
            for yy,dc,c,ls in [(2.02,'-',navy,'-'),(1.49,'+',red,(0,(4,1.8)))]:
                line(a,-.272,yy,-.122,yy,c,1.27,ls=ls)
                text(a,-.082,yy,r'$\chi_*'+dc+'0.01$',color=c,fontsize=8.45,ha='left')
            text(a,.013,-1.80,r'$\chi=\chi_*$'+'   zero at all times',fontsize=8.45)
            assert abs(cd(chi0)[0])<1e-13
        else:
            C,D=cd(chi0)
            assert abs(D-14.011537)<1.e-5
            a.plot(v,-D*F,lw=1.45,c=teal)
            a.fill_between(v,-D*F,0,lw=0,fc='#def0ee')
            text(a,.165,157,r'$\chi=\chi_*$',color=teal,fontsize=9.5)
            text(a,-.14,-165,rf'$D\simeq {D:.2f}$',color=teal,fontsize=9)
    save(f,'turn_pulse')



def shell():
    f=plt.figure(figsize=(7.05,2.09))
    a=drawn_axes(f,0.,0.,7.05,2.09)
    y=1.22;x=.65;inner=.355;r0=.827;ra=1.125;rb=2.20;rc=2.533
    rR=6.74
    a.add_patch(Rectangle((.05,.59),rR-.05,1.25,fc='#f6f9fa',ec='none'))
    def strip(r,rr,c,edge,strok=.45):
        q=np.linspace(-.621,.621,161)
        l=np.sqrt(np.maximum(r*r-q*q,0))
        u=np.sqrt(np.maximum(rr*rr-q*q,0))
        a.fill_betweenx(y+q,x+l,x+u,color=c,lw=0)
        for m in (l,u):a.plot(x+m,y+q,c=edge,lw=strok)
    strip(ra,rb,'#fbebd4','#e3b478')
    for h in np.arange(2.688,5.83,.368):
        t=np.linspace(-.615,.615,111)
        a.plot(x+np.sqrt(h*h-t*t),y+t,lw=.72,c='#9aafc2')
    a.plot([rR,rR],[.599,1.844],c=navy,lw=1.1)
    # Spatial axial view of a hole and matching sphere. These are not null rays in a Penrose diagram.
    for r,c,ls in [(r0,dim,(0,(3,2))),(rc,ghost,(0,(1,2)))]:
        t=np.linspace(-.621,.621,141)
        a.plot(x+np.sqrt(r*r-t*t),y+t,c=c,lw=.65,ls=ls)
    a.add_patch(Circle((x,y),inner,fc=ink,ec='none',zorder=4))
    a.add_patch(Arc((x,y),.49,.49,theta1=40,theta2=314,lw=.92,color='white',zorder=6))
    arrow(a,x+.161,y-.186,x+.201,y-.133,'white',.8,5,zorder=6)
    text(a,x,y,'Kerr',color='white',fontsize=9.6,zorder=7)
    for y0 in [-.32,.32]:
        x1=x+np.sqrt(ra**2-y0**2)
        X2=x+.428
        arrow(a,x1,y+y0,X2,y+.45*y0,teal,1.01,6.65,zorder=5)
    # Two distinct local functions, neither assigned exclusively to either control.
    s=np.linspace(.01,.99,180)
    for beta,k,h,c in [(.36,.185,.27,ochre),(.66,.165,-.26,red)]:
        ys=h*np.exp(-((s-beta)/k)**2)
        a.fill_between(x+ra+s*(rb-ra),y,y+ys,fc=c,alpha=.14,lw=0)
        a.plot(x+ra+s*(rb-ra),y+ys,c=c,lw=.93)
    text(a,x+1.65,1.682,'two controls',color='#8e4800',fontsize=8.75)
    text(a,x+1.64,.755,r'fixed outside $r_0$',color='#8e4800',fontsize=8.5)
    # Direction and order. Avoid drawing a signal issuing from the interior of the horizon.
    arrow(a,x+.40,y,3.9,y,navy,1.0,7,zorder=6)
    xx=np.linspace(0.,1.,470)
    yy=y+.242*np.sin(2*np.pi*(xx-.5)*2.2)*np.exp(-8*(xx-.50)**2)
    a.plot(3.85+2.19*xx,yy,c='white',lw=3.6,zorder=5)
    a.plot(3.85+2.19*xx,yy,c=navy,lw=1.28,zorder=6)
    arrow(a,6.04,y,6.64,y,navy,.96,7.2,zorder=6)
    text(a,.87,1.983,'Inner vacuum',weight='bold',fontsize=9.4)
    text(a,2.305,1.983,'Active source',weight='bold',fontsize=9.4)
    text(a,4.933,1.983,'Outgoing mixed wave',weight='bold',color=navy,fontsize=9.4)
    text(a,6.74,1.984,r'$\mathcal{I}^+$',color=navy,fontsize=10.6)
    text(a,1.013,1.695,'tide',color=teal,fontsize=8.3)
    for z,lbl in [(x+inner,r'$r_+$'),(x+r0,r'$r_0$'),(x+rc,r'$R_{\rm ctrl}$')]:
        line(a,z,.38,z,.542,dim,.52)
        text(a,z,.25,lbl,fontsize=9.3)
    line(a,.1,.46,6.7,.46,dim,.5)
    arrow(a,6.67,.46,6.93,.46,dim,.61,5)
    text(a,6.95,.30,r'$r$',fontsize=9.4)
    # Support of lower fields, stopping before the control radius.
    line(a,x+inner,.057,2.776,.057,teal,1.35)
    line(a,x+inner,.024,x+inner,.088,teal,.76);line(a,2.776,.024,2.776,.088,teal,.76)
    text(a,2.907,.049,'support of the first two orders',color=teal,fontsize=8.3,ha='left')
    text(a,4.82,1.674,r'$m=3$',fontsize=9.0,color=navy,bbox={'boxstyle':'square,pad=.10','fc':'#f6f9fa','ec':'none'})
    save(f,'drive')




def finite():
    t=np.genfromtxt(dat/'nullwave.csv',delimiter=',',names=True)
    x=t['v'];f=t['C'];u=t['unit']
    g=third(x)
    norm=lambda a:np.sqrt(np.trapezoid(a*a,x))
    df=g*norm(f)/norm(g)
    y=np.clip(x,-1+1e-8,1-1e-8)**2
    d4=32*(3+3*y-106*y**2+78*y**3+135*y**4+15*y**5)/(1-y)**8*np.exp(-4*y/(1-y))
    print('matched residual, overlaps',np.trapezoid(f*g,x)/np.trapezoid(u*g,x),
      np.trapezoid(f*g,x)/(norm(f)*norm(g)),np.trapezoid(f*d4,x)/(norm(f)*norm(d4)))
    f1=plt.figure(figsize=(7.05,2.38))
    a=figaxes(f1,.37,.404,2.71,1.584);b=figaxes(f1,3.82,.404,3.05,1.584)
    a.set(xlim=(-1,1),ylim=(-.53,.61),xticks=[-1,-.5,0,.5,1],yticks=[-.4,-.2,0,.2,.4])
    a.set_xticklabels(['−1','−0.5','0','0.5','1']);a.set_yticklabels(['−0.4','−0.2','0','0.2','0.4'])
    a.set_xlabel(r'Retarded time $u/L$',labelpad=1.2)
    a.set_ylabel(r'$(L/M)^3\,\mathcal H_+$'.replace(r'\mathcal H',r'\mathcal{H}'),labelpad=1.2,fontsize=9.6)
    a.axhline(0,c=fade,lw=.53)
    a.plot(x,df,c=ink,lw=.95,ls=(0,(3,2)))
    a.plot(x,f,lw=1.31,c=teal)
    a.fill_between(x,f,0,lw=0,fc=teal,alpha=.07)
    text(a,0,.485,r'$L/M=2^{16}$',fontsize=8.5)
    text(a,-.235,.083,'residual',color=teal,fontsize=8.5)
    text(a,-.40,-.362,r"template $f'''$",fontsize=8.5)
    b.set(xlim=(11.58,21.83),ylim=(-.25,.143),yticks=[-.2,-.1,0,.1])
    b.set_xticks([12,14,16,18,20],labels=[r'$2^{%d}$'%k for k in [12,14,16,18,20]])
    b.set_yticklabels(['−0.2','−0.1','0','0.1'])
    b.set_ylabel(r'Measured $\widehat C$',labelpad=.8)
    b.set_xlabel(r'Pulse duration $L/M$',labelpad=1.1)
    with open(dat/'pulse.csv',encoding='utf8',newline='')as stream:rs=list(csv.DictReader(stream))
    for i,col,marker in [(-1,navy,'o'),(0,teal,'D'),(1,red,'s')]:
        rr=[z for z in rs if z['profile']=='broad' and int(z['spin_offset'])==i]
        xx=np.log2([float(z['L'])for z in rr]);yy=[float(z['C_ref']) for z in rr]
        if i==-1:
            wrong,=[y for X,y in zip(xx,yy) if X==12];assert wrong<0
        v,vr=cd(chi0+i*.01)
        line(b,11.58,v,20.2,v,col,.75,ls=(0,(2,2)))
        b.plot(xx,yy,c=col,marker=marker,ms=4.25 if i else 3.75,mec='white',mew=.48,lw=.9,zorder=4)
        text(b,20.27,v,{-1:r'$\chi_*-0.01$',0:r'$\chi_*$',1:r'$\chi_*+0.01$'}[i],ha='left',fontsize=8.25,color=col)
    b.plot(12,wrong,marker='o',mfc='none',mec=ochre,ms=8.1,mew=.84,zorder=6)
    arrow(b,14.80,-.047,12.27,-.014,ochre,.61,4.9)
    text(b,15.00,-.052,'wrong sign',fontsize=8.5,color=ochre,ha='left')
    for ax,txt in [(a,r'(a)  Aligned pulse at $\chi_*$'),(b,'(b)  Recovering the sign')]:
        text(ax,-.105,1.116,txt,ha='left',fontsize=9.55,weight='bold',transform=ax.transAxes)
    save(f1,'finite_limit')


def mid(x):
    y=x.strip('[] ')
    return float(y.split()[0]) if not y.startswith('+/-') else 0.


def cross():
    chi=np.linspace(1e-8,1.-1e-9,1701)
    X=lambda a:512*np.pi/81*a*a/np.tanh(2*np.pi*a/np.sqrt(1.-a*a))
    Y=lambda a:(56.-179*a*a)/(28.+707*a*a)
    x=X(chi);y=Y(chi);x0=X(chi0)
    st=json.loads((dat/'measured.json').read_text())['records']
    quad=json.loads((dat/'finite22.json').read_text())
    pts=[]
    for rec in st:
        c=mid(rec['chi'])
        for rr in quad:
            if abs(float(rr['chi'])-c)<1e-8:
                pts.append((c,abs(mid(rr['real'])/mid(rr['kappa'])),mid(rec['q'])))
    assert len(pts)==5
    print('quadrupole prediction',x0,'stationary checks',pts)
    for c,q,r in pts:
        assert abs(X(c)-q)<1.e-7 and abs(Y(c)-r)<1.e-7
    f=plt.figure(figsize=(3.41,2.34))
    a=figaxes(f,.41,.36,2.89,1.94)
    a.set(xlim=(0,20),ylim=(-.265,2.075),xticks=[0,5,10,15,20],yticks=[0,.5,1,1.5,2])
    a.set_xlabel(r'Quadrupole ratio $|Q_{22}|$',labelpad=1.3)
    a.set_ylabel(r'Octupole ratio $C/D$',labelpad=2.)
    a.set_yticklabels(['0','0.5','1','1.5','2'])
    b=a.inset_axes([.417,.414,.567,.546])
    for spine in b.spines.values():
        spine.set(visible=True,lw=.45,edgecolor='#aec0c7')
    b.set(xlim=(4.5,17.35),ylim=(-.173,.077),xticks=[6,10,14],yticks=[-.1,0])
    b.tick_params(length=2.1,width=.53,labelsize=7.9,pad=1.45)
    for ax,ms in [(a,4.62),(b,4.45)]:
        ax.axhline(0,c=ghost,lw=.56,ls=(0,(2.8,2.6)))
        ax.plot(x,y,c=navy,lw=1.07)
        for c,q,r in pts:
            at=abs(c-chi0)<1.e-6
            ax.plot(q,r,marker='D' if at else 'o',ms=ms*.96 if at else ms,zorder=4,
                    mfc=red if at else navy,mec='white',mew=.62)
    text(a,1.62,.915,r'$\chi=0.2$',ha='left',fontsize=8.35)
    text(b,x0+.58,.038,rf'${x0:.4f}$',ha='left',color=red,fontsize=8.2)
    text(b,16.77,-.073,r'$\chi=0.9$',ha='right',fontsize=8.2)
    arrow(a,6.25,.355,6.225,.051,red,.76,5.8)
    text(a,6.24,.434,'reversal',color=red,fontsize=8.6)
    save(f,'cross')


def ticks(ax,x,y):
    ax.set(xticks=x,yticks=y)


def propagation():
    data=np.genfromtxt(dat/'chart.csv',delimiter=',',names=True)
    v=data['v']
    assert np.max(np.abs(4/15*third(v)-data['analytic']))<3e-12
    table=[r for r in csv.DictReader(open(dat/'ratio.csv')) if r['run']=='0' and r['mode']=='sph' and 128<=float(r['L'])<=65536]
    leg=np.array([(float(r['L']),float(r['one_error']),float(r['both_error']))for r in table])
    row=leg[leg[:,0]==8192][0]
    assert 7.99e-5<row[1]<8e-5 and 1.71e-7<row[2]<1.73e-7
    fig=plt.figure(figsize=(7.05,2.27))
    a=fig.add_axes([.071,.192,.40,.698])
    ticks(a,[-1,-.5,0,.5,1],[-20,-10,0,10,20])
    a.text(0,1.065,'(a)  Unit moment at '+r'$r=4M$',transform=a.transAxes,weight='bold')
    a.axhline(0,lw=.55,color=fade)
    a.plot(v,data['analytic'],color='#a2abad',label='slow limit',lw=2.7)
    a.plot(v,data['L128_re'],color=red,label=r'$L/M=128$',lw=1.15)
    a.plot(v,data['L8192_re'],color=navy,label=r'$L/M=8192$',lw=1.1,ls=(0,(3,1.7)))
    a.set(xlim=(-1.25,1.25),ylim=(-25,25))
    a.set_xlabel(r'Retarded time $u/L$',labelpad=2);a.set_ylabel(r'$(L/M)^3\,\mathcal{H}_+$',labelpad=2)
    a.legend(frameon=False,fontsize=8.2,loc='upper center',bbox_to_anchor=(.455,1.018),borderaxespad=.06,labelspacing=.12,handlelength=1.55,handletextpad=.4)
    b=fig.add_axes([.589,.192,.395,.698])
    b.set_xscale('log',base=2);b.set_yscale('log')
    ticks(b,[128,1024,8192,65536],[1e-8,1e-6,1e-4,1e-2])
    b.xaxis.set_major_formatter(FuncFormatter(lambda x,p:str(int(x))))
    b.yaxis.set_minor_locator(NullLocator())
    b.text(0,1.065,'(b)  Two compact emitters',transform=b.transAxes,weight='bold')
    b.set(xlim=(92,87000),ylim=(1.5e-9,1.4e-2))
    for k,marker,co in [(1,'o',red),(2,'s',navy)]:
        b.plot(leg[:,0],leg[:,k],color=co,marker=marker,ms=3,mec=co,markerfacecolor='white',lw=1.05)
    b.set_xlabel(r'Pulse duration $L/M$',labelpad=2)
    b.set_ylabel(r'Recovery error $|\widehat{d}-d_{\rm p}|$',labelpad=2)
    b.text(4200,5e-4,'one frequency',color=red,fontsize=8.6)
    b.text(740,2.6e-8,'paired signs',color=navy,fontsize=8.6)
    save(fig,'propagation')


def plotwindow():
    fig=plt.figure(figsize=(2.92,1.96))
    a=fig.add_axes([.01,.01,.98,.98]);a.set_aspect('equal');a.axis('off')
    a.set_xlim(-1.18,2.16);a.set_ylim(-1.06,1.265)
    a.add_patch(Circle((0,0),1,facecolor='#f4f8fa',edgecolor='#95aab6',linewidth=.7))
    # equatorial line and latitude circles
    x,y=sorted(np.sqrt(np.roots([165,-120,11])))
    vals=np.array([x,y,-x,-y])
    mat=np.array([vals**j for j in range(4)])
    mass=np.linalg.solve(mat,[1,.5,1/3,7/30])
    assert np.max(abs(np.array([mass@vals**i for i in range(6)])-np.array([1,.5,1/3,7/30,29/165,3/22])))<1e-14
    for v in [0,y,x,-x,-y]:
        w=np.sqrt(1-v*v)
        a.add_patch(Arc((0,v),2*w,.275*w,theta1=0,theta2=180,lw=.53,ls=(0,(2,2)),ec='#b7c4ce'))
        a.add_patch(Arc((0,v),2*w,.275*w,theta1=180,theta2=360,lw=.65,ec='#afbec8'if v else '#6d7f89'))
    a.annotate('',xy=(0,1.22),xytext=(0,-1.026),arrowprops=dict(arrowstyle='-|>',mutation_scale=9,color=ink,lw=.83,shrinkA=0,shrinkB=0))
    a.text(-.08,1.075,'spin',ha='right',fontsize=8.45)
    a.plot([-1.12,1.13],[0,0],ls=(0,(2,2)),lw=.6,c=dim)
    a.text(-1.2,-.205,'equator',color=dim,ha='left',fontsize=8)
    for yy,col in [(y,navy),(x,teal)]:
        xx=np.sqrt(1-yy*yy)
        for sg in [1,-1]:
            a.plot([0,xx],[0,sg*yy],color=col,ls='-' if sg>0 else (0,(2,2)),lw=.95)
            a.plot([xx,xx],[-yy,yy],c=col,lw=.49,ls=(0,(1.0,2.1)))
            a.plot(xx,sg*yy,'o',ms=4.85,mew=.9,mec=col,mfc=col if sg>0 else 'white',zorder=5)
        a.plot([xx+.053,1.182],[yy,yy],c=col,lw=.55)
        a.text(1.235,yy,r'$%.2f^\circ$'%np.rad2deg(np.arccos(yy)),va='center',color=col,fontsize=9.1)
    a.plot(0,0,'o',ms=7,mfc=ink,mec='white',mew=.65)
    a.text(1.25,-.46,'reflected',fontsize=8.3,va='center',color=dim)
    a.text(1.25,-.68,'directions',fontsize=8.3,va='center',color=dim)
    a.plot([.66,1.16,1.16,1.03],[-y,-y,-x,-x],ls=':',c=dim,lw=.52)
    for yy,cc,r0 in [(y,navy,.762),(x,teal,.566)]:
        a.add_patch(Arc((0,0),2*r0,2*r0,theta1=np.rad2deg(np.arcsin(yy)),theta2=90,lw=.59,ec=cc,alpha=.87))
    save(fig,'latitudes')
    fig=plt.figure(figsize=(3.36,2.07))
    b=fig.add_axes([.126,.204,.853,.779])
    b.set_yscale('log');b.set_xscale('log',base=2)
    ticks(b,[512,1024,2048,4096,8192],[1.e-10,1.e-7,1.e-4,.1,100])
    data=np.genfromtxt(windata/'headline.csv',delimiter=',',names=True)
    x=data['L'];ok=(x>=512)&(x<=8192)
    b.set(xlim=(430,16400),ylim=(3.6e-11,180))
    b.yaxis.set_minor_locator(NullLocator());b.xaxis.set_major_formatter(FuncFormatter(lambda x,p:str(int(x))))
    b.set_xlabel(r'Pulse duration $L/M$',labelpad=1.35);b.set_ylabel(r'Absolute error $|\widehat{d}_C-d_C|$',labelpad=1.1)
    for k,col,m,ls in [('truncated_C_abs',red,'x',(0,(3,2))),('err2_C',dim,'o','-'),('err4_C',navy,'s','-'),('err6_C',teal,'^','-')]:
        v=data[k][ok]
        b.plot(x[ok],v,marker=m,mfc='white',ms=3.45,mew=.75,lw=1.08,c=col,ls=ls)
        label={'truncated_C_abs':'cut integral','err2_C':'two','err4_C':'four','err6_C':'six'}[k]
        if label=='cut integral':
            text(b,1770,13.,'cut Fourier integral',ha='left',color=col,fontsize=8.6)
        else:
            text(b,9360,v[-1],label,ha='left',color=col,fontsize=8.7)
    text(b,560,3.5e-10,r'$\chi=\chi_*$',color=ink,fontsize=9.,ha='left')
    save(fig,'window')


if __name__=='__main__':
    pulse()
    shell()
    cross()
    finite()
    propagation()

