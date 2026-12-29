"""Numerical illustrations, distinct from the interval proofs. Run using python -B."""
import os
from pathlib import Path
base=Path(__file__).resolve().parents[1]
for k,n in [('MPLCONFIGDIR','mpl'),('XDG_CACHE_HOME','cache')]:
    os.environ[k]=str(base/'work'/n)
import numpy as np
import scipy
from scipy.special import roots_legendre, expi, exp1
from scipy.integrate import quad
from scipy.optimize import brentq,minimize_scalar
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle,Rectangle
import csv
pi=np.pi
from figure_style import configure,panel,save_figure
configure()
ink,teal,rust,violet='#173b59','#00796b','#bf4e20','#7351a0'
def frame(n,m,w=7.0,h=2.72):
    f,ax=plt.subplots(n,m,figsize=(w,h),layout='constrained')
    for i,a in enumerate(ax.flat):
        panel(a,i)
        a.grid(axis='y',alpha=.2,lw=.77)
        a.set_axisbelow(True)
    return f,ax
def save(f,s):
    save_figure(f,base,s)
from pulse_kernel import calc,mean,moment,response,spectrum
print('versions',np.__version__,scipy.__version__,mpl.__version__)
print('temporal moments',moment(0),mean,moment(2))
assert abs(moment(0)-1)<1.e-9 and abs(moment(2)-5)<1.e-5
def point(k,fun=calc):
    dn=brentq(lambda d:fun(d,k)[0],.4,1.45)
    dp=minimize_scalar(lambda d:-fun(d,k)[1],bounds=(1.e-5,4),method='bounded', options={'xatol':3.e-9}).x
    j,w,tail=fun(dp,k)
    z=fun(dn,k)
    return [k,dn,dp,dp/dn,j,z[1]/w,z[1],w,z[2]/z[1],z[1]/mean]
ks=[0,.01,.25,.5,1,1.4,1.5513330913,1.7,1.78,1.79]
def table(file,cols,rows):
    with open(base/'data'/file,'w',encoding='utf8',newline='') as f:
        c=csv.writer(f);c.writerow(cols.split());c.writerows(rows)
cols='epsilon dn dpeak ratio Jpeak Rn wn wpeak post_neutral_fraction Eneutral'
rows=np.array([point(k) for k in ks])
print(cols);print(np.round(rows,9))
table('pulse.csv',cols,rows)
assert abs(rows[6,5]-1)<1.e-11
check=response(400)
for k,d in [(0,1.204182879),(.01,2.99385),(1,.96),(1.5513330913,.715741794),(1.79076257,.0001)]:
    print('space order 224 to 400',k,d,np.max(abs(calc(d,k)-check(d,k))))
    assert np.max(abs(calc(d,k)-check(d,k)))<1.e-8
# Single-event figures
f,ax=frame(2,2,h=5.15)
ds=np.linspace(.00001,4.5,320)
curves=[]
for i,c,style,label in [(0,ink,'-','0'),(4,teal,'--','1'),(6,rust,'-','1.55133'),(8,violet,'-.','1.78')]:
    k,dn,dp=rows[i,:3]
    y=np.array([calc(d,k) for d in ds])
    curves.extend([[k,d,*p] for d,p in zip(ds,y)])
    for l in [0,1]:
        a=ax[0,l]; a.plot(ds,y[:,l],style,color=c,label=label)
        for d,mark,fc in [(dn,'s','white'),(dp,'o',c)]:
            a.plot(d,calc(d,k)[l],marker=mark,ms=5.9 if mark=='s' else 3.7,mfc=fc,mec=c,ls='None',zorder=5)
        a.set(xlim=(-.065,4.5),xlabel=r'$d$',ylabel=[r'$J$',r'$w$'][l])
table('resistance.csv','epsilon d J w post',curves)
ax[0,0].axhline(0,color='.45',lw=.8)
ax[0,0].legend(ncol=2,title=r'$\epsilon$',loc='upper right',columnspacing=.8,handletextpad=.45)
ax[0,1].set_ylim(-.03,1.12)
e_star=ks[6]
e_c=1.79076257
out=np.array([point(k) for k in np.r_[np.linspace(0,1.78,171),1.79,e_c-1.e-5]])
table('stiffness.csv',cols,out)
a,b=ax[1]
a.plot(out[:,0],out[:,1],'--',color=teal,label=r'$d_{\rm n}$')
a.plot(out[:,0],out[:,2],color=ink,label=r'$d_{\rm pk}$')
a.plot(e_star,rows[6,1],'o',color=rust,ms=5)
a.plot(e_c,0,'o',mec=ink,mfc='white',ms=5)
a.legend(loc='upper center',bbox_to_anchor=(.59,1.01),ncol=2)
a.set(ylabel='Resistance',ylim=(-.12,3.25))
b.plot(out[:,0],out[:,5],color=ink,label=r'$R_{\rm n}$')
b.plot(out[:,0],out[:,9],'-.',color=rust,label=r'$\mathrm{ℰ}(d_{\rm n})$')
b.plot(out[:,0],out[:,8],color=teal,ls='--',label='After pulse')
b.plot(e_star,1,'o',color=rust,ms=5)
b.legend(loc='center left',bbox_to_anchor=(0,.59),ncol=1,labelspacing=.3)
b.set(ylabel='Work ratios',ylim=(-.045,1.085))
for a in ax[1]:
    a.set(xlim=(-.015,1.85),xlabel=r'$\epsilon$',xticks=[0,.4,.8,1.2,1.6])
    for k in [e_star,e_c]:a.axvline(k,color='.62',lw=.8,ls=':',zorder=0)
save(f,'Fig2')
# Geometry and resonant work density
f,(a,b)=frame(1,2,h=2.73)
a.axis('off');a.set_xlim(-1.65,1.65);a.set_ylim(-1.03,1.83);a.set_aspect('equal')
a.add_patch(Rectangle((-1.6,-.92),3.2,.92,fc='#f0f2f4'))
a.add_patch(Rectangle((-1.6,0),3.2,1.75,fc='#e8f4f4'))
a.add_patch(Circle((0,1.12),.27,ec=teal,fc='white',lw=1.5))
a.text(0,1.12,'$Q$',ha='center',va='center')
a.plot([-1.6,1.6],[0,0],color=ink,lw=3)
a.plot([.27,1.25],[1.12,1.12],ls=':',lw=.8,color=ink)
a.annotate('',(1.03,0),(1.03,1.12),arrowprops={'arrowstyle':'<->','color':ink})
a.text(1.11,.5,'$h$')
a.annotate('',(0,1.76),(0,1.43),arrowprops={'arrowstyle':'->','color':rust,'lw':1.5})
a.text(.135,1.545,'$+I$',color=rust)
a.text(-1.4,1.32,r'$\rho$')
a.text(-1.42,-.52,r'$\rho_b$')
a.text(1.29,.08,'$m$')
a.annotate('',(.93,-.59),(.93,.18),arrowprops={'arrowstyle':'->','color':teal,'lw':1.3})
a.text(1.06,-.42,r'$v$',color=teal)
a.plot([-.55,-.55,-.66,-.44,-.66,-.44,-.55,-.55],[0,-.16,-.21,-.31,-.41,-.51,-.56,-.76],color=ink,lw=1)
a.plot([.46,.46],[0,-.4],color=ink,lw=1)
a.plot([.35,.57],[-.4,-.4],color=ink,lw=1.3)
a.plot([.32,.32,.60,.60],[-.23,-.53,-.53,-.23],color=ink,lw=1)
a.plot([.46,.46],[-.53,-.76],color=ink,lw=1)
a.plot([-.89,.8],[-.76,-.76],color=ink,lw=1)
a.text(-1.01,-.42,'$K$');a.text(-.01,-.44,'$D$')
x=np.linspace(.001,5,1800)
for t,sty in [(.7,'--'),(.23,'-.'),(.08,'-')]:
    b.plot(x,t*x*np.exp(-x)/((1-x)**2+(t*x)**2),sty,label=r'$t=%g$'%t)
b.axvline(1,color='.5',ls=':',lw=.8)
b.set(xlim=(0,4),xticks=[0,1,2,3,4],ylim=(0,5),xlabel='$x=2kh$',ylabel='Work density')
b.legend(loc='upper right')
save(f,'Fig1')
# Harmonic limits and the impulse constraint
h=lambda u:u*(u*np.exp(-u)*expi(u)-1)
p=lambda u:pi*u*np.exp(-u)
u0=brentq(lambda u:h(u)-.5,1,2,xtol=1.e-15)
lam=p(u0)*(1-1/u0)/(.5+1/u0)
def H(z): return -np.exp(-1/z)*exp1(-1/z)/z
f,(a,b)=frame(1,2,h=2.75)
u=np.r_[np.linspace(.0001,13,2700),np.linspace(13.01,200,600)]
a.plot(u,h(u),color=ink,label=r'$h_0$')
a.plot(u,p(u),'-.',color=teal,label=r'$\pi u\,\mathrm{e}^{-u}$')
a.plot(u,(u-1)*h(u)-u,'--',color=violet,label=r'$g_0$')
a.axhline(0,lw=.78,color='.5')
a.set(xlim=(0,9),ylim=(-1.84,3.32),xlabel=r'Resonant wavenumber $u$',ylabel='Boundary values')
a.legend(loc='upper right',ncol=3,columnspacing=.75,handlelength=1.55)
a.plot([u0,u0],[.5,p(u0)],':',lw=1,color=rust)
a.plot([u0,u0],[.5,p(u0)],'o',ms=4,color=rust)
b.plot(h(u),p(u),color=ink,label=r'$t=0^+$')
for t,style in [(.08,'--'),(.3,'-.')]:
    z=1/u+1j*t
    v=H(z)
    b.plot(((v-1)/z).real,v.imag,style,color=teal if t<.1 else violet,label='$t=%g$'%t)
xx=np.linspace(-.5,1.8)
b.plot(xx,p(u0)-lam*(xx-.5),color='.35',ls=':',lw=1.3)
b.plot(.5,p(u0),'o',color=rust,ms=5)
b.axvline(.5,color='.5',ls=':',lw=.7)
b.text(.58,p(u0)+.075,r'$(1/2,p_0)$',color=rust)
b.set(xlim=(-.52,1.84),ylim=(-.035,1.46),xlabel=r'$j$',ylabel=r'$p$')
b.legend(loc='upper right',bbox_to_anchor=(1.01,1.005),handlelength=1.7)
save(f,'Fig7')
# Weak damping and finite observation at the crossing
f,(a,b)=frame(1,2,h=2.68)
ds=np.geomspace(.00005,8,231)
for k,style in [(1.5513330913,'-'),(1.79076257,'--')]:
    y=np.array([calc(d,k) for d in ds])
    for ax,i in [(a,1),(b,2)]:
        ax.semilogx(ds,y[:,i] if i==1 else y[:,1]-y[:,2],style,color=rust if k<1.6 else teal,label=r'$\epsilon=%.5f$'%k)
        ax.set(xlim=(.0001,8),xlabel='$d$',ylim=(0,1.14))
a.set(ylabel='Work over all time')
b.set(ylabel=r'Heat up to $\tau=\pi$')
a.legend(loc='lower left');b.legend(loc='upper left')
save(f,'Fig3')
print('support',u0,h(2),p(u0),lam)
# Check the limiting wave energy via evaluation of the spectrum on the oscillator branch.
for k in [1,1.5513330913,1.79076257]:
    rad=quad(lambda x:np.exp(-x)*k*x*spectrum(np.sqrt(k*x))*pi/2,0,100,epsabs=1.e-12)[0]
    w0=2*calc(.00001,k)[1]-calc(.00002,k)[1]
    print('wave residue compared with extrapolation',k,rad,w0)
    assert abs(rad-w0)<1.e-7
