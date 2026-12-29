"""All composite plots use computed points or the displayed analytic kernels."""
from branch import ROOT,point,table,events
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm,LinearSegmentedColormap
import numpy as np
from matplotlib.ticker import FixedLocator,FuncFormatter
pi=np.pi
ink,teal,rust,violet='#173b59','#00796b','#bf4e20','#7351a0'
from figure_style import configure,panel,save_figure
configure()
def rows(name):
    return np.genfromtxt(ROOT/'data'/(name+'.csv'),delimiter=',',skip_header=1).T
def layout(h):
    fig,axes=plt.subplots(2,2,figsize=(7.,h),layout='constrained')
    for i,ax in enumerate(axes.flat):
        panel(ax,i)
        ax.grid(axis='y',lw=.77,alpha=.28)
    return fig,axes.flat
def save(f,s):
    save_figure(f,ROOT,s)
ec,ed,er=1.551333091221,1.790762573582,69.505008632795
dc=.715741793992
def field(X,O):
    # Densities in d log(x) d Omega, positive frequencies combined.
    Q=(16*O*np.cos(pi*O/2)/(pi*(O*O-1)*(O*O-9)))**2
    U=1/(1-(ec/O**2+1j*dc/O)*X)
    return Q*X**2*np.exp(-X)*(2*U.real-1), Q*X**2*np.exp(-X)*dc*abs(U)**2
def layer():
    f,(a,b,c,d)=layout(5.22)
    x=np.geomspace(.04,11,461); o=np.linspace(.12,5.49,387)
    X,O=np.meshgrid(x,o)
    j,w=field(X,O)
    col=LinearSegmentedColormap.from_list('sign',[rust,'#fffdf7','#007379'])
    for ax,y,cm in [(a,j,col),(b,w,'magma_r')]:
        ax.grid(False)
        norm=TwoSlopeNorm(0.,vmin=-abs(y).max(),vmax=abs(y).max()) if ax is a else None
        h=ax.pcolormesh(x,o,y,norm=norm,cmap=cm,shading='auto',rasterized=True)
        ax.plot(o**2/np.hypot(ec,dc*o),o,c=ink if ax is a else '#ce4928',lw=1.35)
        ax.plot(o**2/ec,o,'--',color=ink if ax is a else teal,lw=1.05)
        ax.set(xscale='log',xlabel=r'$x=2kh$',ylabel=r'$\Omega$',ylim=(.12,5.49),yticks=[1,2,3,4,5],xlim=(.04,11))
        f.colorbar(h,ax=ax,shrink=.81,pad=.013,aspect=18)
    a.text(.05,4.8,'Impulse',color=ink)
    b.text(.05,4.8,'Heat',color=ink)
    a.text(.952,2.28,'+',color='white',ha='center')
    a.text(2.28,1.45,'−',color='white',ha='center')
    e,dn,jl,wl,js,ws,va,el,g=rows('balance')
    c.plot(e,va,c=ink,label='$2\\,\\mathrm{Var}(\\Re U)$')
    c.plot(e,el,'--',c=rust,label='Elastic term')
    c.plot(e,g,':',c=teal,label=r'$\partial_d w$')
    c.axhline(0,c='.6',lw=.78)
    c.plot(ec,.810924,'o',c=rust,ms=5)
    c.set(xlabel=r'$\epsilon$',ylabel='At zero impulse',xlim=(0,1.87),ylim=(-.10,1.39))
    c.legend(loc='upper left')
    ds,J,w,dr,ar=rows('two_windows')
    d.plot(ds,w,c=ink,label='All time')
    d.plot(ds,dr,'--',c=teal,label='During')
    d.plot(ds,ar,'-.',c=rust,label='After')
    d.plot(dc,.93828337,'o',ms=4.5,c=ink)
    d.plot(1.80465653547,.82262027,'s',ms=4,mec=teal,mfc='white')
    d.set(xlabel=r'$d$',ylabel='Heat',xlim=(0,4),ylim=(0,1.07))
    d.legend(loc='center right')
    f.set_constrained_layout_pads(hspace=.068,wspace=.05)
    save(f,'Fig4')
    # One panel graphical abstract. The image is the signed density above.
    fig=plt.figure(figsize=(4.8,4),facecolor='#fcfcf6')
    ax=fig.add_axes((0,0,1,1))
    x=np.geomspace(.085,10.8,1152);o=np.linspace(.22,4.9,960)
    X,O=np.meshgrid(x,o)
    im,_=field(X,O)
    cap=abs(im).max()
    cm=LinearSegmentedColormap.from_list('signed',
        ['#762c16','#e05525','#f8b872','#fffaf0','#80d2c3','#078b88','#063956'])
    ax.pcolormesh(x,o,im,cmap=cm,vmin=-cap,vmax=cap,shading='auto')
    ax.contour(x,o,im,levels=cap*np.array([-.75,-.5,-.25,-.1,-.04,.04,.1,.25,.5,.75]),
               colors='white',alpha=.64,linewidths=1.1,linestyles='solid')
    ax.plot(o**2/np.hypot(ec,dc*o),o,color=ink,lw=2.2)
    ax.set(xscale='log',xlim=(x.min(),x.max()),ylim=(o.min(),o.max()))
    ax.axis('off')
    fig.savefig(ROOT/'Graphical_Abstract.jpg',dpi=300,pil_kwargs={'quality':98,'subsampling':0})
    plt.close(fig)
def plot_return_slope(c, traces, peak, dmax=1.6):
    # Same integrals as the work curves. Plot the analytic slope so
    # nearly coincident endpoints have distinct heights when appropriate.
    eps,ds,w,g=traces.T
    c.grid(False)
    c.axhline(0.,color='#65727b',lw=.85,zorder=-2)
    c.set(xlabel=r'$d$',ylabel=r'$10^3\,\partial w/\partial d$',
          xlim=(0.,dmax),ylim=(-4.62,1.65),
          xticks=[0,.4,.8,1.2,1.6],yticks=[-4,-3,-2,-1,0,1])
    for ep,col,ls in [(60.,rust,'-.'),(er,teal,'--'),(80.,ink,'-')]:
        i=(eps==ep)&(ds<=dmax)
        c.plot(ds[i],g[i]*1000,ls=ls,color=col)
    for x,y,tag,col in [(.11,-2.86,r'$\epsilon=60$',rust),
                        (.11,-1.33,r'$\epsilon_r\approx69.51$',teal),
                        (.10,1.08,r'$\epsilon=80$',ink)]:
        c.text(x,y,tag,color=col)
    c.plot(peak,0,'o',mfc=ink,mec=ink,ms=4.5,zorder=5)
    c.text(peak,.46,r'$d_{\rm pk}=%.3f$'%peak,color=ink,ha='center')

def diagram():
    f,(a,b,c,d)=layout(5.1)
    e,dn,dp,j,w,j0,w0,g0,g=rows('branches')
    for ax in [a,b]:
        ax.set(xscale='log',xlim=(.035,1e6),xlabel=r'$\epsilon$')
        ax.axvspan(ed,er,color='#e9eef2',zorder=-5)
        for y in [ed,er]:ax.axvline(y,c='#728899',ls=':',lw=.85)
        ax.set_xticks([.1,1,10,100,1e3,1e4,1e5,1e6])
        ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    for mask in [e<ed,e>er]:
        a.plot(e[mask],dp[mask]/(1+e[mask]/5),color=ink)
    a.plot(e,dn/(1+e/5),'--',c=teal)
    a.plot([ed,er],[0,0],c=rust,ls=':',lw=2)
    a.plot([ed,er],[0,0],'o',ms=5,mfc='white',mec=ink,clip_on=False)
    a.plot(ec,dc/(1+ec/5),'o',ms=4.5,c=rust)
    a.text(.049,1.97,'Peak',color=ink)
    a.text(.043,.36,'Neutral',color=teal)
    a.text(11.,1.58,'Limit\nat $0^+$',ha='center',color=ink)
    a.set(ylabel=r'$d/(1+\epsilon/5)$',ylim=(-.1,3.17))
    b.plot(e,j,c=ink)
    b.axhline(0.,lw=.78,c='.4')
    b.axhline(-1.,lw=.95,c=rust,ls='--')
    b.plot(ec,0,'o',ms=4.5,c=rust)
    b.set(ylabel=r'$J$ at maximum work',ylim=(-1.75,.85),yticks=[-1.5,-1.,-.5,0.,.5])
    b.text(1.e3,-1.37,'Rigid limit',color=rust)
    lines=[]
    ds=np.linspace(0.,3.,151)
    for ep in [60.,er,80.]:
        _,v,h=events(ep,ds,192,12)
        lines.extend(zip(np.repeat(ep,len(ds)),ds,v,h))
    table('near_return.csv','epsilon d w g',lines)
    peak=dp[e==80.].item()
    gain=(w[e==80.]-w0[e==80.]).item()
    assert abs(point(80.,peak,420,16)[2])<1e-10
    assert point(80.,peak-.001,420,16)[2]>0>point(80.,peak+.001,420,16)[2]
    assert abs(peak-1.04355011)<1e-7 and abs(gain-0.00047305815)<1.e-10
    plot_return_slope(c,np.asarray(lines),peak)
    k=e>=er
    d.plot(e[k],dp[k]/e[k],c=ink,label='Frequency integral')
    et,rat,jj,ww,bb,sw,pred,*_=rows('stiff_limit')
    i=et<=1.e6
    d.plot(et[i],pred[i],'s',mfc='white',mec=teal,ms=4,label='Two terms')
    d.axhline(.352017755,c=rust,ls='--')
    d.text(97,.374,r'$\lambda_{\mathrm{*}}=0.3520$',color=rust,bbox=dict(ec='none',fc='white',pad=.45))
    d.set(xscale='log',xlim=(62,1.25e6),ylim=(-.015,.435),xlabel=r'$\epsilon$',ylabel=r'$d_{\rm pk}/\epsilon$')
    d.legend(loc='lower right')
    a.text(1.6,3.03,r'$\epsilon_c$',ha='center',color=ink,bbox=dict(ec='none',fc='white',pad=.3))
    a.text(69.5,3.03,r'$\epsilon_r$',ha='center',color=ink,bbox=dict(ec='none',fc='white',pad=.3))
    f.set_constrained_layout_pads(hspace=.07,wspace=.05)
    save(f,'Fig5')
def bands():
    e,x,dens=rows('band')
    f,(u,r,a,b)=layout(5.3)
    v,y=rows('slope_kernel')
    u.axhline(0,c='.4',lw=.8)
    u.plot(v,y,c=ink)
    u.fill_between(v,y,where=y>=0,color=teal,alpha=.19,interpolate=True,lw=0)
    u.fill_between(v,y,where=y<0,color=rust,alpha=.19,interpolate=True,lw=0)
    for pos in [1.798288,3.942641]:
        u.axvline(pos,c='.55',ls=':',lw=.85)
    u.text(.85,4.1,'Slow',ha='center',c=teal)
    u.text(2.87,4.1,'Middle',ha='center',c=rust)
    u.text(4.93,-5.4,'Fast',ha='center',c=teal)
    u.set(xlim=(0,6),ylim=(-18.,11.5),yticks=[-15,-10,-5,0,5,10],xlabel=r'$v=\omega_k T$',ylabel=r'$v^2 L(v)$')
    ee,sl,mid,fa=rows('slope_parts')
    r.set(xscale='log',xlim=(1.,500),ylim=(-.045,1.93),xlabel=r'$\epsilon$',ylabel='Slope ratio')
    r.axhline(1.,lw=.84,c='.45')
    r.plot(ee,-(sl+fa)/mid,c=ink,lw=1.7,label='Sum')
    r.plot(ee,-sl/mid,c=violet,ls='-.',label='Slow')
    r.plot(ee,-fa/mid,c=teal,ls='--',label='Fast')
    r.plot([ed,er],[1,1],'o',mec=rust,mfc='white',mew=1.1,ms=5)
    for xpos,label in [(ed,r'$\epsilon_c$'),(er,r'$\epsilon_r$')]:
        r.text(xpos*1.12 if xpos==ed else xpos/1.15,1.15,label,ha='left' if xpos==ed else 'right',c=rust)
    r.legend(loc='upper center',ncol=3,columnspacing=.75,handlelength=1.6,handletextpad=.3)
    f.set_constrained_layout_pads(hspace=.067,wspace=.06)
    for k,c,s,l in [(200,rust,':','200'),(1.e4,violet,'-.',r'$10^4$'),(1.e6,teal,'--',r'$10^6$'),(1.e8,ink,'-',r'$10^8$')]:
        i=e==k
        a.plot(x[i],dens[i],ls=s,c=c,label=l)
    a.axhline(6.449866,c='.45',lw=.85,ls=':')
    a.set(xscale='log',xlabel=r'$x=2kh$',ylabel=r'$\epsilon\,{\rm d}w/{\rm d}\ln x$',xlim=(1e-9,10))
    a.set_xticks([1e-9,1e-7,1e-5,1e-3,.1,10])
    a.set_ylim(-.4,14.8)
    a.legend(loc='upper center',ncol=4,columnspacing=.49,handlelength=1.10,handletextpad=.2)
    p,la,post=rows('stiff_tail')
    b.plot(p,post,'o-',ms=3.6,c=teal,markevery=[0,4,*range(6,len(p))])
    b.axhline(.034634046,c=rust,ls='--',label='Limit 0.0346')
    b.legend(loc='upper right')
    b.set(xscale='log',xlabel=r'$\epsilon$',ylabel='Fraction after shut-off',ylim=(0,1.13),xlim=(49,2e12),xticks=[1.e2,1.e4,1.e6,1.e8,1.e10,1.e12])
    save(f,'Fig6')
if __name__=='__main__':
    layer(); diagram(); bands()
    print('Generated Fig4, Fig5, Fig6 and graphical abstract')
