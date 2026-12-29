"""Independent modal, temporal and spectral checks for the paper."""
import numpy as np
from numpy import pi
from scipy.special import roots_legendre,roots_laguerre
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from branch import grid,point,table,ROOT
from pulse_kernel import response
ecross=1.551333091221
dcross=.715741793992
def sectors(d,e,n,end):
    # Signed impulse density vanishes at x0. Integrate each side separately.
    a,w=roots_legendre(n)
    nodes=(a+1)/2; w=w/2
    o,p=grid(end,n)
    b=e/o[:,None]**2
    t=d/o[:,None]
    x0=1/np.sqrt(b*b+t*t)
    vals=[]
    for x,jac in [(x0*nodes,x0),(x0+nodes/(1-nodes),1/(1-nodes)**2)]:
        U=1/(1-(b+1j*t)*x)
        wt=jac*w*p[:,None]*x*np.exp(-x)
        vals.append(np.array([(wt*z).sum() for z in
             (2*U.real-1,d*abs(U)**2,2*(U.real-.5)**2,x*b*abs(U)**2,(U**2).real)]))
    L,H=vals
    J,W,F,V,G=L+H
    assert abs(F-V-G+J*.5)<3e-7 and abs(J)<1e-6 and L[0]>0>H[0]
    return np.r_[e,d,L[:2],H[:2],F,V,G]
def decompose():
    res=[]
    for e in np.unique(np.r_[np.linspace(0.,1.85,76),1.,ecross,1.7]):
        d=brentq(lambda d:point(e,d,130,14)[0],.25,2.)
        res.append(sectors(d,e,32,64))
    table('balance.csv','epsilon dn Jlong wlong Jshort wshort twice_variance elastic slope',res)
    for e in (0.,1.,ecross,1.7):
        a=np.array(res)[np.array(res)[:,0]==e][0]
        b=sectors(a[1],e,64,128)
        print('sector check',b, 'grid change',max(abs(a-b)))
        assert max(abs(a-b))<2e-7
    calc=response(380)
    out=[]
    for d in np.unique(np.r_[np.linspace(.004,4.,201),dcross,1.80465653543]):
        j,w,post=calc(d,ecross)
        out.append([d,j,w,w-post,post])
    table('two_windows.csv','d J w during after',out)
def sensitivity(d,n):
    x,b=roots_laguerre(n)
    ep=ecross
    def rhs(t,Y):
        u,v,s,p=np.split(Y[:4*n],4)
        f=-np.sin(t)+3*np.sin(3*t)
        return np.r_[v,f-x*(d*v+ep*u),p,-x*(d*p+ep*s+v),
                     (b*x)@(d*v*v)/pi,(b*x)@(v*v+2*d*v*p)/pi,
                     2*(b*x)@v*(np.cos(t)-np.cos(3*t))/pi]
    y=solve_ivp(rhs,(0,pi),np.zeros(4*n+3),method='DOP853',rtol=1e-10,atol=1e-12)
    assert y.success
    u,v,s,p=np.split(y.y[:4*n,-1],4)
    h,g,j=y.y[-3:,-1]
    return np.array([j-1,h,b@(v*v+ep*x*u*u)/(2*pi),g,b@(v*p+ep*x*u*s)/pi])
def temporal():
    calc=response(384)
    def pre(d):
        _,w,post=calc(d,ecross)
        return w-post
    def slope(d,h=.0001):
        return (pre(d-2*h)-8*pre(d-h)+8*pre(d+h)-pre(d+2*h))/(12*h)
    opt=brentq(slope,1.4,2.2)
    assert slope(opt-.001)>0>slope(opt+.001)
    for d in (dcross,opt):
        c=sensitivity(d,96); f=sensitivity(d,144)
        j,w,r=calc(d,ecross)
        print('ODE d,J,heat before/after,slopes',d,f,'change',max(abs(f-c)))
        assert max(abs(f-c))<1e-7
        assert max(abs(f[:3]-[j,w-r,r]))<1e-8 and abs(f[3]-slope(d))<1e-8
        if d==dcross:assert abs(f[3]+f[4])<1e-8
def modal(x,e,d):
    # Velocity impulse response in space, integrated over time in closed form.
    a=.5*(d*x+np.sqrt((d*x)**2-4*e*x+0j)); b=e*x/a
    def Y(z):
        l=1/(1+z*z); r=1/(9+z*z)
        return .5*(l+9*r)+z**3/pi*(1+np.exp(-pi*z))*(l-r)**2
    def P(z):return 8*z*z*(1+np.exp(-pi*z))/((1+z*z)*(9+z*z))
    f,g=Y(a),Y(b)
    j=(2*((a*f-b*g)/(a-b)).real-1)
    heat=((a*a*f-b*b*g)/(a-b)).real
    v=((a*P(a)-b*P(b))/(a-b)).real
    u=((P(b)-P(a))/(a-b)).real
    left=(v*v+e*x*u*u)/(2*pi)
    return np.array([x*j,heat,left])*np.exp(-x)
def space(e,d,n):
    # Composite Gaussian quadrature on the log-wavenumber axis.
    t,w=roots_legendre(n)
    edges=np.linspace(np.log(1e-9/(1+e)),np.log(64.),180)
    h=np.diff(edges)[:,None]/2
    x=np.exp(edges[:-1,None]+(t+1)*h).ravel()
    return modal(x,e,d)@(x*(h*w).ravel())
def timesplit():
    s=np.genfromtxt(ROOT/'data'/'stiff_limit.csv',delimiter=',',skip_header=1)
    for e,d in [(ecross,dcross),(3.,.2),(30.,1.),(69.505,.02),(70.,.047268),(200.,16.),(200.,16.6063974),(1000.,161.96284),(1e6,274553.)]:
        c=space(e,d,18)
        r=space(e,d,32)
        a=point(e,d,620,16)
        print('modal',e,d,r,'errors',max(abs(r-c)),max(abs(r[:2]-a[:2])))
        assert max(abs(r-c))<2e-7 and max(abs(r[:2]-a[:2]))<2e-7
    out=[]
    for e in [69.52,70.,72.,75.,80.,90.]:
        d=brentq(lambda q:point(e,q,600,14)[2],0.,6.)
        v=space(e,d,36)
        assert abs(v[1]-point(e,d,600,14)[1])<1e-8
        out.append([e,d/e,v[2]/v[1]])
    for e,l,j,w in s[:9,:4]:
        v=space(e,l*e,36)
        out.append([e,l,v[2]/v[1]])
    table('stiff_tail.csv','epsilon d_ratio after_fraction',out)
    l=.3520177550202892
    z=1/l
    p=8*z*z*(1+np.exp(-pi*z))/((1+z*z)*(9+z*z))
    print('limiting delayed fraction',p*p/(2*pi*l*l*6.44986629381656))
    x=np.geomspace(1.e-10,10.,760)
    rows=[]
    for e in (200.,1.e4,1.e6,1.e8):
        dens=e*x*modal(x,e,l*e)[1]
        rows.extend(zip(np.repeat(e,len(x)),x,dens))
    table('band.csv','epsilon x scaled_density_per_ln_x',rows)

def endpoint_partition(n=40):
    # C'(z) = integral q(t)q'(t+z)dt / pi. No removable poles at 1 or 3.
    a,w=roots_legendre(n)
    z=(a+1)*pi/2
    t=(pi-z[:,None])*(a+1)/2
    h=t+z[:,None]
    cp=((np.cos(t)-np.cos(3*t))*(-np.sin(h)+3*np.sin(3*h)))@w
    cp*=(pi-z)*w/4
    def kernel(v):
        r=np.atleast_1d(v)
        out=np.zeros_like(r,dtype=float)
        i=r<=6
        b=r[i,None]*z
        out[i]=(-np.cos(b)+.5*b*np.sin(b))@cp
        v=r[~i]; y=v*v; D=(y-1)*(y-9)
        out[~i]=((41*y-90)*y+81-32*y*y*np.cos(pi*v)+32*v**3*
                   (3*y*y+10*y-45)*np.sin(pi*v)/(pi*D))/(D*D)
        return out
    v1,v2=[brentq(lambda b:kernel(b)[0],*p) for p in [(1.25,2.4),(3.3,4.45)]]
    e=np.unique(np.r_[np.geomspace(1,500,160),1.790762573582,10.,69.505008632795,200.])
    out=[e]
    for lo,hi in [(0.,v1),(v1,v2),(v2,180.)]:
        edges=np.linspace(lo,hi,int(np.ceil(hi-lo))+1)
        hh=.5*np.diff(edges)[:,None]
        v=(edges[:-1,None]+hh*(1+a)).ravel()
        out.append(np.exp(-v**2/e[:,None])@(2*v**3*kernel(v)*(hh*w).ravel()))
    v=np.linspace(0,6,601)
    return v1,v2,np.array(out).T,np.array([v,v**2*kernel(v)]).T

def validate_slope():
    u,v,L,T=endpoint_partition(36)
    r,s,M,H=endpoint_partition(56)
    print('slope zero frequencies',r,s,'quadrature changes',abs(L-M).max())
    assert abs(r-u)+abs(s-v)<1e-11 and abs(L-M).max()<1e-8
    for e,b,c,d in M:
        if e in [1.790762573582,10.,69.505008632795,200.]:
            print('scaled endpoint contributions',e,b,c,d,'ratios',b/-c,d/-c)
            assert abs((b+c+d)/e**2-point(e,0,900,14)[2])<1e-9
    table('slope_parts.csv','epsilon slow intermediate fast',M)
    table('slope_kernel.csv','natural_frequency yL',H)

if __name__=='__main__':
    validate_slope()
    decompose()
    temporal()
    timesplit()
