"""Independent checks for finite sheet mass, a backing liquid and propagation."""
import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre
from branch import channels,grid,table,point
pi=np.pi

def spectrum(pulse,n):
    t,w=roots_legendre(n)
    if pulse=='cosines':
        return grid(700,n)
    o=5*(1+t)
    p=5*w*4/np.sqrt(pi)*o**2*np.exp(-o**2)
    assert abs(p.sum()-1)<1e-12
    return o,p

def work(o,p,a,m,e,d):
    b=a*o**2/(e-m*o**2+1j*d*o)
    H,j,g=channels(b)
    return np.array([2*(p@j.real)/a-1, (p*o)@H.imag/a,p@g.real/a**2])

def direct(o,p,a,m,e,d):
    # Integrate |U|^2 before averaging, independent of exp1.
    t,w=roots_legendre(20)
    edges=np.linspace(np.log(1e-11/(1+e)),np.log(65.),210)
    h=np.diff(edges)[:,None]/2
    x=np.exp(edges[:-1,None]+h*(1+t)).ravel()
    wt=np.exp(-x)*x**2*(h*w).ravel()
    z=(e/o**2-m+1j*d/o)/a
    j=heat=0.
    for k in range(0,len(o),64):
        u=1/(a*(1-z[k:k+64,None]*x))
        j+=p[k:k+64]@(u.real@wt)
        heat+=p[k:k+64]@((abs(u)**2)@wt)
    return np.array([2*j-1,d*heat])

def limits():
    records=[]
    for name,n in [('cosines',14),('gaussian',104)]:
        o,p=spectrum(name,n)
        weight=o**3*p
        def profile(l):
            r=l*o
            return weight@(r/(1+r*r))
        def derivative(l):
            r=l*o
            return (weight*o)@((1-r*r)/(1+r*r)**2)
        opt=brentq(derivative,.01,4)
        A=profile(opt)
        assert 0<A<.5*weight.sum()
        print('profile, peak, ratio',name,A,opt)
        for a,m in [(1.,0.),(2.,.5),(3.,2.)]:
            for e in [1000.,1.e4,1.e8,1.e16,1.e32]:
                l=brentq(lambda q:work(o,p,a,m,e,q*e)[2],.01,4.)
                j,h,g=work(o,p,a,m,e,l*e)
                h0=work(o,p,a,m,e,0.)[1]
                if e in [1000.,1.e8] and m>0:
                    idx=o<=180
                    alt=direct(o[idx],p[idx],a,m,e,l*e)
                    err=max(abs(alt[0]-j),abs(alt[1]-h)/h)
                    print('spatial check',name,a,m,e,err)
                    assert err<3e-5
                if e==1.e32:
                    assert abs(l/opt-1)<.08 and abs(e*h/(np.log(e)*A)-1)<.08
                    assert abs(e*h0/(pi*weight.sum())-1)<1.e-10
                records.append([name,a,m,e,l,opt,j,h,e*h/np.log(e),A,e*h0,pi*weight.sum()])
    table('fixed_pulse.csv','pulse a mu epsilon ratio ratio_limit J w_a scaled_work profile_peak scaled_weak weak_limit',records)

def acoustics():
    # Direct angular integral using geometrically refined panels near grazing incidence.
    t,w=roots_legendre(12)
    edge=np.r_[0.,2.**np.arange(-58,1)]
    h=np.diff(edge)[:,None]/2
    v=(edge[:-1,None]+h*(1+t)).ravel()
    weights=v*(h*w).ravel()
    o,p=grid(180,10)
    l=.3520177550202892
    ell=1/15
    for e in [1.805034798,47.247957840,200.,1.e6,1.e12]:
        for q in [0.,l]:
            d=e*q
            def calc(z):
                return (1/abs(1+ell*(d-1j*e/z[:,None])*v)**2)@weights
            integral=np.concatenate([calc(z) for z in np.array_split(o,15)])
            raw=p@((ell*o)**2*integral)
            if q==0.:
                test=p@(o**4*np.log1p((e*ell/o)**2))/(2*e**2)
                assert abs(raw/test-1.)<2.e-11
            else:
                z=q*o
                c=z/np.sqrt(1+z*z)
                L=e*ell*np.hypot(q,1/o)
                u=np.sqrt(1-c*c)
                I=.5*np.log1p(L*(2*c+L))-c/u*np.arctan2(L*u,1+c*L)
                test=p@(o**3*z/(1+z*z)*I)
                assert abs(raw*d*e/test-1.)<1.e-9
                wc=point(e,d,600,12)[1]+raw*d
                print('sound: stiffness, scaled heat, extra scaled heat',e,wc*e/np.log(e),test/np.log(e))
    print('Independent angular checks passed.')

if __name__=='__main__':
    limits()
    acoustics()
