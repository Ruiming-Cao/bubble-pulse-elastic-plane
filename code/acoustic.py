"""Angular spectrum, local spring, prescribed back pressure. Numerical diagnostics only."""
from pathlib import Path
from pulse_kernel import response
from scipy.special import roots_legendre
from scipy.optimize import root
import numpy as np
import csv
pi=np.pi
def table(N,M,n):
    # Composite Gaussian rule in frequency. Dyadic panels near zero.
    a,w=roots_legendre(n)
    z,b=roots_legendre(n+10)
    v=(1+z)/2
    b=b*v/2
    panels=np.r_[0.,2.**np.arange(-13,0),np.arange(1,N+1)]
    half=np.diff(panels)[:,None]/2
    om=(panels[:-1,None]+half*(1+a)).ravel()
    weights=(w*half).ravel()*(16*om*np.cos(pi*om/2)/(pi*(om*om-1)*(om*om-9)))**2*om**2
    assert abs(weights.sum()-5)<2.e-6
    comp=response(M)
    def values(d,k,ell):
        u=1/(1+ell*(d-1j*k/om[:,None])*v)
        E=np.exp(-1j*ell*om[:,None]*v)
        dj=ell**2*(weights@(((2*u-1)*E).real@b))
        wp=ell**2*d*(weights@(np.abs(u)**2@b))
        gp=ell**2*(weights@((np.abs(u)**2*(1-2*d*ell*v*u.real))@b))
        j,w,post=comp(d,k)
        h=.00015
        g=sum(c*comp(d+i*h,k)[1] for i,c in [(1,8),(-1,-8),(2,-1),(-2,1)])/(12*h)
        return np.array([j+dj,g+gp,w+wp,dj,wp/(w+wp)])
    ans=[]
    for ell in [0,.01,.05,.1,.2]:
        d,k=.715741794,1.5513330913
        v0=values(d,k,ell)
        sol=root(lambda q:values(*q,ell)[:2],[d,k],tol=1.e-9)
        assert np.linalg.norm(sol.fun)<1.e-8
        d,k=sol.x
        y=values(d,k,ell)
        assert abs(v0[3])<=2.5*ell**2+1.e-12
        assert v0[2]*v0[4]<=1.79*ell**2+1.e-12
        assert y[1]<1.e-7 and values(d+.001,k,ell)[1]<0<values(d-.001,k,ell)[1]
        ans.append([ell,v0[3],v0[4],d,k,y[2]])
    return np.array(ans)
if __name__=='__main__':
    low=table(160,192,10)
    high=table(400,340,16)
    print(high)
    error=np.max(abs(low-high),axis=0)
    print('grid changes by column',error)
    assert error.max()<1.e-6
    with open(Path(__file__).resolve().parents[1]/'data'/'acoustic.csv','w',newline='') as f:
        c=csv.writer(f);c.writerow('ell Jcorrection prop_fraction d_joint epsilon_joint w_joint'.split())
        c.writerows(high)
