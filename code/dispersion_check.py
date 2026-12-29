"""Independent spatial integrals for the pure and mixed stiffness bounds.
Numerical sanity checks only. These checks are not used for the inequalities."""
import numpy as np
from scipy.integrate import quad_vec
from scipy.special import exp1
from scipy.optimize import brentq
from math import pi, e

def spatial(t,l1,l2=0.,l4=0.,b=0.):
    # The real part of 1/U vanishes once. Resolve this layer on both sides.
    def den(x):return 1+b*x-l1*x**2-l2*x**3-l4*x**5
    x0=brentq(den,0.,128.)
    width=t*x0/abs(b-2*l1*x0-3*l2*x0*x0-5*l4*x0**4)
    pts=[x0]+[x0+s*width*2**i for i in range(26) for s in [-1,1]]
    def obs(x):
        u=1/(den(x)-1j*t*x)
        return x*np.exp(-x)*np.array([u.real,t*abs(u)**2])
    result,err=quad_vec(obs,0.,90.,points=[y for y in pts if 0.<y<90.],
                        epsabs=3.e-11,epsrel=3.e-11)
    assert err<1.e-8
    return result

def pair(t,l1,b):
    # Independent closed form. Split the quadratic in the Cauchy variable.
    z=-b+1j*t
    a,c=(z+np.sqrt(z*z+4*l1))/2,(z-np.sqrt(z*z+4*l1))/2
    def H(q):return -np.exp(-1/q)*exp1(-1/q)/q
    return np.array([((H(a)-H(c))/(a-c)).real,((a*H(a)-c*H(c))/(a-c)).imag])

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions")
    errors=[]
    for x in [.475358885289105,1.,4.79597962898570]:
        for t in [.19,.01,.0001]:
            for b in [0.,.1,.4]:
                l1=1/x**2
                v=spatial(t,l1,b=b)
                errors.append(max(abs(v-pair(t,l1,b))))
                assert -.08125310<v[0]<1.25569161 and 0<v[1]<pi/(2*e)
                if b==0. and t==.0001: print('X t j p',x,t,*v)
    print('Pure half-space cases',len(errors),'largest method discrepancy',max(errors))
    assert max(errors)<1.e-9
    n=0
    for l1,l2,l4 in [(1.,.1,.01),(.05,.25,.1),(.01,.01,1.)]:
        for b in [-2.,-.2,.3]:
            for t in [.004,.12,.72]:
                j,p=spatial(t,l1,l2,l4,b)
                assert -.448322<j<1.784111 and 0<p<pi/e
                n+=1
    print('Mixed stiffness cases',n,'passed')
