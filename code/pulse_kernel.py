"""Single-event spatial quadrature and temporal density."""
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import quad
pi=np.pi
def response(N=224):
    z,w=roots_legendre(N)
    t=(z+1)/2
    x=(t/(1-t))**2
    ex=w*t/(1-t)**3*np.exp(-x)
    weight=ex*x
    def Y(z):
        l=1/(1+z*z); r=1/(9+z*z)
        return .5*(l+9*r)+z**3/pi*(1+np.exp(-pi*z))*(l-r)**2
    def F(z):return (1+np.exp(-pi*z))*(-1/(1+z*z)+9/(9+z*z))
    def calc(d,k):
        a=.5*(d*x+np.sqrt(d*d*x*x-4*k*x+0j))
        b=k*x/a
        ya,yb=Y(a),Y(b)
        A=weight@((a*ya-b*yb)/(a-b)).real
        w=d*(weight@((a*a*ya-b*b*yb)/(a*a-b*b)).real)
        X=((F(b)-F(a))/(a-b)).real
        V=((a*F(a)-b*F(b))/(a-b)).real
        tail=ex@(V*V+k*x*X*X)/(2*pi)
        return np.array([2*A-1,w,tail])
    return calc
calc=response()
def spectrum(y):
    if y in (1.,3.):return .25
    return (16*y*np.cos(pi*y/2)/(pi*(y*y-1)*(y*y-9)))**2
# Fourier power on positive frequencies, both signs combined.
def moment(p):
    return sum(quad(lambda y:y**p*spectrum(y),i,i+1,epsabs=1.e-15)[0] for i in range(320))
mean=moment(1)
