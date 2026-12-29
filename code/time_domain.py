"""Independent time-domain convolution for the spring examples.
No imports from the manuscript or other audit scripts. Needs NumPy/SciPy.
For q=cos(t)-cos(3t), first integrate the oscillator response to q' over lag.
Work includes the kinetic and spring energy still to dissipate after pi.
"""
import numpy as np
from scipy.special import roots_legendre, roots_laguerre
def one_grid(n):
    g,w=roots_legendre(n)
    s=np.pi*(1+g)/2
    lag=s[:,None]
    t=(1+g[None,:])*(np.pi-lag)/2
    def q(u):return np.cos(u)-np.cos(3*u)
    def dq(u):return -np.sin(u)+3*np.sin(3*u)
    weight=(np.pi-s)*w/4  # time Jacobians, normalised by int(q^2)=pi
    qa=(dq(t)*q(t+lag))@w*weight
    qw=(dq(t)*dq(t+lag))@w*weight
    assert abs(np.sum(qw)-0)<1.e-9
    x,b=roots_laguerre(n)
    def response(d,k):
        c=d*x/2
        z=np.sqrt(c*c-k*x+0j)
        A=c+z
        B=k*x/A
        K=((A*np.exp(-lag*A)-B*np.exp(-lag*B))/(2*z)).real
        return np.array([2*qa@K@(x*b)-1,qw@K@b])
    return response
if __name__=='__main__':
    r1=one_grid(128)
    r2=one_grid(224)
    print('stiffness  d   J   work   max_two_grid_change')
    tests=[(0.,1.20418287891),(0.,3.00547456),(.01,1.203325848223),(.01,2.9938532),(1.,.960829914427),(1.,1.68828887)]
    for i,(k,d) in enumerate(tests):
        a=r1(d,k)
        b=r2(d,k)
        change=np.max(abs(a-b))
        print(f'{k:.2f} {d:.11f} {b[0]:+.10f} {b[1]:.10f} {change:.2e}')
        assert change<1.e-8
        if i%2==0:
            assert abs(b[0])<1.e-8
            v=b[1]
        else:
            print('trial work ratio',v/b[1])
            assert abs(v/b[1]-[.854063916201,.855543235064,.970911304539][i//2])<1.e-8
    for eps,d in [(1.5513330913,.7157417940),(1.79076257,.58)]:
        a,b=r1(d,eps),r2(d,eps)
        print(eps,d,b[0],b[1],max(abs(a-b)))
        assert max(abs(a-b))<1.e-8
        if eps<1.6:
            assert abs(b[0])<1.e-8 and abs(b[1]-.9382833678)<1.e-8
    print('Local checks only. Global certificates are separate.')
