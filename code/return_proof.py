"""Rigorous right-endpoint return of the positive-resistance work peak.

Run python -B code/return_proof.py with assertions enabled. Reuses the
integer intervals, phase, real exponential and Gauss nodes of appendix B.
All polynomial and quadrature errors are bounded in the paper.
"""
from math import comb, factorial
from functools import lru_cache
from single_coincidence import (R,I,P,one,zero,n,rule,pi,prod,inverse,phase,
                                decay,Y,as_i,pad)
if not __debug__:
    raise RuntimeError("Assertions must be enabled.")
p = R(22,7)
center = R('69.505008632795')
radius = R('0.000000000010')
left,right = center-radius,center+radius
assert 69 < left and right < 70
assert n==28 and P==1<<192
# |exp(-z)K_z| < exp(8) on the discs. Error for the work integral only.
assert (p/6)**2*70*R(3,8)<8
assert R(1,128)+p*(1+R(11,10))<8 and 70*R(2,128)<R(11,10)**2
assert 5*p*R(11,4)**8<100000
err = R(1,10**26)
assert R(100000*64,(2*n+1)*comb(2*n,n)**2)+16*R(128,129)**(64*128)<err

def grid():
    points = rule()
    a,b = R(0),R(1,128)
    while a<64:
        h = as_i((b-a)/2)
        for s,v in points:
            x = as_i(a)+h*(s+1)
            yield x,h*v*decay(x)
        a,b = b,min(R(64),b*4/3)

nodes = list(grid())
assert len(nodes)==33*n

def modal(r,u):
    # Im{z^2 Y(z)}/u, z=r+iu, with the continuous extension at r=0.
    z=r,u
    z2=prod(z,z)
    a,b=inverse(1+z2[0],z2[1])
    c,f=inverse(9+z2[0],z2[1])
    ph = phase(pi*u/4)
    ph = prod(ph,ph)
    co,si = prod(ph,ph)
    g=decay(pi*r)
    m=(1+g*co,-g*si)
    sq=prod((a-c,b-f),(a-c,b-f))
    e,h=prod(prod(z,z2),prod(m,sq))
    val=(a+9*c)/2+e/pi,(b+9*f)/2+h/pi
    return prod(z2,val)[1]/u

@lru_cache(None)
def work(d,k=center):
    assert 0<=d<=128 and left<=k<=right
    d,k=as_i(d),as_i(k)
    W=zero
    for x,wt in nodes:
        t=d*x/2
        disc=t*t-k*x
        if disc>0:
            a=t+disc.sqrt()
            b=k*x/a
            val=(a*a*Y(a)-b*b*Y(b))/(a-b)
        else:
            assert disc<0
            val=modal(t,(-disc).sqrt())
        W+=wt*val
    assert (W.h-W.l)*10**26<P
    return W+pad(err)

@lru_cache(None)
def matrix(m):
    # Degree m, m+1 equidistant nodes. Lagrange basis expanded in
    # binom(m,k) z^k (1-z)^(m-k) on [0,1].
    out=[]
    for i in range(m+1):
        a=[1]
        den=1
        for j in range(m+1):
            if j==i:continue
            den*=i-j
            a=[(m-j)*x-j*y for x,y in zip([0]+a,a+[0])]
        out.append([as_i(R(v,den*comb(m,k))) for k,v in enumerate(a)])
    return tuple(zip(*out))

def coefficients(a,b,m,k=center):
    y=[work(a+(b-a)*i/m,k) for i in range(m+1)]
    return [sum((c*v for c,v in zip(row,y)),zero) for row in matrix(m)]

def diff(c,width):
    return [(len(c)-1)*(b-a)/as_i(width) for a,b in zip(c,c[1:])]

def remainder(m,b,j):
    N=m+1
    return 5*p**(N+1)*factorial(N)*b**(N-j)/((N+1)*factorial(N-j))

def endpoints(k):
    b,m=R(1,1000),10
    s=diff(coefficients(R(0),b,m,k),b)
    return (s[0]+pad(remainder(m,b,1)),
            diff(s,b)[0]+pad(remainder(m,b,2)))

def test():
    gl,cl=endpoints(left)
    gr,cr=endpoints(right)
    assert gl<0 and gr>0 and gl>R("-2e-15") and gr<R("2e-15")
    ge=(gr-gl)/as_i(2*radius)+pad(243*2*radius)
    curv=cl+pad(462*2*radius)
    assert ge>R(".00012252") and ge<R(".00012255")
    assert curv>R("-.00128575") and curv<R("-.00128571")
    c=ge/(-curv)
    assert c>R(".09528") and c<R(".09533")
    print("Endpoint signs -,+. Return in (69.505008632785,69.505008632805).")
    print("Slope of returning branch in (.09528,.09533).",flush=True)
    b,m=R(1,8),22
    s=diff(diff(coefficients(R(0),b,m),b),b)
    u=pad(remainder(m,b,2)+462*radius)
    assert all(v+u < R("-.0005") for v in s)
    assert gr+pad(2*radius*R(".00012255"))<R(".0005")*b
    w0=work(R(0))+pad(26*radius)
    assert w0>R(".53100985") and w0<R(".53100986")
    print("Strict concavity through d=1/8. Endpoint work in (.53100985,.53100986).",flush=True)
    # Degree m on [a,2a], pointwise interpolation error at most the
    # unknown maximum times eta, by the spectral Cauchy kernel.
    for j in range(-3,7):
        a=R(2)**j
        m=max(6,8-j)
        eta=R(factorial(m),4*m**(m+1))
        s=coefficients(a,2*a,m)
        margin=(R(".53100985")-26*radius)*(1-eta)
        assert all(v<margin for v in s),j
    print("All ten dyadic panels excluded. The large-d bound covers d>=128.")
    print("Spatial integrals:",work.cache_info().currsize)
if __name__ == "__main__":
    test()

