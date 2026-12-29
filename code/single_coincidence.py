"""Integer interval proof of neutral work maximisation for a finite volume pulse.

Use Python >=3.9 with assertions enabled. Only standard library imports.
See the accompanying appendix for transfer formulas and analytic error bounds.
"""
from math import comb, factorial, isqrt
from fractions import Fraction as R
from functools import lru_cache
if not __debug__:
    raise RuntimeError('Assertions must be enabled.')
P = 1 << 192

class I:
    """Closed intervals in units 1/P, all rounding outwards."""
    __slots__ = ('l','h')
    def __init__(self,l,h):
        assert l <= h
        self.l, self.h = l,h
    def __add__(self,o):
        if type(o) is int:
            return I(self.l+o*P, self.h+o*P)
        return I(self.l+o.l,self.h+o.h)
    __radd__=__add__
    def __neg__(self):
        return I(-self.h,-self.l)
    def __sub__(self,o):
        return self+(-o)
    def __rsub__(self,o):
        return (-self)+o
    def __mul__(self,o):
        if type(o) is int:
            if o<0:return I(o*self.h,o*self.l)
            return I(o*self.l,o*self.h)
        a,b,c,d=self.l,self.h,o.l,o.h
        if a>=0 and c>=0:
            return I(a*c//P,-((-b*d)//P))
        if b<=0 and d<=0:
            return I(b*d//P,-((-a*c)//P))
        u,v,w,y=a*c,a*d,b*c,b*d
        return I(min(u,v,w,y)//P,-((-max(u,v,w,y))//P))
    __rmul__=__mul__
    def inv(self):
        assert self.l>0
        return I(P*P//self.h,-((-P*P)//self.l))
    def __truediv__(self,o):
        if type(o) is int:
            assert o>0
            return I(self.l//o,-((-self.h)//o))
        return self*o.inv()
    def __lt__(self,o):
        return self.h<as_i(o).l
    def __gt__(self,o):
        return self.l>as_i(o).h
    def sqrt(self):
        assert self.l>0
        return I(isqrt(P*self.l),isqrt(P*self.h)+1)

def as_i(q):
    if type(q) is I: return q
    v=R(q)
    return I(v.numerator*P//v.denominator, -((-v.numerator*P)//v.denominator))
def pad(q):
    err=as_i(q)
    return I(-err.h,err.h)

zero,one=as_i(0),as_i(1)
def atan_small(q):
    v=sum(R((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(48))
    return as_i(v)+pad(R(1,97*q**97))
pi=16*atan_small(5)-4*atan_small(239)
assert pi>3 and pi<R(22,7)

# Real exponentials or complex unit phases. After subdivision |z| <= 1/2;
# remainder after degree 46 at most 2/47!, including both components.
rem=pad(R(2,factorial(47)))
def decay(s):
    if s>128:
        return I(0,P>>128)
    assert s.l>=0 and s.h<=256*P
    v=s/512
    u=one
    for j in range(46,0,-1):
        u=one-v*u/j
    u+=rem
    for _ in range(9):
        u=u*u
    return u
def phase(s):
    assert s.l>=0 and s.h<=64*P
    v=s/128
    a,b=one,zero
    for j in range(46,0,-1):
        a,b=one-v*b/j,v*a/j
    a+=rem
    b+=rem
    for _ in range(7):
        a,b=a*a-b*b,2*a*b
    return a,b

# 28 Gauss nodes, 168-bit integer bisection. The resulting brackets
# contain all roots, certified by exact signs and the polynomial degree.
n=28
poly=[(-1)**j*comb(n,j)*comb(2*n-2*j,n) for j in range(n//2+1)]
def rule():
    N=1<<168
    def leg(q):
        s=q*q
        val=poly[0]
        for j,b in enumerate(poly[1:],1):
            val=val*s+(b<<(336*j))
        return val
    abc=[]
    for i in range(-512,512):
        a,b=i*(N//512),(i+1)*(N//512)
        v=leg(a)
        if v*leg(b)>=0:continue
        while b-a>1:
            m=(a+b)//2
            if v*leg(m)<0:b=m
            else:a=m
        assert leg(a)*leg(b)<0
        x=I(a*(P//N),b*(P//N))
        p=zero
        for j,c in enumerate(poly[:-1]):
            p=p*x*x+c*(n-2*j)
        der=x*p/(1<<n)
        abc.append((x,as_i(2)/((1-x*x)*der*der)))
    assert len(abc)==n
    return abc
def grid():
    nodes=rule()
    yield_intervals=[(zero,as_i(R(1,128)))]
    for j in range(-7,6):
        yield_intervals.append((as_i(R(2)**j),as_i(R(2)**(j+1))))
    for a,b in yield_intervals:
        h=(b-a)/2
        for s,v in nodes:
            x=a+h*(s+1)
            yield x,h*v*x*decay(x)
nodes=list(grid())
assert len(nodes)==14*n
# Derivative bound from complex x discs and the integral form of the pulse.
quaderr=R(10**7*64)*R(5,4)**(2*n)/((2*n+1)*comb(2*n,n)**2)
tail=R(8*65)*R(128,129)**(64*128)
assert quaderr+tail<R(1,10**18)
err=pad(R(1,10**18))

def Y(z):
    z2=z*z
    a=(1+z2).inv()
    b=(9+z2).inv()
    v=a-b
    return (a+9*b)/2+z*z2/pi*(1+decay(pi*z))*v*v

def prod(z,w):
    a,b=z
    u,v=w
    return a*u-b*v,a*v+b*u

def inverse(a,b):
    k=(a*a+b*b).inv()
    return a*k,-b*k

def complex_pair(t,u):
    z=t,u
    z2=prod(z,z)
    a,b=inverse(1+z2[0],z2[1])
    c,f=inverse(9+z2[0],z2[1])
    g=decay(pi*t)
    co,si=phase(pi*u)
    m=(1+g*co,-g*si)
    sq=prod((a-c,b-f),(a-c,b-f))
    e,h=prod(prod(z,z2),prod(m,sq))
    v=(a+9*c)/2+e/pi,(b+9*f)/2+h/pi
    return prod(z,v)[1]/u,prod(z2,v)[1]/(2*t*u)

k0=R('1.551333091')
dk=R('0.000000005')
left=k0-dk
right=k0+dk
@lru_cache(None)
def evaluate(d,k=k0):
    assert R(1,1024)<=d<=128 and left<=k<=right
    d,k=as_i(d),as_i(k)
    A,W=zero,zero
    for x,wt in nodes:
        v=d*x/2
        disc=v*v-k*x
        if disc>0:
            a=v+disc.sqrt()
            b=k*x/a
            f,g=Y(a),Y(b)
            A1=(a*f-b*g)/(a-b)
            B1=(a*a*f-b*b*g)/(a*a-b*b)
        else:
            assert disc<0
            A1,B1=complex_pair(v,(-disc).sqrt())
        A+=wt*A1
        W+=wt*B1
    W=d*W
    assert max(A.h-A.l,W.h-W.l)*10**19<P
    return A+err,W+err

L,U=R('.708'),R('.724')
def W(d,k=k0):return (evaluate(d) if k==k0 else evaluate(d,k))[1]
def test():
    lo,hi=R('.715741'),R('.715743')
    for d in (lo,hi):
        w=W(d)+pad(26*dk)
        assert w>R('.9382832') and w<R('.9382837')
    assert evaluate(lo)[0]-as_i(24*dk)>R(1,2)
    assert evaluate(hi)[0]+as_i(24*dk)<R(1,2)
    assert ((hi-lo)/lo)**2<R(1,10**10)
    assert evaluate(L)[0]-evaluate(U)[0]-as_i(48*dk)>R('.005')
    assert (U-L)/L<R('.023')
    assert W(L)+as_i(26*dk)<R('.94') and W(U)+as_i(26*dk)<R('.94')
    assert R('.94')<1-R('.023')**2/8
    m=R('.716'); r=R('1.01')
    assert L<m/r<m*r<U
    assert W(m*r)+W(m/r)-2*W(m)+as_i(104*dk)<-R('0.0000052')
    assert 2*R('.023')<R('.052')
    print('Local interval passed, A strictly decreasing and w strictly log-coordinate concave.',flush=True)
    # The central difference has error at most 2h^3/3 for h=log(r).
    r=R('1.00001')
    for k,d,sign in ((left,R('.715741798'),1),(right,R('.715741790'),-1)):
        assert L<d/r<d*r<U
        assert sign*(evaluate(d,k)[0]-as_i(R(1,2))) < -R(4,10**10)
        assert sign*(W(d*r,k)-W(d/r,k))>R(1,10**14)
    print('Opposite slopes at the neutral roots certified.',flush=True)
    assert W(R(1,1024))+as_i(26*dk)+as_i(R(25,1024))<R('.92')
    assert evaluate(R(1,1024))[0]-as_i(24*dk)-as_i(R(23,1024))>R('.5')
    vals=sorted([R(2)**j for j in range(-10,8)]+[L,U])
    todo=[(a,b) for a,b in zip(vals,vals[1:]) if not (a==L and b==U)]
    accepted=[]
    cap=R('.938282')-26*dk
    while todo:
        a,b=todo.pop()
        assert b-a>R(1,10**8)
        s=cap*(1-((b-a)/a)**2/8)
        sign=1 if b<=L else -1
        assert sign==1 or a>=U
        def separated(d):
            margin=sign*(evaluate(d)[0]-as_i(R('.5')))-as_i(24*dk)
            return margin>0 and margin*margin>((b-a)/a)**4/(64*a)
        if W(a)<s and W(b)<s and separated(a) and separated(b):
            accepted.append((a,b))
        else:
            c=(a+b)/2
            todo.extend([(a,c),(c,b)])
    accepted.sort()
    assert accepted[0][0]==R(1,1024) and accepted[-1][1]==128
    assert [(b,c) for (a,b),(c,e) in zip(accepted,accepted[1:]) if b!=c]==[(L,U)]
    print('Outside interval passed:',len(accepted),'accepted logarithmic interpolation panels.')
    print('Total evaluations:',evaluate.cache_info().currsize)
    print('There exists 1.551333086 < epsilon < 1.551333096.')
    print('The unique neutral resistance equals the unique global work maximum location.')
    print('0.715741 < d < 0.715743 and 0.938283 < w < 0.938284.')
if __name__=='__main__':test()
