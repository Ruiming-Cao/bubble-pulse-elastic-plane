"""Rational sign tests for the stationary-impulse appendix. Python 3 standard library."""
from fractions import Fraction as F
from math import factorial
if not __debug__:
    raise RuntimeError("Enable assertions.")

B=1<<128
class I:
    """Outward rounding onto a dyadic lattice."""
    def __init__(self,a,b=None):
        a=F(a); b=a if b is None else F(b)
        assert a<=b
        self.l=F((B*a)//1,B);self.h=F(-((-B*b)//1),B)
    def __neg__(self):return I(-self.h,-self.l)
    def __add__(self,b):
        b=iv(b);return I(self.l+b.l,self.h+b.h)
    def __sub__(self,b):return self+(-iv(b))
    def __rsub__(self,b):return iv(b)+(-self)
    def __mul__(self,b):
        b=iv(b); s=[x*y for x in (self.l,self.h) for y in (b.l,b.h)]
        return I(min(s),max(s))
    def inv(self):
        assert self.l*self.h>0
        return I(1/self.h,1/self.l)
    def __truediv__(self,b):return self*iv(b).inv()
    def __rtruediv__(self,b):return iv(b)*self.inv()
    __rmul__=__mul__;__radd__=__add__
    def fmt(self): # outward; no floating point used
        D=10**16
        def form(z):return ('-' if z<0 else '')+str(abs(z)//D)+'.'+str(abs(z)%D).zfill(16)
        return '['+form(self.l*D//1)+', '+form(-(-self.h*D//1))+']'
def iv(x):return x if isinstance(x,I) else I(x)
def between(s,x,t): assert F(s)<x.l<=x.h<F(t),(s,x.fmt(),t)
def log0(x):
    assert 1<=x<=2
    z=(x-1)/(x+1);r=sum(2*z**i/i for i in range(1,80,2))
    return I(r,r+2*z**81/(81*(1-z*z)))
log2=log0(F(2))
def logp(x):
    m=0
    while x>2:x/=2;m+=1
    while x<1:x*=2;m-=1
    return log0(x)+m*log2
# Euler-Maclaurin for H_N-log N. Use |B_14({x})| <= |B_14|.
M=64
bernoulli=[F(1,6),-F(1,30),F(1,42),-F(1,30),F(5,66),-F(691,2730),F(7,6)]
cor=[v/(2*j*M**(2*j)) for j,v in enumerate(bernoulli,1)]
gamma=sum(F(1,j) for j in range(1,M+1))-6*log2-F(1,2*M)+sum(cor)+I(-cor[-1],cor[-1])
between('.577215664901532860606',gamma,'.577215664901532860607')
def em(x):
    assert 0<x<8
    s=sum((-x)**i/factorial(i) for i in range(81))
    return I(s-x**81/factorial(81),s)
def E(x):
    assert 0<x<8
    s=sum(x**i/(i*factorial(i)) for i in range(1,81))
    return gamma+logp(x)+I(s,s+2*x**81/(81*factorial(81)))
def h(u):
    u=iv(u)
    e=I(em(u.h).l,em(u.l).h);f=I(E(u.l).l,E(u.h).h)
    return u*(u*e*f-1)
def g(u):return (u-1)*h(u)-u
def L(u,c):return h(u)-c*g(u)
def Q(u,c,C):
    return 2*C*(1+c)+(1+c-C*(1+4*c))*u+c*(C+c-1)*u*u
def zero(f,l,r):
    l,r=F(l),F(r)
    assert f(l)*f(r)<0
    for _ in range(80):
        m=(l+r)/2
        if f(m)==0:return I(m)
        if f(l)*f(m)<0:r=m
        else:l=m
    return I(l,r)
# Upper contact.
u=I('3.0657708258384584','3.0657708258384585')
assert g(u.l).h<0<g(u.h).l
c=1/u;C=u/(u-1)
v=2*C*(1+c)/(c*(C+c-1)*u)
assert u.h<(1+u).l and (1+u).h<v.l and (1+c).h<C.l
between('-.36',L(v,c)-C,'-.35')
between('1.48408080290',C,'1.48408080292')
print("Upper constant",C.fmt(),"other root",v.fmt(),"residual",(L(v,c)-C).fmt())

# For a downward Q the signs at its roots determine the two minimum tests.
def tests(m,t,s1,s2):
    c,C=F(m),F(t)
    assert c*(C+c-1)<0 and 0<c<1
    p=1+1/c; f=lambda x:Q(x,c,C)
    x=zero(f,0,p); y=zero(f,p,8)
    e=L(x,c)-C;z=L(y,c)-C
    assert (s1*e).l>0 and (s2*z).l>0
    print("c",m,"C",t, "left",e.fmt(),"right",z.fmt())
a,b='.77779886','.77779888'
for m in (a,b):
    tests(m,'-.26640',1,1)
    tests(m,'-.2663943285',1 if m==b else -1,-1 if m==b else 1)
    assert L(F('.3455'),F(m)).h<F('-.26639')
tests('.77779886711','-.2663943285',1,1)
x,y=map(F,['.3454748736','7.2144693702'])
assert g(x).h<0<g(y).l
trial=(h(x)*g(y)-h(y)*g(x))/(g(y)-g(x))
between('-.2663943285',trial,'-.2663943284')
print("Trial at G=0",trial.fmt())

# Locate both lower contacts and verify the frequency and weight ratios.
c=I(a,b);C=I('-.26640','-.26639')
x=I('.3454','.3456');y=I('7.213','7.216')
assert Q(x.l,c,C).h<0<Q(x.h,c,C).l
assert Q(y.h,c,C).h<0<Q(y.l,c,C).l
def contact_g(u):return ((u-1)*C-u)/(1+c-c*u)
gx=contact_g(x); gy=contact_g(y)
assert gx.h<0<gy.l
between('2.89',1/x,'2.90')
between('.138',1/y,'.139')
between(F('4.56')**2,y/x,F('4.58')**2)
between(0,-gx/gy,'.05')
print("Lower contact boxes",x.fmt(),y.fmt(),"weight ratio",(-gx/gy).fmt())

# Derivative bounds for the global-peak proof.
def fp(x): return em(1/x)*((1-x)/x**3)
for z,sgn,bound in [('1.2',-1,'.050'),('4',1,'-.037'),('.6',-1,'-.35'),
                    ('5.8',-1,'.020'),('6.9',-1,'.015'),('.75',-1,'-.16')]:
    assert (sgn*fp(F(z))).l>F(bound)
assert (F('.82')*em(1/F('.7'))/F('1.2')**5).l>F('.078')
print("All checks passed.")
