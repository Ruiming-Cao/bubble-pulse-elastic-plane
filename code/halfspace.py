"""Appendix D. Proof by dyadic interval arithmetic, standard library only."""
from math import factorial
from stationary import I, F, h, gamma, logp, em, between
from harmonic import pi

def reflected(x):
    # h_0(-x) = x + x^2 exp(x) Ei(-x). Alternating remainder after term 80.
    assert 0 < x < 8
    s=sum((-x)**j/(j*factorial(j)) for j in range(1,81))
    value=gamma+logp(x)+I(s-x**81/(81*factorial(81)),s)
    return x+x*x*value/em(x)

def mean_h(u):
    # The positive-side h enclosure accepts intervals; R(u) is increasing.
    return (h(u)+I(reflected(u.l).l,reflected(u.h).h))/2

def slope(q):
    return (2/q-1)*mean_h(I(q))+reflected(q)

for low,high,sgn,lo,hi in [
    ('.47535888528909','.47535888528912',1,'-.08125310','-.08125309'),
    ('4.79597962898568','4.79597962898573',-1,'1.25569160','1.25569161')]:
    u=I(low,high)
    assert (sgn*slope(u.l)).h<0<(sgn*slope(u.h)).l
    value=mean_h(u)
    between(lo,value,hi)
    print('Half-space extremum X',u.fmt(),'H_s',value.fmt())
limit=pi*em(F(1))/2
between('.57786367489545',limit,'.57786367489547')
print('Half-space work cap',limit.fmt())
# Exact sign checks in the mixture argument.
F4=lambda y:y+y*y+y**3+y**4
b4=lambda y:4+3*y+2*y*y+y**3
a=F('.65')
assert b4(a)<4*F('1.78') and 2+a<2*F('1.78')
assert F(5,8)*a-F(9,64)>0
assert 4*4*F('1.78')*F('.24')>F('2.6')**2
assert F('.76')**2<4*F('.24')*F('.61')
assert F('1.46')**2<4*F('.23')*F('4.095')
r=F('3.6')
assert 1+F('1.5')/r+3/r**2+6/r**3<F('1.777')
print('Half-space and mixture tests passed.')
