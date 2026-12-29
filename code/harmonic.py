"""Outward rational tests for the harmonic supports and plate appendix."""
from stationary import I,F,h,em,between
def atan(x,n=70):
    v=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
    return I(v,v+x**(2*n+1)/(2*n+1))
pi=16*atan(F(1,5))-4*atan(F(1,239))
def ex(u):return I(em(u.h).l,em(u.l).h)
def hp(x):return 1+(2/x-1)*h(x)
for lo,hi,sgn in [('.61909151218700','.61909151218702',1),('4.55066087953081','4.55066087953084',-1)]:
    u=I(lo,hi)
    assert (sgn*hp(u.l)).h<0<(sgn*hp(u.h)).l
    print('impulse extremum',u.fmt(),h(u).fmt())
u=I('1.8227495091355932','1.8227495091355933')
assert h(u.l).h<F('0.5')<h(u.h).l
p=pi*u*ex(u)
lam=p*(1-1/u)/(F('.5')+1/u)
print('u0',u.fmt(),'q0',(1/u).fmt(),'p0',p.fmt(),'lambda',lam.fmt())
between('.92526643705980',p,'.92526643705981')
between('.39828008876403',lam,'.39828008876404')
for x,lo,hi in [('2','.68193','.68194'),('3.1','1.5','1.501'),('3.6','1.67','1.679'),('4.5','1.78','1.8'),(F(4,3),'-.014','-.013')]:
    between(lo,h(x),hi)
assert (2*pi*em(F(2))).l>F('.85')
assert p.h<F('.926') and (1/u).h<F('.549')
assert (pi*em(F(2))).h<F('.618')
assert (em(1/F('.349'))/F('.349')+em(F(1))).h<F('.532')
assert (4*em(F(2))).l>F('.54')
assert (3*em(F(2))*F('.24')).h<F('.098')
# atan(2) = pi/4 + atan(1/3)
assert (pi/4+atan(F(1,3))).l>2/F('1.82')
assert F('.463')*(F('.5')+F('1.3')*F('1.82')/3)<F('.598')
assert (F('.5')+F('1.8')*F('.75')/F('2.5'))/pi.l<F('.5')
print('h0(2)',h(2).fmt(),'pi/e',(pi*em(F(1))).fmt())
print('All additional checks passed.')
