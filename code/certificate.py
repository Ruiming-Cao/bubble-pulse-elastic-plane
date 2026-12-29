"""Integer certificates. Python standard library only. No CAS or quadrature libraries."""
from fractions import Fraction as F
from math import factorial, inf, nextafter
from pathlib import Path
import json
from collections import defaultdict
out=Path(__file__).resolve().parents[1]/'data'
# A tiny sparse polynomial ring over Z[p,z,v].
class Poly(dict):
    def __add__(self,b):
        b=poly(b); c=Poly(self)
        for k,x in b.items(): c[k]=c.get(k,0)+x
        return Poly({k:x for k,x in c.items() if x})
    __radd__=__add__
    def __neg__(self): return Poly({k:-v for k,v in self.items()})
    def __sub__(self,b): return self+(-b)
    def __rsub__(self,b): return (-self)+b
    def __mul__(self,b):
        b=poly(b); c=defaultdict(int)
        for (i,j,k),x in self.items():
            for (l,m,n),y in b.items(): c[i+l,j+m,k+n]+=x*y
        return Poly({k:x for k,x in c.items() if x})
    __rmul__=__mul__
    def __pow__(self,n):
        a=poly(1)
        for _ in range(n): a=a*self
        return a
def poly(x): return x if isinstance(x,Poly) else Poly({(0,0,0):x})
p,z,v=(Poly({key:1}) for key in [(1,0,0),(0,1,0),(0,0,1)])
def certificate(K=None,C=None,E=None):
    # B=5b, Y=5y, J/H=r. L is denominator times a positive scale.
    # N/L = 100 times the slope comparison or 200 times the work comparison.
    def NL(B,Y):
        H=100*(1+v); J=207+208*v
        R=H**2*B**2+J**2*Y**2; S=B**2+Y**2
        if K is not None:
            L=R**2*S
            N=2500*H**2*(H**2*B**2-J**2*Y**2)*S-10*K*B*R**2+K*L
        else:
            L=R*S
            N=5000*J*H*S-(50*C+10*E*B)*R+E*L
        return N,L
    Y=(5+p)*z
    N,L=NL(5+p*Y,Y)
    N0,L0=NL(poly(5),5*z)
    cert=(1+z)**12*((1+p)*N*L0-N0*L)
    assert min(i for i,j,k in cert)>=1 and min(cert.values())>0
    return dict(parameters=[K,C,E],count=len(cert),degrees=[max(q[i] for q in cert)-(i==0) for i in range(3)],minimum=min(cert.values()))
# Fixed-point enclosure of weighted rational integrals. Composite Simpson on
# [0,40], grid 1/N. kern(x) is Re (1+i t x)^(-n), or d/d log t of it.
# |Re[(1+itx)^(-n)]^(j)| <= (n)_j t^j. log derivatives are n(f_{n+1}-f_n).
S=10**34
def ceildiv(x,y): return -((-x)//y)
def enclose(t,kind,N=2048,beta=F(0),end=40):
    t=F(t); beta=F(beta); h=F(1,N)
    assert not kind.startswith("d") or beta==0
    assert end==40 and N>=1024
    # exact rational Taylor bounds on exp(-1/N)
    lo=sum((-h)**j/factorial(j) for j in range(14)); hi=lo+h**14/factorial(14)
    l0=int(lo*S); u0=ceildiv(hi.numerator*S,hi.denominator)
    l=u=S; sl=su=0
    for i in range(end*N+1):
        # x=i/N, z=1+(beta+i t)x
        r=N*beta.denominator*t.denominator
        a=r+beta.numerator*t.denominator*i; b=t.numerator*beta.denominator*i
        c=a*a+b*b
        if kind=='F': num,den=r*a,c
        elif kind=='H': num,den=r*b,c
        elif kind=='G': num,den=r*r*(a*a-b*b),c*c
        elif kind=='dF': num,den=r*r*(a*a-b*b)-a*r*c,c*c
        elif kind=='dG': num,den=2*(r**3*a*(a*a-3*b*b)-r*r*(a*a-b*b)*c),c**3
        elif kind.startswith('slope'):
            f=F(kind[5:]);p=f.numerator;q=f.denominator
            num,den=r*r*b*b*(4*q*r*r-(p+q)*c),q*c**3
        elif kind.startswith('minor'):
            k=int(kind[5:])
            num,den=r*b**3*(8*r*r-k*c),c**3
        elif kind=='concave06':
            num,den=r*b*(40*r*r*b*b-8*c*c+6*r*r*c),5*c**3
        elif kind=='concave0': num,den=r*b*(8*r*r*b*b-c*c),c**3
        elif kind=='concave1': num,den=2*r*b**3*(3*r*r-b*b),c**3
        else: raise ValueError(kind)
        num*=i*(1 if i in (0,end*N) else 4 if i%2 else 2)
        sl+=min(l*num,u*num)//den; su+=ceildiv(max(l*num,u*num),den)
        l=l*l0//S;u=ceildiv(u*u0,S)
    # conservative uniform bounds for 4th derivatives (see manuscript)
    B=200000 if beta==0 else 5000
    assert (beta==0 and 0<t<=F(13,10)) or (beta==-F(1,3) and F(305,1000)<=t<=F(315,1000))
    err=F(end*B,180*N**4)+F(1,10**10)
    return F(sl,3*N*N*S)-err,F(su,3*N*N*S)+err
def pair(l,u): return [nextafter(float(l),-inf),nextafter(float(u),inf)]
def check():
    d={}
    for t,k,sg in [('0.6250011','F',1),('0.6250014','F',-1),('1.297881','G',1),('1.2978825','G',-1),('.305','G',1),('.315','G',-1),('.309','F',1)]:
        spring=t.startswith('.')
        l,u=enclose(t,k,beta=-F(1,3) if spring else F(0))
        ref=F(1,2) if k=='F' else F(0)
        assert l>ref if sg>0 else u<ref
        if t=='.309': assert l>F(69,100)
        d[k+'('+t+')']=pair(l,u)
    # Tangent argument. The last entry selects the required sign.
    d['tangents']={}
    for t,typ,sign in [('1/3','slope2',-1),('0.5','slope1',1),('0.6','slope1',-1),('1','slope3/5',-1),
                   ('1/3','minor4',1),('0.6','minor3',1),('0.5','concave0',1),
                   ('1.3','concave0',1),('1','concave1',1),('1.3','concave06',1)]:
        a,b=enclose(t,typ)
        assert (a if sign>0 else -b)>F(1,10000)
        d['tangents'][typ+'_'+t]=pair(a,b)
    # control uncertainty in log derivatives around the two roots.
    # ||d^2 f_n/d(log t)^2|| <= 2n(2n+1), use |log(t/t0)|<=.00004.
    vals=[]
    for t,k,n in [('0.625','dF',1),('1.29788','dG',2)]:
        l,u=enclose(t,k); off=F(4,100000)*2*n*(2*n+1)
        vals.append((l-off,u+off)); d[k]=pair(l-off,u+off)
    (fl,fu),(gl,gu)=vals
    assert fu<0 and gu<0 and gu/fl>F(7,25) and gl/fu<F(3,10)
    d['kappa_interval']=pair(gu/fl,gl/fu)
    assert F('1.297881')**2/F('.6250014')**2>F(21,5)
    assert F('1.2978825')**2/F('.6250011')**2<F(22,5)
    rl=F('1.297881')/F('.6250014');ru=F('1.2978825')/F('.6250011')
    assert F('2.07')<rl<ru<F('2.08')
    yl=enclose('1.2978825','F')[0];yu=enclose('1.297881','F')[1]
    cl=2*rl*yl;cu=2*ru*yu
    el=rl*yl/(-fl)-cu;eu=ru*yu/(-fu)-cl
    assert F('1.11')<cl<cu<F('1.12') and F('.47')<el<eu<F('.49')
    assert 2*yu-1<F('-.46383') and rl>F('2.0766') and 1/cl<F('.8982')
    d['r_interval']=pair(rl,ru)
    d['Fstar_interval']=pair(yl,yu)
    d['c_interval']=pair(cl,cu)
    d['ell_interval']=pair(el,eu)
    assert -gu/yu>F(1,4)
    d['gamma_slope']=pair(-gu/yu,-gl/yl)
    d['polynomial']=[certificate(k) for k in [14,15]]+[certificate(None,c,e) for c in (111,112) for e in (47,49)]
    report=json.dumps(d,indent=2)
    print(report)
    (out/'certificates.json').write_bytes(report.encode('utf-8'))
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    check()