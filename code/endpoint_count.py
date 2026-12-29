"""Global counts of the endpoint work slope and impulse for the cosine pair.
Integer tests for the sign changes of the two modal traces in appendix B.
"""
from math import comb
from single_coincidence import R,pi,phase,as_i,pad,n as ng
from return_proof import nodes
if not __debug__:
    raise RuntimeError('Assertions must be enabled.')

def product(*terms):
    vals=[1]
    for term in terms:
        tmp=[0]*(len(vals)+len(term)-1)
        for i,a in enumerate(vals):
            for j,b in enumerate(term):
                tmp[i+j]+=a*b
        vals=tmp
    return vals

def positive_tail():
    # 9 (P0^2 - (32 y^2)^2) D^2 - 32^2 y^3 (3 y^2 + 10 y - 45)^2.
    D=[9,-10,1]
    C=[-45,10,3]
    a=product([9],[81,-90,9],[81,-90,73],D,D)
    b=product([0,0,0,1024],C,C)
    assert len(a)==9 and len(b)==8
    poly=[x-z for x,z in zip(a,b+[0])]
    shifted=[sum(comb(j,i)*36**(j-i)*poly[j] for j in range(i,9))
             for i in range(9)]
    assert all(x>0 for x in shifted)

def trace(t):
    assert t not in (1,3)
    c,s=phase(pi*as_i(t))
    y=t*t
    D=(y-1)*(y-9)
    P0=41*y*y-90*y+81
    C=3*y*y+10*y-45
    return (as_i(P0)-c*as_i(32*y*y)+s*as_i(32*t**3*C/D)/pi)/as_i(D*D)

def twiceF(t):
    y=t*t
    D=(y-1)*(y-9)
    return as_i(2*(9-5*y)/D)-phase(pi*as_i(t))[1]*as_i(128*t**3/(D*D))/pi

def impulse(e):
    assert 2<e<3
    p=R(22,7)
    # 10^7 bounds the integrand on the same complex discs as in return_proof.
    assert 2*R(4,3)*64*R(9,4)*p*R(11,4)**8<10**7
    assert R(64*10**7,(2*ng+1)*comb(2*ng,ng)**2)+16*65*R(128,129)**(64*128)<R(1,10**23)
    J=-as_i(1)
    for x,wt in nodes:
        y=as_i(e)*x
        D=(y-1)*(y-9)
        v=y.sqrt()
        sine=phase(pi*v)[1]
        twice=(2*(9-5*y)*D-128*y*v*sine/pi)/(D*D)
        J+=wt*x*twice
    return J+pad(R(1,10**23))

def test():
    positive_tail()
    p=R(22,7)
    assert R(9,4)*(2*p**3/3+3*p**4/4)<220
    n=1025
    h=R(6,n)
    changes=[]
    last=None
    for j in range(n+1):
        f=trace(h*j)
        gap=220*h**2/8
        assert f>gap or f< -gap
        if last is not None and (f>0)!=(last>0):
            assert f-last>220*h**2 or last-f>220*h**2
            changes.append(j-1)
        last=f
    assert changes==[307,673]
    assert R(9,2)*p**3/3<47
    assert (1-R(1,36))*(1-R(9,36))>R(1,2)
    assert R(256,3*6**5)<R(1,2)
    last=None
    fchanges=[]
    for j in range(n+1):
        g=twiceF(h*j)-1
        gap=47*h**2/8
        assert g>gap or g< -gap
        if last is not None and (g>0)!=(last>0):
            assert last-g>47*h**2
            fchanges.append(j-1)
        last=g
    assert fchanges==[370]
    assert impulse(R("2.510815552703"))>0 and impulse(R("2.510815552704"))<0
    print("2F-1 changes sign only in panel 370. Endpoint neutrality in (2.510815552703,2.510815552704).")
    print("L has two sign changes, in panels 307 and 673 of 1025 (zero-based).")
    print("Positive tail proved for t >= 6. See appendix B for the Laplace argument.")

if __name__=='__main__':
    test()

