"""Exclude every competing maximum between the two certified transitions.

The cosine pair, a=1 and mu=0. Put t=70/epsilon and p=td. The integral
F(t,p)=w(d,epsilon)/t reuses its exponential weights across p and its
modal values across t. Run with Python -B and assertions enabled.
"""
from math import factorial
from return_proof import (R,I,P,as_i,pad,zero,one,rule,modal,decay,Y,
                          matrix,diff,n,err)
if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

pi_hi=R(22,7)
tmin=70/R('69.505008632805')
tmax=70/R('1.79076250')
assert 1<tmin<tmax<40
# Grid and analytic discs as in return_proof, reducing first panel
# for 0 <= p <= 8192, with e^(-t x), 1<t<40.
assert R(40,8192)+pi_hi*(1+R(1,5)) < 8
assert R(140,8192) < R(1,5)**2
assert 5*pi_hi*R(11,4)**8<100000
assert R(6400000,(2*n+1)*__import__('math').comb(2*n,n)**2)+16*R(128,129)**(64*128)<err

def grid():
    pts=rule()
    a,b=R(0),R(1,8192)
    while a<64:
        h=as_i((b-a)/2)
        for s,v in pts:
            x=as_i(a)+h*(s+1)
            yield x,h*v
        a,b=b,min(R(64),4*b/3)
nodes=list(grid())

def kernels(p):
    p=as_i(p)
    for x,_ in nodes:
        r=p*x/2
        disc=r*r-70*x
        if disc>0:
            a=r+disc.sqrt()
            b=70*x/a
            v=(a*a*Y(a)-b*b*Y(b))/(a-b)
        else:
            assert disc<0
            v=modal(r,(-disc).sqrt())
        assert v.h>=0
        yield I(max(0,v.l),v.h)

def weights(left,right,m):
    step=as_i((right-left)/m)
    row=[v*decay(as_i(left)*x) for x,v in nodes]
    factors=[decay(step*x) for x,_ in nodes]
    for j in range(m+1):
        yield row
        if j<m:
            row=[v*f for v,f in zip(row,factors)]

def compress(seq):
    # Outwards from 192 bits to 104 bits. All entries non-negative.
    assert P==1<<192
    ls,hs=[],[]
    for v in seq:
        assert v.l>=0
        ls.append(v.l>>88)
        hs.append(-((-v.h)>>88))
    return ls,hs

def integrate(values,cols):
    l,h=compress(values)
    row=[]
    allowance=pad(err)
    for vl,vh in cols:
        lo=sum(map(int.__mul__,l,vl))
        hi=sum(map(int.__mul__,h,vh))
        val=I(lo>>16,-((-hi)>>16))
        assert (val.h-val.l)*10**25<P
        row.append(val+allowance)
    return row

def eta(m):
    return R(factorial(m),4*m**(m+1))

def remainders(t0,t1,p0,p1,k,m,j):
    # Max of partial_p^u partial_t^v, on this rectangle.
    def bound(u,v):
        a=5*pi_hi**(u+1)*factorial(u+v)/((u+1)*t0**(u+v+1))
        if p0>0:
            a=min(a,16*factorial(u)*factorial(v)/(p0**u*t0**(v+1)))
        return a
    K,M=k+1,m+1
    et=(t1-t0)**K*eta(k)/factorial(K)
    ep=(p1-p0)**(M-j)/factorial(M-j)
    if j==0:
        ep*=eta(m)
    return (ep*bound(M,0)+et*bound(j,K)+et*ep*bound(M,K)
            +(16*et*factorial(K)/t0**(K+1) if j==0 else 0))

def trans(grid,m):
    return [[sum((v*c for v,c in zip(row,coeff)),zero)
             for coeff in matrix(m)] for row in grid]

def test():
    tt=[tmin,R('1.10'),R('1.5')]
    while tt[-1]<35:
        tt.append(min(tt[-1]*3/2,R(35)))
    tt+=[R(38),tmax]
    pp=[R(0)]+[R(2)**j for j in range(-4,14)]
    k,m=14,16
    assert all(b<=a*3/2 for a,b in zip(tt,tt[1:]))
    assert pp[-1]>=128*tmax
    cols=[]
    for a,b in zip(tt,tt[1:]):
        wl=[compress(w) for w in weights(a,b,k)]
        cols.extend(wl[:-1])
    cols.append(wl[-1])
    base=integrate(kernels(0),cols)
    for idx,a in enumerate(tt[:-1]):
        assert base[(idx+1)*k]*as_i(a)>R(1,3)
    last=base
    for i,(p0,p1) in enumerate(zip(pp,pp[1:])):
        rows=[last]
        for j in range(1,m+1):
            rows.append(integrate(kernels(p0+(p1-p0)*j/m),cols))
        last=rows[-1]
        if i:
            rows=[[v-b for v,b in zip(row,base)] for row in rows]
        rows=trans(zip(*rows),m)
        first=[]
        for idx,(a,b) in enumerate(zip(tt,tt[1:])):
            co=trans(zip(*rows[idx*k:idx*k+k+1]),k)
            candidates=[0] if i else [1,2]
            for order in candidates:
                if order:
                    co=[diff(c,p1-p0) for c in zip(*co)]
                    co=list(zip(*co))
                margin=remainders(a,b,p0,p1,k,m,order)
                if all(v < -margin for row in co for v in row):
                    if not i:
                        first.append(order)
                    break
            else:
                raise AssertionError((i,idx,float(a),float(b),float(margin),
                                      max(v.h for row in co for v in row)/P))
        if not i:
            print('First-strip derivative orders:',first,flush=True)
        print('Certified p panel',p0,p1,flush=True)
    print('No interior winner between transitions.')
    print('Rectangles:',(len(tt)-1)*(len(pp)-1),'spatial nodes:',len(nodes))
if __name__=='__main__':
    test()
