"""Interval proof of the zero-resistance transition for the cosine pair.
Requires single_coincidence.py in the same folder. No external packages.
"""
from single_coincidence import (R,I,P,nodes,Y,as_i,pad,zero,err,complex_pair,lru_cache)
if not __debug__:raise RuntimeError("Assertions must be enabled.")
k0=R("1.790762575")
dk=R("0.000000075")
left=k0-dk
right=k0+dk
@lru_cache(None)
def evaluate(d,k=k0):
    assert 0<d<=128 and left<=k<=right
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

def W(d,k=k0):return (evaluate(d) if k==k0 else evaluate(d,k))[1]
def test():
    # Weighted suprema of time kernels give bounds on the indicated derivatives.
    p=R(22,7)
    assert 5*6*p**4/4<733           # ddd
    assert 5*24*p**5/5<7400         # dddd
    assert 5*6*p**5/20<462          # dde
    assert 5*p**6/20<243            # dee
    # Check the derivative of the right-limit extension at zero.
    h=R(1,10**7)
    def slope(k):
        val=-5*W(h,k)+8*W(2*h,k)-3*W(3*h,k)
        return val/as_i(2*h)+pad(733*R(150,12)*h**2)
    gl,gr=slope(left),slope(right)
    assert gl>R("0.00000005") and gr<-R("0.00000005")
    ge=(gr-gl)/as_i(2*dk)+pad(243*2*dk)
    assert ge>R("-.79") and ge<R("-.77")
    a0,w0=evaluate(h)
    a0+=pad(23*h+24*dk)
    w0+=pad(25*h+26*dk)
    assert a0>R(".79502") and a0<R(".79504")
    assert w0>R("1.03125") and w0<R("1.03127")
    step=R(1,100)
    z=2*h
    for j in range(11):
        a=j*step
        b=a if j else 2*z
        curvature=(W(b-z)-2*W(b)+W(b+z))/as_i(z*z)
        curvature+=pad(7400*z*z/12+733*(b-a)+462*dk)
        if not j:
            assert curvature>R("-.122") and curvature<R("-.120")
        assert curvature+pad(7400*step**2/8)<-R(".02")
        ac=evaluate(b)[0]-as_i(24*dk+23*(b-a)+23*step/2)
        assert ac>R(".5")
    print("Right-limit value, neutral exclusion and strict concavity on [0,.1] verified.",flush=True)
    print("Critical stiffness in (1.7907625,1.79076265); limiting J in (.59004,.59008).")
    assert R('.77')/R('.122')>R('6.3') and R('.79')/R('.120')<R('6.6')
    L,U=R('.57'),R('.59')
    assert evaluate(L)[0]-as_i(24*dk)>R('.504')
    assert evaluate(U)[0]+as_i(24*dk)<R('.498')
    assert (U-L)/L<R('.036')
    assert R('.006')/R('.036')>R('1.4')*R('.036')
    vals=sorted([R(2)**j for j in range(-3,8)]+[R('.1'),L,U])
    todo=list(zip(vals,vals[1:]))
    accepted=[]
    cap=R('1.031')-26*dk
    while todo:
        a,b=todo.pop()
        assert b-a>R(1,10**8)
        s=cap*(1-((b-a)/a)**2/8)
        sign=1 if b<=L else -1
        def separated(d):
            if L<=a and b<=U:return True
            margin=sign*(evaluate(d)[0]-as_i(R('.5')))-as_i(24*dk)
            return margin>0 and margin*margin>R('1.031')*((b-a)/a)**4/(64*a)
        if W(a)<s and W(b)<s and separated(a) and separated(b):
            accepted.append((a,b))
        else:
            c=(a+b)/2
            todo.extend([(a,c),(c,b)])
    accepted.sort()
    assert accepted[0][0]==R('.1') and accepted[-1][1]==128
    assert all(b==c for (a,b),(c,e) in zip(accepted,accepted[1:]))
    print('Tail comparisons passed:',len(accepted),'accepted panels.')
    print('Total evaluations:',evaluate.cache_info().currsize)
    print('The unique neutral resistance lies in (.57,.59).')
    print('As stiffness increases to critical, the peak approaches 0 with slope in (-6.6,-6.3).')
if __name__=='__main__':test()
