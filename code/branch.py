"""Evaluate the single pulse by integrating out space BEFORE time."""
from pathlib import Path
import csv
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
def table(path,header,rows):
    with (ROOT/'data'/path).open('w',encoding='utf-8',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(rows)

from scipy.special import roots_legendre, exp1
from scipy.optimize import brentq
from functools import lru_cache
from math import pi
@lru_cache(None)
def grid(end,n):
    a,b=roots_legendre(n)
    edges=np.r_[0.,2.**np.arange(-9,0),np.arange(1,end+1)]
    h=np.diff(edges)[:,None]/2
    o=(edges[:-1,None]+h*(1+a)).ravel()
    w=(h*b).ravel()*(16*o*np.cos(pi*o/2)/(pi*(o*o-1)*(o*o-9)))**2
    return o,w
def channels(u):
    # u=1/z. Choose the boundary value from Im(z)>0.
    H=np.empty_like(u)
    j=np.empty_like(u)
    g=np.empty_like(u)
    near=abs(u)<=50
    v=u[near]
    b=np.maximum(0.,-v.imag)
    a=-v.real+1j*b
    F=a*np.exp(a)*exp1(a)
    h=v*(F-1.)
    H[near]=F
    j[near]=h
    g[near]=v*(h-F)
    # Integrate the large-u series directly for all three kernels.
    if not np.all(near):
        r=1/u[~near]
        f=np.ones_like(r)
        h=f.copy()
        s=h.copy()
        t=f.copy()
        for m in range(1,21):
            t*=m*r
            f+=t; h+=(m+1)*t; s+=(m+1)**2*t
        H[~near]=f; j[~near]=h; g[~near]=s
    return H,j,g
def events(e,d,end=60,n=10,skew=0.):
    d=np.atleast_1d(d)[:,None]
    o,w=grid(end,n)
    if e==0 and np.any(d==0):
        d=np.maximum(d,1.e-16)
    if skew:
        a,b=roots_legendre(n)
        h=np.diff(np.r_[0.,2.**np.arange(-9,0),np.arange(1,end+1)])[:,None]/2
        w2=(h*b).ravel()*(24*o*np.sin(pi*o/2)/(pi*(o*o-4)*(o*o-16)))**2
        c=(2*skew/3)**2
        w=(w+c*w2)/(1+c)
    u=o**2/(e+1j*d*o)
    H,j,g=channels(u)
    return np.array([2*(j.real@w)-1,H.imag@(w*o),g.real@w])
def point(e,d,end=90,n=16,skew=0.):
    return events(e,d,end,n,skew)[:,0]

def special(end,n,skew=0.,ell=0.):
    def f(e,d=0.):
        j,w,g=point(e,d,end,n,skew)
        if ell:
            assert not d and not skew
            om,p=grid(end,n)
            g+=p@(om**4*np.log1p((ell*e/om)**2))/(2*e**2)
        return j,w,g
    def root(i,a,b):
        return brentq(lambda e:f(e)[i],a,b,xtol=1.e-12)
    drop=root(2,1,3)
    back=root(2,10,105)
    if ell:return drop,back
    neutral=root(0,1,5)
    def slope(e):
        dn=brentq(lambda d:f(e,d)[0],0,3.)
        return f(e,dn)[2],dn
    cross=brentq(lambda e:slope(e)[0],.8,drop)
    return cross,slope(cross)[1],drop,neutral,back

def track(e,nn,ng,end,n):
    def solve(i,br):
        return brentq(lambda d:point(e,d,end,n)[i],*br,xtol=2e-12,rtol=3e-13)
    dn=solve(0,nn) if nn else np.nan
    dp=solve(2,ng) if ng else 0.
    j0,w0,g0=point(e,0,end,n)
    j,w,g=point(e,dp,end,n)
    return np.array([e,dn,dp,j,w,j0,w0,g0,g])

def scan():
    # Each stationary point is found from scratch. Zero in dp means a right
    # limit, never a positive optimiser. Do not rely on continuation seeds.
    levels=np.unique(np.r_[np.linspace(0.,3.,121),np.geomspace(.001,1.e6,163),
        np.geomspace(3.,140.,79),np.linspace(68.,72.,21),
        1.5513330913,1.79,1.7905,1.791,2.506,69.49,69.52,70.,80.,100.,200.,500.,1000.,1e4,1e5])
    rows=[]; stats=[]; changes=[]
    for e in levels:
        # The higher frequency cut-off in the stiff range controls g(0+).
        cutoff=120 if e<10 else (280 if e<1000 else 900)
        ds=np.r_[0.,np.geomspace(1.e-6,128*max(1.,e),145)]
        d2=np.r_[0.,np.geomspace(1.e-6,128*max(1.,e),73)]
        def check(ds,end,n):
            j,w,g=events(e,ds,end,n)
            def brackets(y):
                r=np.where(np.signbit(y[1:])!=np.signbit(y[:-1]))[0]
                assert len(r)<=1 and y[-1]<0,(e,ds[r])
                return (ds[r[0]],ds[r[0]+1]) if len(r) else None
            return brackets(j),brackets(g),w.max()
        nn,ng,m=check(ds,64,8)
        n1,g1,m1=check(d2,42,6)
        assert bool(nn)==bool(n1) and bool(ng)==bool(g1),(e,nn,ng,n1,g1)
        # Brackets may move slightly when changing temporal quadrature.
        def wide(b):
            if b is None:return None
            return (b[0]*.5,b[1]*2)
        row=track(e,wide(nn),wide(ng),cutoff,12)
        test=track(e,wide(nn),wide(ng),cutoff//2,10)
        e,dn,dp,j,w,j0,w0,g0,g=row
        if not e:row[6]=0.
        assert w+2.e-10>=w0 and (not dp or abs(g)<1.e-9)
        assert (g0>0)==bool(ng) and (j0>0)==bool(nn)
        if e<1.79 or e>69.52:
            assert dp>0
        rows.append(row)
        changes.append(np.abs(row-test)/np.maximum(1.,np.abs(row)))
        stats.append([e,int(bool(nn)),int(bool(ng)),m,m1,cutoff])
    print('Independent sign scans at',len(rows),'stiffnesses. Column-wise maximum scaled changes')
    diff=np.nanmax(changes,axis=0)
    print(diff)
    assert diff[1]<1e-5 and diff[2]<3e-4 and diff[4]<2e-6
    table('branches.csv','epsilon dn dp_or_zero Jbest wbest J0 w0 g0 g_at_best',rows)
    table('scan_counts.csv','epsilon neutral_crossings stationary_crossings fine_grid_max coarse_grid_max refinement_cutoff',stats)
    return np.asarray(rows)

def stiff():
    # Full two-term high-stiffness expansion, computed without pole extraction.
    from scipy.optimize import minimize_scalar
    o,p=grid(1400,12)
    wt=p*o**3
    def layers(l):
        r=l*o
        C=.5*np.log1p(r*r)-np.euler_gamma-2*np.log(o)
        return np.array([wt@(r/(1+r*r)),wt@((pi-np.arctan(r)+r*C)/(1+r*r))])
    lam=.352017755020289217
    a,b=layers(lam)
    db=(layers(lam+1.e-6)[1]-layers(lam-1.e-6)[1])/2.e-6
    d2a=wt@(2*o**2*(lam*o)*((lam*o)**2-3)/(1+(lam*o)**2)**3)
    print('lambda, A, B, Asecond, Bprime, drift',lam,a,b,d2a,db,-db/d2a)
    assert abs(a-6.449866294)<1.e-6 and abs(db/d2a-.87872)<2.e-5
    out=[]
    for e in (100,200,500,1000,1e4,1e6,1e8,1e10,1e12,1e18,1e30,1e60):
        l=brentq(lambda q:point(e,e*q,1000,12)[2],.0001,.6,xtol=3e-14)
        j,w,g=point(e,e*l,1000,12)
        wb=point(e,0,1000,12)[1]
        pred=minimize_scalar(lambda u:-(layers(u)@[np.log(e),1]),bounds=(0.,.6),method='bounded',options={'xatol':1e-12})
        out.append([e,l,j,w,wb,e*w/np.log(e),pred.x,-pred.fun/e,lam-db/d2a/np.log(e)])
    table('stiff_limit.csv','epsilon dp_over_epsilon Jpeak wpeak w0 scaled_w ratio_two_terms w_two_terms ratio_first_correction',out)
    print('strong spring checks',np.array(out)[[1,3,5,8]])
    assert abs(out[1][3]-.210398774)<1e-7 and abs(out[1][4]-.20135770945)<1.e-8
    assert abs(out[-1][1]-lam)<.007

if __name__=='__main__':
    for N in [120,360,840]:
        print('crossing e,d, drop, loss of neutrality, return',N,special(N,14))
    table('pulse_variants.csv','skew e_cross dn_cross e_drop e_J_zero e_return',[[b,*special(560,14,b)] for b in [0.,.4,.8]])
    table('sound_slopes.csv','ell g_zero_1 g_zero_2',[[ell,*special(480,14,ell=ell)] for ell in [0.01,1/15,.1,.2]])
    for b in [0.,.4,.8]:
        print('skew',b,special(560,14,b))
    for ell in [.01,1/15,.1,.2]:
        print('acoustic endpoint slope zeros',ell,special(480,14,ell=ell))
    stiff()
    scan()
