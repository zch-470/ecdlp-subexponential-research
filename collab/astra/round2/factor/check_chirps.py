"""Reduced-scale boundary tests for smooth_chirps.md. Python 3.10+, no dependencies.
The Fourier and quadrature checks are numerical; the scale and rank checks are exact.
"""
from cmath import exp
from fractions import Fraction as F
from math import pi,ceil,floor
from random import Random


def e(x):
    return exp((2j*pi)*float(x%1))


def periodic():
    a,b,c=F(1,2),F(-1,3),F(3,2)
    d=2*a.denominator*b.denominator*c.denominator
    def f(x,y):
        return a*x*x/2+b*x*y+c*y*y/2
    err=0
    for t in [F(0),F(1,2)]:
        v=[j+t for j in range(d)]
        for x in v:
            for y in v:
                assert (f(x+d,y)-f(x,y)).denominator==1
                assert (f(x,y+d)-f(x,y)).denominator==1
        W=[[e(x*j/d) for j in range(d)] for x in v]
        A=[[e(f(x,y)) for y in v] for x in v]
        tmp=[[sum(A[x][y]*W[x][j].conjugate() for x in range(d))/d
              for y in range(d)] for j in range(d)]
        B=[[sum(tmp[j][y]*W[y][k].conjugate() for y in range(d))/d
            for k in range(d)] for j in range(d)]
        for r in range(-12,13):
            x,y=(31*r+1+t),(-13*r+7+t)
            sx=[e(j*x/d) for j in range(d)]
            sy=[e(j*y/d) for j in range(d)]
            z=sum(B[j][k]*sx[j]*sy[k] for j in range(d) for k in range(d))
            err=max(err,abs(z-e(f(x,y))))
    assert err<1e-11
    print("Half-lattice rational phase: period",d,"max error",f"{err:.3g}")


def scale():
    for n in (2,3,7,23):
        U,V=n**12,n**4
        r_x,r_y=F(1,n**50),F(1,n**300)
        assert n**100*U*V==n**116 and n**100*U*r_y==F(1,n**188)
        assert n**100*U**2==n**124 and n**350*V**2==n**358
        for D,u in ((n**100,r_x),(n**350,r_y)):
            residual=F(D,n**30)-D*(2*r_x+2*r_y)
            assert u*residual>=n**15
    # Exact one-variable sections of the stationary strip, all directions.
    N=317
    eta=F(1,100)
    trials=0
    for A,B in [(0,1),(1,0),(-1,1),(-7,2),(1,27)]:
        D=max(abs(A),abs(B))
        a,b=(A,B) if abs(A)==D else (B,A)
        for y in (F(1,3),F(1,2),F(2,3)):
            for phase in (0, F(-1,2),F(11,8),-(a+b)*F(1,2)):
                bad=sum(abs(a*F(N+j,3*N)+b*y+phase)<eta*D for j in range(N))
                assert bad<=6*eta*N+1
                trials+=1
    print("Scale bounds and stationary-strip sections",trials)


def poisson():
    # Truncated Poisson sum; midpoint quadrature is used only as a diagnostic.
    wx=19.5
    c=31.31
    rho,lam=.0032,.263
    def weight(x):
        return max(0.,1-((x-c)/wx)**2)**14*exp(-pi*.0009*(x-c-3)**2)
    K=8192
    pairs=[]
    for i in range(K):
        x=c+wx*(2*(i+.5)/K-1)
        pairs.append((x,weight(x)*e(.5*rho*x*x+lam*x)))
    modes={m:2*wx/K*sum(z*e(-m*x) for x,z in pairs) for m in range(-8,9)}
    for t in (0.,.5):
        lhs=sum(weight(j+t)*e(.5*rho*(j+t)**2+lam*(j+t))
                for j in range(ceil(c-wx-t),floor(c+wx-t)+1))
        rhs=sum(e(t*m)*v for m,v in modes.items())
        assert abs(lhs-rhs)<1e-10
        print("Poisson shift",t,"absolute error",f"{abs(lhs-rhs):.3g}")


def one_mode():
    d,w,deg=18,900,16
    peak=0
    for t in (0.,.5):
        for lam in (-4/d+.0001,2.5/d):
            mags=[]
            for j in range(d):
                nu=(lam+j/d+.5)%1-.5
                pts=[i+t for i in range(-w,w)]
                weights=[max(0,1-(x/w)**2)**deg for x in pts]
                z=sum(v*e(nu*x+.19*(x/w)**2) for v,x in zip(weights,pts))/sum(weights)
                mags.append((abs(nu),abs(z)))
            mags.sort()
            peak=max(peak,max(v for d0,v in mags[1:]))
    assert peak<1e-11
    print("Largest non-nearest mean",f"{peak:.3g}")


def rank(M,p):
    h=0
    for j in range(len(M[0])):
        i=next((i for i in range(h,len(M)) if M[i][j]%p),None)
        if i is None: continue
        M[i],M[h]=M[h],M[i]
        inv=pow(M[h][j],-1,p)
        for t in range(h+1,len(M)):
            u=M[t][j]*inv%p
            if u: M[t]=[(x-u*y)%p for x,y in zip(M[t],M[h])]
        h+=1
    return h


def check_ranks():
    p,U,V,k=65537,20,6,2
    rng=Random(79)
    B={(x,y):[rng.randrange(p) for _ in range(k+1)]
       for x in range(2) for y in range(-(U-1),U)}
    def value(typ,l,r):
        if typ: t,a,F0=r,l,367
        else: t,a,F0=l,r,53+197*r
        return pow(3,F0*t,p)*sum(c*t**i for i,c in enumerate(B[typ,a]))%p
    for typ in (0,1):
        M=[[value(typ,i-j,a-b) for j in range(U) for b in range(V)]
           for i in range(U) for a in range(V)]
        d=rank(M,p)
        bound=(U if typ else V**2)*(k+1)
        assert d<=bound<U*V
        print("Y" if typ else "X","block rank",d,"bound",bound)
    T=[[int(i>=j and a>=b) for j in range(U) for b in range(V)]
       for i in range(U) for a in range(V)]
    assert rank(T,p)==U*V


if __name__=="__main__":
    assert __debug__
    periodic()
    scale()
    poisson()
    one_mode()
    check_ranks()
    print("PASS")
