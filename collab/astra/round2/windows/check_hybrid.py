"""Small exact arithmetic and high precision checks for hybrid.md. Python 3.10+."""
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
import math

def sign_grids():
    total=0
    for half in (False, True):
        for h in range(4,37):
            for t in range(h+1):
                off=t+F(int(half),2)
                if not h<=4*off<=3*h:
                    continue
                for i,j in product(range(7), repeat=2):
                    x=(i-j)*h+off
                    assert 0<abs(x)<7*h and (x>0)==(i>=j)
                    total+=1
    print("step/truncation checks",total)

def chirps():
    count=0
    for half in (0,1):
        for a,b,c in [(F(1,3),F(-5,7),F(0)),(F(-3,2),F(1,5),F(2,7)),(F(1,8),F(3,4),F(-1,3))]:
            h=2*a.denominator*b.denominator
            for m,n in product(range(-16,17),repeat=2):
                x,y=F(2*m+half,2),F(2*n+half,2)
                q=lambda x,y:a*x*x+2*b*x*y+c*y*y
                assert (q(x+h,y)-q(x,y))%2==0
                count+=1
    print("period checks",count)

def rank(A,p):
    L=[r[:] for r in A]
    i=0
    for j in range(len(L[0])):
        piv=next((k for k in range(i,len(L)) if L[k][j]%p),None)
        if piv is None:continue
        L[i],L[piv]=L[piv],L[i]
        L[i]=[x*pow(L[i][j],-1,p)%p for x in L[i]]
        for k in range(i+1,len(L)):
            if L[k][j]:
                L[k]=[(x-L[k][j]*y)%p for x,y in zip(L[k],L[i])]
        i+=1
        if i==len(L):break
    return i

def rank_checks():
    # Exact algebra over a prime field. For fixed y use arbitrary periodic-polynomial
    # dependence in x, multiplied by a fixed geometric progression.
    p=65537
    for U,period,degree in [(10,2,1),(12,3,1),(13,4,0)]:
        rows=list(product(range(U),repeat=2))
        def g(x,y):
            b=(x%period+2)*(y+3)+17
            return sum(pow(b,k+2,p)*pow(x,k,p) for k in range(degree+1))*pow(3,x,p)%p
        M=[[g(i-j,a-b) for j,b in rows] for i,a in rows]
        r=rank(M,p)
        assert r<=U*period*(degree+1)
        target=[[int(i>=j and a>=b) for j,b in rows] for i,a in rows]
        assert rank(target,p)==U**2
        print("matrix",U,period,degree,r,"bound",U*period*(degree+1))

def sharp_shear():
    # Rank-one semidefinite ellipses. Sections have width 2/sqrt(Aii).
    trials=cases=0
    for step in (7,18,31):
        for s in (0,1):
            ts=[F(2*t+s,2) for t in range(step) if step<=4*t+2*s<=3*step]
            for alpha,beta in [(3,4),(20,-19),(2,0)]:
                hit=0
                for x,y in product(ts,repeat=2):
                    if abs(alpha*x+beta*y-F(step,3))<=1:hit+=1
                assert hit<=len(ts)*(1+2//alpha)
                trials+=len(ts)**2
                cases+=1
    print("thin ellipses",cases,"shift pairs",trials)

def taylor():
    count=0
    for mode in (-1,0,1):
        for a,b in product(range(-9,10),repeat=2):
            x,y=a/10,b/10
            # correlation +/-1 and 0. Very different marginal scales.
            A,B=1e-6,9.0
            shift=mode*A*x*B*y
            val=-math.pi*((A*x)**2+2*shift)+1j*math.pi*(A*B*x*y)
            poly=sum(val**j/math.factorial(j) for j in range(7))
            from cmath import exp
            assert abs(poly-exp(val)) < 1e-14
            count+=1
    print("Taylor small-beta residuals",count)

if __name__=="__main__":
    assert __debug__
    sign_grids()
    chirps()
    sharp_shear()
    taylor()
    rank_checks()
    print("PASS")
