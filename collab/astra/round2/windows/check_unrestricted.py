"""Independent finite fixtures for unrestricted.md, not an asymptotic inference."""
from fractions import Fraction as F
from itertools import product
from math import prod, gcd, floor, pi, sqrt, lcm, sin, cos
from cmath import exp
from check_hybrid import rank

def near(z):
    a=z%1
    return min(a,1-a)

def arithmetic():
    count=dense=perturbed=0
    for h,H0 in [(512,192),(751,380),(1024,256)]:
        D=5
        for a,den,j,shift in product(range(1,8),range(1,9),[0,1,3,12,17,31,100,300],[0,1,2,3]):
            t=F(a,den)+F(j, h*H0)
            c=F(shift,den)-F(j,2*H0)
            # Shifted integer box, direct integer-scaled distances.
            q=lcm(t.denominator,c.denominator)
            r,w=int(t*q),int(c*q)
            good=[i for i in range(-20,h-20) if near_int(i*r-w,q)*H0<=q]
            count+=1
            if len(good)*D<h:continue
            d=min(v-u for u,v in zip(good,good[1:]))
            assert 1<=d<=2*D and near(d*t)*H0<=2
            # Exact nearest numerator from one gap, verify refinement at length h.
            assert near(d*t)*h*H0<=16*d*D
            dense+=1
            perturbed+=bool(near(d*t))
    assert dense>0 and perturbed>0
    print("near-integer events",count,"dense",dense,"nonzero drift",perturbed)

def near_int(a,q):
    r=a%q
    return min(r,q-r)

def e(x):
    # Reduce rational phase exactly before floating evaluation.
    return exp((2j*pi)*float(x%1))

def one_mode():
    runs=0
    worst=0
    for shift,a,b,d in product([F(0),F(1,2)],[F(1,3),F(5,7)],[F(-3,5),F(2,3)],[0,1]):
        period=2*a.denominator*b.denominator
        h=period*24
        lam=F(-7,period)
        gamma=F(4,5)
        # Each x-averaging interval consists of whole rational periods.
        # The extra chirp and increasing real amplitude test variation control.
        for y0 in [0,1,9]:
            y=y0+shift
            rat=lambda j:e(a*(j+shift)**2/2+b*(j+shift)*y)
            DFT=[sum(rat(i)*e(F(-i*k,period)) for i in range(period))/period
                 for k in range(period)]
            k=min(range(period),key=lambda j:near(lam+F(j,period)))
            assert (lam+F(k,period))%1==0
            for l in [-2,1,3]:
                raw=single=0j
                for j in range(h):
                    x=F(l*h+j)+shift
                    smooth=exp((-0.03+0.07j)*d*float(x/h)**2)
                    common=smooth*e(lam*x+gamma*y*y/2)
                    raw+=common*rat(j%period)
                    single+=common*DFT[k]*e(F(k*j,period))
                err=abs(raw-single)/h
                assert err<=(2e-12 if d==0 else 0.6*period/h)
                worst=max(worst,err)
                runs+=1
    print("one-mode checks",runs,"max scaled residual",round(worst,8))

def kernel(rows):
    """Return a rational null vector for a matrix having more columns than rows."""
    a=[list(map(F,row)) for row in rows]
    n=len(a[0])
    piv=[]
    for j in range(n):
        r=len(piv)
        i=next((i for i in range(r,len(a)) if a[i][j]),None)
        if i is None:continue
        a[r],a[i]=a[i],a[r]
        c=a[r][j]
        a[r]=[v/c for v in a[r]]
        for i in range(len(a)):
            if i==r:continue
            c=a[i][j]
            a[i]=[v-c*w for v,w in zip(a[i],a[r])]
        piv.append(j)
    j=next(j for j in range(n) if j not in piv)
    x=[F(0)]*n
    x[j]=1
    for i,k in enumerate(piv):x[k]=-a[i][j]
    assert all(sum(v*w for v,w in zip(row,x))==0 for row in rows)
    return x

def quadrature():
    # i^(y^2+cy) takes Gaussian integer values. Preserve a whole vector
    # of both real and imaginary parts for multiple second-axis differences.
    cases=0
    for V,K in [(2,2),(3,1),(4,1)]:
        offsets=[i for i in range(41,123) if i%11 and i%17]
        cols=[]
        for s in offsets:
            c=[1]
            for j,l in product(range(K),range(-V+1,V)):
                y=163*l+s
                u=((1,0),(0,1),(-1,0),(0,-1))[(y*y+(j+1)*y)%4]
                d=((y+13)*(j+2))%7-3
                c+= [v*d for v in u]
            cols.append(c)
        weights=[F(1,len(cols)) for c in cols]
        expected=[sum(v*w for v,w in zip(row,weights)) for row in zip(*cols)]
        initial=len(cols)
        while len(cols)>len(expected):
            n=len(expected)+1
            h=kernel(list(zip(*cols[:n])))
            c=min(w/x for w,x in zip(weights,h) if x>0)
            for j,x in enumerate(h): weights[j]-=c*x
            assert min(weights)==0 and sum(weights)==1
            i=weights.index(0)
            del weights[i],cols[i]
            cases+=1
        assert [sum(v*w for v,w in zip(row,weights)) for row in zip(*cols)]==expected
        print("positive quadrature",V,K,initial,len(cols),"coordinates",len(expected)-1)
    assert cases

def asymmetric():
    p=65537
    U,V=18,3
    grid=list(product(range(U),range(V)))
    # First group has arbitrary x frequency per y shift.
    def a(x,y,t):return pow(3,(2+y*t)*x,p)*((y+4)**2+t)
    def b(x,y):return ((x+18)**7+4)*pow(5,13*y,p)
    A=[[(a(i-j,r-s,3)+a(i-j,r-s,5))%p for j,s in grid] for i,r in grid]
    B=[[b(i-j,r-s)%p for j,s in grid] for i,r in grid]
    T=[[int(i>=j and r>=s) for j,s in grid] for i,r in grid]
    rA,rB,rT=(rank(Z,p) for Z in [A,B,T])
    assert rA<=2*V*V and rB<=U and rA+rB<rT==U*V
    print("asymmetric ranks",rA,rB,rT)

if __name__=="__main__":
    assert __debug__
    arithmetic()
    one_mode()
    quadrature()
    asymmetric()
    print("PASS")
