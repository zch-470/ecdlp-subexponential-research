"""Finite checks for the two simultaneous Hasse windows and nearby products.
Uses standard library, plus check025.py and check_density.py in this directory.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd,isqrt,ceil,comb
from check025 import pcount,prime,odd
from check_density import h,units,discr


@lru_cache(None)
def hw(D):
    d,f=discr(D)
    return sum(Fraction(h(d*c*c),units(d*c*c))
               for c in range(1,f+1) if f%c==0)


@lru_cache(None)
def window(N):
    m=N//(N&-N)
    if m==1:return (0,0,1)
    a=isqrt(2*m)
    a-=1-a%2
    for z in (a-2,a-4,a-6):
        if z<1:continue
        u=2*m-z*z
        b0=isqrt(u)//2
        for i in range(1,b0+1):
            b=2*(b0-i)
            l=u-b*b
            if not prime(l):continue
            assert l%4==1
            c,d=next((c,isqrt(l-c*c)) for c in range(1,isqrt(l)+1,2)
                     if isqrt(l-c*c)**2+c*c==l)
            pp=1
            while m%(pp*l)==0:pp*=l
            rest=m//pp
            x,y=(z*c+b*d)*pow(l,-1,rest)%rest,(b*c-z*d)*pow(l,-1,rest)%rest
            if pp>1:
                w=c*pow(d,-1,l)%l
                s=l
                while s<pp:
                    s=min(pp,s*s)
                    w=(w-pow(w,-1,s))*pow(2,-1,s)%s
                x+=rest*((w-x)*pow(rest,-1,pp)%pp)
                y+=rest*(-y*pow(rest,-1,pp)%pp)
            assert (x*x+y*y+1)%m==0
            return x,y,pp
    return None


def moments():
    for p in (2,3,5,7):
        total=singular=smooth=sm=0
        for a1,a2,a3,a4,a6 in product(range(p),repeat=5):
            b2=a1*a1+4*a2
            b4=2*a4+a1*a3
            b6=a3*a3+4*a6
            b8=a1*a1*a6+4*a2*a6-a1*a3*a4+a2*a3*a3-a4*a4
            disc=(-b2*b2*b8-8*b4**3-27*b6*b6+9*b2*b4*b6)%p
            t=p-sum((y*y+a1*x*y+a3*y-x**3-a2*x*x-a4*x-a6)%p==0
                    for x,y in product(range(p),repeat=2))
            total+=t*t
            if disc:
                smooth+=1
                sm+=t*t
            else:
                assert abs(t)<=1
                singular+=1
        assert total==p**5*(p-1) and singular==p**4
        print("long models",p,"smooth",smooth,"all t^2",total,"smooth t^2",sm)


def dual():
    stats=Counter()
    for p in (2,3,5,7,11,13,17,19,23,31,43):
        for e in range(1,13):
            r=p**e
            if r>4096:break
            q=r*r
            for t in range(-isqrt(4*r),isqrt(4*r)+1):
                N1,N2=r+1-t,r+1+t
                tau=t*t-2*r
                assert N1*N2==q+1-tau
                D=t*t-4*r
                assert t*t*D==tau*tau-4*q
                if t%p and r<=625:
                    assert hw(t*t*D)>=abs(t)*hw(D)
                    stats["class ratio"]+=1
                z=window(N1),window(N2)
                stats["traces"]+=1
                if all(z):
                    stats["dual witnesses"]+=1
                    stats["nonunit prime"]+=int(z[0][2]>1 or z[1][2]>1)
                elif any(z):stats["one-sided"]+=1
                if gcd(odd(N1,p),odd(N2,p))>1:stats["odd overlap"]+=1
    assert stats["one-sided"] and stats["odd overlap"] and stats["nonunit prime"]
    print("integer windows",dict(sorted(stats.items())))


def factors_near(q,C):
    r=isqrt(q)
    W=isqrt(C*C*r)
    if W>r//2:return Counter()
    counts=Counter()
    sums={}
    for N in range(q+1-isqrt(4*q),q+2+isqrt(4*q)):
        choices=[(a,N//a) for a in range(r-W,r+W+1)
                 if N%a==0 and abs(N//a-r)<=W and a<=N//a]
        if not choices:continue
        counts["orders"]+=1
        for a,b in choices:
            s=a+b
            assert abs(s-2*r)<=C*C+6
            assert s*s-4*N==(a-b)**2
            assert len({z for z in range(q+1-isqrt(4*q),q+2+isqrt(4*q)) if z%a==0})<=10
            sums.setdefault(N,[]).append((s,a-b))
        for (s,d),(t,e) in product(sums[N],repeat=2):
            if s==t:continue
            assert (d-e)*(d+e)==s*s-t*t
            counts["ordered collisions"]+=1
    return counts


def nearby():
    out=Counter()
    for q in (2**11,3**7,5**5,7**4,11**3,13**3,17**3,23**2):
        for c in (1,2,3):
            out+=factors_near(q,c)
    assert out["ordered collisions"]
    # Exact determinant and Cauchy/LLL inequalities. No lattice solver is used.
    for r in (257,1021,4099,16381):
        k=3+(r-1).bit_length()
        d=2*k
        X=isqrt(r)//16
        for N in ((r-1)**2,r*r+1,(r+1)**2,4*r*r):
            Delta=N**(k*(k+1)//2)*X**(d*(d-1)//2)
            assert d**d*2**(d*(d-1)//2)*Delta**2*2**(2*k*d)<r**(2*k*d)
            out["LLL envelope"]+=1
        for x in range(-X,X+1):
            A=r+x
            N=A*(r-x)
            for j in range(d):
                row=[N**max(k-j,0)*comb(j,i)*r**(j-i) for i in range(j+1)]
                assert sum(v*x**i for i,v in enumerate(row))%(A**k)==0
                out["divisibility"]+=1
    print("nearby products",dict(sorted(out.items())))


def group_test():
    # Brute-force abstract test of the noncoprime sequential rule.
    count=reject=0
    for a,b in ((3,3),(3,9),(5,5),(3,5),(7,3)):
        for s,t in ((a,b),(a*b,1)):
            def mul(k,P):return k*P[0]%s,k*P[1]%t
            def log(P,Q,M):
                r=next(k for k in range(1,M+1) if mul(k,P)==(0,0))
                return r,next((k for k in range(r) if mul(k,P)==Q),None)
            pts=list(product(range(s),range(t)))
            for P,Q in product(pts,repeat=2):
                r,x=log(mul(b,P),mul(b,Q),a)
                T=mul(r,P)
                Q0=mul(x or 0,P)
                Y=((Q[0]-Q0[0])%s,(Q[1]-Q0[1])%t)
                h,y=log(T,Y,b)
                ans=(r*h,None if x is None or y is None else x+r*y)
                assert ans==log(P,Q,a*b)
                count+=1
                reject+=ans[1] is None
    print("overlapping annihilators",count,"nonmembers",reject)


if __name__=="__main__":
    moments()
    dual()
    nearby()
    group_test()

