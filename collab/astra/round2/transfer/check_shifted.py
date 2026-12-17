"""Small exact checks for shifted.md.
No external packages. Only toy arithmetic intervals, pairings of quadratic
twists and exponent arithmetic are tested.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product,combinations
from math import gcd,isqrt,prod
from check025 import prime,factors,pcount,field
from check_density import kronecker


def margins(S):
    a_star=F(87,344)
    assert 4*(1-a_star)==F(257,86)
    for a in (F(251,1000),F(252,1000),a_star):
        for eps in (F(1,10000),F(1,100000),F(1,10**6),F(1,10**9)):
            a0=a-eps
            rho=(4*a0-F(1,2))/88-eps/4
            v,j,d=2*rho,4*rho,6*rho+eps/8
            k=2*a0-F(1,2)+eps/16
            N=a0-v-d
            lo=1-2*a0-d
            hi=1-2*a0+k+v+j-d
            assert min(k,v,j,d,N,rho)>0
            assert d-v-j==eps/8
            assert (4*N-hi)/14==4*rho+F(345,224)*eps
            assert (lo-N/2)/14>4*rho
            assert N>4*rho
            assert rho>k>2*a0-F(1,2)+eps/32
            for t in range(17):
                D=F(t,16)*N
                assert D+(4*(N-D)-hi)/14>=4*rho
                assert D+(lo-(N-D)/2)/14>=4*rho
                S['fourth derivative margins']+=1


def crt(a,p,b,r):
    return a if r==1 else (a+p*((b-a)*pow(p,-1,r)%r))%(p*r)


def interval_counts(S):
    windows=([7,11,13],[17,19,23],[29,31,37],[41,43,53])
    assert all(max(factors(t-1))<=19 for W in windows for t in W)
    A=[x*y for x,y in product(*windows[:2])]
    C=[x*y for x,y in product(*windows[2:])]
    for p,e in ((2,31),(2,36),(3,22),(5,15),(7,13),(101,5)):
        q=p**e
        Q=q+1
        H=isqrt(q)
        good=defaultdict(set)
        total=Counter()
        for a,c in product(A,C):
            if a*c%p==0:continue
            lo,hi=(Q-H)//a,(Q+H)//a
            L=[Q-a*b for b in range(lo+1,hi+1) if (2*Q-a*b)%c==0]
            for z in L:
                assert -H<=z<H
                total[z]+=1
                if any((Q-z)%l==0 and a%l for W in windows[:2] for l in W):continue
                if any((Q+z)%l==0 and c%l for W in windows[2:] for l in W):continue
                good[z].add((a,c))
            for m in (1,2,3,5,8,15):
                counts=Counter(z%m for z in L)
                for r in range(m):
                    lam=crt(2*Q,c,Q-r,m)
                    T=m*c
                    b0=lam*pow(a,-1,T)%T
                    real=(F(Q+H,a*T)-F(b0,T),F(Q-H,a*T)-F(b0,T))
                    assert real[0]//1-real[1]//1==counts[r]
                    assert real[0]-real[1]==F(2*H,T*a)
                    S['CRT classes']+=1
        assert all(len(u)==1 for u in good.values())
        S['good injective']+=len(good)
        S['duplicate traces']+=sum(v>1 for v in total.values())
        S['ordinary good']+=sum(t%p!=0 for t in good)
        S['all triples']+=sum(total.values())
    # Weighted harmonic mass: compare ordered enumeration and reciprocal subsets.
    P=[t for t in range(7,200,2) if prime(t) and max(factors(t-1))<=19]
    for t in (1,2,3):
        value=sum(F(1,prod(U)) for U in combinations(P,t))
        upper=sum(F(1,x) for x in P)**t
        rv=sum(F(1,x*x) for x in P)
        assert value*prod(range(1,t+1))<=upper
        if t>=2:assert upper-value*prod(range(1,t+1))<=t*(t-1)//2*rv*sum(F(1,x) for x in P)**(t-2)
        S['harmonic masses']+=1


def diff(S):
    # CRT removal of the long inverse component and derivative in the remaining AP.
    for c,d,m in ((7*11,13,2),(5*7*13,17,3),(11*13,7*19,5)):
        M=c*d*m
        for h in (1,2,37,7*11):
            for j in (1,2,7,13):
                D=j*c
                for x in range(200,400):
                    if gcd(x*(x+D),M)>1:continue
                    lhs=h*(pow(x+D,-1,M)-pow(x,-1,M))%M
                    rhs=h*pow(c,-1,m*d)*(pow(x+D,-1,m*d)-pow(x,-1,m*d))%(m*d)
                    assert lhs==c*rhs
                    for v in (1,c):
                        step=m*d*v
                        exact=24*step**4*(F(1,x**5)-F(1,(x+D)**5))
                        assert F(120*D*step**4,(x+D)**6)<=exact<=F(120*D*step**4,x**6)
                        S['inverse shifts']+=1


def twists(S):
    for p,e in [(2,i) for i in range(1,7)]+[(3,i) for i in range(1,5)]:
        q=p**e
        add,mul=field(p,e)
        if p==2:
            H={add(mul(x,x),x) for x in range(q)}
        else:H={mul(x,x) for x in range(q)}
        z=next(t for t in range(1,q) if t not in H)
        def trace(a,b):
            return q-sum(mul(y,add(y,x if p==2 else 0))==add(mul(mul(x,x),add(x,a)),b)
                         for x,y in product(range(q),repeat=2))
        for B in range(1,q):
            if p==2:t,u=trace(0,B),trace(z,B)
            else:t,u=trace(1,B),trace(z,mul(mul(z,z),mul(z,B)))
            assert t==-u and t%p and t*t<=4*q
            S['char '+str(p)+' twist pairs']+=1
    for p in (5,7,11,13,17,19,23):
        z=next(t for t in range(1,p) if pow(t,(p-1)//2,p)==p-1)
        for a,b in product(range(1,p),repeat=2):
            if (4*a**3+27*b*b)%p==0:continue
            t=p+1-pcount(p,a,b)
            u=p+1-pcount(p,a*z*z%p,b*z**3%p)
            assert t==-u
            S['odd twist pairs']+=1


def periods(S):
    for q in (2,4,8,9,25,49,101):
        P=[p for p in (3,5,7,11,13,17,19) if q%p]
        for p,r in combinations(P,2):
            assert sum(kronecker(t*t-4*q,p) for t in range(p))==-1
            assert sum(kronecker(t*t-4*q,p)*kronecker(t*t-4*q,r) for t in range(p*r))==1
            S['joint short weights']+=1


if __name__=='__main__':
    assert __debug__
    S=Counter()
    margins(S)
    interval_counts(S)
    diff(S)
    twists(S)
    periods(S)
    print(dict(sorted(S.items())))
    print('PASS')

