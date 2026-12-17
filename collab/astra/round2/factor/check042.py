"""Independent tiny checks of #042 Theorems 2--5. No imports from Neon.
The Hurwitz arithmetic uses exact rational coordinates, not scaled integers.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd,isqrt,lcm,prod


stats=Counter()


def hmul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)


def bar(x):
    return (x[0],-x[1],-x[2],-x[3])


def nn(x):
    return sum(t*t for t in x)


def hurwitz(x):
    return all(F(t).denominator==1 for t in x) or all(F(t).denominator==2 for t in x)


def gcrd(s,x):
    a=(s,0,0,0)
    b=x
    while nn(b):
        z=[F(t,nn(b)) for t in hmul(a,bar(b))]
        def rounded(c): return tuple(round(t-c)+c for t in z)
        q=min((rounded(0),rounded(F(1,2))),key=lambda u:sum((t-r)**2 for t,r in zip(z,u)))
        r=tuple(t-w for t,w in zip(a,hmul(q,b)))
        assert hurwitz(r) and 2*nn(r)<=nn(b)
        a,b=b,r
    assert hurwitz(a)
    return a


def integral(x):
    if F(x[0]).denominator==1: return tuple(map(int,x))
    stats["half_associate"]+=1
    for sig in product((-1,1),repeat=4):
        w=hmul(tuple(F(j,2) for j in sig),x)
        if all(F(t).denominator==1 for t in w): return tuple(map(int,w))
    raise AssertionError(x)


def tiny_norm(t):
    for a in range(isqrt(t)+1):
        for b in range(isqrt(t-a*a)+1):
            for c in range(isqrt(t-a*a-b*b)+1):
                d=isqrt(t-a*a-b*b-c*c)
                if a*a+b*b+c*c+d*d==t: return (a,b,c,d)
    raise AssertionError(t)


def remove_multiplier(x,r,k):
    assert nn(x)==r*k
    if gcd(k,r)==1:
        z=gcrd(r,x)
        assert nn(z)==r
        stats["coprime_gcrd"]+=1
        return integral(z)
    stats["noncoprime"]+=1
    while k>1:
        p=next(p for p in range(2,k+1) if k%p==0)
        z=gcrd(p,x)
        assert nn(z) in (p,p*p)
        if nn(z)==p*p:
            assert hurwitz(tuple(F(t,p) for t in x))
            stats["p_squared"]+=1
            z=tiny_norm(p)
        if p==2: stats["ramified_two"]+=1
        x=tuple(F(t,p) for t in hmul(x,bar(z)))
        assert hurwitz(x)
        k//=p
        assert nn(x)==k*r
    return integral(x)


def greedy(n,h):
    b=[]
    for _ in range(h):
        b.append(isqrt(n))
        n-=b[-1]**2
    return tuple(b),n


def stage():
    for M in (65,901):
        b,r=greedy(M,4)
        assert r==0 and gcd(b[0]*b[0]+b[1]*b[1],M)==M
    # B=2 and max_k2=1. Current recursive branch splits 477 at 3; 159 then fails.
    assert greedy(477,2)==((21,6),0) and gcd(21,477)==3
    assert greedy(159,2)==((12,3),6)
    assert all(i*i+j*j!=6 for i in range(3) for j in range(3))
    assert nn(remove_multiplier((21,6,0,0),477,1))==477
    # Test all successful two-square pairs, including multiples of the odd residue.
    for r in range(1,61,2):
        for k in range(1,19):
            ab,w=greedy(r*k,2)
            assert w**4<=64*r*k
            uv=next(((u,isqrt(w-u*u)) for u in range(isqrt(w)+1)
                     if isqrt(w-u*u)**2==w-u*u),None)
            if uv is None:
                stats["not_two_square"]+=1
                continue
            x=ab+uv
            y=remove_multiplier(x,r,k)
            assert nn(y)==r
    for r,k in ((3,3),(5,5),(15,15),(25,5),(21,63),(27,18)):
        assert nn(remove_multiplier(tiny_norm(r*k),r,k))==r
    for k in range(2,24):
        for r in range(3,18,2):
            q=(k,0,0,0)
            assert nn(remove_multiplier(hmul(q,tiny_norm(r)),r,k*k))==r
    assert 2**126*100000**64<391429**64


def algebra():
    for t in range(-12,13):
        # (T^4+1)(T^2+1)=(T^3+T/2)^2+1+3T^2/4.
        assert 4*(t**4+1)*(t*t+1)==(2*t**3+t)**2+4+3*t*t
    def count(p,a,b):
        assert (4*a**3+27*b*b)%p
        return 1+sum((y*y-x**3-a*x-b)%p==0 for x in range(p) for y in range(p))
    assert count(53,1,19)==55 and count(17,6,8)==13
    d1,d2,d3=2,106,-157
    assert 4*d1+4*d2+d3==275 and gcd(275,55)==55
    assert 4*(1-5)+2*17+1-5*5==-6
    for q in range(5,110):
        for t in range(-isqrt(4*q-1),isqrt(4*q-1)+1):
            N=q+1-t
            if gcd(q,N)>1: continue
            trace=[2,t]
            for i in range(2,67): trace.append(t*trace[-1]-q*trace[-2])
            j=next(i for i in range(1,65) if trace[i]<=0)
            for c in range(-3,7):
                z=c*c*(1-trace[j])+2*c*(1-trace[j+1])+1-trace[j+2]
                assert (z+q**j*(q+c)**2)%N==0
                assert gcd(z,N)==gcd((q+c)**2,N)
                stats["chebyshev"]+=1


@lru_cache(None)
def primes(n):
    return tuple(i for i in range(2,n+1) if n%i==0 and all(i%t for t in range(2,i)))


def phi(n):
    return n*prod(p-1 for p in primes(n))//prod(primes(n))


def selberg():
    for z in (12,28,44):
        for s in range(2,21,2):
            ds=[d for d in range(1,z+1) if gcd(d,s)==1 and all(d%(p*p) for p in primes(d))]
            g={d:F(1,prod(p-2 for p in primes(d))) for d in ds}
            G=sum(g.values())
            lam={d:(-1)**len(primes(d))*phi(d)*g[d]*sum(g[e] for e in ds if d*e<=z and gcd(d,e)==1)/G for d in ds}
            assert lam[1]==1 and max(map(abs,lam.values()))==1
            Q=sum(lam[d]*lam[e]/phi(lcm(d,e)) for d,e in product(ds,repeat=2))
            assert Q==1/G
            stats["selberg_weight"]+=1


if __name__=="__main__":
    assert __debug__
    stage()
    algebra()
    selberg()
    print("PASS",dict(sorted(stats.items())))
