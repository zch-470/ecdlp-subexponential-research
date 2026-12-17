"""Exact finite identities from short_window.md, Python 3.10+ standard library.
Test-only trial division, direct small prime norms, and toy Fourier blocks.
No external state and no use of analytic asymptotics in the assertions.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,product
from math import gcd,isqrt,lcm,prod

counts=Counter()


@lru_cache(None)
def divisors(n):
    return tuple(d for d in range(1,n+1) if n%d==0)


@lru_cache(None)
def phi(n):
    return sum(gcd(i,n)==1 for i in range(1,n+1))


@lru_cache(None)
def mu(n):
    return 1 if n==1 else -sum(mu(d) for d in divisors(n) if d!=n)


def prime(n):
    return n>=2 and all(n%k for k in range(2,isqrt(n)+1))


def ram(d,x):
    return sum(s*mu(d//s) for s in divisors(d) if x%s==0)


def leg(x,p):
    a=pow(x,(p-1)//2,p)
    return a if a!=p-1 else -1


def jac(x,d):
    assert d%2 and mu(d)
    return prod(leg(x,p) for p in divisors(d) if prime(p))


def projection_identity():
    # Sum primitive characters before testing (6). Exact real sums, no complex rounding.
    for d in range(1,43):
        for p in [47,53,71]:
            for n in range(d):
                val=F()
                for r in divisors(d):
                    t=d//r
                    if gcd(r,t)!=1 or gcd(n,r)!=1: continue
                    prim=sum(mu(r//s)*phi(s) for s in divisors(r) if (n-p)%s==0)
                    val+=F(r*prim,phi(r))*F(mu(t)*ram(t,n),phi(t))
                assert val==ram(d,n-p),(d,p,n,val)
                counts["primitive_projection"]+=1
    for p in range(3,43,2):
        if not prime(p): continue
        for u in range(p):
            s=sum(leg(u-4*j*j,p) for j in range(p))
            assert s==leg(-1,p)*(-1 if u else p-1)
            counts["real_character"]+=1
    for t in range(1,101):
        if not mu(t): continue
        for u in range(1,33):
            b=1-u%2
            z=[ram(t,u-(2*j+b)**2) for j in range(t)]
            J=jac(u,t) if t%2 else -jac(u,t//2)
            assert sum(z)==t*J
            assert sum(map(abs,z))<=t*3**sum(prime(p) for p in divisors(t))
            counts["ramanujan_average"]+=1
    for d,e in combinations([t for t in range(1,26,2) if mu(t)],2):
        assert sum(jac(u,d)*jac(u,e) for u in range(1,2*lcm(d,e),2))==0
        counts["tail_orthogonality"]+=1


def geometry(b):
    H=5
    def f(i,y,v): return v+8*i*y+4*b*i-4*i*i
    for i,j in combinations(range(H,2*H),2):
        q=8*(j-i)
        shift=-4*(j*j-i*i)+4*b*(j-i)
        images={(f(i,y,v),f(j,y,v)) for y in range(13,31) for v in range(43)}
        assert len(images)==18*43
        for s,t in images:
            assert (t-s-shift)%q==0
            y=(t-s-shift)//q
            v=s-8*i*y-4*b*i+4*i*i
            assert 13<=y<31 and 0<=v<43
            counts["lattice_pair"]+=1
        # A rational test signal supported on primes, followed by exact scaled projection.
        W=49
        def block(a):
            b=range(a,a+W)
            theta=[(p%19)+1 if prime(p) else 0 for p in b]
            return {n:W*theta[n-a]-sum(z*ram(d,n-p) for p,z in zip(b,theta)
                                        for d in range(1,5)) for n in b}
        A=block(486+i)
        B=block(689+j)
        lhs=sum(a*b for s,a in A.items() for t,b in B.items() if (t-s-shift)%q==0)
        rhs=sum(ram(d,t-s-shift)*a*b for s,a in A.items() for t,b in B.items()
                for d in divisors(q))
        assert q*lhs==rhs
        counts["fourier_block"]+=1


def gram_bound():
    # Exact Gram verification by a Ramanujan reproducing kernel.
    D,W=7,77
    U=range(W)
    K=[[sum(ram(d,i-j) for d in range(1,D+1)) for i in U] for j in U]
    h=[(i*i+5*i+3)%17 for i in U]
    z=[sum(x*y for x,y in zip(row,h)) for row in K]
    r=[x*W-y for x,y in zip(h,z)]
    E=sum(r[i]*K[i][j]*r[j] for i in U for j in U)
    assert E>0  # Low Fourier modes are NOT assumed to vanish exactly on an incomplete period.
    W2=lcm(*range(1,D+1))
    assert all(sum(ram(d,j) for j in range(W2))==W2*(d==1) for d in range(1,D+1))
    counts["incomplete_gram"]+=1


def characteristic_cover():
    for r in (1,3,5,15,21,35,105,385,1155):
        for z in range(8,40,2):
            for M in range(1,42,4):
                u=[M-x*x for x in (z,z-2,z-4)]
                v=[r//gcd(r,a) for a in u]
                assert prod(v)%r==0 and max(v)**3>=r
                counts["exceptional_cover"]+=1


def norm(v):
    return sum(a*a for a in v)


def split_primitive(x,m):
    assert len(x)==8 and norm(x)%m==0 and gcd(*x)==1 and m%2==1
    b=m
    mod=1
    y=[0]*4
    for idx in combinations(range(8),4):
        if b==1: break
        A=[x[j] for j in idx]
        B=[x[j] for j in range(8) if j not in idx]
        s=norm(A)
        g=gcd(b,pow(s,m.bit_length(),b))
        h=b//g
        if h==1: continue
        a,c,d,e=A
        u,v,w,z=B
        T=(u*a+v*c+w*d+z*e,-u*c+v*a-w*e+z*d,
           -u*d+w*a-z*c+v*e,-u*e+z*a-v*d+w*c)
        assert norm(T)==s*norm(B)
        for i in range(4):
            y[i]+=mod*((T[i]*pow(s,-1,h)-y[i])*pow(mod,-1,h)%h)
        mod*=h
        b=g
        counts["crt_block"]+=1
    assert b==1 and mod==m and (norm(y)+1)%m==0
    counts["primitive_norm"]+=1


def toy_windows():
    # Direct final window with five already fixed coordinates.
    for M in range(1000,5000):
        k=(M-1)%4
        head=[5]*k+[6]*(5-k)
        u=M-norm(head)
        y=isqrt(u)//2
        for i in range(3,6):
            p=u-4*(y-i)**2
            if not prime(p): continue
            assert p%4==1
            a=next(a for a in range(1,isqrt(p)+1) if isqrt(p-a*a)**2==p-a*a)
            x=head+[2*(y-i),a,isqrt(p-a*a)]
            assert norm(x)==M
            m=M//(M&-M)
            split_primitive(x,m)
            counts["window_hit"]+=1
            break
        else:
            counts["window_miss"]+=1
    # Include zero components and repeated prime factors.
    for x in product(range(4),repeat=5):
        M=norm(x)
        if M>1 and gcd(*x)==1:
            split_primitive((*x,0,0,0),M//(M&-M))
    for M in (10**16+1,10**20+2,10**22+3,10**24+4):
        # A finite check of the frozen-root inclusion only.
        k=(M-1)%4
        L=next(h for h in range(1,100) if h**32>=M)
        for a in (0,2,4):
            r=M
            for j in range(5):
                def floorpar(t):
                    v=isqrt(t)
                    return v-((v-int(j<k))%2)
                z=floorpar(r)-2-(a if j==4 else 0)
                assert all(floorpar(r+i)-z in (2,4,6,8,10,12) for i in range(0,2*L+1,4))
                r-=z*z
            assert r%4==1
            counts["frozen_root"]+=1


if __name__=="__main__":
    assert __debug__
    projection_identity()
    geometry(0)
    geometry(1)
    gram_bound()
    characteristic_cover()
    toy_windows()
    assert counts["crt_block"]>0 and counts["window_hit"] and counts["window_miss"]
    print("PASS",dict(sorted(counts.items())))
