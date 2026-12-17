"""Exact tests of direct modular conic sampling.  Python 3.10+, standard library.
No integer factorization is used by the sampler.  Reference counting and
trial factoring are confined to small test fixtures. Run with -B, no -O.
"""
from collections import Counter
from math import gcd, isqrt
from random import Random


def gaussian_norm(z):
    return z[0]**2+z[1]**2


def gaussian_gcd(z,w):
    while w!=(0,0):
        a,b=z
        c,d=w
        n=gaussian_norm(w)
        # nearest quotient of z/w, ties rounded upward
        u=(2*(a*c+b*d)+n)//(2*n)
        v=(2*(b*c-a*d)+n)//(2*n)
        z,w=w,(a-u*c+v*d,b-u*d-v*c)
        assert 2*gaussian_norm(w)<=n
    return z


def attempt(M,x,y,t):
    if x>=M or y>=M: return None
    R=(-x*x-y*y)%M
    if R*2<=M or R%4!=1 or gcd(R,M)!=1 or not 0<t<R: return None
    s=pow(t,(R-1)//4,R)
    if (s*s+1)%R: return None
    u,v=gaussian_gcd((R,0),(s,1))
    if u*u+v*v!=R: return None
    inv=pow(R,-1,M)
    a=(x*u+y*v)*inv%M
    b=(y*u-x*v)*inv%M
    return (a,b) if (a*a+b*b+1)%M==0 else None


def sample(M,getbits):
    """The proof uses independent fair bits. Tests may choose adversarial streams."""
    if M<3 or M%2==0: raise ValueError("odd M >= 3 required")
    n=M.bit_length()
    for i in range(M*M):
        hit=attempt(M,getbits(n),getbits(n),getbits(n))
        if hit is not None: return hit,i+1,"random"
        a,b=divmod(i,M)
        if not (a*a+b*b+1)%M: return (a,b),i+1,"fallback"
    raise AssertionError("local existence failed")


def primes_dividing(M):
    p=3
    while p*p<=M:
        if M%p==0:
            yield p
            while M%p==0: M//=p
        p+=2
    if M>1: yield M


def isprime(n):
    return n>=2 and all(n%j for j in range(2,isqrt(n)+1))


def small(stats):
    for M in range(3,252,2):
        counts=[0]*M
        witness={}
        for x in range(M):
            for y in range(M):
                R=(-x*x-y*y)%M
                counts[R]+=1
                witness.setdefault(R,(x,y))
        stats["counted_pairs"]+=M*M
        expected=M
        phi=M
        for p in primes_dividing(M):
            expected=expected//p*(p-(1 if p%4==1 else -1))
            phi=phi//p*(p-1)
        assert expected>=phi and phi*(M.bit_length()+1)>=M
        for R,total in enumerate(counts):
            if gcd(R,M)>1: continue
            assert total==expected
            stats["unit_fibers"]+=1
            if 2*R<=M or R%4!=1: continue
            x,y=witness[R]
            hits=0
            for t in range(1,R):
                z=attempt(M,x,y,t)
                if z:
                    a,b=z
                    assert not (a*a+b*b+1)%M
                    hits+=1
            if isprime(R):
                assert 2*hits==R-1
                stats["prime_power_tests"]+=1
            elif hits:
                stats["composite_successes"]+=1
        z,k,path=sample(M,lambda _:0)
        assert path=="fallback" and k<=M*M and not (gaussian_norm(z)+1)%M
        stats["all_zero_stream"]+=1


def gaussian(stats):
    for R in range(3,2048,2):
        for s in range(R):
            if (s*s+1)%R: continue
            g=gaussian_gcd((R,0),(s,1))
            assert gaussian_norm(g)==R
            assert (g[0]-s*g[1])%R==0
            stats["gaussian_roots"]+=1
            stats["composite_roots"]+=not isprime(R)


def main():
    assert __debug__
    stats=Counter()
    small(stats)
    gaussian(stats)
    rng=Random(90117)
    moduli=[3**20,5**21,7**27,3**13*5**8*7**5,11**6*31**8,105*143*187]
    moduli.extend((1<<k)+2*rng.getrandbits(k-2)+1 for k in (18,25,40,60,79,101))
    for M in moduli:
        for _ in range(4):
            z,k,path=sample(M,rng.getrandbits)
            assert not (gaussian_norm(z)+1)%M
            assert k<=M*M
            stats["seeded_"+path]+=1
    assert stats["composite_roots"] and stats["composite_successes"]
    print("PASS",dict(sorted(stats.items())))


if __name__=="__main__":
    main()
