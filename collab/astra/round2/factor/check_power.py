"""Finite exact tests of shell/power_window.md §§5--7, standard library only."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import gcd,lcm,prod

counts=Counter()


def blocks():
    # A full rectangular period of a single frequency. Mod q the allowed
    # differences t-s occupy an arithmetic progression with step q.
    for h in range(1,8):
        q=8*h
        for b in (0,1):
            c=4*h*(b-2*11-h)
            for d in range(1,20):
                W=lcm(q,d)
                phases=Counter((-a)%d for a in range(c,c+W,q))
                if q%d==0:
                    assert phases==Counter({(-c)%d:W//q})
                else:
                    k=gcd(d,q)
                    assert phases==Counter({(-c+j*k)%d:1 for j in range(d//k)})
                counts["full_block_phase"]+=1
    for H in (11,32,81):
        for d in range(1,H):
            for tau in (2,H,7*H):
                v=sum(min(F(1),F(H,h*tau)) for h in range(1,H) if (8*h)%d==0)
                assert d*tau*v<=8*H*(1+H.bit_length())
                counts["harmonic"]+=1


def dyadic():
    # In Q[zeta_(2^e)], reduce coefficients using z^(m/2)=-1, exactly.
    for e in range(4,10):
        m=2**e
        for b in (0,1):
            sq=[(2*i+b)**2%m for i in range(m)]
            ref={}
            for a in range(1,m,2):
                C=Counter(a*zz%m for zz in sq)
                sig=tuple(C[k]-C[k+m//2] for k in range(m//2))
                assert sig==ref.setdefault(a%8,sig)
                counts["dyadic_character"]+=1
            D=Counter((x-y)%m for x in sq for y in sq)
            P=[D[k]-D[k+m//2] for k in range(m//2)]
            assert 0<=P[0]<=8*m and not any(P[1:])
            counts["dyadic_energy"]+=1


@lru_cache(None)
def primes(n):
    return tuple(p for p in range(2,n+1) if n%p==0 and all(p%q for q in range(2,p)))


def phi(n):
    return n*prod(p-1 for p in primes(n))//prod(primes(n))


def mu(n):
    return 0 if any(n%(p*p)==0 for p in primes(n)) else (-1)**len(primes(n))


def jac(m,d):
    assert d%2 and mu(d)
    return prod(0 if m%p==0 else 1 if pow(m,(p-1)//2,p)==1 else -1 for p in primes(d))


def partial_inverse():
    for D in (10,20,39):
        J=[d for d in range(1,D+1,2) if mu(d)]
        for u in range(1,42):
            S=sum(F(mu(d)*jac(u,d),phi(d)) for d in J)
            U=sum(F(jac(u,d),phi(d)) for d in J)
            G=sum(F(mu(d)*jac(u,d)**2,phi(d)**2) for d in J)
            assert G>F(49,100)
            tail=F()
            for d in J:
                for e in J:
                    if d==e or d*e<=D: continue
                    h=gcd(d,e)
                    k=d*e//(h*h)
                    assert mu(k)
                    tail+=F(mu(d)*jac(u,k)*int(gcd(h,u)==1),phi(d)*phi(e))
            assert S*U-G==tail
            counts["inverse"]+=1


def shifts():
    for a in range(3,28):
        for z in range(3,19):
            for x,y,t in combinations(range(9),3):
                d=gcd(*(z-(a-2*j)**2 for j in (x,y,t)))
                assert d and 4*(x-y)*(y-t)*(t-x)%d==0
                counts["shift"]+=1


if __name__=="__main__":
    assert __debug__
    blocks()
    dyadic()
    partial_inverse()
    shifts()
    print("PASS",dict(sorted(counts.items())))
