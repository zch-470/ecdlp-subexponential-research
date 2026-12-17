"""Toy identities and adaptive transcripts for reverse.md and reverse_depth.md.
Python 3.10+, no packages. No claim of checking Sardari's theorem by finite data.
"""
from collections import Counter
from itertools import product
from math import gcd,isqrt

stats=Counter()


def dyadic():
    assert all((a*a+b*b+1)%4 for a,b in product(range(4),repeat=2))
    assert all((a*a+b*b)%4 for a,b in product(range(4),repeat=2) if a%2 or b%2)
    residues={sum(a*a for a in v)%8 for v in product(range(4),repeat=4) if any(a%2 for a in v)}
    assert set((1,2,3,5,6,7)).issubset(residues)
    x=1
    for j in range(3,61):
        if (x*x+7)%2**(j+1): x+=2**(j-1)
        assert (x*x+4+1+1+1)%2**(j+1)==0
        stats["dyadic_lift"]+=1


def finite_fibres():
    for p in (5,13,17,29,37):
        i=next(i for i in range(p) if (i*i+1)%p==0)
        for power in (1,2,3):
            if power>1:
                i=(i-(i*i+1)*pow(2*i,-1,p**power))%p**power
            m=p**power
            assert (i*i+1)%m==0
            for s in (2,4):
                for target in range(p):
                    for u0 in (1,2,p-1):
                        u=[u0]+[j+target for j in range(1,s)]
                        v=[0]+[2*j+1 for j in range(1,s)]
                        v[0]=(target-sum(a*b for a,b in zip(u,v)))*pow(u0,-1,m)%m
                        x=[((a+b)*pow(2,-1,m)%m,(a-b)*pow(2*i,-1,m)%m) for a,b in zip(u,v)]
                        assert sum(a*a+b*b for a,b in x)%m==target
                        assert all((a+i*b-u[j])%m==0 and (a-i*b-v[j])%m==0 for j,(a,b) in enumerate(x))
                        assert gcd(x[0][0]+i*x[0][1],m)==1
                        stats["hyperbolic_chart"]+=1


def four(t):
    for a in range(1,isqrt(t)+1):
        for b in range(1,isqrt(t-a*a)+1):
            h=t-a*a-b*b
            for c in range(1,isqrt(h)+1):
                d=isqrt(h-c*c)
                if d and d*d+c*c==h: yield (a,b,c,d)


def transcripts():
    # A small, deliberately limited tree with a first Q, then S8 and a changed Q modulus.
    # Tested output attempts including (a+ib)/(c+id) all fail, as do the chosen gcd probes.
    for M in (5*13,5*13**2,5*17**2,13*17**2,5**2*13**3):
        def good(X):
            a,b,c,d=X
            return all(gcd(u,M)==1 for u in (a,b,c,d,a*a+b*b,c*c+d*d,a*a+b*b+1))
        q=next(v for v in four(2*M-1) if good(v))
        a,b,c,d=q
        assert max(q)<M and sum(t*t for t in q)==2*M-1
        assert gcd(sum(t*t for t in q)+1,M)==M
        assert gcd((a*a+b*b)*pow(c*c+d*d,-1,M)+1,M)==1
        # Parameter f=M+q[0]^2+q[1]^2, all coordinates integral.
        f=M+a*a+b*b
        x=(a,b,1,1)+next(four(M-2))
        assert sum(t*t for t in x)==f
        f2=2*M+x[4]**2+3
        y=next(v for v in four(2*f2-1) if gcd(v[0]**2+v[1]**2+1,M)==1)
        assert sum(t*t for t in y)==2*f2-1 and max(y)<f2
        # For n=(M+1)/2, multiplier 2 would give special-fibre norm zero.
        n=(M+1)//2
        z=next(v for v in four(4*n-1) if good(v))
        assert (2*n-1)%M==0 and (4*n-1)%M==1
        assert (sum(t*t for t in z)+1)%n==0 and max(z)<n
        stats["transcript"]+=1


if __name__=="__main__":
    assert __debug__
    dyadic()
    finite_fibres()
    transcripts()
    print("PASS",dict(stats))
