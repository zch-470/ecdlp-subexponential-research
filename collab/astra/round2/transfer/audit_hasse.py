"""Independent exact cyclic analogue and multiplicity tests for positive/hasse.md."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd,isqrt
from check025 import prime,factors


def cyc(z,n,p):
    return n%p if z==1 else (pow(z,n,p)-1)*pow(z-1,-1,p)%p


def transform(D,k,I,J):
    # Finite cyclic Fourier transform of [0,I) minus [1,J], with asymmetric weights.
    p=next(D*j+1 for j in range(1,400) if prime(D*j+1))
    a=next(t for t in range(2,p) if all(pow(t,(p-1)//r,p)!=1 for r in set(factors(p-1))))
    w=pow(a,(p-1)//D,p)
    assert pow(w,D,p)==1 and all(pow(w,D//r,p)!=1 for r in set(factors(D)))
    acc=0
    for h in range(D):
        b=pow(w,h,p)
        acc+=pow(b,k+1,p)*cyc(pow(b,-1,p),I,p)*cyc(b,J,p)
    return acc*pow(D,-1,p)%p


def fourier(c):
    for p,e in ((2,9),(3,5),(5,5),(7,3),(11,3)):
        q=p**e
        x=q+1
        I=max(2,isqrt(q)//5)
        J=max(1,I-1)
        for u in range(6,11):
            for v in range(3,7):
                d=u*v
                if d%p==0 or d<=I+J:continue
                for A in (1,p):
                    r0=x*pow(d,-1,A)%A if A!=1 else 0
                    direct=sum((x-i+j)%d==0 and ((x-i+j)//d-r0)%A==0
                               for i in range(I) for j in range(1,J+1))
                    z=transform(A*d,x-r0*d,I,J)
                    assert z==direct
                    c['asymmetric exact DFT']+=1
                    c['positive DFT']+=direct>0
                    if direct>0 and A!=1:c['nonordinary DFT']+=1


def spacing(c):
    for h,v in ((1,51),(41,1),(6,8),(13,30),(33,7),(17,39)):
        pairs=list(product(range(h,2*h),range(v,2*v)))
        M=Counter(F(a,b) for a,b in pairs)
        assert all(sum(t>=r for t in M.values())*r*r<=4*h*v for r in range(1,max(M.values())+2))
        n=h*v
        G=sum(m*m for m in M.values())
        B=Counter()
        for a,b in pairs:
            for x,y in pairs:
                B[abs(a*y-b*x)]+=1
        assert B[0]==G
        assert sum(B.values())==n*n
        # Non-dyadic exact prefixes. The normalized ratio spacing uses only v's size.
        cur=0
        for k in sorted(B):
            cur+=B[k]
            assert cur<=(8*k+1)*G
            c['prefix bounds']+=1
        c['gap pairs']+=n*n
        c['repeated fractions']+=G


def regularity(c):
    # Compare CRT scalar signs for composite moduli, including all characteristics.
    for p,e in ((2,12),(3,7),(5,6),(7,5),(23,3)):
        q=p**e
        x=q+1
        for u in range(10,39):
            for v in range(4,18):
                n=u*v
                if n%p==0:continue
                L=isqrt(q)
                for r in range((x-L-1)//n,(x+L)//n+2):
                    t=x-r*n
                    assert (t%p==0)==((r-x*pow(n,-1,p))%p==0)
                    c['ordinary signs']+=1
        for y in (3,7,11,19):
            small={l for l in range(2,q+2*isqrt(q)+4)
                   if prime(l) and all(t<=y for t in factors(l-1))}
            for t in range(-isqrt(q),isqrt(q)+1):
                N=x-t
                if not t%p:continue
                F0=factors(N)
                R=N
                for l in F0:
                    if l in small or l==p:R//=l
                assert all(max(factors(l-1),default=1)>y for l in factors(R))
                c['residual orders']+=1


if __name__=='__main__':
    assert __debug__
    c=Counter()
    fourier(c)
    spacing(c)
    regularity(c)
    print(dict(sorted(c.items())))
    print('PASS')

