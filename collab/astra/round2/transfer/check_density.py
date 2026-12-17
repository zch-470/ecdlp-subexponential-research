"""Toy verification of the Hasse-interval certificate and transfer of trace mass.
Run python -E -B astra/round2/transfer/check_density.py from collab/.
No logarithm computations. Only check025.py in this directory is imported.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import gcd, isqrt
from check025 import certificate, factors, field, norm, odd, pcount, prime, rep


def three(v):
    assert v > 0 and v % 4 == 2
    for a in range(isqrt(v)+1):
        for b in range(isqrt(v-a*a)+1):
            c = isqrt(v-a*a-b*b)
            if a*a + b*b + c*c == v:
                return (a,b,c)
    raise AssertionError(v)


def intervals():
    totals = Counter()
    for p,e in [(2,26),(3,17),(5,12),(7,10),(11,8),(31,6)]:
        q = p**e
        n = 3 + (q-1).bit_length()
        A = isqrt(q)-2
        H = n**3
        bound = isqrt(4*q)
        for t in range(-bound, bound+1, max(1, bound//600)):
            N = q+1-t
            delta = N-A*A
            x = 2*delta-H
            assert 2*isqrt(q)-3 <= delta <= 8*(isqrt(q)+1) and x > 0
            for u in range(2*delta-1, x, -2):
                f = factors(u)
                if len(f) == 2 and f[0] <= n*n:
                    v = 4*delta-2*u
                    assert 0 < v < 2*H and v % 4 == 2
                    b = (2*A,*three(v),*rep(2*u))
                    assert norm(b) == 4*N
                    M = odd(N,p)
                    if M > 1:
                        certificate(b,M,totals)
                    if gcd(M,u)>1:
                        totals["shared"] += 1
                    totals["witness"] += 1
                    break
            else:
                totals["no witness"] += 1
    assert totals["shared"] > 0 and not totals["no witness"]
    print("Hasse integer identities",dict(sorted(totals.items())))


@lru_cache(maxsize=None)
def h(d):
    # Reduced primitive positive binary quadratic forms of discriminant d.
    assert d<0 and d%4 in (0,1)
    count = 0
    for a in range(1,isqrt(-d//3)+1):
        for b in range(-a,a+1):
            c,r = divmod(b*b-d,4*a)
            if r or c<a or (b<0 and (abs(b)==a or a==c)):
                continue
            if gcd(a,b,c)==1:
                count += 1
    return count


def units(d):
    return {-3:6,-4:4}.get(d,2)


def discr(Delta):
    assert Delta<0 and Delta%4 in (0,1)
    f,d = 1,Delta
    for ell in sorted(set(factors(-Delta))):
        while d%(ell*ell)==0 and (d//(ell*ell))%4 in (0,1):
            d //= ell*ell
            f *= ell
    assert d*f*f == Delta
    return d,f


def kronecker(d,l):
    if d % l == 0:
        return 0
    if l == 2:
        return 1 if d % 8 in (1,7) else -1
    return 1 if pow(d,(l-1)//2,l) == 1 else -1


def sigma(D,l):
    return kronecker(D,l) or 1


def class_checks():
    totals = Counter()
    for p in (2,3,5,7,11,13,17,19,31):
        for e in range(1,14):
            q = p**e
            if q>10000:
                break
            reps = Counter()
            for t in range(-isqrt(4*q),isqrt(4*q)+1):
                if t%p == 0:
                    continue
                D=t*t-4*q
                d,f=discr(D)
                reps[d]+=1
                Hw = sum(Fraction(h(d*c*c), units(d*c*c))
                         for c in range(1,f+1) if f%c==0)
                pred = f*Fraction(h(d),units(d))
                for l,a in Counter(factors(f)).items():
                    m=kronecker(d,l)
                    local = (sum(Fraction(1,l**b) for b in range(a))
                             + Fraction(l, (l-m)*l**a))
                    assert local <= Fraction(l,l-sigma(D,l))
                    pred *= local * Fraction(l-m,l)
                    totals["local"] += 1
                assert Hw == pred, (D,d,f,Hw,pred)
                totals["orders"] += 1
            assert max(reps.values(),default=0) <= 12
            for l in range(3,72,2):
                if not prime(l) or l==p:
                    continue
                assert sum(sigma(t*t-4*q,l) for t in range(l)) in (-1,1)
                totals["mean"] += 1
    print("conductor and sign factors",dict(sorted(totals.items())))


def ordinary_models():
    # Ordinary normal forms in char 2 and 3 with two twists for each nonzero j.
    checked=0
    for p,e in [(2,j) for j in range(1,7)]+[(3,j) for j in range(1,5)]:
        q = p**e
        plus,times = field(p,e)
        twists = ({plus(times(u,u),u) for u in range(q)} if p==2
                  else {times(u,u) for u in range(q)})
        other=next(z for z in range(1,q) if z not in twists)
        count=Counter()
        for A in (0 if p==2 else 1, other):
            for B in range(1,q):
                N=1
                for x in range(q):
                    rhs=plus(times(times(x,x),plus(x,A)), B)
                    N+=sum(times(y,plus(y,x if p==2 else 0))==rhs
                           for y in range(q))
                t=q+1-N
                assert t%p
                count[t]+=1
                checked+=1
        for t in range(-isqrt(4*q),isqrt(4*q)+1):
            if t%p:
                d,f=discr(t*t-4*q)
                assert count[t]==sum(h(d*c*c) for c in range(1,f+1) if f%c==0)
    for p in (5,7,11,13,17,19,23,29):
        count=Counter()
        for a in range(p):
            for b in range(p):
                if (4*a**3+27*b*b)%p:
                    t=p+1-pcount(p,a,b)
                    if t%p:
                        count[t]+=1
                        checked+=1
        for t in range(-isqrt(4*p),isqrt(4*p)+1):
            if t%p:
                d,f=discr(t*t-4*p)
                Hw=sum(Fraction(h(d*c*c),units(d*c*c)) for c in range(1,f+1) if f%c==0)
                assert count[t] == Hw*(p-1)
    print("ordinary model counts",checked)


if __name__=="__main__":
    intervals()
    class_checks()
    ordinary_models()

