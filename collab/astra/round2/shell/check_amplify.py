"""Exact independent checks of amplify.md on toy integer ranges."""

from functools import cache
from itertools import combinations
from math import gcd, isqrt


def root(m, odd):
    a = isqrt(m)
    return a - ((a-int(odd)) % 2) - 2


def pair_inverse():
    checked = 0
    for use_base in (False, True):
        seen = set()
        for m in range(900, 5000):
            if use_base and m % 4 == 0:
                continue
            a = root(m, m % 4 == 3 if use_base else m % 2 == 0)
            for s,t in combinations(range(6),2):
                u = m - (a-2*s)**2
                w = m - (a-2*t)**2
                assert 0 < u < w
                assert (w-u) % (4*(t-s)) == 0
                ap = s+t + (w-u)//(4*(t-s))
                assert ap == a and u + (ap-2*s)**2 == m
                assert (s,t,u,w) not in seen
                seen.add((s,t,u,w))
                if use_base:
                    assert u % 4 == w % 4 == (1 if m%4 == 1 else 2)
                else:
                    assert u%2 and w%2
                checked += 1
    print("pair inversions",checked)


def sparse_bad_sets():
    # Arbitrary children, deliberately correlated rather than random.
    x0 = 1 << 14
    e = {u for u in range(20*isqrt(x0)+1) if u%11 in (0,1,3)}
    bad = {}
    for m in range(x0, 2*x0+1):
        a = root(m, m%2==0)
        u,w = m-a*a, m-(a-2)**2
        assert isqrt(x0) <= u < w <= 20*isqrt(x0)
        if u in e and w in e:
            assert (u,w) not in bad
            bad[u,w]=m
    assert 0 < len(bad) <= len(e)**2
    # Adversarial many-shift construction from Sec. 5.
    y,tlim,l = 10000,13,53
    parents = set()
    images = [set() for _ in range(tlim+1)]
    for a in range(y,y+2*l,2):
        for u in range(5*y+1,5*y+2*l,2):
            m = a*a+u
            assert root(m,False) == a
            assert y*y <= m <= 2*y*y
            parents.add(m)
            for t in range(tlim+1):
                images[t].add(m-(a-2*t)**2)
    assert len(parents)==l*l
    assert all(len(s)<= (1+4*t)*l for t,s in enumerate(images))
    print("bad-pair parents",len(bad),"adversarial parents",len(parents),
          "projections",len(images))


@cache
def two_prime(r):
    if r<5 or r%4!=1 or any(r % j == 0 for j in range(2,isqrt(r)+1)):
        return None
    for a in range(1,isqrt(r)+1):
        b = isqrt(r-a*a)
        if a*a+b*b == r:
            return a,b
    raise AssertionError(r)


def scan(m,k,h):
    if k == 4:
        v = 1
        while m%4==0:
            m //= 4
            v *= 2
        a,b = root(m,m%4==3), int(m%4!=1)
        for t in range(5):
            z = a-2*t
            u = m-z*z
            if u <= 0:
                continue
            y0 = (isqrt(u)-b)//2
            for i in range(h,3*h):
                c = 2*(y0-i)+b
                p = two_prime(u-c*c)
                if p is not None:
                    return tuple(v*j for j in (z,c,*p))
        return None
    a = root(m,m%2==0)
    for z in (a,a-2):
        if m>z*z:
            child = scan(m-z*z,k-1,h)
            if child is not None:
                return (z,*child)
    return None


def primitive_crt(m, z):
    # General coordinate split into k-1 modular squares. No factoring.
    odd = m//(m&-m)
    res = [0]*(len(z)-1)
    done,b = 1,odd
    for i,x in enumerate(z):
        if b==1:
            break
        g = gcd(b,pow(x,m.bit_length(),b))
        h = b//g
        if h>1:
            assert gcd(done,h)==gcd(h,g)==1 and gcd(x,h)==1
            for j,y in enumerate((*z[:i],*z[i+1:])):
                val = y*pow(x,-1,h) % h
                res[j] += done*((val-res[j])*pow(done,-1,h)%h)
            done *= h
        b = g
    assert b==1 and done==odd and (sum(t*t for t in res)+1)%odd==0


def certificates():
    for k in range(4,9):
        x0 = 10**(2*k)
        success = miss = 0
        for j in range(2500):
            m = x0 + (j*104729 + 2221)
            z = scan(m,k,1)
            if z is None:
                miss += 1
                continue
            assert len(z)==k and sum(x*x for x in z)==m
            g = gcd(*z)
            assert g and not (g&(g-1))
            primitive_crt(m,z)
            success += 1
        assert success
        assert (1 << (k-3))*10000 == 2*(10000 << (k-4))
        print("k",k,"certificates",success,"toy misses",miss)


if __name__ == "__main__":
    assert __debug__
    pair_inverse()
    sparse_bad_sets()
    certificates()
    print("PASS")

