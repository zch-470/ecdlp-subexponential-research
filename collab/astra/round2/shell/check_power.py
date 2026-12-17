"""Finite exact checks for power_window.md. No file or network access.

Python 3.10+ standard library. These tests check finite identities and boundary
cases, not zero-density estimates, integration inequalities, or prime coverage.
"""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import gcd, lcm, prod, isqrt


@cache
def factors(n):
    out = {}
    for d in range(2, isqrt(n) + 1):
        while n % d == 0:
            n //= d
            out[d] = out.get(d, 0) + 1
    if n > 1:
        out[n] = 1
    return out


@cache
def phi(n):
    return prod((p-1)*p**(e-1) for p, e in factors(n).items())


@cache
def mob(n):
    return prod(-1 if e == 1 else 0 for e in factors(n).values())


def jac(u, d):
    assert d % 2
    v = 1
    for p, e in factors(d).items():
        c = pow(u, (p-1)//2, p)
        v *= (-1 if c == p-1 else c) ** e
    return v


def ram(d, z):
    v = d // gcd(d, z)
    return mob(v) * (phi(d) // phi(v))


def divide_monic(a, b):
    a = list(a)
    while a and not a[-1]:
        a.pop()
    assert b[-1] == 1
    q = [0] * max(0, len(a) - len(b) + 1)
    while len(a) >= len(b):
        k, t = len(a) - len(b), a[-1]
        q[k] = t
        for i, c in enumerate(b):
            a[i+k] -= t*c
        while a and not a[-1]:
            a.pop()
    return q, a


@cache
def cyclo(n):
    z = [-1] + [0] * (n-1) + [1]
    for d in range(1, n):
        if n % d == 0:
            z, rem = divide_monic(z, cyclo(d))
            assert not rem
    assert len(z) == 1 + phi(n)
    return z


def primitive_prime_power(q):
    """Character values as integer exponents mod m. Omit nonunits."""
    p, e = next(iter(factors(q).items()))
    assert q == p**e
    if p == 2 and e >= 3:
        m = q//4
        for a in (0, 1):
            for k in range(1, m, 2):
                vals = {pow(5, j, q) * sign % q: (k*j + (m//2)*a*(sign < 0)) % m
                        for sign in (-1, 1) for j in range(m)}
                assert len(vals) == phi(q)
                yield m, vals
    else:
        m = phi(q)
        g = next(g for g in range(1, q)
                 if len({pow(g, j, q) for j in range(m)}) == m and gcd(g, q) == 1)
        for k in range(1, m):
            if e > 1 and k % p == 0:
                continue
            yield m, {pow(g, j, q): (k*j) % m for j in range(m)}


def gauss_checks():
    count = nonreal = 0
    for q in (3, 5, 7, 9, 11, 13, 17, 19, 25, 27, 49, 4, 8, 16, 32, 64, 128):
        for m, vals in primitive_prime_power(q):
            for u in range(q):
                for b in range(2):
                    if q % 2 == 0 and (u-b) % 2 == 0:
                        continue
                    histogram = Counter(vals.get((u-(2*j+b)**2) % q) for j in range(q))
                    histogram.pop(None, None)
                    # Compute |sum chi|^2 as an integer polynomial modulo Phi_m.
                    z = [0]*m
                    for i, x in histogram.items():
                        for j, y in histogram.items():
                            z[(i-j) % m] += x*y
                    _, rem = divide_monic(z, cyclo(m))
                    assert len(rem) <= 1, (q, u, b, m, rem)
                    norm = rem[0] if rem else 0
                    assert 0 <= norm <= (144 if q % 2 == 0 else 1)*q*gcd(q, u)
                    count += 1
                    nonreal += any(2*v % m != 0 for v in vals.values())
    print("complete primitive-character sums", count, "nonreal", nonreal)


def gram_rectangle():
    # Exact resonances in (10) on cells whose width is a common period.
    count = 0
    for r, ds in ((1, (1, 2, 3, 5, 6)), (3, (1, 2, 5)), (4, (1, 3, 5)),
                  (5, (1, 2, 3)), (8, (1, 3, 5))):
        def chi(x):
            if r in (4, 8):
                if x % 2 == 0:
                    return 0
                return (-1)**((x-1)//2 if r == 4 else (x*x-1)//8)
            return jac(x, r)

        def signal(x):
            # Rational real primitive examples, including mixed denominators.
            return F(r*chi(x), phi(r)) * sum(F(mob(d)*ram(d, x), phi(d)) for d in ds)

        for h in (1, 2, 3, 4, 5):
            q = 8*h
            w = lcm(q, *(r*d for d in ds))
            for b in (0, 1):
                i, j = 9, 9+h
                shift = 4*b*h - 4*(j*j - i*i)
                c = sum(F(r * ram(r*d, shift), (phi(r)*phi(d))**2)
                        for d in ds if q % (r*d) == 0)
                corr = 0
                sums = []
                for left in (51, 103):
                    classes = [F(0)] * q
                    for z in range(left, left+w):
                        classes[z % q] += signal(z)
                    sums.append(classes)
                for t in range(q):
                    corr += sums[0][t]*sums[1][(t+shift) % q]
                assert corr == F(w*w, q)*c
                # Exact half-integer cell integrals with rational monomial test weights.
                def integral(left, k):
                    a = F(2*left-1, 2)
                    return ((a+w)**(k+1) - a**(k+1))/(k+1)
                for k in (0, 1, 2, 5):
                    x, y = integral(51, k), integral(103, k)
                    assert corr*(x/w)*(y/w) == x*y*c/q
                count += 1
    print("resonant cell pairs", count, "integral weights", 4*count)


def expanded_rectangle():
    count = diff = 0
    for b in (0, 1):
        for h in (1, 3, 5, 7):
            seen = set()
            for u in range(2501 + b, 3701 + b, 2):
                y0 = (isqrt(u)-b)//2
                for j in range(h):
                    y = y0-j
                    v = u-(2*y+b)**2
                    assert 0 <= v <= 10*h*31 and (y,v) not in seen
                    seen.add((y,v))
                    for i in range(h, 2*h):
                        f = v+8*i*y+4*b*i-4*i*i
                        assert f == u-(2*(y0-(i+j))+b)**2 and h <= i+j < 3*h
                        assert f > 0 and f % 2 == 1
                    count += 1
                for t1, t2, t3 in combinations((0, 1, 3, 4, 8, 13), 3):
                    a = y0 + h
                    us = [u-(a-2*t)**2 for t in (t1,t2,t3)]
                    g = gcd(*us)
                    assert (4*(t1-t2)*(t2-t3)*(t3-t1)) % g == 0
                    diff += 1
    print("expanded lattice points", count, "three-shift determinants", diff)


def inverse_check():
    count = 0
    for r in (1, 3, 4, 5, 8, 12, 15, 24, 35, 40, 105):
        D = 6*r + 1
        B = D//(2*r)
        for u in range(1, 43):
            ds = [d for d in range(1, D+1, 2) if mob(d)]
            def term(d):
                return F(mob(d)*jac(u, d), phi(d))

            pr = prod(1-F(jac(u, p), p-1) for p in factors(r) if p > 2)
            small = sum(term(d) for d in ds if d <= B and gcd(d, r) == 1)
            kept = [d for d in ds if d // gcd(d, r) <= B]
            assert all(d <= D//2 for d in kept)
            assert all(d in kept for d in ds if d <= B)
            assert pr*small == sum(term(d) for d in kept)
            count += 1
    print("partial Euler products", count)


if __name__ == "__main__":
    assert __debug__
    gauss_checks()
    gram_rectangle()
    expanded_rectangle()
    inverse_check()
    print("PASS")

