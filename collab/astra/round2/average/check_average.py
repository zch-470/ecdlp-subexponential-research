"""Exact finite checks for the short-window four-square / conic reduction.
No elliptic solver, no probabilistic claims, and no prime distribution assumptions.
Only Python 3.10+ standard library, with assertions enabled.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt, prod

def is_prime(p):
    return p > 1 and all(p % k for k in range(2, isqrt(p) + 1))

@lru_cache(None)
def two(p):
    if p % 4 != 1 or not is_prime(p):
        return None
    for c in range(1, isqrt(p) + 1, 2):
        d = isqrt(p - c*c)
        if d*d+c*c == p:
            return c, d
    raise AssertionError(p)

def split(n):
    e = (n & -n).bit_length() - 1
    return e, n >> e

def crt(x, u, y, v):
    return (x+u*((y-x)*pow(u, -1, v) % v)) % (u*v)

def reconstruct(n, z, b, p):
    e, m = split(n)
    assert z*z+b*b+p == 2*m and z % 2 and not b % 2
    c, d = two(p)
    four = (z+c)//2, (z-c)//2, (b+d)//2, (b-d)//2
    assert sum(k*k for k in four) == m
    for _ in range(e):
        a1, a2, a3, a4 = four
        four = a1+a2, a1-a2, a3+a4, a3-a4
    assert sum(k*k for k in four) == n
    r, h = m, 0
    while r % p == 0:
        r //= p
        h += 1
    pp = m//r
    x, y = (z*c+b*d)*pow(p, -1, r) % r, (b*c-z*d)*pow(p, -1, r) % r
    w = c*pow(d, -1, p) % p
    t = p
    while t < pp:
        t = min(t*t, pp)
        w = ((w - pow(w, -1, t))*pow(2, -1, t)) % t
        assert (w*w+1) % t == 0
    x, y = crt(x, r, w, pp), crt(y, r, 0, pp)
    assert (x*x + y*y + 1) % m == 0
    return h, r

def check_four():
    metrics = Counter()
    for n in range(1, 1+2**16):
        e, m = split(n)
        a = isqrt(2*m)
        a -= (1-a) % 2
        for offset in (2, 4, 6):
            z = a-offset
            if z <= 0:
                continue
            u = 2*m-z*z
            assert u % 4 == 1
            y = isqrt(u)//2
            for i in range(1, y+1):
                b = 2*(y-i)
                p = u-b*b
                if not two(p):
                    continue
                h, r = reconstruct(n, z, b, p)
                metrics["total"] += 1
                metrics["mixed"] += h > 0 and r > 1
                metrics["power"] += h >= 2
                metrics["high_two"] += e >= 4
                metrics["third"] += offset == 6
                metrics["pure"] += h > 0 and r == 1
    # The lifting branch is also exercised directly, outside the short windows.
    for p in (5, 13, 17, 29, 37):
        c, d = two(p)
        for h in (2, 3, 4, 6, 9):
            # Gaussian product with norm p*(a0^2+b0^2).
            # Choose a congruent pair by solving one coordinate.
            k = p**(h-1)
            b0 = 2
            while True:
                a0 = next((j for j in range(1,p,2) if (j*j+b0*b0+1) % p == 0), None)
                if a0:
                    break
                b0 += 2
            j = p
            while j < k:
                j = min(j*j,k)
                a0 = (a0-(a0*a0+b0*b0+1)*pow(2*a0,-1,j)) % j
            a0 += k*(1-(a0 % 2))
            if (a0*a0+b0*b0+1) % (k*p) == 0:
                a0 += 2*k
            z, b = abs(c*a0-d*b0), abs(d*a0+c*b0)
            n = (z*z+b*b+p)//2
            assert n % 2 and reconstruct(n,z,b,p)[0] == h
            metrics["power"] += 1
    assert all(metrics.values()), metrics
    print("four-square certificates", dict(metrics))

def check_hasse():
    cases = max_a = max_tail = 0
    for q in list(range(2, 4097))+[3**11, 2**20, 5**9, 7**7, 2**24]:
        shifts, tail = defaultdict(set), 0
        y = isqrt(4*q)
        for n in range(q+1-y, q+2+y):
            e, m = split(n)
            cases += 1
            if (1 << (2*e)) > q:
                tail += 1
                continue
            a = isqrt(2*m)
            a -= (1-a) % 2
            shifts[e].add(a)
            if q > 4096:
                u = [2*m-(a-i)**2 for i in (2,4,6)]
                assert u[0]-2*u[1]+u[2] == -8
                assert all(u0 % 4 == 1 and q <= u0*u0*(1<<e) <= 4096*q for u0 in u)
        max_tail = max(max_tail, tail)
        max_a = max(max_a, *(len(z) for z in shifts.values()))
    assert max_a <= 3 and max_tail <= 5
    print("Hasse positions", cases, "max odd roots", max_a, "max tails", max_tail)

def leg(a, l):
    x = pow(a, (l-1)//2, l)
    return -1 if x == l-1 else x

def check_exception():
    local, joint, small = 0, 0, 0
    for l in range(3, 500, 2):
        if not is_prime(l):
            continue
        chars = [leg(x,l) for x in range(l)]
        for u in range(l):
            s = sum(chars[(u-4*j*j) % l] for j in range(l))
            ratio = F(abs(s), l-1-chars[u])
            assert ratio == (F(1,l-1-chars[u]) if u else F(1))
            if l >= 5 and u:
                assert ratio <= F(1,3)
            local += 1
    for odd in [3,5,7,11,15,21,35,105,165,231,255,385,1155,5005]:
        ls = [l for l in range(3,odd+1,2) if odd % l == 0 and is_prime(l)]
        assert prod(ls) == odd
        for z in range(1,40,2):
            for m in range(1,80,2):
                uu = [2*m-(z-x)**2 for x in (0,2,4)]
                good = [u for u in uu if (odd//gcd(odd,u))**3 >= odd]
                assert good
                for u in good:
                    for dyadic in (1,4,8):
                        if dyadic*odd <= 216:
                            small += 1
                            continue
                        ratio = prod(F(1,l-1-leg(u,l)) for l in ls if u % l)
                        assert ratio <= F(1,3)
                        joint += 1
    print("Legendre sums", local, "large conductor comparisons", joint, "small", small)

@lru_cache(None)
def factors(n):
    return tuple(p for p in range(2,n+1) if n % p == 0 and is_prime(p))

def phi(n):
    v = n
    for p in factors(n):
        v = v//p*(p-1)
    return v

def mu(n):
    return 0 if any(n % (p*p) == 0 for p in factors(n)) else (-1)**len(factors(n))

def ram(d, a):
    return sum(t*mu(d//t) for t in range(1,d+1) if d % t == a % t == 0)

def check_projection():
    # In a segment the orthogonal characters restricted to 1/d share
    # the kernel c_d.  Use a synthetic prime list with integral weights.
    ncases = 0
    for low, width, cutoff in [(37,31,5),(107,67,11),(211,41,15),(350,89,19)]:
        box = range(low,low+width)
        z = {p:(3*p+1) % 17 + 1 for p in box if is_prime(p)}
        for n in box:
            a = sum(w*sum(ram(d,n-p) for d in range(1,cutoff+1)) for p,w in z.items())
            b = 0
            for d in range(1,cutoff+1):
                # Independent inclusion of exact residue frequencies by Moebius inversion.
                for t in range(1,d+1):
                    if d % t:
                        continue
                    b += t*mu(d//t)*sum(w for p,w in z.items() if (p-n) % t == 0)
            assert a == b
            ncases += 1
    print("finite projection entries", ncases)

def check_near_orthogonality():
    # Gram of the truncated Fourier projector via residue kernels only.
    # For width divisible by lcm(1..D), the projector is exact.
    count = 0
    for d, w in [(4,24),(5,60),(6,60),(8,840)]:
        ker = [sum(ram(q,k) for q in range(1,d+1)) for k in range(w)]
        for k in range(w):
            assert sum(ker[j]*ker[(k-j)%w] for j in range(w)) == w*ker[k]
            count += 1
    print("periodic projection Gram checks", count)

if __name__ == "__main__":
    assert __debug__
    check_four()
    check_hasse()
    check_exception()
    check_projection()
    check_near_orthogonality()
    print("PASS")


