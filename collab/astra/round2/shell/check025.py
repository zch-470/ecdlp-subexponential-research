"""Independent algebraic toy checks for #025, Theorems 3 and 4. Python 3.10+."""

from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt
from functools import cache


def norm(z):
    return sum(x*x for x in z)


def mul(u, v):
    a, b, c, d = u
    e, f, g, h = v
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def invnorm_ratio(a, b, m):
    s = norm(a)
    if len(a) == 2:
        # Complex case.
        w = (a[0]*b[0]+a[1]*b[1], a[0]*b[1]-a[1]*b[0])
    else:
        w = mul(b, (a[0], -a[1], -a[2], -a[3]))
    v = tuple(t * pow(s, -1, m) % m for t in w)
    assert (norm(v) + 1) % m == 0
    return v


def split_or_solution(z, m):
    assert norm(z) % m == 0 and gcd(norm(z) // m, m) == 1
    for ix in combinations(range(len(z)), len(z) // 2):
        a = tuple(z[i] for i in ix)
        b = tuple(z[i] for i in range(len(z)) if i not in ix)
        g = gcd(norm(a), m)
        if g == 1:
            invnorm_ratio(a, b, m)
            return "unit"
        if g != m:
            assert m % g == 0 and 1 < g < m
            return "split"
    for t in z:
        g = gcd(t, m)
        if 1 < g < m:
            return "coord"
    raise AssertionError((z, m))


def greedy(m):
    z = []
    for _ in range(4):
        z.append(isqrt(m))
        m -= z[-1] ** 2
    return tuple(z), m


def representations(m, k, upper=None):
    if not k:
        if m == 0:
            yield ()
        return
    upper = min(isqrt(m), upper) if upper is not None else isqrt(m)
    for a in range(upper, -1, -1):
        if k * a * a < m:
            break
        for z in representations(m - a*a, k - 1, a):
            yield (a,) + z


def prime(p):
    return p >= 2 and all(p % i for i in range(2, isqrt(p) + 1))


def pp_conic(p, exponent):
    assert p % 2 and prime(p)
    if p % 4 == 1:
        a = -sum(0 if not (f := (x**3-x) % p) else
                 1 if pow(f, (p-1)//2, p) == 1 else -1 for x in range(p)) // 2
        b = isqrt(p - a*a)
        assert a*a + b*b == p
        v = (a * pow(b, -1, p) % p, 0)
    else:
        z = (0, 1)
        order = 4
        while True:
            assert norm(z) % p == 1 and (p + 1) % order == 0
            u = ((1 + z[0]) % p, z[1])
            c = norm(u) % p
            assert c
            sc = pow(c, (p + 1) // 4, p)
            v = tuple(t * pow(sc, -1, p) % p for t in u)
            if norm(v) % p == p - 1:
                break
            assert ((v[0]**2 - v[1]**2) % p, 2*v[0]*v[1] % p) == z
            z = v
            order *= 2
    s = p
    while s < p**exponent:
        w = min(s*s, p**exponent)
        # Lift one component, independent of the scaling lift used by Neon.
        i = 0 if v[0] % p else 1
        step = (1 + norm(v)) * pow(2*v[i], -1, w) % w
        v = tuple((x-step*(i == j)) % w for j, x in enumerate(v))
        assert (norm(v) + 1) % w == 0
        s = w
    return v


def rank4():
    total = 0
    for m in range(3, 96, 2):
        # Count shortest vectors of each rank-4 graph directly.
        radius = isqrt(m)
        for a, b in product(range(m), repeat=2):
            if (a*a + b*b + 1) % m:
                continue
            hits = 0
            for x, y in product(range(-radius, radius+1), repeat=2):
                if x*x + y*y > m:
                    continue
                z = ((x*a-y*b)+m//2) % m - m//2
                t = ((x*b+y*a)+m//2) % m - m//2
                assert norm((x, y, z, t)) % m == 0
                hits += norm((x, y, z, t)) == m
            assert hits == 8
            total += 1
    return total


def spp(r, bound):
    for f in range(2, bound + 1):
        while r % f == 0:
            r //= f
    if r == 1:
        return True
    p = next(f for f in range(2, r+1) if r % f == 0)
    while r % p == 0:
        r //= p
    return r == 1


@cache
def witness(r):
    return next(representations(r, 4))


def main():
    assert (pow(2, 58, 231), pow(2, 116, 231)) == (58, 130)
    assert all(pow(x, 561, 561) == x for x in range(561))
    assert greedy(65) == ((8, 1, 0, 0), 0)
    assert pow(8, 2, 65) == 64
    assert gcd(5, 25) == 5 and norm((0, 5, 0, 0)) == 25
    assert norm((0, 0, 4, 7)) == 65
    print("rank-4 conic graphs", rank4())
    powers = 0
    for p in range(3, 500, 2):
        if prime(p):
            for e in (1, 2, 3, 5, 9):
                assert (norm(pp_conic(p, e)) + 1) % (p**e) == 0
                powers += 1
    print("prime powers", powers)
    for dim in (4, 8):
        counts = Counter()
        for m in range(3, 68, 2):
            for k in range(1, 5):
                if gcd(k, m) == 1:
                    for z in representations(m*k, dim):
                        counts[split_or_solution(z, m)] += 1
                        counts[split_or_solution(z[::-1], m)] += 1
        assert len(counts) == 3
        print("dimension", dim, dict(counts))
    branches = Counter()
    for m in range(3, 9999, 2):
        for k in range(1, min(m, 10)):
            if gcd(k, m) > 1:
                branches["k-split"] += 1
                continue
            z, r = greedy(m*k)
            assert r**16 <= (1 << 30) * m * k
            if r == 0:
                branches["zero-" + split_or_solution(z, m)] += 1
            elif gcd(r, m) > 1:
                assert gcd(r, m) < m
                branches["r-split"] += 1
            elif spp(r, 2):
                invnorm_ratio(witness(r), z, m)
                branches["spp"] += 1
            else:
                branches["next"] += 1
    print("greedy branches", dict(branches))
    z, rest = greedy(125061956879)
    assert rest == 15 and gcd(rest, 125061956879) == 1
    assert not spp(rest, 2) and spp(rest, 3)
    invnorm_ratio(witness(rest), z, 125061956879)
    r = 1 << 20
    n = r
    for _ in range(4):
        # Minimal predecessor realizing this remainder.
        n += ((n + 1) // 2) ** 2
    # Move one unit inside the first square cell for odd n.
    n -= 1
    _, rem = greedy(n)
    assert n % 2 and rem == r - 1
    assert (rem * 1000) ** 16 > n * 3668**16
    assert rem**16 <= (1 << 30) * n
    print("rounding counterexample bit length", n.bit_length(), "R4", rem)
    print("PASS")


if __name__ == "__main__":
    main()

