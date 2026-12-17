"""Independent small exact checks for almost.md. Standard Python 3.10+, no files.

Run python -B verify_almost.py. All trial division, point counting and scaled
sampler parameters here are for small identities. They do not test the analytic
asymptotics or replace AKS / Schoof in the theorem.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, isqrt, lcm, prod


@cache
def factors(a):
    assert a >= 1
    out = []
    for p in range(2, isqrt(a) + 1):
        if a % p:
            continue
        e = 0
        while a % p == 0:
            a //= p
            e += 1
        out.append((p, e))
    if a > 1:
        out.append((a, 1))
    return out


def prime(m):
    return m > 1 and factors(m) == [(m, 1)]


def mu(m):
    return prod(-1 if e == 1 else 0 for _, e in factors(m))


def phi(m):
    return prod((p - 1) * p ** (e - 1) for p, e in factors(m))


def jac(a, m):
    assert m % 2
    s = 1
    for p, e in factors(m):
        z = pow(a, (p - 1) // 2, p)
        s *= (-1 if z == p - 1 else z) ** e
    return s


def ramanujan(u, m):
    d = m // gcd(u, m)
    return mu(d) * (phi(m) // phi(d))


def histogram(r, primes, t_count):
    """Integer multiplicities for the normalized measure U."""
    common = lcm(*primes)
    out = Counter()
    for p in primes:
        for j in range(p):
            for t in range(t_count):
                out[r * j // p + t] += common // p
    assert out.total() == len(primes) * t_count * common
    return out


def check_arcs():
    examples = ties = near = 0
    for b, r in ((2, 144), (3, 201), (5, 800)):
        hmax = r // (4 * b)
        # alpha=A/D. Include denominators that attain the endpoint.
        for den in list(range(1, 72)) + [8 * r, 16 * r + 1]:
            for a in range(den):
                examples += 1
                keep = []
                for h in range(1, hmax):
                    k = (8 * a * h + den // 2) // den
                    err = abs(8 * a * h - k * den) * r
                    if err <= den * b:
                        keep.append((h, k))
                    if err == den * b:
                        ties += 1
                if len(keep) * b <= hmax:
                    continue
                near += 1
                h0, k0 = keep[0]
                g = gcd(h0, k0)
                u, v = h0 // g, k0 // g
                assert 0 < u <= b
                assert all(h * v == k * u for h, k in keep)
                # |alpha - v/(8u)| <= eta/(8u L).
                assert abs(8 * a * u - den * v) * r * len(keep) <= den * b
    assert ties and near
    print("arc determinant", examples, "near", near, "threshold equalities", ties)


def ntt(f, inverse=False):
    """Exact NTT for the convolution identity before the analytic estimates."""
    p = 998244353
    n = len(f)
    assert n & (n - 1) == 0 and (p - 1) % n == 0
    if n == 1:
        return f
    a, b = ntt(f[::2], inverse), ntt(f[1::2], inverse)
    z = pow(3, (p - 1) // n, p)
    if inverse:
        z = pow(z, -1, p)
    w, g = 1, [0] * n
    for i in range(n // 2):
        g[i] = (a[i] + w * b[i]) % p
        g[i + n // 2] = (a[i] - w * b[i]) % p
        w = w * z % p
    return g


def check_sparse_convolution():
    # The integer weights 1_{r prime} replace log(r). No rounding in the check.
    mod, length, x, r = 998244353, 1 << 16, 1 << 14, 7
    f = [int(i <= 2 * x and prime(i)) for i in range(length)]
    fh = ntt(f)
    u = histogram(r, (2, 3, 5), 2)
    weights = defaultdict(int)
    for i, a in u.items():
        for j, b in u.items():
            weights[i + j] += a * b
    assert sum(weights.values()) == u.total() ** 2 < mod
    checked = hits = 0
    for delta in (0, 1):
        shifted = {(2 * i + delta) ** 2: w for i, w in weights.items()}
        assert max(shifted) < x // 2 and 2 * x + max(shifted) < length
        sh = ntt([shifted.get(j, 0) for j in range(length)])
        coeff = ntt([a * b % mod for a, b in zip(fh, sh)], True)
        inv = pow(length, -1, mod)
        for m in range(x // 2 + 1 + delta, x, 4):
            direct = sum(w * f[m - z] for z, w in shifted.items())
            # Every coefficient is strictly below mod, so this equality is exact.
            assert coeff[m] * inv % mod == direct
            checked += 1
            hits += direct > 0
    print("sparse weighted convolution", checked, "nonzero", hits)


def check_character_product():
    local = offdiag = 0
    for d in range(1, 82):
        if not mu(d):
            continue
        odd = d // gcd(2, d)
        for delta, residue in enumerate((1, 2)):
            for m in range(residue, 4 * odd, 4):
                total = sum(ramanujan(m - (2 * k + delta) ** 2, d)
                            for k in range(odd))
                assert total == odd * (1 if d % 2 else -1) * jac(m, odd)
                local += 1
    for y in (3, 9, 19, 42, 81):
        ds = [d for d in range(1, y + 1, 2) if mu(d)]
        scale = lcm(*(phi(d) for d in ds))
        weight = {d: scale // phi(d) for d in ds}
        by_kernel = Counter()
        for d in ds:
            for e in ds:
                if d == e:
                    continue
                h = gcd(d, e)
                k = d * e // (h * h)
                assert k > 1 and mu(k) != 0
                by_kernel[h, k] += mu(d) * weight[d] * weight[e]
                offdiag += 1
        for (h, k), v in by_kernel.items():
            if h * h * k <= y:
                assert not v
        # Exact residue evaluations include nonunits, not just primitive m.
        for m in range(1, 122):
            c = sum(mu(d) * weight[d] * jac(m, d) for d in ds)
            dval = sum(weight[d] * jac(m, d) for d in ds)
            g = sum(mu(d) * (weight[d] * jac(m, d)) ** 2 for d in ds)
            assert 3 * g > scale ** 2
            rem = sum(v * jac(m, h * h * k) for (h, k), v in by_kernel.items())
            assert c * dval == g + rem
    print("Ramanujan averages", local, "off-diagonal terms", offdiag)


def first_square(n):
    m0, j = n, 0
    while m0 % 4 == 0:
        m0 //= 4
        j += 1
    a = isqrt(m0)
    if a % 2 != (m0 % 4 == 3):
        a -= 1
    m = m0 - a * a
    assert m % 4 in (1, 2) and m * m < 16 * m0
    return j, a, m


@cache
def norm_prime(r):
    # Brute small model for the Schoof trace and square identity.
    assert prime(r) and r % 4 == 1
    c = -sum(jac(x ** 3 - x, r) for x in range(r)) // 2
    d = isqrt(r - c * c)
    assert c * c + d * d == r and d
    return c, d


def conic(n, j, a, b, r):
    c, d = norm_prime(r)
    assert n == sum((z << j) ** 2 for z in (a, b, c, d))
    odd = n // (n & -n)
    h, pe = odd, 1
    while h % r == 0:
        pe *= r
        h //= r
    u = (a * c + b * d) * pow(r, -1, h) % h
    v = (b * c - a * d) * pow(r, -1, h) % h
    z = c * pow(d, -1, r) % r
    prec = r
    while prec < pe:
        prec = min(prec * prec, pe)
        z = (z - pow(z, -1, prec)) * pow(2, -1, prec) % prec
        assert (z * z + 1) % prec == 0
    if pe > 1:
        u += h * ((z - u) * pow(h, -1, pe) % pe)
        v += h * (-v * pow(h, -1, pe) % pe)
    assert (u * u + v * v + 1) % odd == 0
    return pe, h


def check_hasse():
    hits = nonunit = power = split = 0
    for n in range(1, (1 << 16) + 1):
        j, a, m = first_square(n)
        for b in range(m % 4 == 2, isqrt(m) + 1, 2):
            r = m - b * b
            if not prime(r):
                continue
            pe, h = conic(n, j, a, b, r)
            hits += 1
            nonunit += pe > 1
            power += pe > r
            split += pe > r and h > 1
    assert power and split
    max_a = max_tail = 0
    for q in range(2, 2049):
        buckets, tail = defaultdict(set), 0
        for n in range(q + 1 - isqrt(4 * q), q + 2 + isqrt(4 * q)):
            j, a, m = first_square(n)
            assert n == (a * a + m) * 4 ** j
            buckets[j].add(a)
            if 4 ** (2 * j) > q:
                tail += 1
        max_a = max(max_a, max(map(len, buckets.values())))
        max_tail = max(max_tail, tail)
    assert max_a <= 5 and max_tail <= 5
    print("four squares/CRT", hits, "nonunit", nonunit, "prime powers", power,
          "mixed powers", split, "Hasse max shifts/tail", max_a, max_tail)


def discriminant(co):
    a1, a2, a3, a4, a6 = co
    b2, b4, b6 = a1 ** 2 + 4 * a2, a1 * a3 + 2 * a4, a3 ** 2 + 4 * a6
    b8 = a1 ** 2 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 ** 2 - a4 ** 2
    return -b2 ** 2 * b8 - 8 * b4 ** 3 - 27 * b6 ** 2 + 9 * b2 * b4 * b6


def transform(p, co, u, r, s, t):
    a, b, c, d, e = co
    raw = (a + 2*s, b - s*a + 3*r - s*s, c + r*a + 2*t,
           d - s*c + 2*r*b - (t+r*s)*a + 3*r*r - 2*s*t,
           e + r*d + r*r*b + r**3 - t*c - r*t*a - t*t)
    return tuple(x * pow(u, -i, p) % p for i, x in zip((1, 2, 3, 4, 6), raw))


def order(p, co):
    a, b, c, d, e = co
    return 1 + sum((y*y + a*x*y + c*y - x**3 - b*x*x - d*x - e) % p == 0
                   for x, y in product(range(p), repeat=2))


def check_models():
    for p in (2, 3, 5, 7):
        forms = {co for co in product(range(p), repeat=5) if discriminant(co) % p}
        count = len(forms)
        assert count == p**4 * (p-1)
        weights, num, card = Fraction(0), 0, Counter()
        while forms:
            co = next(iter(forms))
            orbit = Counter(transform(p, co, u, r, s, t)
                            for u in range(1, p)
                            for r, s, t in product(range(p), repeat=3))
            aut = orbit[co]
            assert 1 <= aut <= 480 and set(orbit.values()) == {aut}
            assert len(orbit) * aut == p**3 * (p-1)
            assert set(orbit) <= forms
            if p > 3:
                assert sum(v[:3] == (0, 0, 0) for v in orbit) * aut == p - 1
            n = order(p, co)
            assert all(order(p, v) == n for v in orbit)
            assert (n - p - 1) ** 2 <= 4*p
            card[n] += len(orbit)
            weights += Fraction(1, aut)
            num += 1
            forms.difference_update(orbit)
        assert sum(card.values()) == count and weights == p and num >= p
        print("long models", p, "equations", count, "classes", num,
              "mass", weights, "orders", len(card))


if __name__ == "__main__":
    check_arcs()
    check_sparse_convolution()
    check_character_product()
    check_hasse()
    check_models()
    print("PASS")

