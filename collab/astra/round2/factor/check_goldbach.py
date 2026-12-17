"""Finite algebraic checks for goldbach.md. Python standard library only.

Small tests deliberately compare explicit dense products, two direct integer
representations and a streamed coefficient algorithm. The dense oracle,
trial primality, caches and test counts are not complexity assumptions.
"""
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, prod


@lru_cache(None)
def prime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n) + 1))


def gsum(x, n, m):
    a, b, y, z = 1, 0, x % m, 1
    while n:
        if n % 2:
            a, b = a*y % m, (b + a*z) % m
        y, z = y*y % m, z*(1+y) % m
        n //= 2
    return b


def digits(s, k, d, *, adjust=True, radix=8):
    B = 1 << k
    assert s > 1 and d >= 1 and B >= 128 and s <= B**d
    K = (B**(d+1)//2 + s - 1)//s
    if adjust and s % 2:
        K += (2 * pow(s, -1, radix) - K) % radix
    m = K*s - 1
    t = (m - 1) % radix
    a = m-t
    coeff = []
    for _ in range(d):
        q, r = divmod(a, B)
        shift = 1 + (q-2) % radix
        x = r + B*shift
        assert x % radix == 1 and B <= x < (radix+1)*B
        coeff.append(x)
        a = q-shift
    assert a % radix == 1 and B <= 3*a <= 3*B
    coeff.append(a)
    assert t + sum(c*B**j for j, c in enumerate(coeff)) == m
    assert not (t and adjust and s % 2)
    return t, coeff, m


def good(p, Y, need):
    got = 0
    for a in range(p+1, Y+1, p):
        if prime(a):
            got += 1
            if got == need(p):
                return True
    return False


def find_triple(c, mod=8, qualify=lambda p: True):
    def pairs(p):
        for q in range(3, c-p, mod):
            r = c-p-q
            if prime(q) and prime(r):
                yield q, r

    best_score = 0
    first = None
    for p in range(3, c-5, mod):
        if not prime(p):
            continue
        score = sum(1 for _ in pairs(p))
        if score > best_score and qualify(p):
            best_score, first = score, p
    if first is None:
        return None
    for q, r in pairs(first):
        if qualify(q) and qualify(r):
            return first, q, r
    return None


@lru_cache(None)
def triple(c, mod):
    out = find_triple(c, mod)
    assert out is not None and sum(out) == c
    assert all(p % mod == 3 and prime(p) for p in out)
    return out


def mul(a, b, m):
    x, y, z, w = a
    r, s, t, v = b
    return tuple(ti % m for ti in (
        x*r - y*s - z*t - w*v, x*s + y*r + z*v - w*t,
        x*t - y*v + z*r + w*s, x*v + y*t - z*s + w*r))


def norm(a, m):
    return sum(x*x for x in a) % m


def power2(v, k, m):
    x, y = 1, 0
    for _ in range(k):
        x, y = (x-y*v) % m, (y+x*v) % m
        v = v*v % m
    return x, y


@lru_cache(None)
def psquares(p):
    w = range(0, isqrt(p)+1) if p % 8 == 7 else [0]
    for d in w:
        for a in range(isqrt(p - d*d)+1):
            for b in range(isqrt(p-d*d-a*a)+1):
                z = p-d*d-a*a-b*b
                c = isqrt(z)
                if c*c == z:
                    return a, b, c, d
    raise AssertionError("Lagrange")


@lru_cache(None)
def dense(x, p, m):
    # Exact cyclic integer coefficients when m is None.
    c = [1] + [0]*(p-1)
    qr = {i*i % p for i in range(1, p)}
    for a in sorted(qr):
        old = c
        c = [x*t-old[j-a] for j, t in enumerate(old)]
        if m is not None:
            c = [v % m for v in c]
    # For p=3 mod 4, -1 is a nonsquare.
    assert p % 4 == 3
    assert all(c[j] == c[1 if j in qr else p-1] for j in range(1, p))
    return c[0], c[1], c[-1]


def cyclic_prime_coeff(x, p, l):
    assert l % p == 1 and prime(l)
    e = (l-1)//p
    z = next(pow(a, e, l) for a in range(1, e+2) if pow(a, e, l) != 1)
    assert z > 1 and pow(z, p, l) == 1
    f0 = pow(x-1, (p-1)//2, l)
    fplus = fminus = 1
    for j in range(1, p):
        if pow(j, (p-1)//2, p) == 1:
            fplus = fplus*(x-pow(z, j, l)) % l
        else:
            fminus = fminus*(x-pow(z, j, l)) % l
    vals = []
    for t in [0, 1, p-1]:
        total = f0
        for j in range(1, p):
            fj = fplus if pow(j, (p-1)//2, p) == 1 else fminus
            total += fj*pow(z, (-j*t) % p, l)
        vals.append(total * pow(p, -1, l) % l)
    return vals


def stream(x, p, m):
    b = 1+m.bit_length()
    K = 4*p*b+8

    def aux():
        l = 1+p
        got = 0
        while got < K:
            if prime(l):
                got += 1
                yield l
            l += p

    total = [0]*3
    low = [0]*3
    modprod = 1
    for l in aux():
        modprod = modprod*l % m
        rl = cyclic_prime_coeff(x, p, l)
        pm, pl = 1, 1
        for r in aux():
            if r != l:
                pm, pl = pm*r % m, pl*r % l
        for j in range(3):
            v = rl[j] * pow(pl, -1, l) % l
            total[j] = (total[j]+v*pm) % m
            low[j] += (32*K*v)//l
    return tuple((total[j] - (low[j]+16*K)//(32*K)*modprod) % m
                 for j in range(3))


def block(v, j, p, m):
    A = power2(v, j, m)
    x = pow(v, 2 << j, m)
    c0, c1, cn = dense(x, p, m)
    u = (2*c0-c1-cn)*pow(2, -1, m) % m
    w = (c1-cn)*pow(2, -1, m) % m
    a, b, c, d = psquares(p)
    assert (u*u+p*w*w) % m == gsum(x, p, m)
    if p % 8 == 3:
        assert d == 0
        z = mul(A+(0, 0), (u, a*w, b*w, c*w), m)
    else:
        z = tuple(u*t % m for t in A) + mul(A+(0, 0), (a*w,b*w,c*w,d*w), m)
    assert norm(z, m) == gsum(v*v, p << j, m)
    return z


def run_cert(m, s, v, k=7, mod=8):
    assert m % 2 and gsum(v*v, s, m) == 0
    d = max(1, ((s-1).bit_length()+k-1)//k)
    t, coeff, a = digits(s, k, d, radix=mod)
    offset = 0
    squares = []

    def append(n, vec):
        nonlocal offset
        assert norm(vec, m) == gsum(v*v, n, m)
        scale = pow(v, 1+offset, m)
        squares.extend(c*scale % m for c in vec)
        offset += n

    for i in range(3):
        if (t >> i) & 1:
            append(1 << i, power2(v, i, m))
    for j, c in enumerate(coeff):
        for p in triple(c, mod):
            append(p << (k*j), block(v, k*j, p, m))
    assert a == offset and (offset+1) % s == 0
    assert norm(squares, m) == m-1
    assert len(squares) <= (12 if mod == 8 else 18)*(d+1)+(0 if s % 2 else 6)
    return len(squares)


def main():
    digit_cases = 0
    tails = set()
    for k in (7, 8, 11):
        for d in range(1, 8):
            B = 1 << k
            for s in list(range(2, min(201, B**d+1))) + [B**d-i for i in range(40)]:
                for adjust, radix in product((False, True), (4, 8)):
                    t, _, _ = digits(s, k, d, adjust=adjust, radix=radix)
                    tails.add(t)
                    digit_cases += 1
    assert tails == set(range(8))
    print("radix identities", digit_cases, "tail values", sorted(tails))

    num = 0
    for m, h in [(8, 2049), (4, 1025)]:
        for c in range(9, h+1, m):
            triple(c, m)
            num += 1
    print("three-prime sums", num)
    count = grown = 0
    for c in range(41, 321, 8):
        # Test the actual no-table choice and its doubling control.
        Y = c
        while True:
            ans = find_triple(c, 8, lambda p: good(p, Y, lambda r: 2*r+1))
            if ans is not None:
                break
            grown += 1
            Y *= 2
        assert sum(ans) == c and all(good(p, Y, lambda r: 2*r+1) for p in ans)
        count += 1
    print("filtered triples", count, "Y doublings", grown)

    crt_count = six_count = 0
    for p, m in [(3, 7*7*3), (7, 29*7), (11, 23*11), (19, 19)]:
        for x in (0, 1, m-1, m//2):
            exact = dense(x, p, None)
            direct = tuple(t % m for t in exact)
            assert direct == dense(x, p, m) == stream(x, p, m)
            crt_count += 1
    for p in (7, 23, 31, 47, 71):
        for v, k in product((0, 1, 2, 5, 9), (0, 1, 3, 11)):
            assert len(block(v, k, p, 7*23*31)) == 6
            six_count += 1
    print("streamed CRT", crt_count, "3 mod 4 six-coordinate blocks", six_count)

    certs = [(m, m, 1) for m in (3, 5, 9, 15, 21, 27, 35, 49, 81, 121, 129, 243, 9*25, 3**10)]
    for m in (9, 13, 15, 21, 25, 27, 35, 45, 49, 63, 65, 77, 91, 133, 169, 175, 225, 441):
        for parity in (0, 1):
            found = next(((m, s, v) for s in range(2+parity, 90, 2)
                         for v in range(2, m//2+1)
                         if v*v % m != 1 and gsum(v*v, s, m) == 0), None)
            if found:
                certs.extend((found, (m, 3*found[1], found[2])))
    # 7, 13, repeated prime overlap, and different orders 3, 5.
    v = next(x for x in range(1, 7*11) if pow(x*x, 3, 7) == 1 and x*x % 7 != 1
             and pow(x*x, 5, 11) == 1 and x*x % 11 != 1)
    certs.append((7*11, 15, v))
    counts = [run_cert(m, s, v) for m, s, v in certs]
    alt = [run_cert(m, s, v, mod=4) for m, s, v in certs[::6]]
    mixed = sum(gcd(v*v-1, m) not in (1, m) for m, s, v in certs)
    assert mixed and any(s % 2 == 0 for m, s, v in certs)
    print("certificates", len(counts), "mod 4 variant", len(alt), "mixed gcd", mixed,
          "even exponents", sum(s % 2 == 0 for m, s, v in certs), "max coordinates", max(counts))

    split = partial = 0
    for m in range(3, 120, 2):
        for w in range(1, m):
            for s in range(3, 30, 2):
                if pow(w, s, m) != 1:
                    continue
                unit = m//gcd(m, pow(w-1, m.bit_length(), m))
                a = gcd(m, gsum(w, s, m))
                assert a % unit == 0 and gcd(unit, m//unit) == 1
                if a > 1:
                    assert gsum(pow(w, s+1, a), s, a) == 0
                    assert pow(w, (s+1)//2, a)**2 % a == w % a
                    split += 1
                    partial += gcd(a, m//a) > 1
    assert partial
    print("odd exponent subblocks", split, "overlap", partial)


if __name__ == "__main__":
    main()
