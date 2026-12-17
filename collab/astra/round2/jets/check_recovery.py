"""Exact matrix, bounded projection and support tests for recovery.md.

Python 3.10+, stdlib and the adjacent check025.py. The ray test provides a
synthetic rank oracle from a complete short-shell enumeration. It is separate
from the actual level-four evaluation tests of check_rank.py.
"""
from collections import Counter
from itertools import product
from math import gcd, isqrt, lcm
from random import Random
from check025 import dot, sq, sphere, oct_left

rng = Random(20261217)
counts = Counter()


def eye(n, a=1):
    return [[a * int(i == j) for j in range(n)] for i in range(n)]


def transpose(A):
    return [list(row) for row in zip(*A, strict=True)]


def mm(A, B, M):
    cols = transpose(B)
    return [[dot(x, y) % M for y in cols] for x in A]


def ax(A, a, M):
    return [[a * x % M for x in row] for row in A]


def add(A, B, M):
    return [[(x + y) % M for x, y in zip(u, v, strict=True)]
            for u, v in zip(A, B, strict=True)]


def join(A, B):
    return [list(u) + list(v) for u, v in zip(A, B, strict=True)]


def check_multiplier(A, a, M):
    assert mm(A, transpose(A), M) == eye(len(A), a % M)
    assert mm(transpose(A), A, M) == eye(len(A), a % M)


def greedy(M):
    z = M - 1
    out = []
    while z:
        out.append(isqrt(z))
        z -= out[-1] ** 2
    assert len(out) <= (M.bit_length() - 1).bit_length() + 3
    return out


class Split(Exception):
    pass


def unit_or_zero(x, M):
    if x % M and (d := gcd(x, M)) != 1:
        assert 1 < d < M
        raise Split(d)


def sim(v, M):
    n = len(v)
    a = sq(v) % M
    unit_or_zero(a, M)
    if not a:
        counts["zero child"] += 1
        return eye(n, 0)
    if n == 1:
        return [[v[0] % M]]
    u, w = v[:n//2], v[n//2:]
    A, B = sim(u, M), sim(w, M)
    if not sq(w) % M or not sq(u) % M:
        T = A if sq(u) % M else B
        C = join(T, eye(n//2, 0)) + join(eye(n//2, 0), T)
    else:
        Binv = ax(transpose(B), pow(sq(w), -1, M), M)
        D = mm(mm(Binv, A, M), B, M)
        C = join(A, B) + join(ax(transpose(B), -1, M), transpose(D))
    check_multiplier(C, a, M)
    return C


def top(v, M):
    n = len(v) // 2
    a = sq(v[:n]) % M
    if not a:
        i, j, a = next((i, j, z) for i in range(n) for j in range(n, 2*n)
                       if (z := (v[j]**2 - v[i]**2) % M))
        v[i], v[j] = v[j], v[i]
        counts["top swap"] += 1
    assert a == sq(v[:n]) % M and a
    unit_or_zero(a, M)
    A, B = sim(v[:n], M), sim(v[n:], M)
    return mm(A, ax(transpose(B), pow(-a, -1, M), M), M)


def negative(entries, M):
    G = max(4, 1 << len(entries).bit_length())
    v = [1, *entries] + [0] * (G - len(entries) - 1)
    assert sq(v) % M == 0 and M > 1 and M % 2
    try:
        out = top(v, M)
    except Split as exc:
        d, = exc.args
        counts["gcd split"] += 1
        e = M // d
        while (g := gcd(e, d)) > 1:
            e //= g
        out, s = negative(entries, d), d
        while s < M // e:
            s = gcd(s*s, M//e)
            E = add(eye(G//2), mm(out, transpose(out), s), s)
            out = mm(add(eye(G//2), ax(E, pow(2, -1, s), s), s), out, s)
            check_multiplier(out, -1, s)
            counts["matrix lift"] += 1
        if e > 1:
            B = negative(entries, e)
            out = add(ax(out, e * pow(e, -1, s), M),
                      ax(B, s * pow(s, -1, e), M), M)
            counts["CRT split"] += 1
    check_multiplier(out, -1, M)
    return out


def pencil(R, m):
    h = len(R)
    S = [[(1 - 2*(i % 2))*int(j == (i ^ 1)) for j in range(h)] for i in range(h)]
    E = join(eye(h), R)
    D = ax(join(eye(h), ax(R, -1, m)), pow(2, -1, m), m)
    F = mm(S, D, m)
    assert mm(E, transpose(D), m) == eye(h)
    assert mm(E, transpose(E), m) == mm(F, transpose(F), m) == eye(h, 0)
    assert mm(E, transpose(F), m) == ax(transpose(S), 1, m)
    return E, F


def test_init():
    for M in list(range(3, 1000, 2)) + [
        3**7*5**3, 11**8, 17**4*23**3, 2**49-1, 2**203+1, 2**597+123
    ]:
        v = greedy(M)
        C = negative(v, M)
        pencil(C, M)
        counts["greedy"] += 1
    # Isotropic child with actual nonzero entries, proper nonunit split, swap.
    for M, v in [(3, [1, 1, 1, 1]),
                 (3, [1]*5),
                 (15, [1]*14 + [0]*5),
                 (31, [1]*61),
                 (5, [2, 1, 2])]:
        if (1 + sq(v)) % M:
            v += [1] * ((-1-sq(v)) % M)
        T = negative(v, M)
        pencil(T, M)
        counts["padded G=" + str(2*len(T))] += 1
    for key in ("top swap", "gcd split", "matrix lift", "CRT split", "zero child",
                "padded G=32", "padded G=64"):
        assert counts[key] > 0, key
    print("Pfister", dict(counts))


def canonical(v, p):
    a = next(x for x in v if x % p)
    return tuple(x * pow(a, -1, p) % p for x in v)


def rank(rows, p):
    pivots = {}
    for raw in rows:
        u = [x % p for x in raw]
        while any(u):
            i = next(i for i, x in enumerate(u) if x)
            if i not in pivots:
                pivots[i] = canonical(u, p)
                break
            u = [(x - u[i]*y) % p for x, y in zip(u, pivots[i], strict=True)]
    return len(pivots)


def graph(R, x, m):
    # The first half I+(x/2)S is invertible for the chosen fixtures.
    E, F = pencil(R, m)
    U = add(E, ax(F, x, m), m)
    h = len(R)
    T = [u[:h] for u in U]
    a = (1 + (x*pow(2, -1, m))**2) % m
    check_multiplier(T, a, m)
    inv = ax(transpose(T), pow(a, -1, m), m)
    V = mm(inv, U, m)
    assert [u[:h] for u in V] == eye(h)
    check_multiplier([u[h:] for u in V], -1, m)
    return [u[h:] for u in V], E[0], F[0]


def rays(R, m, bound):
    """All directions norm m (bound 1) or 2m in root-only fixtures.

    For bound=2 the fixtures have no unit vector. In either case a solution
    of the first nonzero norm uses the unique centered second half.
    """
    cols = transpose(R)
    out = []
    for v in sphere(bound*m, len(R)):
        if not any(v) or next(z for z in v if z) < 0:
            continue
        y = tuple((dot(v, a)+m//2) % m - m//2 for a in cols)
        z = v + y
        assert sq(z) % m == 0 and sq(z) >= bound*m
        if sq(z) == bound*m:
            assert gcd(*z) == 1
            out.append(z)
    return out


def simulated_lists(vs, s):
    # Shuffled projective rays. Tags are used ONLY by the mixed-support
    # membership predicate below and for assertions against the truth.
    p = {canonical(z, s): i for i, z in enumerate(vs)}
    assert len(p) == len(vs)
    order = list(p)
    rng.shuffle(order)
    return [tuple(x*t % s for x in v)
            for v, t in zip(order, (rng.randrange(1, s) for _ in order))], p


def recover(vs, e, f, M, primes, bound):
    L = lcm(*range(1, bound+1))
    N = 1
    prev = None
    cards = len(vs)
    for s in primes:
        assert M % s and s > bound
        zs, tags = simulated_lists(vs, s)
        if prev is None:
            anchor_tags = [tags[canonical(z, s)] for z in zs]
            prev = [[0]*(len(e)**2) for _ in zs]
        else:
            # Single query model: given two rays, only equality of the
            # hidden rational directions can be detected by the mixed test.
            labels = [tags[canonical(z, s)] for z in zs]
            matches = [[i for i in range(cards) if a == labels[i]] for a in anchor_tags]
            assert all(len(v) == 1 for v in matches)
            counts["mixed predicates"] += cards**2
            zs = [zs[b[0]] for b in matches]
        for z, row in zip(zs, prev, strict=True):
            r = M * L * pow(sq(z), -1, s) % s
            for j, (x, y) in enumerate(product(z, repeat=2)):
                row[j] += N * ((r*x*y - row[j])*pow(N, -1, s) % s)
        N *= s
    assert N > 2*M*L
    m0 = None
    us = set()
    for row in prev:
        u = [(z+N//2) % N - N//2 for z in row]
        m = M // gcd(M, *u)
        if m0 is None:
            m0 = m
        assert m == m0
        # A nonzero row is also a nonzero column because the matrix is symmetric.
        i = next(i for i, v in enumerate(u) if v) // len(e)
        vec = u[i*len(e):(i+1)*len(e)]
        c = gcd(*vec)
        t = tuple(z//c for z in vec)
        assert next(z for z in t if z) > 0
        us.add(t)
        assert u == [M*L*i*j//sq(t) for i, j in product(t, repeat=2)]
    assert us == set(vs)
    # Bezout recovery using only the reconstructed rows.
    a, b = m0, 0
    for v in us:
        c = dot(v, f)
        d = -dot(v, e)
        g = gcd(a, c)
        h = pow(c//g, -1, a//g) if a != g else 0
        t = (g - h*c)//a
        assert a*t + h*c == g
        a, b = g, (t*b + h*d) % m0
    assert a == 1
    counts["CRT rows"] += len(us)
    return m0, b


def test_recover():
    P = [[int(a != b) if min(a, b) == -1 else
          (0 if a == b else 1 if (a-b) % 5 in (1, 4) else -1)
          for a in range(-1, 5)] for b in range(-1, 5)]
    fixtures = [
        (3, 2, P, 2, 132),
        (3, 2, oct_left((1,)*8), 2, 112),
        (5, 2, oct_left((1,)*6+(2, 2)), 2, 112),
        (7, 2, oct_left((1,)*4+(2,)*4), 2, 112),
    ]
    for m in [15, 21, 25, 35, 45, 49, 65, 75]:
        a, b = next((u, v) for u, v in product(range(m), repeat=2)
                    if (1+u*u+v*v) % m == 0)
        for x in [2, 3, 5, 9]:
            if gcd(x*x+4, m) == 1:
                fixtures.append((m, x, [[a, b], [-b, a]], 1, 4))
    for m, x, R, bound, size in fixtures:
        C, e, f = graph(R, x, m)
        vs = rays(C, m, bound)
        assert len(vs) == size
        assert rank(vs, 101) == len(e)
        assert all(dot(v, e) % m == -x * dot(v, f) % m for v in vs)
        # A noncoprime annihilator multiplier and several matching primes.
        M = m*m*3
        assert recover(vs, e, f, M, [101, 103, 107], bound) == (m, x % m)
        if bound == 2:
            print("nonsplit G, m, M, norm, rays", len(e), m, M, bound, len(vs))
    print("support cases", len(fixtures), "CRT rows", counts["CRT rows"],
          "mixed predicates", counts["mixed predicates"])


if __name__ == "__main__":
    assert __debug__
    test_init()
    test_recover()
    print("PASS")

