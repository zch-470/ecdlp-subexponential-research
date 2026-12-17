"""Self-contained exact checks of the arithmetic in span.md. Python 3.10+.

The fixtures use S=Z^G, K=ker(beta mod m), L=K^dual. These are precisely
the lattice data used after choosing an orthonormal basis of a cubic S.
Neither the proof nor the algorithm assumes S cubic.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt
from random import Random

rng = Random(365196)
stats = Counter()


def dot(v, w):
    return sum(x*y for x, y in zip(v, w))


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def tr(A):
    return [list(r) for r in zip(*A)]


def mv(A, x):
    return [dot(r, x) for r in A]


def mm(A, B):
    C = tr(B)
    return [[dot(x, y) for y in C] for x in A]


def scale(A, a):
    return [[a*x for x in row] for row in A]


def add(A, B, c=1):
    return [[x+c*y for x, y in zip(u, v)] for u, v in zip(A, B)]


def mod(A, m):
    return [[x % m for x in row] for row in A]


def invdet(A):
    n = len(A)
    M = [[F(x) for x in r+s] for r, s in zip(A, eye(n))]
    d = F(1)
    for i in range(n):
        k = next(k for k in range(i, n) if M[k][i])
        if i != k:
            M[i], M[k] = M[k], M[i]
            d = -d
        q = M[i][i]
        d *= q
        M[i] = [x/q for x in M[i]]
        for j in range(n):
            if i != j and M[j][i]:
                M[j] = [x-M[j][i]*y for x, y in zip(M[j], M[i])]
    return [row[n:] for row in M], d


def integral(n):
    assert F(n).denominator == 1, n
    return int(n)


def gram(A):
    return [[dot(r, s) for r in A] for s in A]


def gramdet(A):
    return integral(invdet(gram(A))[1])


def bezout(a, b):
    x, y, z, w = 1, 0, 0, 1
    while b:
        q = a//b
        a, b = b, a-q*b
        x, y, z, w = z, w, x-q*z, y-q*w
    return (a, x, y) if a >= 0 else (-a, -x, -y)


def kernel(B, n, modulus=None):
    """A saturated Z-kernel if modulus=None, a congruence kernel otherwise."""
    A = eye(n)
    for b in B:
        if not A:
            break
        for j in range(1, len(A)):
            d, e = dot(A[0], b), dot(A[j], b)
            h, x, y = bezout(d, e)
            if h:
                U, V = A[0], A[j]
                A[0] = [x*a+y*c for a, c in zip(U, V)]
                A[j] = [(-e*a+d*c)//h for a, c in zip(U, V)]
        v = dot(A[0], b)
        if modulus is not None:
            A[0] = [x*(modulus//gcd(v, modulus)) for x in A[0]]
        elif v:
            A.pop(0)
    assert all(dot(b, a) % modulus == 0 if modulus else dot(b, a) == 0
               for a in A for b in B)
    return A


def gs(A):
    B, lengths, mu = [], [], []
    for a in A:
        y = a[:]
        coeff = []
        for b, s in zip(B, lengths):
            q = F(dot(b, a), s)
            coeff.append(q)
            y = [u-q*v for u, v in zip(y, b)]
        B.append(y)
        mu.append(coeff)
        lengths.append(dot(y, y))
    return lengths, mu


def lll(A):
    A = [x[:] for x in A]
    k = 1
    while k < len(A):
        lens, mu = gs(A)
        for j in range(k-1, -1, -1):
            q = round(mu[k][j])
            if q:
                A[k] = [x-q*y for x, y in zip(A[k], A[j])]
                lens, mu = gs(A)
        if lens[k] >= (F(3, 4)-mu[k][k-1]**2)*lens[k-1]:
            k += 1
        else:
            A[k-1], A[k] = A[k], A[k-1]
            k = max(1, k-1)
    return A


def generator(beta, m):
    """w with beta.w=1 modulo m."""
    x = [0]*len(beta)
    g = m
    for j, b in enumerate(beta):
        g, s, t = bezout(g, b)
        x = [s*v for v in x]
        x[j] += t
    assert g == 1 and dot(beta, x) % m == 1
    return x


def projector(B):
    n = len(B[0])
    R, d = invdet(gram(B))
    P = mm(mm(tr(B), R), B)
    assert len(P) == n and P == tr(P) and mm(P, P) == P
    return P, integral(d)


def action(X, beta, m):
    """Action of a self-adjoint integral K-endomorphism on L/K in w,beta/m."""
    n, w = len(beta), generator(beta, m)
    assert X == tr(X) and gcd(m, *beta) == 1 and dot(beta, beta) % m == 0
    S = [[0, 1], [1, dot(beta, beta)//m]]
    K = kernel([beta], n, m)
    for k in K:
        a = [integral(x) for x in mv(X, k)]
        assert dot(a, beta) % m == 0
    def coords(t):
        y = [integral(m*z) for z in mv(X, t)]
        b = dot(y, w) % m
        assert all((z-b*v) % m == 0 for z, v in zip(y, beta))
        a = dot(beta, [(z-b*v)//m for z, v in zip(y, beta)]) % m
        return [a, b]
    A = tr([coords(w), coords([F(b, m) for b in beta])])
    assert mod(mm(S, A), m) == mod(mm(tr(A), S), m)
    return A


def eval_space(B, beta, m):
    """Independent formula chi = d a_V a_{V^perp}/m in the unimodular S."""
    n = len(beta)
    C = kernel(B, n)
    P, d = projector(B)
    assert gramdet(C) == d  # B was primitive
    a = m//gcd(m, *mv(B, beta))
    b = m//gcd(m, *mv(C, beta))
    chi = integral(F(d*a*b, m))
    K1 = mm(kernel([mv(B, beta)], len(B), m), B)
    K2 = mm(kernel([mv(C, beta)], len(C), m), C)
    assert gramdet(K1) == d*a*a and gramdet(K2) == d*b*b
    if a == m:
        assert gramdet(K2) <= chi*chi
        stats["contains T"] += 1
    X = scale(P, chi)
    A = action(X, beta, m)
    assert mod(mm(A, A), m) == mod(scale(A, chi), m)
    if gcd(chi, m) > 1:
        stats["nonunit degree"] += 1
        return chi, None, a
    E = mod(scale(A, pow(chi, -1, m)), m)
    assert mod(mm(E, E), m) == E
    if E == eye(2):
        assert a == m and b == 1 and d == chi
        stats["rank two"] += 1
    stats["integral projectors"] += 1
    return chi, E, a


def space_tests():
    for m in (3, 5, 7, 9, 15, 25, 35, 49, 65, 77, 121, 125):
        a, b = next((a, b) for a, b in product(range(m), repeat=2)
                    if (a*a+b*b+1) % m == 0)
        beta = [1, 0, a, b]
        for _ in range(5):
            F0 = eye(4)
            for _ in range(3):
                i, j = rng.sample(range(4), 2)
                c = rng.choice((-2, -1, 1, 2))
                F0[i] = [x+c*y for x, y in zip(F0[i], F0[j])]
            data = {0: (1, scale(eye(2), 0), 1)}
            for s in range(1, 16):
                B = [v for i, v in enumerate(F0) if (s >> i) & 1]
                data[s] = eval_space(B, beta, m)
            for i, j in product(range(16), repeat=2):
                assert data[i | j][0]*data[i & j][0] <= data[i][0]*data[j][0]
                stats["degree inequalities"] += 1
                E, G = data[i][1], data[i | j][1]
                if E is not None and G is not None:
                    assert mod(mm(G, E), m) == E
                    stats["image inclusions"] += 1


def rank_one_and_split():
    for a, b in ((1, 2), (2, 3), (3, 4), (5, 6), (4, 7), (11, 2), (12, 5)):
        m = a*a+b*b
        beta = [1, (-a*pow(b, -1, m)) % m]
        h, E, s = eval_space([[a, b]], beta, m)
        k, D, t = eval_space([[-b, a]], beta, m)
        assert h == k == s == t == 1
        assert mod(add(E, D), m) == eye(2)
        for J in (E, D):
            assert (J[0][0]+J[1][1]) % m == 1
            assert gcd(J[1][0], m) == 1  # w and this anisotropic line span
            stats["rank-one lines"] += 1
    # Both individual images have rank zero somewhere and two elsewhere.
    # A central idempotent trace gcd must split these moduli.
    for p, q in ((5, 13), (25, 17), (125, 169), (289, 65)):
        m = p*q
        x = next(i for i in range(p) if (i*i+1) % p == 0)
        y = next(i for i in range(q) if (i*i+1) % q == 0)
        beta = [q, x*q, p, y*p]
        for C, c in ((eye(4)[:2], p), (eye(4)[2:], q)):
            h, E, a = eval_space(C, beta, m)
            assert h == 1 and a == c
            assert mod(E, c) == eye(2) and mod(E, m//c) == scale(eye(2), 0)
            assert gcd(E[0][0]+E[1][1]-2, m) == c
            stats["central gcd"] += 1


def block(A, B, C, D):
    return [a+b for a, b in zip(A, B)] + [c+d for c, d in zip(C, D)]


def comm(A, B):
    return add(mm(A, B), mm(B, A), -1)


def center_tests():
    # M_2(Q(sqrt(2))) represented by 2x2 blocks with scalar matrix R^2=2.
    # Rational central projection 1/2 on a rank-one idempotent. Each
    # reduction R -> +/-r can vary by prime power without changing rank.
    I, O = eye(2), scale(eye(2), 0)
    R = [[1, 1], [1, -1]]
    assert mm(R, R) == scale(I, 2)
    E11, E12 = block(I, O, O, O), block(O, I, O, O)
    for a, b in product(range(-2, 3), repeat=2):
        X = add(scale(I, a), scale(R, b))
        U, d = invdet(add(I, mm(X, X)))
        Y, Z = mm(X, U), mm(mm(X, X), U)
        P = block(U, Y, Y, Z)
        assert mm(P, P) == P == tr(P)
        T = add(U, scale(I, F(1, 2)), -1)
        # diag(T,-T)=[E12,T E21], [[0,Y],[Y,0]]=[E11,[[0,Y],[-Y,0]]]
        A = comm(E12, block(O, O, T, O))
        B = comm(E11, block(O, Y, scale(Y, -1), O))
        assert P == add(scale(eye(4), F(1, 2)), add(A, B))
        for m in (17, 41, 289, 697, 11849):
            if gcd(m, integral(d)) != 1:
                continue
            for r in range(m):
                if (r*r-2) % m:
                    continue
                def ev(Q):
                    q = Q[0][0] + (r-1)*Q[0][1]
                    return q.numerator*pow(q.denominator, -1, m) % m
                M = [[ev(U), ev(Y)], [ev(Y), ev(Z)]]
                assert mod(mm(M, M), m) == M
                assert (M[0][0]+M[1][1]) % m == 1
                stats["quadratic center reductions"] += 1


def four(b):
    for x in range(isqrt(b)+1):
        for y in range(isqrt(b-x*x)+1):
            for z in range(isqrt(b-x*x-y*y)+1):
                s = b-x*x-y*y-z*z
                w = isqrt(s)
                if w*w == s:
                    return x, y, z, w
    raise AssertionError(b)


def lll_flag():
    # Synthetic hidden ray pair on a tilted small plane from a rational
    # Householder transformation of the first two coordinate axes.
    for m in (101, 125, 169, 289, 377, 625, 1009, 1229, 2009):
        roots = [x for x in range(m) if (x*x+1) % m == 0]
        if not roots:
            continue
        for v in ([1, 1, 1, 0], [1, 2, 1, 1], [2, 1, 1, 1, 1, 0]):
            G, r = len(v), 2
            D = dot(v, v)
            if gcd(D, m) > 1:
                continue
            B = add(scale(eye(G), D), [[x*y for x in v] for y in v], -2)
            assert gram(B) == scale(eye(G), D**2)
            for x in roots[:2]:
                beta = [u+x*w for u, w in zip(B[0], B[1])]
                assert gcd(m, *beta) == 1 and dot(beta, beta) % m == 0
                K = kernel([beta], G, m)
                A = lll(K)[:G-r]
                assert gramdet(A) <= 2**(G*G)*gramdet(B[r:])
                U = lll(kernel(A, G))
                C = kernel(U, G)
                d = gramdet(U)
                assert d == gramdet(C)
                h = isqrt(gramdet(A)//d)
                assert h*h*d == gramdet(A)
                if gcd(h*d, m) > 1:
                    stats["flag nonunit"] += 1
                    continue
                assert all(dot(z, beta) % m == 0 for z in C)
                P = gram(U)
                A0, _ = invdet(P)
                u = [s.numerator*pow(s.denominator, -1, m) % m
                     for s in mv(A0, mv(U, beta))]
                assert gcd(m, *u) == 1 and mod([mv(tr(U), u)], m) == mod([beta], m)
                a = P[0][0]
                z0, z1 = dot(P[0], u), d*u[1]
                assert F(z0*z0, a)+F(z1*z1, a*d) == dot(u, mv(P, u))
                if gcd(a, m) > 1:
                    stats["flag nonunit"] += 1
                    continue
                out = []
                for z, b in ((z0, a), (z1, a*d)):
                    out.extend(y*z*pow(b, -1, m) % m for y in four(b))
                assert dot(out, out) % m == 0 and gcd(m, *out) == 1
                if any(t and gcd(t, m) > 1 for t in out):
                    stats["flag split"] += 1
                else:
                    i = next(i for i, t in enumerate(out) if t)
                    den = pow(out.pop(i), -1, m)
                    assert (1+dot(out, out)*den*den) % m == 0
                    stats["flag negative norms"] += 1


if __name__ == "__main__":
    assert __debug__
    space_tests()
    rank_one_and_split()
    center_tests()
    lll_flag()
    assert stats["central gcd"] and stats["flag negative norms"]
    print(dict(stats))
    print("PASS")

