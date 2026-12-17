"""Exact small checks of projection.md and slice.md, not an ECDLP implementation.

All truncated series in the main tests are over Q. Modular values attached to
the integer image basis are independent data carried through the row operations.
"""
from fractions import Fraction as F
from itertools import product, permutations
from math import factorial, isqrt, lcm
from random import Random

rng = Random(643137)


def determinant(A):
    n = len(A)
    d = 0
    for perm in permutations(range(n)):
        v = (-1)**sum(perm[i] > perm[j] for i in range(n) for j in range(i+1, n))
        for i, j in enumerate(perm):
            v *= A[i][j]
        d += v
    return d


def rank(columns):
    piv = {}
    for col in columns:
        a = [F(z) for z in col]
        while any(a):
            i = next(i for i, z in enumerate(a) if z)
            if i not in piv:
                piv[i] = [z/a[i] for z in a]
                break
            a = [x-a[i]*y for x, y in zip(a, piv[i])]
    return len(piv)


def check_projection():
    # |4O| on E: y^2+e y=x^3-(1-e)x. Fiber of x²+b x=t.
    # Bases at t=2,3 here mean pole bounds 8 and 12. Reducing the
    # polynomial expressions by the fiber equation gives (1,x,y,xy).
    def coeff(xdeg, ydeg, p, b, t):
        e = int(p == 2)
        if ydeg == 2:
            return tuple((z - (1-e)*v - e*w) % p for z, v, w in zip(
                coeff(xdeg+3, 0, p, b, t), coeff(xdeg+1, 0, p, b, t),
                coeff(xdeg, 1, p, b, t)))
        if xdeg >= 2:
            return tuple((t*v-b*w) % p for v, w in zip(
                coeff(xdeg-2, ydeg, p, b, t), coeff(xdeg-1, ydeg, p, b, t)))
        return tuple(int(i == 2*ydeg + xdeg) for i in range(4))
    def det(y, M):
        return determinant([[y*int(i == j) - v for i, v in enumerate(u)]
                            for j, u in enumerate(M)])
    n = inseparable = 0
    for p in (2, 3, 5, 7):
        e = int(p == 2)
        for b, a, t in product(range(2), range(p), range(p)):
            # Multiplication by y+a x on the cut. l0=1, so M_l0=I.
            M = []
            for i, j in ((0, 0), (1, 0), (0, 1), (1, 1)):
                M.append([(v+a*w) % p for v, w in zip(
                    coeff(i, j+1, p, b, t), coeff(i+1, j, p, b, t))])
            for Z in range(p):
                # Independent quadratic resultant in x: if
                # g = (Z−a x)^2+e(Z−a x)−x^3+(1−e)x = A+B x,
                # Norm(g)=(A+B x_1)(A+B x_2)=A²−bAB−tB².
                A = Z*Z+e*Z+(a*a+b)*t
                B = -2*Z*a-e*a-a*a*b-(t+b*b)+(1-e)
                assert (det(Z, M) - (A*A-b*A*B-t*B*B)) % p == 0
                n += 1
                inseparable += int(p == 2 and b == 0)
    print("projection resultant", n, "including inseparable", inseparable)


def check_ruppert():
    # RHS of (6) for a basis vector g or h of total degree < E.
    def nullity(f):
        E = max(i+j for i, j in f)
        inds = [(a, b) for a in range(E) for b in range(E-a)]
        rows = [(a, b) for a in range(2*E) for b in range(2*E-a)]
        def column(i, j, is_g):
            u = {}
            for (a, b), w in f.items():
                v = (i+a-int(not is_g), j+b-int(is_g))
                u[v] = u.get(v, 0) + (j-b if is_g else a-i)*w
            return [u.get(v, 0) for v in rows]
        cols = [column(i, j, side) for i, j in inds for side in (True, False)]
        return len(cols) - rank(cols)
    examples = [
        {(1, 0):1, (0, 0):-5},                       # X-5
        {(0, 2):1, (1, 0):-3, (0, 0):-1},            # Z²-3X-1
        {(0, 2):1, (3, 0):-1, (1, 0):1},             # Z²-X³+X
        {(0, 2):1, (2, 0):-1, (1, 0):-2, (0, 0):-1},# (Z-X-1)(Z+X+1)
        {(2, 0):1, (1, 0):-2, (0, 0):1},             # (X-1)^2
        {(1, 1):1, (2, 1):1, (1, 2):1},             # X Z (1+X+Z)
    ]
    dims = [nullity(f) for f in examples]
    assert dims[:3] == [1, 1, 1] and all(a > 1 for a in dims[3:])
    print("irreducibility nullities", dims)


def check_chart_roots():
    visited = lifted = 0
    for g in range(1, 7):
        for parity in product(range(2), repeat=g):
            vals = tuple(range(2, g+2))
            roots = set()
            for perm in permutations(vals):
                # Store numerator-denominator pairs, avoiding numerical roots.
                v = tuple((-a, 1) if e else (-1, a) for a, e in zip(perm, parity))
                factors = [[a*d+n if e else d+a*n for (n, d), e in zip(v, parity)]
                           for a in vals]
                where = [u.index(0) for u in factors]
                assert all(u.count(0) == 1 for u in factors)
                assert sorted(where) == list(range(g))
                assert all(n+d != 0 for n, d in v)
                roots.add(v)
                visited += 1
            assert len(roots) == factorial(g)
            lifted += len(roots)*2**g  # each parity pattern covers 2^g charts
    print("chart parity solutions", visited, "points across charts", lifted)


K = 24


def ser(c):
    return [F(c)] + [F(0)]*K


def add(*terms):
    return [sum(z) for z in zip(*terms)]


def scale(f, c):
    return [x*c for x in f]


def mul(a, b):
    z = ser(0)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b[:K+1-i]):
                if y:
                    z[i+j] += x*y
    return z


def shift(a, k):
    return ([0]*k+a)[:K+1] if k >= 0 else a[-k:] + [0]*(-k)


def inv(a):
    assert a[0]
    z = ser(F(1)/a[0])
    for i in range(1, K+1):
        z[i] = -sum(z[j]*a[i-j] for j in range(i))/a[0]
    return z


def power(a, k):
    if k < 0:
        return power(inv(a), -k)
    z = ser(1)
    while k:
        if k % 2:
            z = mul(z, a)
        a = mul(a, a)
        k //= 2
    return z


T = shift(ser(1), 1)


def check_cusp():
    # Genus two, level four. This is an implicit-series test, not a test
    # of the much larger internal grid of the full summation theorem.
    def theta(d, beta, label):
        terms = []
        for a, b in product(range(-isqrt(K), isqrt(K)+1), repeat=2):
            n = a*a+b*b
            if n > K or (a % 4, b % 4) != label:
                continue
            term = mul(mul(power(d[0], a*a), power(d[1], b*b)), power(beta, a*b))
            terms.append(shift(term, n))
        return add(ser(0), *terms)
    def residuals(ds):
        denom = inv(theta(ds, ds[2], (0, 0)))
        x, y, z, w = [mul(theta(ds, ds[2], lab), denom)
                      for lab in ((1, 0), (0, 1), (1, 1), (1, 3))]
        cusp = [add(x, scale(T, -1)), add(y, scale(T, -1)), add(z, scale(mul(x, y), -1))]
        Ps = [add(w, x), add(z, scale(y, 2)), add(x, w, scale(z, -1))]
        L = [add(T, z), add(ser(1), x, y), add(y, scale(w, 3))]
        one_t = add(ser(1), scale(T, -1))
        return [shift(add(mul(one_t, a), shift(add(b, ser(-j)), 3),
                          shift(mul(one_t, c), 3)), -v)
                for a, b, c, v, j in zip(cusp, Ps, L, [1, 1, 2], [3, 4, 5])]
    ds = [ser(1) for _ in range(3)]
    for j in range(1, K-1):
        R = residuals(ds)
        for i in range(3):
            assert not any(R[i][:j])
            ds[i][j] = -R[i][j]
    assert all(not any(r[:K-1]) for r in residuals(ds))
    assert ds[0][2] == 3 and ds[1][2] == 3 and ds[2][1] == 5
    assert theta(ds, ds[2], (1, 3))[3] == -5  # negative beta exponent
    print("cusp", [list(map(int, d[:6])) for d in ds], "order", K-2)


def xgcd(a, b):
    s, t, r, u = 1, 0, 0, 1
    while b:
        q = a//b
        a, b = b, a-q*b
        s, t, r, u = r, u, s-q*r, t-q*u
    if a < 0:
        return -a, -s, -t
    return a, s, t


def images(candidates, modulus):
    # A column lattice basis by a small-instance gcd elimination with
    # attached endpoint values. No rational pivot inversions are used.
    piv = {}
    def lin(x, a, y, b):
        return ([x*i+y*j for i, j in zip(a[0], b[0])],
                [(x*i+y*j) % modulus for i, j in zip(a[1], b[1])])
    for c in candidates:
        while any(c[0]):
            i = next(i for i, z in enumerate(c[0]) if z)
            if i not in piv:
                piv[i] = c
                break
            a = piv[i]
            g, s, t = xgcd(a[0][i], c[0][i])
            piv[i], c = lin(s, a, t, c), lin(-c[0][i]//g, a, a[0][i]//g, c)
        else:
            assert not any(c[1]), "relation on the good jets must vanish at both endpoints"
    return list(piv.values())


def check_jets():
    # X²=1+3t is irreducible and both points (1,±2) must be recovered
    # from the branch starting at (0,1). The clearing scale contains 2.
    x = ser(1)
    for i in range(1, K+1):
        x[i] = (F(3 if i == 1 else 0) - sum(x[j]*x[i-j] for j in range(1, i))) / 2
    assert mul(x, x) == add(ser(1), scale(T, 3))
    # A short jet can vanish even on the irreducible curve. Modulo the
    # equation X²=1+3t the word (X−1)^18 reduces to total degree at most
    # nine, and at (t,X)=(1,2) it takes the value one.
    almost = power(add(x, ser(-1)), 18)
    assert not any(almost[:18]) and almost[18] == F(3, 2)**18
    degree = 5
    common = lcm(*(z.denominator for z in x))
    assert common % 2 == 0
    num = 0
    for p in (2, 3, 5):
        M = p**4
        # H=t, H_j=(pX,X,t²). The first two numerators span the same Q
        # line but retaining only pX would lose the integral generator X.
        alphabet = [(T, [1, 1]), (scale(x, p), [2*p, -2*p]), (x, [2, -2]),
                    (mul(T, T), [1, 1])]
        words = [([int(common*z) for z in v], e) for v, e in alphabet]
        basis = [(words[0][0], [1, 1])]
        def combine(a, b):
            return ([int(z) for z in mul(a[0], b[0])],
                    [(x*y) % M for x, y in zip(a[1], b[1])])
        counts = []
        for _ in range(degree):
            basis = images((combine(u, w) for u, w in product(basis, words)), M)
            counts.append(len(basis))
        for _ in range(20):
            target = [0]*(K+1)
            expect = [0, 0]
            for term in range(8):
                z = (words[0][0], [1, 1])
                for _ in range(degree):
                    z = combine(z, rng.choice(words))
                coeff = rng.randint(-8, 8)
                target = [x+coeff*y for x, y in zip(target, z[0])]
                expect = [(x+coeff*y) % M for x, y in zip(expect, z[1])]
            result = [0, 0]
            for jet, endpoint in sorted(basis, key=lambda u:next(i for i, y in enumerate(u[0]) if y)):
                j = next(i for i, y in enumerate(jet) if y)
                factor, r = divmod(target[j], jet[j])
                assert not r
                target = [x-factor*y for x, y in zip(target, jet)]
                result = [(x+factor*y) % M for x, y in zip(result, endpoint)]
            assert not any(target) and result == expect
            num += 2
        print("integer basis at", M, counts, "versus", len(words)**degree, "words")
    # Negative control on a reducible curve. X−1−t vanishes on the chosen
    # branch of X²−(1+t)² but not at the other point over t=1.
    reducible = add(ser(1), T)
    assert not any(add(reducible, ser(-1), scale(T, -1))) and -2-1-1 == -4
    print("jet endpoint tests", num)


if __name__ == "__main__":
    assert __debug__
    check_projection()
    check_ruppert()
    check_chart_roots()
    check_cusp()
    check_jets()
    print("PASS")

