"""Exact Hilbert-rank witnesses in characteristics 2, 3 and 419.

The last fixture uses the nonsplit principal variety of D12^+. It constructs
level-4 sections by descent of products of level-16 eigensections on E^12.
They are an independent source of level-4 values, not the summation engine.
Run with Python 3.10+ and assertions enabled. No nonstdlib dependencies.
"""
from functools import lru_cache
from itertools import product
from random import Random
rng = Random(8848)


def field(p):
    """Polynomial-basis finite fields, with exhaustive log-table checks."""
    if p in (2, 3):
        q = p**8
        # Choose X^8 = rel with X primitive by checking the entire cycle.
        # A quotient in which X generates every nonzero element is a field.
        def trial(rel):
            exp = []
            z = 1
            while len(exp) < q-1:
                exp.append(z)
                t, z = divmod(p*z, q)
                for _ in range(t):
                    z = add(z, rel)
                if z == 1:
                    break
            return exp if z == 1 and len(set(exp)) == q-1 else None

        if p == 2:
            def add(x, y):
                return x ^ y
        else:
            small = [[sum(((x//3**j + y//3**j) % 3)*3**j for j in range(4))
                      for y in range(81)] for x in range(81)]
            def add(x, y):
                return small[x % 81][y % 81] + 81*small[x//81][y//81]
        exp = next(v for c in range(1, q) if c % p and (v := trial(c)))
    else:
        assert p == 419 and p % 4 == 3
        q = p**2
        def add(x, y):
            return (x+y) % p + p*((x//p + y//p) % p)
        def trial(a):
            # Multiplication by a+i in F_p[i].
            x, y = 1, 0
            exp = []
            while len(exp) < q-1:
                exp.append(x + p*y)
                x, y = (x*a-y) % p, (x+y*a) % p
                if (x, y) == (1, 0):
                    break
            return exp if (x, y) == (1, 0) and len(exp) == q-1 else None
        exp = next(v for a in range(1, p) if (v := trial(a)))
    assert set(exp) == set(range(1, q))
    log = [None]*q
    for i, z in enumerate(exp):
        log[z] = i
    exp = exp + exp
    def mul(x, y):
        return exp[log[x]+log[y]] if x and y else 0
    def inv(x):
        assert x
        return exp[q-1-log[x]]
    def neg(x):
        return mul(p-1, x)
    def diff(x, y):
        return add(x, neg(y))
    def total(v):
        x = 0
        for y in v:
            x = add(x, y)
        return x
    def multiply(v):
        x = 1
        for y in v:
            x = mul(x, y)
        return x
    def power(x, n):
        return exp[log[x]*n % (q-1)] if x else int(n == 0)
    for _ in range(100):
        x, y, z = (rng.randrange(q) for _ in range(3))
        assert mul(x, add(y, z)) == add(mul(x, y), mul(x, z))
    return q, add, mul, inv, neg, diff, total, multiply, power


def curve(p):
    """E: y²+y=x³ at 2, and y²=x³−x at odd p."""
    q, add, mul, inv, neg, diff, total, multiply, power = field(p)
    N = {2: 15, 3: 80, 419: 420}[p]
    e = int(p == 2)
    def left(y):
        return add(mul(y, y), y if e else 0)
    def right(x):
        return diff(power(x, 3), 0 if e else x)
    roots = {left(y): y for y in range(q)}
    def plus(P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        x, y = P
        z, w = Q
        if x == z:
            if y != w or not (e or y):
                return None
            if e:
                t = mul(x, x)
            else:
                t = mul(diff(mul(3 % p, mul(x, x)), 1), inv(add(y, y)))
        else:
            t = mul(diff(w, y), inv(diff(z, x)))
        h = diff(mul(t, t), add(x, z))
        k = diff(mul(t, diff(x, h)), add(y, e))
        assert left(k) == right(h)
        return h, k
    def times(P, k):
        assert k >= 0
        Q = None
        while k:
            if k % 2:
                Q = plus(Q, P)
            P = plus(P, P)
            k //= 2
        return Q
    def torsion(m):
        assert N % m == 0
        v = None
        for x in range(q):
            if (z := right(x)) not in roots:
                continue
            T = times((x, roots[z]), N//m)
            row = [times(T, i) for i in range(m)]
            assert times(T, m) is None
            if len(set(row)) != m:
                continue
            if v is None:
                v = row
                continue
            grid = [plus(a, b) for a in v for b in row]
            if len(set(grid)) == m*m:
                return grid
        raise AssertionError("No torsion basis")
    def span(columns):
        piv = {}
        for col in columns:
            a = col
            while any(a):
                i = next(i for i, z in enumerate(a) if z)
                if i not in piv:
                    t = inv(a[i])
                    piv[i] = [mul(z, t) for z in a]
                    break
                t = a[i]
                a = [diff(x, mul(t, y)) for x, y in zip(a, piv[i], strict=True)]
        return list(piv.values())

    def split():
        def F(P):
            if P is None:
                return (0, 0, 0, 1)
            x, y = P
            return (1, x, y, mul(x, x))
        pts = torsion(5)
        report = []
        for a, b in [(1, i) for i in range(5)] + [(0, 1)]:
            coords = [[mul(x, y) for x, y in product(F(times(T, a)), F(times(T, b)))]
                      for T in pts]
            cols = list(zip(*coords))
            first = span(cols)
            second = span(([mul(x, y) for x, y in zip(u, v)]
                           for u in first for v in first))
            d = a*a + min(b, 5-b)**2
            assert (len(first) <= 8) == (d <= 2)
            assert (len(second) <= 16) == (d <= 2)
            report.append((a, b, len(first), len(second)))
        print("split", q, "directions/ranks", report)

    def nonsplit():
        assert p == 419
        # Pull back D12^+ level 4 by 2I from E^12 to the torus of D12^+.
        # The 4-torsion translates preserve [4]^*t. Use a rational function
        # with simple poles only above O, and Fourier project to characters.
        W = torsion(4)
        coef = [rng.randrange(q) for _ in range(16)]
        coef[8] = 1
        def value(P):
            if P is None:
                return neg(coef[8])
            x, y = P
            basis = [power(x, j) for j in range(9)]
            basis += [mul(y, z) for z in basis[:7]]
            b = total(mul(c, z) for c, z in zip(coef, basis))
            # psi4=4 y h(x), h=x^6-5x^4-5x^2+1.
            h = diff(add(basis[6], 1), mul(5, add(basis[4], basis[2])))
            psi = multiply([4, y, h])
            if psi:
                return mul(b, inv(psi))
            assert P in W
            # In the frame [4]^*t, the regular value is 4 b / D(psi4).
            dh = diff(mul(6, basis[5]), add(mul(20, basis[3]), mul(10, x)))
            dy = diff(mul(3, basis[2]), 1)
            dpsi_over_4 = add(mul(dy, h), multiply([2, y, y, dh]))
            return mul(b, inv(dpsi_over_4))
        assert all(P is None or times(P, 4) is None for P in W)
        I = p
        assert power(I, 2) == p-1
        chars = [[power(I, (a*i+b*j) % 4) for i, j in product(range(4), repeat=2)]
                 for a, b in product(range(4), repeat=2)]

        @lru_cache(None)
        def eigen(P):
            values = [value(plus(P, w)) for w in W]
            return tuple(total(mul(v, z) for v, z in zip(values, c)) for c in chars)
        U, V = torsion(5), torsion(7)
        character_checks = 0
        for P, w in product([None, U[1], V[1]], W):
            i = W.index(w)
            assert all(mul(x, c[i]) == y for x, y, c in
                       zip(eigen(plus(P, w)), eigen(P), chars))
            character_checks += 16
        # The trivial character descends to the section of O_E(O).
        assert not eigen(None)[0] and all(eigen(None)[1:])
        assert all(eigen(U[1]))
        # C=2 D12^+ mod 4. All words are 2z+eps 1, wt(z) even.
        def code():
            a = [rng.randrange(2) for _ in range(11)]
            a.append(sum(a) % 2)
            t = rng.randrange(2)
            return [t+2*x for x in a]
        def dot(a, b):
            return sum(x*y for x, y in zip(a, b)) % 4
        checks = []
        sections = []
        for _ in range(64):
            a, b = code(), code()
            assert not any(dot(c, d) for c in (a, b) for d in checks + [a, b])
            checks += [a, b]
            sections.append([4*i + j for i, j in zip(a, b)])
        # Columns indexed by two C words descend. Evaluate on full small
        # torsion subgroups without writing out all 4^12 coordinate columns.
        def pts(gamma, delta):
            us = U if any(gamma) else [None]
            vs = V if any(delta) else [None]
            ua = {P: [times(P, i*pow(4, -1, 5) % 5) for i in gamma] for P in us}
            vb = {P: [times(P, i*pow(4, -1, 7) % 7) for i in delta] for P in vs}
            for P, Q in product(us, vs):
                yield [eigen(plus(x, y)) for x, y in zip(ua[P], vb[Q])]
        def witness(gamma, delta):
            rows = [[multiply(z[i] for z, i in zip(v, c)) for c in sections]
                    for v in pts(gamma, delta)]
            return len(rows), len(span(list(zip(*rows))))
        a = [2, 2] + [0]*10       # 2w with w=e1+e2, norm 2.
        b = [0, 0, 2, 2] + [0]*8
        c = [1]*12                 # 2w with w=glue, norm 3.
        z = [0]*12
        got = [witness(A, B) for A, B in [(a, z), (z, b), (c, z), (a, a), (a, b)]]
        print("D12+ exact", q, "characters", character_checks, "size/rank", got)
        assert got[0] == (25, 8) and got[1] == (49, 8)
        assert got[2][1] > 8 and got[3] == (1225, 8) and got[4][1] > 8
    split()
    if p == 419:
        nonsplit()


if __name__ == "__main__":
    assert __debug__
    for p in (2, 3, 419):
        curve(p)
    print("PASS")

