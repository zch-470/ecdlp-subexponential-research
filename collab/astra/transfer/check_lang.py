"""Exact small-field tests for the Lang fiber note.  Python 3.10+, stdlib only.

Every fiber used by the tests is enumerated as a translate of E(F_q) inside
E(F_{q^2}).  No dependence on a discrete-log or isogeny software package.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import gcd


class K:
    """A single current field; the coefficients of a polynomial are p-digits."""
    __slots__ = ("a",)
    p = size = 0

    @classmethod
    def reset(cls, p, d):
        cls.p, cls.size = p, p**d
        cls.lst = tuple(cls(i) for i in range(cls.size))
        cls.lo = [-1] * cls.size
        # Choose a primitive monic polynomial by the orbit of X.
        for f in range(1, cls.size):
            if f % p == 0:
                continue
            u = 1
            seq = []
            seen = set()
            while u not in seen:
                seen.add(u)
                seq.append(u)
                c, u = divmod(u * p, cls.size)
                if c:
                    w, pw = f, 1
                    for _ in range(d):
                        w, b = divmod(w, p)
                        digit = (u // pw) % p
                        u += ((digit - c * b) % p - digit) * pw
                        pw *= p
            if u == 1 and len(seq) == cls.size - 1:
                break
        else:
            raise ArithmeticError("primitive polynomial")
        cls.ex = tuple(cls.lst[t] for t in seq)
        for i, t in enumerate(seq):
            cls.lo[t] = i
        cls.zero = cls.lst[0]

    def __init__(self, a):
        self.a = a

    def __hash__(self):
        return self.a

    def __repr__(self):
        return str(self.a)

    def __eq__(self, y):
        return self.a == (y.a if type(y) is K else y)

    def __bool__(self):
        return bool(self.a)

    def __add__(self, y):
        a, b, p = self.a, y.a if type(y) is K else y % K.p, K.p
        if p == 2:
            return K.lst[a ^ b]
        if K.size == p * p:
            return K.lst[(a % p + b % p) % p + p * ((a // p + b // p) % p)]
        c, w = 0, 1
        while a or b:
            c += (a + b) % p * w
            a, b, w = a // p, b // p, w * p
        return K.lst[c]

    __radd__ = __add__

    def __neg__(self):
        return self if K.p == 2 else self * (K.p - 1)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __mul__(self, y):
        b = y.a if type(y) is K else y % K.p
        if not self.a or not b:
            return K.zero
        return K.ex[(K.lo[self.a] + K.lo[b]) % (K.size - 1)]

    __rmul__ = __mul__

    def __pow__(self, e):
        if not self:
            if e < 0:
                raise ZeroDivisionError
            return K.lst[int(e == 0)]
        return K.ex[(K.lo[self.a] * e) % (K.size - 1)]

    def __truediv__(self, y):
        return self * ((y if type(y) is K else K.lst[y % K.p]) ** -1)


class Curve:
    def __init__(self, coeff, q):
        self.a1, self.a2, self.a3, self.a4, self.a6 = [
            t if type(t) is K else K.lst[t % K.p] for t in coeff]
        self.q = q
        a1, a2, a3, a4, a6 = self.a1, self.a2, self.a3, self.a4, self.a6
        b2, b4, b6 = a1**2 + 4*a2, 2*a4 + a1*a3, a3**2 + 4*a6
        b8 = a1**2*a6 + 4*a2*a6 - a1*a3*a4 + a2*a3**2 - a4**2
        assert -b2**2*b8 - 8*b4**3 - 27*b6**2 + 9*b2*b4*b6
        self.squares = {}
        if K.p > 2:
            for u in K.lst:
                self.squares[u**2] = u

    def points(self):
        yield None
        for x in K.lst:
            a = self.a1*x + self.a3
            rhs = x**3 + self.a2*x**2 + self.a4*x + self.a6
            if K.p == 2:
                for y in K.lst:
                    if y*y+a*y == rhs:
                        yield x, y
            else:
                u = self.squares.get(a*a+4*rhs)
                if u is not None:
                    yield x, (u-a)/2
                    if u:
                        yield x, (-u-a)/2

    @lru_cache(None)
    def neg(self, P):
        if P is None:
            return None
        x, y = P
        return x, -y-self.a1*x-self.a3

    @lru_cache(None)
    def m(self, P, Q):
        if P is None or Q is None:
            return K.zero
        if P == self.neg(Q):
            return -self.a1
        x, y = P
        if P == Q:
            return (3*x*x+2*self.a2*x+self.a4-self.a1*y)/(2*y+self.a1*x+self.a3)
        return (Q[1]-y)/(Q[0]-x)

    @lru_cache(None)
    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        if P == self.neg(Q):
            return None
        m = self.m(P, Q)
        x = m*m+self.a1*m-self.a2-P[0]-Q[0]
        y = -P[1]-m*(x-P[0])-self.a1*x-self.a3
        return x, y

    def sub(self, P, Q):
        return self.add(P, self.neg(Q))

    def lang(self, P):
        return None if P is None else self.sub(tuple(c**self.q for c in P), P)

    def cycle(self, P):
        out = [None]
        while (T := self.add(out[-1], P)) is not None:
            out.append(T)
            assert len(out) < 3*self.q+5
        return out

    def dx(self, P):
        x, y = P
        return 2*y+self.a1*x+self.a3

    def simple(self, Y, poles):
        a, b = poles
        assert a != b and Y != a and Y != b
        return self.m(self.sub(Y, a), self.sub(a, b))


def p_relation(e):
    """Construct h using its principal part, independently of the finite group."""
    p = K.p
    a1, a2, a3, a4, a6 = [a.a for a in (e.a1,e.a2,e.a3,e.a4,e.a6)]
    # w = -1/y = t^3 W, where t = -x/y. Form W, W^2, W^3 and then 1/W.
    W, square, cube, V = [1], [1], [1], [1]
    def at(seq, i):
        return seq[i] if i >= 0 else 0
    for i in range(1, p+1):
        W.append((a1*at(W,i-1)+a2*at(W,i-2)+a3*at(square,i-3)
                  +a4*at(square,i-4)+a6*at(cube,i-6)) % p)
        square.append(sum(W[j]*W[i-j] for j in range(i+1)) % p)
        cube.append(sum(W[j]*square[i-j] for j in range(i+1)) % p)
        V.append(-sum(W[j]*V[i-j] for j in range(1,i+1)) % p)
    powers = [[1]+[0]*p]
    for _ in range(p//2):
        prev = powers[-1]
        powers.append([sum(prev[j]*V[i-j] for j in range(i+1)) % p for i in range(p+1)])
    # t^(-j) V^floor(j/2) is x^(j/2) or -y x^((j-3)/2).
    coeff, rem = {}, [0]*p+[-1]
    for j in range(p,1,-1):
        coeff[j] = rem[j] % p
        for i in range(j+1):
            rem[j-i] -= coeff[j]*powers[j//2][i]
    a, c = -rem[1] % p, rem[0] % p

    def h(Z):
        if Z is None:
            return K.zero
        x, y = Z
        return sum(lam*(-y*x**((j-3)//2) if j%2 else x**(j//2))
                   for j,lam in coeff.items() if lam) + c
    return a, h


def rank(rows):
    basis = {}
    for row in rows:
        for j, value in enumerate(row):
            if not value:
                continue
            if j not in basis:
                inv = value**-1
                basis[j] = [v*inv for v in row[j:]]
                break
            for i, b in enumerate(basis[j], j):
                row[i] -= value*b
    return len(basis)


def test(p, d, coeff):
    for method in (Curve.neg, Curve.add, Curve.m):
        method.cache_clear()
    K.reset(p, 2*d)
    q = p**d
    e = Curve(coeff, q)
    points = list(e.points())
    H = [P for P in points if e.lang(P) is None]
    M = len(H)
    assert len(points) == M * (2*q + 2 - M)
    fibers = {}
    for P in points:
        A = e.lang(P)
        if A is not None:
            fibers.setdefault(A, []).append(P)
    A = next(iter(fibers))
    B = next(x for x in fibers if x[0] != A[0])
    T, U = fibers[A], fibers[B]
    assert set(T) == {e.add(T[0], h) for h in H}
    assert set(U) == {e.add(U[0], h) for h in H}
    assert len(T) == len(U) == M
    orders = {P: len(e.cycle(P)) for P in H}
    C = e.cycle(max((P for P in H if orders[P] % p), key=orders.get))
    r = len(C)
    assert r >= 2 and gcd(p, r) == 1
    count = Counter()
    # Include tangencies, inverses and the origin in the cocycle checks.
    for a, b, c in product(H, H, H if M < 20 else H[:3]):
        assert e.m(a, b) + e.m(e.add(a, b), c) == e.m(b, c) + e.m(a, e.add(b, c))
        count["cocycle"] += 1
    rho = {z: sum(e.m(z, a) for a in C)/r for z in C}
    hasse, h = p_relation(e)
    # The normalized chord recurrence needs no division by the characteristic.
    for z in C:
        assert rho[z]**p-hasse*rho[z] == h(z)
        count["p-rel"] += 1
    for y,z in zip(T,U):
        slope = e.m(y,z)
        assert slope**p-hasse*slope == h(y)+h(z)-h(e.add(y,z))
        count["p-rel"] += 1
    for z, w in product(C, repeat=2):
        assert rho[e.add(z, w)] == rho[z]+rho[w]-e.m(z, w)
        count["rho"] += 1
    # Ordinary sampled values on two geometrically different fibers.
    assert sum(a[0] for a in T) - sum(b[0] for b in U) == A[0] - B[0]
    for J in [T, U]:
        for a in H[1:]:
            assert sum(e.m(t, a) for t in J) == sum(e.m(t, a) for t in T)
    for F, G in [(H[:2], H[:2]), (H[1:3], H[-2:]), (H[::2][:2], H[2:4])]:
        for z in H:
            def corr(J):
                return sum(e.simple(Y, F)*e.simple(e.add(Y,z), G) for Y in J)
            w = sum((-1)**(i+j) for i,a in enumerate(F) for j,b in enumerate(G)
                    if e.add(a,z) == b)
            assert corr(T)-corr(U) == (A[0]-B[0])*w
            count["collision"] += 1
    if r >= 4:
        h = r//4
        pair = (None,C[h])
        vals = []
        for z in C:
            def twisted(J):
                return sum(e.simple(Y,pair)*e.simple(e.add(Y,z),pair) for Y in J)
            vals.append((twisted(T)-twisted(U))/(A[0]-B[0]))
        for j in range(r):
            value = sum(i*vals[(i-j)%r] for i in range(r))
            goal = -r if j<h else (r if j>=r-h else 0)
            assert value == K.lst[goal % p]
            count["arc"] += 1
    # An auxiliary pole R outside the cosets carrying the other poles.
    D = next(x for x in fibers if x not in (A, B))
    R = fibers[D][0]
    def eta(Y):
        assert Y != R and Y not in T
        return sum(e.m(e.sub(Y, R), e.sub(R, t)) for t in T)
    def deta(Y):
        return M*e.sub(Y, R)[0] - sum(e.sub(Y,t)[0] for t in T)
    # Rational and nonrational poles; the latter lie in U, away from T.
    F = [H[1], U[1]]
    G = [U[0], H[2]]
    for z in C[1:]:
        nz = e.neg(z)
        for b in G:
            assert eta(e.sub(b,z)) == eta(b)-M*e.m(e.sub(b,R),nz)+M*rho[nz]
        if not {e.add(a,z) for a in F}.intersection(G):
            direct = sum(e.simple(y,F)*e.simple(e.add(y,z),G) for y in T)
            az = M*e.simple(R,F)*e.simple(e.add(R,z),G)
            az -= sum((-1)**(i+1)*e.simple(e.add(a,z),G)*eta(a) for i,a in enumerate(F))
            bz = K.zero
            for i,b in enumerate(G):
                v = (-1)**(i+1)*e.simple(e.sub(b,z),F)
                az -= v*(eta(b)-M*e.m(e.sub(b,R),nz))
                bz -= v*M
            assert direct == az+bz*rho[nz]
            count["simple"] += 1
        for a,b in [(H[1],U[0]), (U[0],U[1])]:
            if e.add(a,z) == b:
                continue
            # Double pole functions x(Y-a), x(Y-b). Their residues vanish.
            direct = sum(e.sub(y,a)[0]*e.sub(e.add(y,z),b)[0] for y in T)
            az = M*e.sub(R,a)[0]*e.sub(e.add(R,z),b)[0]
            P = e.sub(e.add(a,z),b)
            az -= e.dx(P)*eta(a) + P[0]*deta(a)
            Q = e.neg(P)
            diff = e.sub(b,R)
            az -= e.dx(Q)*(eta(b)-M*e.m(diff,nz))
            az -= Q[0]*(deta(b)-M*(diff[0]-e.sub(diff,z)[0]))
            bz = -M*e.dx(Q)
            assert direct == az+bz*rho[nz]
            count["double"] += 1
    if r >= 100:
        # Test small pole-degree interpolation spaces against three objectives.
        width = (r - 1)//7
        rows = []
        for i,(x,y) in enumerate(C[1:], 1):
            v = [K.lst[1]] + [(x**(j//2) if j%2 == 0 else x**((j-3)//2)*y)
                              for j in range(2,width+1)]
            u = rho[e.neg((x,y))]
            row = [b*u**j for j in range(3) for b in v]
            rows.append(row+[K.lst[int(i <= r//2)], K.lst[i%p], K.lst[int(i == 1)]])
        score = rank(rows)
        assert score == 3*width+3
        count["fit"] += 3
    print(f"q={q:3} char={p:3} #H={M:3} exp={max(orders.values()):3} "
          f"r={r:3} p|M={int(M%p == 0)} a={hasse:3} {dict(count)}")
    return count, (M, max(orders.values()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions are required")
    total = Counter()
    families = []
    for case in [
        (2, 3, (1,1,0,0,1)),
        (2, 4, (0,0,1,0,0)),
        (3, 2, (0,0,0,-1,0)),
        (3, 2, (0,1,0,0,-1)),
        (3, 3, (0,-1,0,0,-1)),
        (5, 1, (0,0,0,0,1)),
        (7, 1, (0,0,0,0,2)),
        (19,1, (0,0,0,2,12)),
        (29,1, (0,0,0,1,7)),
        (47,1, (0,0,0,1,0)),
        (101,1,(0,0,0,2,7)),
        (191,1,(0,0,0,1,6)),
    ]:
        c, family = test(*case)
        total.update(c)
        families.append(family)
    assert any(m != e for m,e in families)
    print("OK", dict(total))
