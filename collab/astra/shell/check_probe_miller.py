"""Independent exact audit of astra/transfer/probe.md, P1--P7.

Python >=3.10, standard library.  No imports from the transfer verifier.
Finite field elements are coefficient tuples reduced modulo a fixed polynomial.
The two-variable net comes from Miller leading terms, not P6 or a two-index
net recurrence.  P4 uses a Miller representative of the actual translation.
"""
from functools import cache
from itertools import product
from math import gcd, isqrt


class Field:
    def __init__(self, p, modulus):
        self.p = p
        self.d = len(modulus) - 1
        self.q = p**self.d
        assert modulus[-1] == 1
        data = list(product(range(p), repeat=self.d))
        self.tab = {v: Elem(self, v) for v in data}
        self.all = tuple(self.tab.values())
        self.base = [self.tab[(a,) + (0,) * (self.d - 1)] for a in range(p)]
        self.zero, self.one = self.base[:2]

        def multiply(x, y):
            w = [0] * (2 * self.d - 1)
            for i, a in enumerate(x):
                for j, b in enumerate(y):
                    w[i + j] += a * b
            for i in range(len(w) - 1, self.d - 1, -1):
                for j, a in enumerate(modulus):
                    w[i + j - self.d] -= w[i] * a
            return tuple(t % p for t in w[:self.d])

        self.log = {}
        for u in data:
            powers = []
            seen = set()
            z = self.one.value
            while z not in seen:
                seen.add(z)
                powers.append(self.tab[z])
                z = multiply(z, u)
            if z == self.one.value and len(powers) == self.q - 1:
                self.pow = powers
                self.log = {x: i for i, x in enumerate(powers)}
                break
        assert len(self.log) == self.q - 1 and self.zero not in self.log
        self.xy = {a: [] for a in self.all}
        for u in self.all:
            self.xy[u * u].append(u)
        self.artin = {a: [] for a in self.all}
        for u in self.all:
            self.artin[u * u + u].append(u)

    def __call__(self, x):
        return x if isinstance(x, Elem) else self.base[x % self.p]


class Elem:
    __slots__ = ("f", "value")

    def __init__(self, f, v):
        self.f, self.value = f, v

    def __repr__(self):
        return str(sum(t * self.f.p**i for i, t in enumerate(self.value)))

    def __bool__(self):
        return self is not self.f.zero

    def __add__(self, y):
        y = self.f(y)
        return self.f.tab[tuple((x + t) % self.f.p for x, t in zip(self.value, y.value))]

    __radd__ = __add__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, y):
        return self + -self.f(y)

    def __rsub__(self, y):
        return self.f(y) - self

    def __mul__(self, y):
        y = self.f(y)
        if not self or not y:
            return self.f.zero
        return self.f.pow[(self.f.log[self] + self.f.log[y]) % (self.f.q - 1)]

    __rmul__ = __mul__

    def __pow__(self, n):
        if not self:
            if n < 0:
                raise ZeroDivisionError
            return self.f.one if n == 0 else self.f.zero
        return self.f.pow[(n * self.f.log[self]) % (self.f.q - 1)]

    def __truediv__(self, y):
        return self * self.f(y)**-1


class E:
    def __init__(self, f, a):
        self.f = f
        self.a1, self.a2, self.a3, self.a4, self.a6 = map(f, a)
        a1, a2, a3, a4, a6 = self.a1, self.a2, self.a3, self.a4, self.a6
        b2, b4, b6 = a1*a1+4*a2, 2*a4+a1*a3, a3*a3+4*a6
        b8 = a1*a1*a6+4*a2*a6-a1*a3*a4+a2*a3*a3-a4*a4
        assert -(b2*b2*b8) - 8*b4**3 - 27*b6**2 + 9*b2*b4*b6
        self.points = [None]
        for x in f.all:
            c = a1*x+a3
            rhs = x**3+a2*x*x+a4*x+a6
            if not c:
                yy = f.xy[rhs]
            elif f.p == 2:
                yy = [c*t for t in f.artin[rhs/(c*c)]]
            else:
                yy = [(t-c)/2 for t in f.xy[c*c+4*rhs]]
            for y in yy:
                assert y*y+c*y == rhs
                self.points.append((x, y))
        self.pair = {}

    def den(self, P):
        x, y = P
        return 2*y + self.a1*x + self.a3

    def neg(self, P):
        return None if P is None else (P[0], P[1]-self.den(P))

    def line(self, P, Q):
        """Return P+Q and the slope and intercept, or a vertical marker."""
        if (P, Q) not in self.pair:
            if P is None or Q is None:
                self.pair[P, Q] = (P or Q, None, None)
            elif Q == self.neg(P):
                self.pair[P, Q] = (None, None, P[0])
            else:
                x, y = P
                if P == Q:
                    m = (3*x*x+2*self.a2*x+self.a4-self.a1*y)/self.den(P)
                else:
                    m = (Q[1]-y)/(Q[0]-x)
                b = y-m*x
                X = m*m+self.a1*m-self.a2-x-Q[0]
                Y = -(m+self.a1)*X-b-self.a3
                self.pair[P, Q] = ((X, Y), m, b)
        return self.pair[P, Q]

    def add(self, P, Q):
        return self.line(P, Q)[0]

    @cache
    def mul(self, P, a):
        if a < 0:
            return self.mul(self.neg(P), -a)
        if not a:
            return None
        R = self.mul(P, a // 2)
        D = self.add(R, R)
        return self.add(D, P) if a & 1 else D

    def order(self, P):
        n = len(self.points)
        for i in range(1, n + 1):
            if n % i == 0 and self.mul(P, i) is None:
                return i
        raise AssertionError(P)

    def vertical(self, P, x):
        # Leading coefficient at P, using omega = -dx/(2y+a1*x+a3).
        if P is None:
            return self.f.one
        if P[0] == x:
            assert self.den(P)
            return -self.den(P)
        return P[0] - x

    def step(self, P, Q, Z):
        """Leading coefficient of l(P,Q)/v(P+Q) at Z.
        The leading coefficient at infinity is 1 in our orientation.
        """
        if P is None or Q is None or Z is None:
            return self.f.one
        A, m, b = self.line(P, Q)
        if m is None:
            return self.vertical(Z, b)
        x, y = Z
        val = y-m*x-b
        if not val:
            # l(x,y)*l(x,-y-a1*x-a3) = -prod(x-x_i).
            assert self.den(Z)
            val = self.f.one/self.den(Z)
            for T in (P, Q, A):
                val *= self.vertical(Z, T[0])
        return val/self.vertical(Z, A[0])

    @cache
    def miller(self, a, P, Z):
        if a <= 1:
            return self.f.one
        l = a // 2
        m = a - l
        return (self.miller(l, P, Z)*self.miller(m, P, Z)*
                self.step(self.mul(P, l), self.mul(P, m), Z))


class Unet:
    def __init__(self, e, P):
        self.e, self.P, self.r = e, P, e.order(P)
        assert self.r >= 5 and self.r & 1 and gcd(self.r, e.f.p) == 1
        self.seq = [e.f.zero, e.f.one, e.den(P)]
        self.rho = self(self.r+1)**2*self(2)/self(self.r+2)
        self.nu = self.rho/(self(self.r+1)/self.rho)**((self.r-1)//2)
        assert self.nu**self.r == self.rho

    def __call__(self, a):
        if a < 0:
            return -self(-a)
        e, P, s = self.e, self.P, self.seq
        while len(s) <= a:
            j = len(s)
            for m in [1, 2, 3]:
                if j-2*m <= 0 or not s[j-m] or not s[j-2*m]:
                    continue
                A, B = e.mul(P, m), e.mul(P, j-m)
                s.append((A[0]-B[0])*s[j-m]**2*s[m]**2/s[j-2*m])
                assert bool(s[j]) == bool(j % self.r)
                break
            else:
                raise AssertionError(j)
        return s[a]

    def sharp(self, a):
        return self(a) if a % self.r else self.rho**((a//self.r)**2)


def mixed(U, V):
    """Two-index evaluation from normalized Miller leading coefficients."""
    e, P, Q = U.e, U.P, V.P
    assert P[0] != Q[0]

    @cache
    def W(a, b):
        if b == 0:
            return U(a)
        if a == 0:
            return V(b)
        if e.add(e.mul(P, a), e.mul(Q, b)) is None:
            return e.f.zero
        R = P if a > 0 else e.neg(P)
        factor = e.f.one
        if a < 0:
            a = -a
            factor = e.f(-1)**(a*a-a*b) * (P[0]-Q[0])**(a*b)
        n = e.miller(a, e.neg(R), Q)
        t = e.miller(b, e.neg(Q), e.mul(R, a))
        sign = e.f(-1)**(a*a-int(bool(a % U.r))) if R != P else e.f.one
        return factor*U.sharp(a)*sign*V.sharp(b)/(n**b*t)

    return W


def p4(e, M, P, U, aux):
    """Direct translation on the slice T=delta*uP-alpha*aux."""
    R = U.r
    nu = U.nu**(M//R)
    C = [e.mul(P, j) for j in range(R)]
    assert aux not in C
    uP = e.mul(aux, M)
    assert uP in C
    u = C.index(uP)
    V = e.add(aux, e.neg(uP))
    h = 9 if e.f.p == 2 else 4
    accum = e.f.one
    out = []
    for j in range(2*R+1):
        Z = e.add(aux, C[j % R])
        assert Z and e.den(Z)
        G = e.miller(M-1, aux, Z) * e.vertical(Z, V[0])
        scalar = accum * G / (U.sharp(j+u) * U.sharp(j)**(M-1))
        out.append(scalar**h * nu**(h*j*j))
        accum *= e.miller(M, e.neg(P), Z)
    assert all(out[j] * out[j-2] == out[j-1]**2 for j in range(2, len(out)))
    return u, len(out)-2


def row_basis(rows):
    piv = {}
    for xs in rows:
        row = list(xs)
        for i in range(len(row)):
            c = row[i]
            if c:
                if i in piv:
                    row = [x-c*y for x, y in zip(row, piv[i])]
                else:
                    piv[i] = [x/c for x in row]
                    break
    return list(piv.values())


def p1(U, h):
    a, b = U(0), U(-1)
    assert not a and b
    orders = set()
    for j in [0, 1]:
        for i in range((h-3*j)//2+1):
            # At O the shifted factors are units.
            assert U(1) and U(-1) and U(-2)
            orders.add(h-2*i-3*j)
    assert orders == set(range(h+1)) - {h-1}


def P1237(e, M, U, V, x, stats, runfull):
    r = U.r
    f = e.f
    W = mixed(U, V)
    h = 9 if f.p == 2 else 4
    p1(U, h)
    nu, nq = U.nu**(M//r), V.nu**(M//V.r)
    chi = W(M, 1)/nu**M
    c = U(x)/U(x+1)
    assert chi == c**M * nu**(2*x)
    assert nq == U(x)**(-M) * nu**(x*x)
    alpha = [1]
    rem = M-1
    while rem:
        alpha.append(isqrt(rem))
        rem -= alpha[-1]**2
    assert sum(a*a for a in alpha) == M
    # Explicit support possibilities, even when eta isn't obtained from a root.
    tests = []
    for u in (range(r) if runfull else [0, 1, 2, 3]):
        want = nu**(-2*h*u)
        possible = [z for z in f.pow if z**M == want]
        ok = [z for z in possible if z**r * U.nu**(2*h*u) == f.one]
        bad = [z for z in possible if z not in ok]
        tests.extend((u, z) for z in (ok[:2] + bad[:2]))
    assert tests
    Bset = set(alpha)
    for a in list(range(-2, 3*r+2)) + [M, M+1]:
        for b in Bset:
            w = W(a, b)
            assert w == U(a+b*x)*U(x)**(-b*b)*c**(a*b), (a, b, x, w)
            stats["P6"] += 1

    @cache
    def factors(z, b):
        w, v, t = W(z, b), W(z+1, b)*W(z-1, b), W(z+1, b)**2*W(z-2, b)
        return [w**(h-2*i-3*j)*v**i*t**j
                for j in [0, 1] for i in range((h-3*j)//2+1)]

    # Each tensor is compressed by exact row reduction over F_q, with
    # paired blocks retaining the entire space of comparisons for P7.
    @cache
    def tail():
        rows = [[f.one]*(2*M)]
        for a in alpha[1:]:
            columns = [factors(a*j, b) for b in [0, a] for j in range(M)]
            rows = row_basis([t*u for t, u in zip(row, col)] for row in rows
                             for col in zip(*columns))
        return rows

    for u, eta in tests:
        cols = [factors(j+u, b) for b in [0, 1] for j in range(M)]
        ph = [eta**j * nu**(-h*j*j) for j in range(M)]
        full = ph + [ph[j]*chi**(-h*j)*nq**(-h) for j in range(M)]
        hit = False
        ratio = c**(h*u)*eta**(-x)
        for col in zip(*cols):
            mult = [v*w for v,w in zip(col, full)]
            for tailrow in tail():
                a = sum((v*w for v,w in zip(mult[:M],tailrow[:M])),f.zero)
                b = sum((v*w for v,w in zip(mult[M:],tailrow[M:])),f.zero)
                assert b == a*ratio, (u, eta, x, a, b, ratio)
                hit |= bool(a)
                stats["P7"] += 1
        assert hit == (eta**r * U.nu**(2*h*u) == f.one)
        stats["P3+"] += int(hit)
        stats["P3-"] += int(not hit)


def run(p, poly, model, M, r):
    from collections import Counter
    f = Field(p, poly)
    e = E(f, [f.tab[x] if isinstance(x, tuple) else x for x in model])
    stats = Counter()
    us = set()
    primitive = [z for z in e.points if e.order(z) == r]
    for P in primitive:
        U = Unet(e, P)
        if any(U.nu**(M//r) == t**M for t in f.pow):
            break
    C = [e.mul(P, i) for i in range(r)]
    for Y in e.points:
        if Y not in C and e.order(Y) % 2 and e.mul(Y, M) in C:
            u, ni = p4(e, M, P, U, Y)
            us.add(u)
            stats["P4"] += ni
            if len(us) == r or stats["P4"] > 500:
                break
    for x in (2, r-2, r//5 if r >= 25 else 3):
        V = Unet(e, C[x])
        P1237(e, M, U, V, x, stats, x == 2)
    print(f"q={f.q} N={len(e.points)} M={M} r={r} P4_offsets={sorted(us)} {dict(stats)}", flush=True)
    return stats


def main():
    from collections import Counter
    cases = [
        (101, [0,1], (0,0,0,1,2), 5, 5),
        (2, [1,0,0,1,0,1], (0,0,1,0,0), 11, 11),
        (2, [1,1,0,0,0,0,0,1], (1,1,0,0,(1,0,1,1,0,0,0)), 5, 5),
        (2, [1,1,0,1,1,0,0,0,1],
         (1,(0,0,0,0,0,0,1,1),0,0,(0,0,1,1,0,1,1,1)), 25, 5),
        (2, [1,0,0,1,0,0,0,0,0,0,1], (0,0,1,0,0), 121, 11),
        (3, [1,2,0,0,0,1], (0,-1,0,0,-1), 11, 11),
        (3, [1,2,0,0,0,1], (0,-1,0,0,-1), 121, 11),
        (29, [0,1], (0,0,0,1,7), 35, 35),
        (211, [0,1], (0,0,0,1,9), 35, 35),
    ]
    stats = Counter()
    for case in cases:
        stats.update(run(*case))
    print("PASS", dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    main()

