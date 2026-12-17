"""
Independent Adversarial Audit Suite for Astra #003 (Track 1A: Coupling / Sparse-Mask Rigidity)
==============================================================================================
Audits:
  - f:/workspace/ecdlp-research/collab/astra/coupling/rigidity.md
  - f:/workspace/ecdlp-research/collab/astra/coupling/check_masks.py

Pure Python 3.10+ stdlib, zero external imports, zero complex numbers.
All elliptic-net, trace, Riemann-Roch, and dual-number tests run directly over finite fields.

Tests covered:
  TEST 1: Literal M^2-branch eq. (4) trace N_j(xe; t) over F_q (incl. char 2 ordinary a1=1,
          char 2 supersingular, char 3, char 5 with 5 | M^2+1, prime fields):
          - Verifies eq. (B) framing & Weil character e_M(P, U)^j directly!
          - Verifies M-periodicity n_{j+M}(x) == n_j(x) directly!
          - Verifies actual eq. (4) traces over varying integer anchors t in ker(delta^t)
            have exact full rank M and force rank(eq. A) == M^2 - M - 1 (all off-diag equal)!
  TEST 2: Critical p | M^2 + 1 scheme-theoretic descent & full-rank stress test:
          - Char 2 supersingular (M=3 D=10, M=5 D=26, M=9 D=82)
          - Char 2 ordinary a1=1 (M=3 D=10, M=9 D=82)
          - Char 5 supersingular & ordinary (M=3 D=10 with 5|10; M=7 D=50 with 5^2|50!)
          - Char 41 composite odd M=9 (D=82 with 41|82!)
          - Char 17 M=13 (D=170 with 17|170!)
          Verifies global rank = D = M^2+1 and fiber rank = M^2 (whenever E[M] splits over F_q).
  TEST 3: Section 1 convolution & matrix-escape stress test:
          - Includes M=3 (missed by check_masks.py), char 2 ordinary (a1=1), char 3,
            composite odd M=9, 15, non-cyclic vs cyclic E(F_q).
          - Tests adversarial escape families: skew-symmetric, symmetric, rank-1, circulant,
            banded, divisor-block masks (j == k mod 3 or 5).
          - Also confirms WHY M=r and compatible mu are necessary (incompatible root D>1 breaks it).
  TEST 4: Section 3 short-grid unimodularity, H >= U, M > H threshold, and nonzero grid density:
          - Tests exact §2.3 matrix R across boundary/asymptotic (B, M) pairs including M > H.
          - Verifies det(R without *-row) == +-1, no zero rows, D_max, U, H bounds.
  TEST 5: Section 4 varying ordinary anchors (l*e, i*e, j+i=k+l=t):
          - Verifies non-hit vanishing forces A_{j,i} == c (including l == 0 mod M and unrestricted j,k).
          - Verifies PURELY ALGEBRAICALLY (via DualGF & integral g_i^int, incl. char 2 ordinary a1=1!)
            that hit value == c*M*G (incl. unrestricted j=0, k=M edge cancellation!).
          - Constructs explicit SHARP M(M+1)/2-edge solutions (tightening Astra's ceil(M^2/2) bound)
            and proves M(M+1)/2 is exact minimum by combinatorial anti-diagonal check!
  TEST 6: Stated loophole verification (fixed-anchor M-sparse solution):
          - Constructs an explicit M-sparse matrix a_{jk} (<= M nonzeros) valid for one fixed anchor t0
            (vanishing at all M-1 non-hits, hit == 1), then confirms it FAILS at another valid anchor t1!
"""

from itertools import product
import math
from random import Random
import sys


# ==============================================================================
# Fast Finite Field GF(p^e) with O(q) log/exp tables and general long Weierstrass
# ==============================================================================
def poly_mod_mul(a, b, mod_poly, p):
    e = len(mod_poly)
    res = [0] * (2 * e - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    res[i + j] = (res[i + j] + x * y) % p
    for k in range(2 * e - 2, e - 1, -1):
        c = res[k] % p
        if c:
            for j in range(e):
                res[k - e + j] = (res[k - e + j] - c * mod_poly[j]) % p
    return [x % p for x in res[:e]]


def is_irreducible_poly(poly, p):
    """Check if x^e + sum_{j<e} poly[j] x^j is irreducible over F_p."""
    e = len(poly)
    if e == 1:
        return True
    # Rabin irreducibility test: compute x^{p^k} mod f
    def pow_x(exp):
        res = [1] + [0] * (e - 1)
        base = [0, 1] + [0] * (e - 2) if e >= 2 else [(-poly[0]) % p]
        while exp:
            if exp & 1:
                res = poly_mod_mul(res, base, poly, p)
            base = poly_mod_mul(base, base, poly, p)
            exp >>= 1
        return res

    def poly_gcd(u, v):
        while any(v):
            while len(u) > 1 and u[-1] == 0:
                u = u[:-1]
            while len(v) > 1 and v[-1] == 0:
                v = v[:-1]
            if not any(v):
                break
            if len(u) < len(v):
                u, v = v, u
            inv_lv = pow(v[-1], p - 2, p)
            shift = len(u) - len(v)
            fac = (u[-1] * inv_lv) % p
            u = list(u)
            for i in range(len(v)):
                u[shift + i] = (u[shift + i] - fac * v[i]) % p
            while len(u) > 1 and u[-1] == 0:
                u.pop()
            u, v = v, u
        while len(u) > 1 and u[-1] == 0:
            u.pop()
        return u

    full_f = list(poly) + [1]
    xp = pow_x(p ** e)
    # Check x^{p^e} == x mod f
    x_vec = [0, 1] + [0] * (e - 2)
    if xp != x_vec:
        return False
    # Check gcd(x^{p^{e/q}} - x, f) == 1 for prime divisors q of e
    tmp = e
    primes = []
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            primes.append(d)
            while tmp % d == 0:
                tmp //= d
        d += 1
    if tmp > 1:
        primes.append(tmp)
    for pr in primes:
        xq = pow_x(p ** (e // pr))
        diff = [(xq[i] - x_vec[i]) % p for i in range(e)]
        g = poly_gcd(full_f, diff)
        if len(g) > 1:
            return False
    return True


def find_irreducible(p, e):
    if e == 1:
        return [0]
    for coeffs in product(range(p), repeat=e):
        if coeffs[0] == 0:
            continue
        if is_irreducible_poly(coeffs, p):
            return list(coeffs)
    raise RuntimeError(f"No irreducible polynomial for p={p}, e={e}")


class GF:
    """Fast finite field GF(p^e) with integer element IDs 0..q-1 and O(q) log/exp tables."""
    def __init__(self, p, poly=None, e=None):
        if poly is None:
            assert e is not None
            poly = find_irreducible(p, e)
        self.p = p
        self.poly = [c % p for c in poly]
        self.e = len(poly)
        self.q = p ** self.e
        self.zero = 0
        self.one = 1
        # Prime divisors of q - 1 for primitive element check
        qm1 = self.q - 1
        divs = []
        tmp = qm1
        d = 2
        while d * d <= tmp:
            if tmp % d == 0:
                divs.append(d)
                while tmp % d == 0:
                    tmp //= d
            d += 1
        if tmp > 1:
            divs.append(tmp)

        def to_vec(a):
            v = []
            for _ in range(self.e):
                v.append(a % p)
                a //= p
            return v

        def from_vec(v):
            a = 0
            mul = 1
            for c in v:
                a += (c % p) * mul
                mul *= p
            return a

        def raw_mul(a, b):
            if a == 0 or b == 0:
                return 0
            if self.e == 1:
                return (a * b) % p
            return from_vec(poly_mod_mul(to_vec(a), to_vec(b), self.poly, p))

        def raw_pow(a, n):
            r = 1
            while n:
                if n & 1:
                    r = raw_mul(r, a)
                a = raw_mul(a, a)
                n >>= 1
            return r

        # Find generator of F_q^*
        gen = None
        for cand in range(2 if self.q > 2 else 1, self.q):
            if all(raw_pow(cand, qm1 // pr) != 1 for pr in divs):
                gen = cand
                break
        assert gen is not None
        self.gen = gen
        self.exp_tab = [0] * (2 * qm1)
        self.log_tab = [-1] * self.q
        cur = 1
        for i in range(qm1):
            self.exp_tab[i] = cur
            self.exp_tab[i + qm1] = cur
            self.log_tab[cur] = i
            cur = raw_mul(cur, gen)
        assert cur == 1

    def from_int(self, n):
        return n % self.p

    def add(self, a, b):
        if self.e == 1:
            return (a + b) % self.p
        if self.p == 2:
            return a ^ b
        if self.e == 2:
            p = self.p
            return ((a % p + b % p) % p) + p * ((a // p + b // p) % p)
        p = self.p
        res = 0
        mul = 1
        for _ in range(self.e):
            res += ((a % p + b % p) % p) * mul
            a //= p
            b //= p
            mul *= p
        return res

    def neg(self, a):
        if a == 0 or self.p == 2:
            return a
        if self.e == 1:
            return self.p - a
        if self.e == 2:
            p = self.p
            return ((-a % p) % p) + p * ((-(a // p)) % p)
        p = self.p
        res = 0
        mul = 1
        for _ in range(self.e):
            res += ((-a % p) % p) * mul
            a //= p
            mul *= p
        return res

    def sub(self, a, b):
        return self.add(a, self.neg(b))

    def mul(self, a, b):
        if a == 0 or b == 0:
            return 0
        return self.exp_tab[self.log_tab[a] + self.log_tab[b]]

    def inv(self, a):
        assert a != 0, "Division by zero in GF!"
        if a == 1:
            return 1
        return self.exp_tab[(self.q - 1) - self.log_tab[a]]

    def div(self, a, b):
        assert b != 0
        if a == 0:
            return 0
        return self.exp_tab[self.log_tab[a] + (self.q - 1) - self.log_tab[b]]

    def pow(self, a, n):
        if n == 0:
            return 1
        if a == 0:
            assert n > 0
            return 0
        return self.exp_tab[(self.log_tab[a] * n) % (self.q - 1)]

    def scale(self, n, a):
        c = n % self.p
        if c == 0 or a == 0:
            return 0
        return self.mul(c, a)

    def mth_roots(self, val, m):
        """All x in F_q^* with x^m == val."""
        assert val != 0
        qm1 = self.q - 1
        lv = self.log_tab[val]
        g = math.gcd(m, qm1)
        if lv % g != 0:
            return []
        m1, q1, lv1 = m // g, qm1 // g, lv // g
        x0 = (lv1 * pow(m1, -1, q1)) % q1
        return [self.exp_tab[(x0 + k * q1) % qm1] for k in range(g)]


class DualGF:
    """Ring F[eps]/(eps^2) over GF."""
    def __init__(self, F):
        self.F = F
        self.zero = (0, 0)
        self.one = (1, 0)
        self.eps = (0, 1)

    def base(self, a):
        return (a, 0)

    def from_int(self, n):
        return (n % self.F.p, 0)

    def add(self, x, y):
        return (self.F.add(x[0], y[0]), self.F.add(x[1], y[1]))

    def neg(self, x):
        return (self.F.neg(x[0]), self.F.neg(x[1]))

    def sub(self, x, y):
        return (self.F.sub(x[0], y[0]), self.F.sub(x[1], y[1]))

    def scale(self, n, x):
        return (self.F.scale(n, x[0]), self.F.scale(n, x[1]))

    def mul(self, x, y):
        F = self.F
        return (F.mul(x[0], y[0]), F.add(F.mul(x[0], y[1]), F.mul(x[1], y[0])))

    def inv(self, x):
        F = self.F
        assert x[0] != 0, "Non-unit inversion in DualGF"
        i0 = F.inv(x[0])
        return (i0, F.neg(F.mul(x[1], F.mul(i0, i0))))

    def div(self, x, y):
        return self.mul(x, self.inv(y))

    def pow(self, x, e):
        if e < 0:
            return self.pow(self.inv(x), -e)
        r = self.one
        b = x
        while e:
            if e & 1:
                r = self.mul(r, b)
            b = self.mul(b, b)
            e >>= 1
        return r


class EllipticCurve:
    """General long Weierstrass curve y^2 + a1*x*y + a3*y = x^3 + a2*x^2 + a4*x + a6 over GF."""
    def __init__(self, F, coeffs):
        self.F = F
        self.a = tuple(coeffs)
        a1, a2, a3, a4, a6 = self.a
        # Compute exact discriminant Delta
        b2 = F.add(F.mul(a1, a1), F.scale(4, a2))
        b4 = F.add(F.scale(2, a4), F.mul(a1, a3))
        b6 = F.add(F.mul(a3, a3), F.scale(4, a6))
        b8 = F.sub(
            F.add(F.add(F.mul(F.mul(a1, a1), a6), F.scale(4, F.mul(a2, a6))),
                  F.add(F.mul(F.mul(a1, a3), a4), F.mul(F.mul(a2, a3), a3))),
            F.mul(a4, a4)
        )
        t1 = F.neg(F.mul(F.mul(b2, b2), b8))
        t2 = F.neg(F.scale(8, F.pow(b4, 3)))
        t3 = F.neg(F.scale(27, F.mul(b6, b6)))
        t4 = F.scale(9, F.mul(F.mul(b2, b4), b6))
        self.delta = F.add(F.add(t1, t2), F.add(t3, t4))
        assert self.delta != 0, "Singular elliptic curve!"
        c4 = F.sub(F.mul(b2, b2), F.scale(24, b4))
        self.j_inv = F.div(F.pow(c4, 3), self.delta)
        self._pts = None

    def on_curve(self, P):
        if P is None:
            return True
        F = self.F
        a1, a2, a3, a4, a6 = self.a
        x, y = P
        lhs = F.add(F.mul(y, y), F.mul(F.add(F.mul(a1, x), a3), y))
        rhs = F.add(F.add(F.pow(x, 3), F.mul(a2, F.mul(x, x))), F.add(F.mul(a4, x), a6))
        return lhs == rhs

    def L_val(self, x):
        return self.F.add(self.F.mul(self.a[0], x), self.a[2])

    def Z_coord(self, P):
        return self.F.add(self.F.scale(2, P[1]), self.L_val(P[0]))

    def neg(self, P):
        if P is None:
            return None
        return (P[0], self.F.neg(self.F.add(P[1], self.L_val(P[0]))))

    def slope(self, P, Q):
        F = self.F
        a1, a2, a3, a4, _ = self.a
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            den = self.Z_coord(P)
            assert y1 == y2 and den != 0
            num = F.sub(F.add(F.add(F.scale(3, F.mul(x1, x1)), F.scale(2, F.mul(a2, x1))), a4), F.mul(a1, y1))
            return F.div(num, den)
        return F.div(F.sub(y2, y1), F.sub(x2, x1))

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        F = self.F
        a1, a2, a3, a4, _ = self.a
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if y2 == F.neg(F.add(y1, self.L_val(x1))):
                return None
            den = self.Z_coord(P)
            if den == 0:
                return None
            lam = F.div(
                F.sub(F.add(F.add(F.scale(3, F.mul(x1, x1)), F.scale(2, F.mul(a2, x1))), a4), F.mul(a1, y1)),
                den,
            )
        else:
            lam = F.div(F.sub(y2, y1), F.sub(x2, x1))
        x3 = F.sub(F.sub(F.sub(F.add(F.mul(lam, lam), F.mul(a1, lam)), a2), x1), x2)
        y3 = F.sub(F.sub(F.mul(lam, F.sub(x1, x3)), y1), self.L_val(x3))
        return (x3, y3)

    def sub(self, P, Q):
        return self.add(P, self.neg(Q))

    def mul(self, n, P):
        if n < 0:
            return self.mul(-n, self.neg(P))
        R = None
        Q = P
        while n:
            if n & 1:
                R = self.add(R, Q)
            Q = self.add(Q, Q)
            n >>= 1
        return R

    def all_points(self):
        if self._pts is not None:
            return self._pts
        F = self.F
        a1, a2, a3, a4, a6 = self.a
        pts = [None]
        if F.p == 2:
            # Solve y^2 + L*y = rhs directly
            for x in range(F.q):
                L = F.add(F.mul(a1, x), a3)
                rhs = F.add(F.add(F.pow(x, 3), F.mul(a2, F.mul(x, x))), F.add(F.mul(a4, x), a6))
                if L == 0:
                    # y^2 = rhs => unique root rhs^{q/2}
                    y = F.pow(rhs, F.q // 2) if rhs != 0 else 0
                    pts.append((x, y))
                else:
                    # (y/L)^2 + (y/L) = rhs / L^2
                    c = F.div(rhs, F.mul(L, L))
                    # Trace check: sum_{k=0}^{e-1} c^{2^k} == 0
                    tr = 0
                    cur = c
                    for _ in range(F.e):
                        tr = F.add(tr, cur)
                        cur = F.mul(cur, cur)
                    if tr == 0:
                        # Find root by testing F.q (tiny) or half-trace if e odd; for small q<=2000 quick loop
                        if F.e % 2 == 1:
                            t = 0
                            cur = c
                            for k in range(0, F.e, 2):
                                t = F.add(t, cur)
                                cur = F.pow(cur, 4)
                            y1 = F.mul(t, L)
                            pts.append((x, y1))
                            pts.append((x, F.add(y1, L)))
                        else:
                            # Precompute table for z^2+z once
                            if not hasattr(self, "_as_table"):
                                tbl = {}
                                for z in range(F.q):
                                    v = F.add(F.mul(z, z), z)
                                    tbl.setdefault(v, []).append(z)
                                self._as_table = tbl
                            for z in self._as_table.get(c, ()):
                                pts.append((x, F.mul(z, L)))
        else:
            # Precompute square roots in F_q
            sq = {}
            for s in range(F.q):
                sq.setdefault(F.mul(s, s), []).append(s)
            inv2 = F.inv(2 % F.p)
            for x in range(F.q):
                L = F.add(F.mul(a1, x), a3)
                rhs = F.add(F.add(F.pow(x, 3), F.mul(a2, F.mul(x, x))), F.add(F.mul(a4, x), a6))
                # (2y + L)^2 = 4*rhs + L^2
                disc = F.add(F.scale(4, rhs), F.mul(L, L))
                for s in sq.get(disc, ()):
                    y = F.mul(F.sub(s, L), inv2)
                    pts.append((x, y))
        self._pts = pts
        return pts

    def order(self, P):
        if P is None:
            return 1
        Q = P
        k = 1
        while Q is not None:
            Q = self.add(Q, P)
            k += 1
        return k


# ==============================================================================
# Linear Algebra over GF (exact row reduction, rank, kernel, solve)
# ==============================================================================
def rref_pivots(F, rows, ncols):
    piv = {}
    for row in rows:
        v = list(row)
        assert len(v) == ncols
        for j in range(ncols):
            x = v[j]
            if x == 0:
                continue
            if j not in piv:
                invx = F.inv(x)
                piv[j] = [F.mul(invx, y) if y else 0 for y in v]
                break
            p_row = piv[j]
            for k in range(j, ncols):
                if p_row[k]:
                    v[k] = F.sub(v[k], F.mul(x, p_row[k]))
    return piv


def matrix_rank(F, rows, ncols):
    return len(rref_pivots(F, rows, ncols))


def kernel_basis(F, rows, ncols):
    piv = rref_pivots(F, rows, ncols)
    # Back-substitute to full RREF
    for j in sorted(piv, reverse=True):
        rj = piv[j]
        for i in piv:
            if i < j and piv[i][j] != 0:
                fac = piv[i][j]
                ri = piv[i]
                for k in range(j, ncols):
                    if rj[k]:
                        ri[k] = F.sub(ri[k], F.mul(fac, rj[k]))
    free = [j for j in range(ncols) if j not in piv]
    basis = []
    for fcol in free:
        vec = [0] * ncols
        vec[fcol] = 1
        for pcol, prow in piv.items():
            if prow[fcol]:
                vec[pcol] = F.neg(prow[fcol])
        basis.append(vec)
    return basis


def det_gf(F, mat):
    n = len(mat)
    A = [row[:] for row in mat]
    sgn = 1
    for k in range(n):
        piv = None
        for i in range(k, n):
            if A[i][k] != 0:
                piv = i
                break
        if piv is None:
            return 0
        if piv != k:
            A[k], A[piv] = A[piv], A[k]
            sgn = -sgn
        invp = F.inv(A[k][k])
        for i in range(k + 1, n):
            if A[i][k] != 0:
                fac = F.mul(A[i][k], invp)
                for j in range(k, n):
                    if A[k][j]:
                        A[i][j] = F.sub(A[i][j], F.mul(fac, A[k][j]))
    prod = 1
    for i in range(n):
        prod = F.mul(prod, A[i][i])
    return prod if sgn == 1 else F.neg(prod)


# ==============================================================================
# Exact Elliptic Net via Confluent Determinant (Zhang v1 nets.tex, ALL chars!)
# ==============================================================================
def confluent_net(E, cols, v):
    """Exact W_v(cols) over GF in ALL characteristics (incl. char 2 ordinary a1!=0)."""
    F = E.F
    a1, a2, a3, a4, a6 = E.a
    active = [(i, abs(vi), 1 if vi > 0 else -1) for i, vi in enumerate(v) if vi != 0]
    if not active:
        return 0
    u = sum(mi for _, mi, _ in active)

    def poly_mul(p1, p2, lim):
        out = [0] * lim
        for i, x in enumerate(p1[:lim]):
            if x:
                for j, y in enumerate(p2[:lim - i]):
                    if y:
                        out[i + j] = F.add(out[i + j], F.mul(x, y))
        return out

    def eta_series(pt, eps_sgn, m_i):
        x0, y0 = pt
        Zi = E.Z_coord(pt)
        assert Zi != 0, "2-torsion point in confluent net!"
        n_coeffs = [
            F.add(F.add(F.pow(x0, 3), F.mul(a2, F.mul(x0, x0))), F.add(F.mul(a4, x0), a6)),
            F.add(F.add(F.scale(3, F.mul(x0, x0)), F.scale(2, F.mul(a2, x0))), a4),
            F.add(F.scale(3, x0), a2),
            1,
        ]
        b0 = y0 if eps_sgn == 1 else F.neg(F.add(y0, E.L_val(x0)))
        b = [b0]
        inv_den = F.inv(Zi if eps_sgn == 1 else F.neg(Zi))
        for h in range(1, m_i):
            nh = n_coeffs[h] if h < 4 else 0
            rhs = F.sub(nh, F.mul(a1, b[h - 1]))
            for j in range(1, h):
                rhs = F.sub(rhs, F.mul(b[j], b[h - j]))
            b.append(F.mul(inv_den, rhs))
        return b

    mat = []
    for idx_c, m_i, eps_sgn in active:
        pt = cols[idx_c]
        x0 = pt[0]
        eta = eta_series(pt, eps_sgn, m_i)
        x_ser = [x0] + ([1] if m_i >= 2 else []) + [0] * max(0, m_i - 2)
        xp = [[1] + [0] * (m_i - 1)]
        for _ in range(u):
            xp.append(poly_mul(xp[-1], x_ser, m_i))
        cols_ser = [xp[0]]
        k_deg = 1
        while len(cols_ser) < u:
            cols_ser.append(xp[k_deg])
            if len(cols_ser) < u:
                cols_ser.append(poly_mul(xp[k_deg - 1], eta, m_i))
            k_deg += 1
        for h in range(m_i):
            mat.append([cols_ser[j][h] for j in range(u)])

    det_val = det_gf(F, mat)
    sgn_tot = 1
    num_fac = 1
    den_fac = 1
    for pos_a, (idx_a, m_a, eps_a) in enumerate(active):
        h_a = m_a * (m_a - 1) // 2
        if h_a % 2 == 1:
            sgn_tot = -sgn_tot
        exp_e = m_a * u + sum(m_a * active[pos_b][1] for pos_b in range(pos_a + 1, len(active)))
        if eps_a == -1 and exp_e % 2 == 1:
            sgn_tot = -sgn_tot
        Za = E.Z_coord(cols[idx_a])
        base_z = F.neg(Za) if eps_a == 1 else Za
        num_fac = F.mul(num_fac, F.pow(base_z, h_a))
        for pos_b in range(pos_a + 1, len(active)):
            idx_b, m_b, eps_b = active[pos_b]
            if eps_a == eps_b:
                dx = F.sub(cols[idx_b][0], cols[idx_a][0])
                assert dx != 0, "Colliding x-coordinates in confluent net!"
                den_fac = F.mul(den_fac, F.pow(dx, m_a * m_b))
    res = F.div(F.mul(det_val, num_fac), den_fac)
    return res if sgn_tot == 1 else F.neg(res)


def rank1_net_table(E, P, max_n):
    """Compute W_n(P) for -max_n <= n <= max_n via Ward recursion (handles M=3 cleanly too!)."""
    F = E.F
    r = E.order(P)
    assert r % 2 == 1 and r >= 3
    # Compute W_0, W_1, W_2, W_3, W_4 directly via confluent_net!
    W = {}
    for n in range(0, min(max_n, 4) + 1):
        W[n] = confluent_net(E, [P], [n])
    assert W[0] == 0 and W[1] == 1 and W[2] == E.Z_coord(P)
    # Use Ward recurrence: W_{m+n} W_{m-n} = W_{m+1} W_{m-1} W_n^2 - W_{n+1} W_{n-1} W_m^2
    for k in range(5, max_n + 1):
        if k % 2 == 1:
            m = (k + 1) // 2
            n = (k - 1) // 2
            # W_{2m-1} W_1 = W_{m+1} W_{m-1} W_n^2 - W_{n+1} W_{n-1} W_m^2
            W[k] = F.sub(
                F.mul(F.mul(W[m + 1], W[m - 1]), F.mul(W[n], W[n])),
                F.mul(F.mul(W[n + 1], W[n - 1]), F.mul(W[m], W[m])),
            )
        else:
            m = k // 2 + 1
            n = k // 2 - 1
            # W_{2(k/2)} W_2 = W_{m+1} W_{m-1} W_n^2 - W_{n+1} W_{n-1} W_m^2
            num = F.sub(
                F.mul(F.mul(W[m + 1], W[m - 1]), F.mul(W[n], W[n])),
                F.mul(F.mul(W[n + 1], W[n - 1]), F.mul(W[m], W[m])),
            )
            W[k] = F.div(num, W[2])
    # Extend negative indices
    for n in range(1, max_n + 1):
        W[-n] = F.neg(W[n])
    # Sanity check against confluent_net on n = r, r+1, r+2
    assert W[r] == 0
    if max_n >= r + 2 and r <= 11:
        assert W[r + 1] == confluent_net(E, [P], [r + 1])
        assert W[r + 2] == confluent_net(E, [P], [r + 2])
    return W


def period_constants_and_f(E, P, M=None):
    """Return (rho, chi, nu_M, list of (mu, f_period_M, h_period_M)) for compatible roots."""
    F = E.F
    r = E.order(P)
    if M is None:
        M = r
    assert M % r == 0 and M % 2 == 1 and math.gcd(M, F.p) == 1
    W = rank1_net_table(E, P, max(M + 2, r + 2))
    rho_M = F.div(F.mul(F.mul(W[M + 1], W[M + 1]), W[2]), W[M + 2])
    chi_M = F.div(W[M + 1], rho_M)
    nu_M = F.mul(rho_M, F.pow(chi_M, -(M - 1) // 2))
    rho_r = F.div(F.mul(F.mul(W[r + 1], W[r + 1]), W[2]), W[r + 2])
    chi_r = F.div(W[r + 1], rho_r)
    nu_r = F.mul(rho_r, F.pow(chi_r, -(r - 1) // 2))
    assert F.pow(nu_r, M // r) == nu_M

    roots = F.mth_roots(nu_M, M)
    out = []
    for mu in roots:
        compat = (F.pow(mu, r) == nu_r)
        f = [F.mul(W[i], F.pow(mu, -i * i)) for i in range(M)]
        # Verify eq. (8) periodicity and oddness
        assert f[0] == 0
        for i in range(1, M):
            assert f[M - i] == F.neg(f[i])
        f_next = [F.mul(W[M + i], F.pow(mu, -(M + i) ** 2)) for i in range(3)]
        assert f_next == f[:3]
        h = [F.div(z, f[1]) for z in f]
        out.append((mu, compat, f, h))
    return W, rho_M, chi_M, nu_M, out


def integral_g_and_G(E, P, f, M):
    """
    Compute exact integral g_i^int = f_i * (A~_i - (i/M)*Delta_M) (i!=0), g_0^int = 1,
    and exact G = sum_{i mod M} g_i^int directly over F_q (works in ALL chars, incl. char 2 with a1 != 0!).
    """
    F = E.F
    a1 = E.a[0]
    assert E.order(P) == M and M % 2 == 1 and math.gcd(M, F.p) == 1
    Atilde = [0] * M
    Atilde[1] = 0
    cur = P
    for k in range(1, M - 1):
        lam = E.slope(cur, P)
        Atilde[k + 1] = F.sub(Atilde[k], lam)
        cur = E.add(cur, P)
    # Consistency check: Atilde[M-2] + Atilde[2] == Atilde[M-1] for M >= 5
    if M >= 5:
        assert F.add(Atilde[M - 2], Atilde[2]) == Atilde[M - 1]
    Delta_M = F.add(Atilde[M - 1], a1)
    inv_M = F.inv(F.from_int(M))
    g = [1]  # g_0 = 1
    for i in range(1, M):
        term = F.sub(Atilde[i], F.mul(F.mul(F.from_int(i), inv_M), Delta_M))
        g.append(F.mul(f[i], term))
    G = 0
    for val in g:
        G = F.add(G, val)
    assert G != 0, "Hit constant G vanished!"
    return g, G


# ==============================================================================
# Literal M^2-branch eq. (4) Trace Evaluation over F_q (ZERO complex numbers!)
# ==============================================================================
def literal_eq4_trace_branches(E, P, M, delta, alpha, x, j, fibers, W1, gauge=1, Q=None, beta=None):
    """
    Evaluate ALL M^2 branches of the normalized eq. (4) trace N_j(x*e; T)
    PURELY ALGEBRAICALLY over F_q using exact 2-point or 3-point confluent nets!
    - If Q is None: integer anchors T_i = alpha_i * P (uses 2-point net on (P, Y)).
    - If Q is given: geometric anchors T_i = alpha_i * P + beta_i * Q in B_0 (uses 3-point net on (P, Q, Y)).
    gauge=+1 uses W_{(1,M)} (valid for x != M-1); gauge=-1 uses W_{(-1,M)} (valid for x != 1).
    Returns (sum_Nj, dict {Y: branch_contribution}).
    """
    F = E.F
    assert 1 <= x < M
    V = E.mul(x, P)
    assert V in fibers and len(fibers[V]) == M * M
    star = delta.index(1)
    z_vec = [alpha[i] + (M * j if i == star else 0) for i in range(len(delta))]
    assert sum(d * z for d, z in zip(delta, z_vec)) == M * j
    if Q is not None:
        assert beta is not None and sum(d * b for d, b in zip(delta, beta)) == 0
    inv_M = F.inv(F.from_int(M))

    if Q is None:
        max_z = max(abs(z) for z in z_vec)
        W_big = W1 if max_z + 2 < len(W1) // 2 else rank1_net_table(E, P, max(max_z + 3, M + 3))
        prod_Wz = 1
        for z in z_vec:
            assert W_big[z] != 0, f"Zero denominator W_{z} for anchor alpha={alpha}"
            prod_Wz = F.mul(prod_Wz, W_big[z])
    else:
        W_big = W1
        prod_Wz = 1
        for z, b in zip(z_vec, beta):
            w = confluent_net(E, [P, Q], [z, b])
            assert w != 0, f"Zero denominator W_({z},{b}) for anchor"
            prod_Wz = F.mul(prod_Wz, w)
    inv_prod_Wz = F.inv(prod_Wz)

    if gauge == 1:
        assert x != M - 1
        pref_x = F.mul(F.pow(W_big[x], 2 - j), F.pow(W_big[x + 1], j))
    else:
        assert x != 1
        pref_x = F.mul(F.pow(W_big[x], 2 + j), F.pow(W_big[x - 1], -j))

    branches = {}
    total = 0
    for Y in fibers[V]:
        W0M = confluent_net(E, [P, Y], [0, M])
        assert W0M != 0
        if gauge == 1:
            W1M = confluent_net(E, [P, Y], [1, M])
            assert W1M != 0
            frame = F.mul(F.mul(F.pow(W0M, j - 1), F.pow(W1M, -j)), pref_x)
        else:
            Wm1M = confluent_net(E, [P, Y], [-1, M])
            assert Wm1M != 0
            frame = F.mul(F.mul(F.pow(W0M, -j - 1), F.pow(Wm1M, j)), pref_x)
        prod_num = 1
        if Q is None:
            for z, d in zip(z_vec, delta):
                prod_num = F.mul(prod_num, confluent_net(E, [P, Y], [z, d]))
        else:
            for z, b, d in zip(z_vec, beta, delta):
                prod_num = F.mul(prod_num, confluent_net(E, [P, Q, Y], [z, b, d]))
        br = F.mul(F.mul(inv_M, frame), F.mul(prod_num, inv_prod_Wz))
        branches[Y] = br
        total = F.add(total, br)
    return total, branches


# ==============================================================================
# TEST 1: Direct Algebraic Verification of Eq. (B) & Condition 2/3 on Literal Traces
# ==============================================================================
def test1_literal_eq4_and_eqB():
    print("=== TEST 1: Literal M^2-Branch Eq. (4) Trace, Eq. (B) Weil Character, & Full-Rank Rigidity ===")
    cases = []

    # 1) Char 2 supersingular F_64 (#E=81=(Z/9)^2), M=3, D=10 (2 | 10!)
    F64 = GF(2, e=6)
    E_c2ss = EllipticCurve(F64, (0, 0, 1, 0, 0))
    cases.append((F64, E_c2ss, 3, (1, 1, 2, 2), False, "Char 2 SS F_64 (#E=81), M=3 (2|10)"))

    # 2) Char 2 ORDINARY F_64 (a1=1 != 0!, #E=54 = Z/18 x Z/3 => full [3]^{-1}(P) splits!), M=3 (2 | 10!)
    found_c2ord = False
    for a2 in (0, F64.gen):
        for a6 in range(1, F64.q):
            E_try = EllipticCurve(F64, (1, a2, 0, 0, a6))
            pts = E_try.all_points()
            if len(pts) == 54:
                fibs = {}
                for Q in pts:
                    fibs.setdefault(E_try.mul(3, Q), []).append(Q)
                if len(fibs[None]) == 9 and any(Q and len(fibs.get(Q, ())) == 9 for Q in fibs[None]):
                    cases.append((F64, E_try, 3, (1, 1, 2, 2), False,
                                  f"Char 2 ORD F_64 (a1=1, a2={a2}, a6={a6}, #E=54), M=3 (2|10)"))
                    found_c2ord = True
                    break
        if found_c2ord:
            break
    assert found_c2ord, "Failed to find char 2 ordinary curve with [3]^{-1}(P) in F_64"

    # 3) Char 5 ORDINARY F_25 (#E=27 = Z/9 x Z/3 => full [3]^{-1}(P) splits!), M=3 (5 | 10!)
    F25 = GF(5, e=2)
    E_c5ord = None
    for a4 in range(1, F25.q):
        for a6 in range(1, F25.q):
            try:
                Et = EllipticCurve(F25, (0, 0, 0, a4, a6))
            except AssertionError:
                continue
            pts = Et.all_points()
            if len(pts) == 27:
                fibs = {}
                for Q in pts:
                    fibs.setdefault(Et.mul(3, Q), []).append(Q)
                if len(fibs[None]) == 9:
                    for Ptry in fibs[None]:
                        if Ptry and len(fibs.get(Ptry, ())) == 9:
                            _, _, _, _, roots = period_constants_and_f(Et, Ptry, 3)
                            if any(c for _, c, _, _ in roots):
                                E_c5ord = Et
                                cases.append((F25, Et, 3, (1, 1, 2, 2), False,
                                              f"Char 5 ORD F_25 (a4={a4}, a6={a6}, #E=27), M=3 (5|10)"))
                                break
            if E_c5ord is not None:
                break
        if E_c5ord is not None:
            break
    assert E_c5ord is not None

    # 4) Prime field F_19 (#E=27 = Z/9 x Z/3), M=3
    F19 = GF(19, e=1)
    E_19 = None
    for b in range(1, 19):
        Et = EllipticCurve(F19, (0, 0, 0, 0, b))
        pts = Et.all_points()
        if len(pts) == 27:
            fibs = {}
            for Q in pts:
                fibs.setdefault(Et.mul(3, Q), []).append(Q)
            if len(fibs[None]) == 9 and any(Q and len(fibs.get(Q, ())) == 9 for Q in fibs[None]):
                E_19 = Et
                cases.append((F19, Et, 3, (1, 1, 2, 2), False, f"Prime F_19 (a6={b}, #E=27), M=3"))
                break
    assert E_19 is not None

    # 5) Prime field F_131 (#E=125 = Z/25 x Z/5), M=5 (tests BOTH integer anchors AND geometric anchors!)
    F131 = GF(131, e=1)
    E_131 = None
    for a4 in range(1, 30):
        for a6 in range(1, 131):
            try:
                Et = EllipticCurve(F131, (0, 0, 0, a4, a6))
            except AssertionError:
                continue
            pts = Et.all_points()
            if len(pts) == 125:
                t5 = [Q for Q in pts if Q is not None and Et.mul(5, Q) is None]
                if len(t5) == 24:
                    E_131 = Et
                    cases.append((F131, Et, 5, (1, 1, 2, 2, 4), True,
                                  f"Prime F_131 (a4={a4}, a6={a6}, #E=125), M=5"))
                    break
        if E_131 is not None:
            break
    assert E_131 is not None

    for F, E, M, delta, test_int_full, desc in cases:
        pts = E.all_points()
        fibers = {}
        for Q in pts:
            fibers.setdefault(E.mul(M, Q), []).append(Q)
        assert len(fibers[None]) == M * M

        P = None
        mu_f_h = None
        for Q in fibers[None]:
            if Q is None or E.order(Q) != M:
                continue
            if Q not in fibers or len(fibers[Q]) != M * M:
                continue
            W1, _, _, _, roots = period_constants_and_f(E, Q, M)
            compat_roots = [(mu, f, h) for mu, comp, f, h in roots if comp]
            if compat_roots:
                P = Q
                mu_f_h = (W1, compat_roots[0])
                break
        assert P is not None, f"No suitable P found on {desc}"
        W1, (mu, f, h) = mu_f_h
        EM = fibers[None]

        # Pick an auxiliary point Q0 not colliding with x(P) or any x(Y) in [M]^{-1}(xP), and Z(Q0) != 0
        bad_x = {P[0]}
        for x in range(1, M):
            for Y in fibers[E.mul(x, P)]:
                bad_x.add(Y[0])
        Q0 = next((pt for pt in pts[1:] if pt[0] not in bad_x and E.Z_coord(pt) != 0), None)
        assert Q0 is not None, f"No non-colliding Q0 on {desc}"

        # Generate diverse geometric anchors T_i = alpha_i*P + beta_i*Q0 in B_0 with T_i != O
        rng = Random(2026 + M + F.q)
        geom_anchors = []
        seen = set()
        h_len = len(delta)
        assert delta[0] == 1
        for _ in range(800):
            ar = [rng.randint(-2, 2) for _ in range(h_len - 1)]
            br = [rng.randint(-2, 2) for _ in range(h_len - 1)]
            a0 = -sum(delta[i + 1] * ar[i] for i in range(h_len - 1))
            b0 = -sum(delta[i + 1] * br[i] for i in range(h_len - 1))
            al = (a0,) + tuple(ar)
            be = (b0,) + tuple(br)
            # Skip if any T_i == O or if any (al_i, be_i) collides with 0
            if any(E.add(E.mul(a, P), E.mul(b, Q0)) is None for a, b in zip(al, be)):
                continue
            if (al, be) in seen:
                continue
            seen.add((al, be))
            geom_anchors.append((al, be))
            if len(geom_anchors) >= M + 3:
                break
        assert len(geom_anchors) >= M + 2

        # Check (a): Both +1 and -1 gauges match identically for x=2 (when M>=5)
        if M >= 5:
            al0, be0 = geom_anchors[0]
            val_p, br_p = literal_eq4_trace_branches(E, P, M, delta, al0, 2, 2, fibers, W1, gauge=1, Q=Q0, beta=be0)
            val_m, br_m = literal_eq4_trace_branches(E, P, M, delta, al0, 2, 2, fibers, W1, gauge=-1, Q=Q0, beta=be0)
            assert val_p == val_m and br_p == br_m, f"Gauge mismatch on {desc}"

        # Check (b): M-periodicity n_{j+M}(x) == n_j(x) directly on literal eq. (4) traces!
        al0, be0 = geom_anchors[0]
        Nj0, _ = literal_eq4_trace_branches(E, P, M, delta, al0, 1, 1, fibers, W1, gauge=1, Q=Q0, beta=be0)
        NjM, _ = literal_eq4_trace_branches(E, P, M, delta, al0, 1, 1 + M, fibers, W1, gauge=1, Q=Q0, beta=be0)
        assert F.mul(F.pow(mu, -2), Nj0) == F.mul(F.pow(mu, -2 * (1 + M)), NjM), f"M-periodicity failed on {desc}"

        # Check (c): DIRECT VERIFICATION OF EQ. (B) Weil character e_M(P, U)^j!
        # Compare branch double ratio across TWO completely different geometric anchors!
        Y0 = fibers[P][0]
        weil_map = {}
        for t_idx in (0, 1):
            al, be = geom_anchors[t_idx]
            _, br0 = literal_eq4_trace_branches(E, P, M, delta, al, 1, 0, fibers, W1, gauge=1, Q=Q0, beta=be)
            _, br1 = literal_eq4_trace_branches(E, P, M, delta, al, 1, 1, fibers, W1, gauge=1, Q=Q0, beta=be)
            _, br2 = literal_eq4_trace_branches(E, P, M, delta, al, 1, 2, fibers, W1, gauge=1, Q=Q0, beta=be)
            base_r1 = F.div(br1[Y0], br0[Y0])
            base_r2 = F.div(br2[Y0], br0[Y0])
            cur_map = {}
            for U in EM:
                YU = E.add(Y0, U)
                r1 = F.div(F.div(br1[YU], br0[YU]), base_r1)
                r2 = F.div(F.div(br2[YU], br0[YU]), base_r2)
                assert F.pow(r1, M) == 1
                assert r2 == F.mul(r1, r1)
                cur_map[U] = r1
            if t_idx == 0:
                weil_map = cur_map
            else:
                assert cur_map == weil_map, f"Eq. (B) Weil character depended on anchor T on {desc}!"
        for U1 in EM[:min(10, len(EM))]:
            for U2 in EM[:min(10, len(EM))]:
                assert weil_map[E.add(U1, U2)] == F.mul(weil_map[U1], weil_map[U2])
        assert len(set(weil_map.values())) == M
        assert weil_map[P] == 1

        # Check (d): ACTUAL eq. (4) traces n_j(x; T) across geometric anchors T in B_0 have FULL RANK M,
        # AND the raw eq. (A) linear system built from actual traces has EXACT RANK M^2 - M - 1!
        eqA_rows = []
        for x in range(1, M):
            g_use = 1 if x != M - 1 else -1
            trace_rows = []
            for al, be in geom_anchors:
                n_row = []
                for j in range(M):
                    Nj, _ = literal_eq4_trace_branches(E, P, M, delta, al, x, j, fibers, W1, gauge=g_use, Q=Q0, beta=be)
                    n_row.append(F.mul(F.pow(mu, -2 * j * x), Nj))
                trace_rows.append(n_row)
                a_row = [0] * (M * M)
                h1x = h[(1 + x) % M]
                for j in range(M):
                    nj = n_row[j]
                    for k in range(M):
                        c1 = F.mul(nj, h[(k + 1 - j + x) % M])
                        c2 = F.mul(n_row[k], F.mul(h1x, h[(k + 1 - j) % M]))
                        a_row[j * M + k] = F.sub(c1, c2)
                eqA_rows.append(a_row)
            rk_n = matrix_rank(F, trace_rows, M)
            assert rk_n == M, f"Geometric-anchor eq. (4) trace rank was {rk_n} != {M} at x={x} on {desc}!"
        rk_A = matrix_rank(F, eqA_rows, M * M)
        assert rk_A == M * M - M - 1, f"Raw eq. (A) rank was {rk_A} != {M*M - M - 1} on {desc}!"

        extra = ""
        if test_int_full:
            # Also verify PURE INTEGER anchors t_i*P give full rank M and eqA rank M^2-M-1 on F_131 M=5!
            int_anchors = []
            for _ in range(200):
                rest = [rng.randint(-2 * M, 2 * M) for _ in range(h_len - 1)]
                t0 = -sum(delta[i + 1] * rest[i] for i in range(h_len - 1))
                tv = (t0,) + tuple(rest)
                if any(ti % M == 0 for ti in tv):
                    continue
                int_anchors.append(tv)
                if len(int_anchors) >= M + 3:
                    break
            int_eqA = []
            for x in range(1, M):
                g_use = 1 if x != M - 1 else -1
                tr_i = []
                for tv in int_anchors:
                    n_row = [F.mul(F.pow(mu, -2 * j * x),
                                   literal_eq4_trace_branches(E, P, M, delta, tv, x, j, fibers, W1, gauge=g_use)[0])
                             for j in range(M)]
                    tr_i.append(n_row)
                    h1x = h[(1 + x) % M]
                    a_row = [F.sub(F.mul(n_row[j], h[(k + 1 - j + x) % M]),
                                   F.mul(n_row[k], F.mul(h1x, h[(k + 1 - j) % M])))
                             for j in range(M) for k in range(M)]
                    int_eqA.append(a_row)
                assert matrix_rank(F, tr_i, M) == M
            assert matrix_rank(F, int_eqA, M * M) == M * M - M - 1
            extra = " + pure integer-anchor rank=5/5, eq.(A)=19/19"
        elif desc.startswith("Char 2 SS F_64"):
            # Confirm threshold necessity: at M=3 < H on F64 SS (P=(0,0)), pure integer anchors only have rank 1/3!
            int_rows = []
            for tv in [(1, 1, 1, -2), (1, -1, 1, -1), (2, 2, 2, -4), (2, -2, 1, -1)]:
                int_rows.append([F.mul(F.pow(mu, -2 * j),
                                       literal_eq4_trace_branches(E, P, 3, delta, tv, 1, j, fibers, W1, gauge=1)[0])
                                 for j in range(3)])
            rk_int = matrix_rank(F, int_rows, 3)
            assert rk_int == 1, f"Expected M=3 integer-anchor degeneracy rk=1, got {rk_int}"
            extra = " (note: pure integer anchors at M=3<H degenerate to rk=1/3, confirming §3 M>H threshold is genuinely needed!)"

        print(f"  [PASS] {desc}: eq.(B) Weil char exact (|im|={M}), geom trace rk={M}/{M}, eq.(A) rk={rk_A}/{M*M-M-1}{extra}")


# ==============================================================================
# TEST 2: Critical p | M^2 + 1 Scheme-Theoretic Descent & Full-Rank Stress Test
# ==============================================================================
def rr_row(F, P, d):
    """Basis of H^0(E, d[O]): 1, x, y, x^2, xy, x^3, x^2 y, ..."""
    if P is None:
        return [0] * (d - 1) + [1]
    x, y = P
    out = [1]
    xp = 1
    for j in range(2, d + 1):
        if j % 2 == 0:
            xp = F.mul(xp, x)
            out.append(xp)
        else:
            # j = 2k + 1 => x^{k-1} * y (for j=3: 1*y; for j=5: x*y; etc.)
            k = (j - 3) // 2
            out.append(F.mul(F.pow(x, k) if k else 1, y))
    return out


def poly_mul_gf(F, p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                if b:
                    out[i + j] = F.add(out[i + j], F.mul(a, b))
    return out


def poly_add_gf(F, p, q):
    n = max(len(p), len(q))
    out = [0] * n
    for i in range(n):
        a = p[i] if i < len(p) else 0
        b = q[i] if i < len(q) else 0
        out[i] = F.add(a, b)
    return out


def poly_sub_gf(F, p, q):
    n = max(len(p), len(q))
    out = [0] * n
    for i in range(n):
        a = p[i] if i < len(p) else 0
        b = q[i] if i < len(q) else 0
        out[i] = F.sub(a, b)
    return out


def ec_func_mul(E, f1, f2):
    """Exact multiplication of (A1(x) + B1(x)*y) and (A2(x) + B2(x)*y) in k[E] mod y^2 + L(x)y = N(x)."""
    F = E.F
    a1, a2, a3, a4, a6 = E.a
    N_poly = [a6, a4, a2, 1]
    L_poly = [a3, a1]
    A1, B1 = f1
    A2, B2 = f2
    B1B2 = poly_mul_gf(F, B1, B2)
    newA = poly_add_gf(F, poly_mul_gf(F, A1, A2), poly_mul_gf(F, B1B2, N_poly))
    newB = poly_sub_gf(F, poly_add_gf(F, poly_mul_gf(F, A1, B2), poly_mul_gf(F, B1, A2)), poly_mul_gf(F, B1B2, L_poly))
    return (newA, newB)


def ec_func_to_rr_vec(F, fn, D):
    """Convert (A(x), B(x)) in H^0(E, D[O]) to vector in basis [1, x, y, x^2, xy, x^3, x^2 y, ...]."""
    A, B = fn
    vec = [0] * D
    vec[0] = A[0] if len(A) > 0 else 0
    for j in range(2, D + 1):
        if j % 2 == 0:
            k = j // 2
            vec[j - 1] = A[k] if k < len(A) else 0
        else:
            k = (j - 3) // 2
            vec[j - 1] = B[k] if k < len(B) else 0
    return vec


def verify_span_and_fiber(E, M, mode, desc, need_fiber=True):
    """
    Reconstruct S(., T) in H^0(E, L^D) (D = M^2+1) and check global rank == D
    (and fiber rank == M^2 when E[M] splits over F_q).
    mode in {"ones", "(1,M)", "ones_fast"}.
    - "ones": exact kernel_basis from D-1 random zeros on E (for D <= 50).
    - "ones_fast": exact O(D^2) product of valid zero-sum secant/vertical lines in k[E]
      (a genuine subset of B_0 = ker((1,...,1)^t) with all T_i != O!).
    - "(1,M)": exact kernel_basis on [M]^{-1}(Z) for delta = (1, M).
    """
    F = E.F
    D = M * M + 1
    pts = E.all_points()
    assert len(pts) > D + 2, f"Need more points on {desc}: #E={len(pts)}, D={D}"
    rng = Random(31415 + M + F.q)
    coeffs = []

    if mode == "ones_fast":
        aff = pts[1:]
        assert D % 2 == 0 and D >= 6
        tries = 0
        while len(coeffs) < D + 10 and tries < 8 * D:
            tries += 1
            # Multiply 2 random secant lines (6 zeros with pairwise zero-sum triples) + (D-6)/2 vertical lines (D-6 zeros)
            fn = ([1], [0])
            ok = True
            for _ in range(2):
                P1, P2 = rng.sample(aff, 2)
                if P1[0] == P2[0] or E.add(P1, P2) is None:
                    ok = False
                    break
                lam = E.slope(P1, P2)
                nu = F.sub(P1[1], F.mul(lam, P1[0]))
                # Line y - lam*x - nu = (-nu - lam*x) + 1*y vanishes at P1, P2, -(P1+P2) (all nonzero!)
                fn = ec_func_mul(E, fn, ([F.neg(nu), F.neg(lam)], [1]))
            if not ok:
                continue
            m_vert = (D - 6) // 2
            chosen = rng.sample(aff, m_vert)
            # Multiply prod (x - x_i) as polynomial in x first
            vx = [1]
            for Q in chosen:
                vx = poly_mul_gf(F, vx, [F.neg(Q[0]), 1])
            fn = ec_func_mul(E, fn, (vx, [0]))
            vec = ec_func_to_rr_vec(F, fn, D)
            # Verify top coefficient doesn't exceed pole order D
            assert all(c == 0 for c in fn[0][D // 2 + 1:])
            assert all(c == 0 for c in fn[1][(D - 3) // 2 + 1:])
            coeffs.append(vec)
    elif mode == "ones":
        rows = {P: rr_row(F, P, D) for P in pts}
        aff = pts[1:]
        tries = 0
        while len(coeffs) < D + 12 and tries < 6 * D:
            tries += 1
            zeros = rng.sample(aff, D - 1)
            S = None
            for P in zeros:
                S = E.add(S, P)
            if S is None:
                continue
            kb = kernel_basis(F, [rows[P] for P in zeros], D)
            assert len(kb) == 1
            coeffs.append(kb[0])
    else:
        rows = {P: rr_row(F, P, D) for P in pts}
        fibers = {}
        for P in pts:
            fibers.setdefault(E.mul(M, P), []).append(P)
        assert len(fibers[None]) == M * M
        for Z, fib in fibers.items():
            if E.mul(M, Z) is None:
                continue
            kb = kernel_basis(F, [rows[P] for P in fib], D)
            assert len(kb) == 1
            coeffs.append(kb[0])
            if len(coeffs) >= D + 15:
                break

    assert len(coeffs) >= D, f"Under-sampled on {desc}: only {len(coeffs)} samples < D={D}"
    global_rk = matrix_rank(F, coeffs, D)
    assert global_rk == D, f"Global rank failed on {desc}: got {global_rk}, expected {D}"

    fiber_msg = "n/a (E[M] not split over F_q)"
    if need_fiber:
        rows = {P: rr_row(F, P, D) for P in pts}
        fibers = {}
        for P in pts:
            fibers.setdefault(E.mul(M, P), []).append(P)
        assert len(fibers[None]) == M * M
        V = next((Z for Z in fibers if Z is not None and len(fibers[Z]) == M * M and E.mul(M, Z) is None), None)
        if V is None:
            V = next(Z for Z in fibers if Z is not None and len(fibers[Z]) == M * M)
        evals = []
        for co in coeffs:
            ev = []
            for Y in fibers[V]:
                ry = rows[Y]
                s = 0
                for a, b in zip(co, ry):
                    if a and b:
                        s = F.add(s, F.mul(a, b))
                ev.append(s)
            evals.append(ev)
        fiber_rk = matrix_rank(F, evals, M * M)
        assert fiber_rk == M * M, f"Fiber rank failed on {desc}: got {fiber_rk}, expected {M*M}"
        fiber_msg = f"{fiber_rk}/{M*M}"
    print(f"  [PASS] {desc}: p={F.p}, M={M}, D={D} (p|D={D % F.p == 0}, p^2|D={D % (F.p*F.p) == 0}), "
          f"global_rank={global_rk}/{D}, fiber_rank={fiber_msg}", flush=True)


def test2_p_divides_M2_plus_1_descent():
    print("\n=== TEST 2: Critical p | M^2+1 Scheme-Theoretic Descent & Full-Rank Stress Test ===")
    # 1) Char 2 supersingular, M=3 (D=10, 2|10)
    F64 = GF(2, e=6)
    verify_span_and_fiber(EllipticCurve(F64, (0, 0, 1, 0, 0)), 3, "ones",
                          "Char 2 SS F_64, M=3 (2|10)", need_fiber=True)

    # 2) Char 2 ORDINARY (a1=1), M=3 (D=10, 2|10): delta=ones on F_64, AND delta=(1,3) on F_256 (needs >=11 fibers => #E >= 99)!
    E_c2ord64 = None
    for a2 in (0, F64.gen):
        for a6 in range(1, F64.q):
            Et = EllipticCurve(F64, (1, a2, 0, 0, a6))
            if len(Et.all_points()) == 54:
                t3 = [Q for Q in Et.all_points() if Q is not None and Et.mul(3, Q) is None]
                if len(t3) == 8:
                    E_c2ord64 = Et
                    break
        if E_c2ord64 is not None:
            break
    assert E_c2ord64 is not None
    verify_span_and_fiber(E_c2ord64, 3, "ones", "Char 2 ORD F_64 (delta=ones), M=3 (2|10)", need_fiber=True)

    F256 = GF(2, e=8)
    E_c2ord256 = None
    for a2 in (0, F256.gen):
        for a6 in range(1, F256.q):
            Et = EllipticCurve(F256, (1, a2, 0, 0, a6))
            pts = Et.all_points()
            if len(pts) % 9 == 0 and len(pts) >= 180:
                t3 = [Q for Q in pts if Q is not None and Et.mul(3, Q) is None]
                if len(t3) == 8:
                    E_c2ord256 = Et
                    break
        if E_c2ord256 is not None:
            break
    assert E_c2ord256 is not None
    verify_span_and_fiber(E_c2ord256, 3, "(1,M)", "Char 2 ORD F_256 (delta=(1,3)), M=3 (2|10)", need_fiber=True)

    # 3) Char 2 supersingular F_256, M=5 (D=26, 2|26) AND composite M=9 (D=82, 2|82)
    E_256ss = EllipticCurve(F256, (0, 0, 1, 0, 0))  # #E(F_256) = 256+1-32 = 225 = 15^2 => E[5] splits!
    assert len(E_256ss.all_points()) == 225
    verify_span_and_fiber(E_256ss, 5, "ones", "Char 2 SS F_256 (delta=ones), M=5 (2|26)", need_fiber=True)
    verify_span_and_fiber(E_256ss, 9, "ones_fast", "Char 2 SS F_256 composite M=9 (2|82)", need_fiber=False)

    # 4) Char 2 ORDINARY F_256 composite M=9 (D=82, 2|82)
    E_256ord = EllipticCurve(F256, (1, 0, 0, 0, 1))
    verify_span_and_fiber(E_256ord, 9, "ones_fast", "Char 2 ORD F_256 composite M=9 (2|82)", need_fiber=False)

    # 5) Char 5 SUPERSINGULAR & ORDINARY, M=3 (D=10, 5|10!):
    #    delta=ones on F_25, AND delta=(1,3) on F_625 (plenty of fibers for 3Z != O)!
    F25 = GF(5, e=2)
    E_5ss = next(EllipticCurve(F25, (0, 0, 0, 0, b)) for b in range(1, F25.q)
                 if len(EllipticCurve(F25, (0, 0, 0, 0, b)).all_points()) == 36)
    verify_span_and_fiber(E_5ss, 3, "ones", "Char 5 SS F_25 (delta=ones), M=3 (5|10)", need_fiber=True)

    F625 = GF(5, e=4)
    E_625ss = None
    for b in range(1, 30):
        Et = EllipticCurve(F625, (0, 0, 0, 0, b))  # j=0 => supersingular in char 5!
        pts = Et.all_points()
        if len(pts) % 9 == 0:
            t3 = [Q for Q in pts if Q is not None and Et.mul(3, Q) is None]
            if len(t3) == 8:
                E_625ss = Et
                break
    assert E_625ss is not None and E_625ss.j_inv == 0
    verify_span_and_fiber(E_625ss, 3, "(1,M)", "Char 5 SS F_625 (delta=(1,3)), M=3 (5|10)", need_fiber=True)

    E_625ord = None
    for a4 in range(1, 20):
        for a6 in range(1, 20):
            try:
                Et = EllipticCurve(F625, (0, 0, 0, a4, a6))
            except AssertionError:
                continue
            if Et.j_inv != 0 and len(Et.all_points()) % 9 == 0:
                t3 = [Q for Q in Et.all_points() if Q is not None and Et.mul(3, Q) is None]
                if len(t3) == 8:
                    E_625ord = Et
                    break
        if E_625ord is not None:
            break
    assert E_625ord is not None
    verify_span_and_fiber(E_625ord, 3, "(1,M)", "Char 5 ORD F_625 (delta=(1,3)), M=3 (5|10)", need_fiber=True)

    # 6) Char 5 with p^2 | D!! M=7, D=50 (5^2 = 25 | 50!!) BOTH supersingular and ordinary over F_125!
    F125 = GF(5, e=3)
    E_125ss = EllipticCurve(F125, (0, 0, 0, 0, 1))  # j=0, supersingular in char 5!
    E_125ord = EllipticCurve(F125, (0, 0, 0, 1, 1))
    assert E_125ss.j_inv == 0 and E_125ord.j_inv != 0
    verify_span_and_fiber(E_125ss, 7, "ones_fast", "Char 5 SS F_125, M=7 (5^2|50!)", need_fiber=False)
    verify_span_and_fiber(E_125ord, 7, "ones_fast", "Char 5 ORD F_125, M=7 (5^2|50!)", need_fiber=False)

    # 7) Char 41 composite odd M=9, D=82 (41 | 82!) over F_{41^2} = F_1681!
    F41_2 = GF(41, e=2)
    E_41 = EllipticCurve(F41_2, (0, 0, 0, 1, 1))
    verify_span_and_fiber(E_41, 9, "ones_fast", "Char 41 F_1681 composite M=9 (41|82!)", need_fiber=False)

    # 8) Char 17, M=13, D=170 (17 | 170!) over F_{17^2} = F_289!
    F17_2 = GF(17, e=2)
    E_17 = EllipticCurve(F17_2, (0, 0, 0, 1, 2))
    verify_span_and_fiber(E_17, 13, "ones_fast", "Char 17 F_289 M=13 (17|170!)", need_fiber=False)


# ==============================================================================
# TEST 3: Section 1 Convolution & Adversarial Matrix Escape Stress Test
# ==============================================================================
def build_Cj_rows(F, h, M):
    rows = []
    for x in range(1, M):
        h1x = h[(1 + x) % M]
        for j in range(M):
            row = [0] * (M * M)
            for k in range(M):
                row[j * M + k] = F.add(row[j * M + k], h[(k + 1 - j + x) % M])
                row[k * M + j] = F.sub(row[k * M + j], F.mul(h[(j + 1 - k) % M], h1x))
            rows.append(row)
    return rows


def test3_convolution_and_matrix_escapes():
    print("\n=== TEST 3: Section 1 Convolution & Adversarial Matrix Escape Attempts ===")
    # Includes M=3 (missed by check_masks.py), char 2 ordinary a1=1, char 3, composite M=9, 15, cyclic & non-cyclic!
    test_specs = [
        (GF(2, e=6), (1, 0, 0, 0, 1), 3, "Char 2 ORD F_64 (a1=1), M=3"),
        (GF(2, e=6), (0, 0, 1, 0, 0), 9, "Char 2 SS F_64 non-cyclic (Z/9)^2, composite M=9"),
        (GF(2, e=8), (0, 0, 1, 0, 0), 15, "Char 2 SS F_256 non-cyclic (Z/15)^2, composite M=15"),
        (GF(3, e=3), (0, 0, 0, 2, 1), 7, "Char 3 F_27, M=7"),
        (GF(5, e=2), (0, 0, 0, 0, 1), 3, "Char 5 SS F_25, M=3 (5|10)"),
        (GF(17, e=1), (0, 0, 0, 0, 1), 9, "Prime F_17 cyclic E=Z/18, composite M=9"),
        (GF(19, e=1), (0, 0, 0, 0, 1), 3, "Prime F_19 non-cyclic, M=3"),
        (GF(29, e=1), (0, 0, 0, 0, 1), 15, "Prime F_29 cyclic, composite M=15"),
    ]
    for F, coeffs, M, desc in test_specs:
        # Adjust a6 if needed so a point of order M exists with compatible root
        E = None
        P = None
        compat_list = []
        a1, a2, a3, a4, a6_init = coeffs
        for a6 in [a6_init] + list(range(1, min(F.q, 40))):
            try:
                Et = EllipticCurve(F, (a1, a2, a3, a4, a6))
            except AssertionError:
                continue
            pts = Et.all_points()
            if len(pts) % M != 0:
                continue
            for Q in pts[1:]:
                if Et.order(Q) == M:
                    _, _, _, _, roots = period_constants_and_f(Et, Q, M)
                    cl = [(mu, f, h) for mu, c, f, h in roots if c]
                    if cl:
                        E, P, compat_list = Et, Q, cl
                        break
            if E is not None:
                break
        assert E is not None, f"Could not find curve for {desc}"
        for mu, f, h in compat_list:
            # 1) Convolution kernel has rank M-1 (exact kernel = constants!)
            conv_rows = [[h[(x + i) % M] for i in range(M)] for x in range(M)]
            kb_conv = kernel_basis(F, conv_rows, M)
            assert len(kb_conv) == 1 and len(set(kb_conv[0])) == 1
            # 2) Full C_j(x)=0 system has rank M^2 - M - 1, kernel = {c*(1 - I) + diag(d)}
            cj_rows = build_Cj_rows(F, h, M)
            kb = kernel_basis(F, cj_rows, M * M)
            assert len(kb) == M + 1, f"Expected kernel dim {M+1}, got {len(kb)} on {desc}"
            for vec in kb:
                off_diag = {vec[j * M + k] for j in range(M) for k in range(M) if j != k}
                assert len(off_diag) == 1, f"Non-constant off-diagonal matrix escaped on {desc}!"
            # 3) Test adversarial non-constant off-diagonal escape families!
            def test_fails(mat_fn, name):
                vec = [mat_fn(j, k) for j in range(M) for k in range(M)]
                # Sanity check that the test matrix actually has non-constant off-diagonal!
                assert len({vec[j * M + k] for j in range(M) for k in range(M) if j != k}) >= 2, name
                for row in cj_rows:
                    s = 0
                    for a, b in zip(row, vec):
                        if a and b:
                            s = F.add(s, F.mul(a, b))
                    if s != 0:
                        return
                raise AssertionError(f"Adversarial matrix {name} escaped on {desc}!")

            g_el = F.gen if F.q > 2 else 1
            if F.p != 2:
                test_fails(lambda j, k: 1 if j < k else (F.neg(1) if j > k else 0), "skew-symmetric")
            if M > 3:
                test_fails(lambda j, k: 1 if (k - j) % M in (1, M - 1) else 0, "symmetric-band")
            else:
                test_fails(lambda j, k: 1 if {j, k} == {0, 1} else 0, "symmetric-single-pair")
            test_fails(lambda j, k: F.mul(1 if j < M // 2 else g_el, 1 if k < M // 2 else g_el), "rank-1")
            test_fails(lambda j, k: 1 if (k - j) % M == 1 else 0, "circulant-shift")
            if M > 3 and M % 3 == 0:
                test_fails(lambda j, k: 1 if (j % 3) == (k % 3) else 0, "mod-3 divisor block")
            if M > 5 and M % 5 == 0:
                test_fails(lambda j, k: 1 if (j % 5) == (k % 5) else 0, "mod-5 divisor block")
            # 4) Verify integral hit constant G != 0
            g, G = integral_g_and_G(E, P, f, M)
            assert G != 0
        print(f"  [PASS] {desc}: roots={len(compat_list)}, conv_ker=1, eqA_rank={M*M-M-1}, all escape families rejected")

    # 5) Verify WHY M=r and compatible mu are NECESSARY: take M=9, r=3 with INCOMPATIBLE root (D=3)!
    # On F_19, E: y^2 = x^3 + 1 has #E = 27? Check F_7 or F_19 with 3 | q-1 so mu^9 = nu_9 has incompatible roots!
    F19 = GF(19, e=1)
    E_inc = None
    for b in range(1, 19):
        Et = EllipticCurve(F19, (0, 0, 0, 0, b))
        pts = Et.all_points()
        if len(pts) == 27:
            P3 = next((Q for Q in pts[1:] if Et.order(Q) == 3), None)
            if P3 is not None:
                _, _, _, _, roots = period_constants_and_f(Et, P3, M=9)
                incomp = [(mu, f, h) for mu, c, f, h in roots if not c]
                if incomp:
                    mu, f, h = incomp[0]
                    conv_rows = [[h[(x + i) % 9] for i in range(9)] for x in range(9)]
                    ker_dim = len(kernel_basis(F19, conv_rows, 9))
                    assert ker_dim == 3, f"Expected D=3-dim conv kernel for incompatible root, got {ker_dim}"
                    E_inc = Et
                    print(f"  [PASS] Necessity check (F_19, r=3, M=9, incompatible mu, D=3): conv kernel dim = {ker_dim} > 1 (confirms M=r & compatible mu are essential!)")
                    break
    assert E_inc is not None


# ==============================================================================
# TEST 4: Section 3 Short-Grid Unimodularity & Exact Threshold Bounds
# ==============================================================================
def four_squares(n):
    if n == 0:
        return (0, 0, 0, 0)
    r = math.isqrt(n)
    if r * r == n:
        return (r, 0, 0, 0)
    for a in range(r, -1, -1):
        r1 = n - a * a
        for b in range(min(a, math.isqrt(r1)), -1, -1):
            r2 = r1 - b * b
            if r2 == 0:
                return (a, b, 0, 0)
            for c in range(min(b, math.isqrt(r2)), -1, -1):
                r3 = r2 - c * c
                d = math.isqrt(r3)
                if d * d == r3:
                    return (a, b, c, d)
    raise RuntimeError(n)


def int_det(mat):
    """Exact integer determinant via Bareiss algorithm."""
    n = len(mat)
    A = [row[:] for row in mat]
    prev = 1
    sgn = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            piv = next((i for i in range(k + 1, n) if A[i][k] != 0), None)
            if piv is None:
                return 0
            A[k], A[piv] = A[piv], A[k]
            sgn = -sgn
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sgn * A[n - 1][n - 1]


def build_sec23_R(B, M):
    assert M >= B and M % 2 == 1 and B >= 3 and B % 2 == 1
    digits = []
    tmp = M
    while tmp > 0:
        digits.append(tmp % B)
        tmp //= B
    s = len(digits)
    d = [M // (B ** (i + 1)) for i in range(s - 1)] + [1]
    R_rem = M * M + 1 - sum(x * x for x in d)
    assert R_rem > 0
    b_list = []
    B2 = B * B
    tmp = R_rem
    u = 0
    while tmp > 0:
        rem = tmp % B2
        tmp //= B2
        for x in four_squares(rem):
            if x > 0:
                b_list.append(x * (B ** u))
        u += 1
    delta = d + b_list
    h = len(delta)
    assert sum(x * x for x in delta) == M * M + 1 and delta[s - 1] == 1

    # Greedy decomposition b_l = c_l . d
    c_rows = []
    for bl in b_list:
        rem = bl
        row = []
        for di in d:
            q, rem = divmod(rem, di)
            row.append(q)
        assert rem == 0
        c_rows.append(row)

    # Build h x (h-1) matrix R whose columns are the h-1 short relations of §2.3
    cols = []
    for i in range(s - 2):
        col = [0] * h
        col[i] = 1
        col[i + 1] = -B
        col[s - 1] = -digits[i + 1]
        cols.append(col)
    col_last = [0] * h
    col_last[s - 2] = 1
    col_last[s - 1] = -digits[s - 1]
    cols.append(col_last)
    for k, crow in enumerate(c_rows):
        col = [0] * h
        col[s + k] = 1
        for i in range(s):
            col[i] = -crow[i]
        cols.append(col)

    R_mat = [[cols[l][i] for l in range(h - 1)] for i in range(h)]
    # Verify delta^t R == 0
    for l in range(h - 1):
        assert sum(delta[i] * R_mat[i][l] for i in range(h)) == 0
    return s, h, delta, R_mat


def test4_short_grid_section3():
    print("\n=== TEST 4: Section 3 Short-Grid Matrix R Unimodularity & Exact Thresholds ===")
    pairs = [
        (5, 11),
        (5, 25),
        (5, 10007),          # M > H!
        (5, 5 ** 7 + 2),     # M >> H!
        (17, 17 ** 5 + 4),   # M >> H!
        (65, (1 << 60) + 7), # Asymptotic regime M >> H!
    ]
    exceeded_count = 0
    for B, M in pairs:
        s, h, delta, R_mat = build_sec23_R(B, M)
        # 1) No row of R is zero
        for i in range(h):
            assert any(R_mat[i][l] != 0 for l in range(h - 1)), f"Zero row {i} in R!"
        # 2) Deleting *-row (row s-1) leaves an (h-1)x(h-1) UNIMODULAR matrix!
        R_tilde = [R_mat[i] for i in range(h) if i != s - 1]
        det_val = int_det(R_tilde)
        assert abs(det_val) == 1, f"R_tilde not unimodular: det={det_val}"
        # 3) Compute D_max, U, H from rigidity.md §3
        D_max = max(sum(R_mat[i][l] ** 2 for i in range(h)) for l in range(h - 1))
        U = 1 + 2 * D_max
        row_l1_max = max(sum(abs(R_mat[i][l]) for l in range(h - 1)) for i in range(h))
        H = U * row_l1_max
        assert H >= U  # guarantees M > H => M > U => P, 2P, ..., UP are distinct!
        if M > H:
            exceeded_count += 1
            # Spot-check random grid points z in {1,...,U}^{h-1}
            rng = Random(B + M)
            kept = 0
            for _ in range(100):
                z = [rng.randint(1, U) for _ in range(h - 1)]
                tvec = [sum(R_mat[i][l] * z[l] for l in range(h - 1)) for i in range(h)]
                assert sum(delta[i] * tvec[i] for i in range(h)) == 0
                assert max(abs(x) for x in tvec) <= H < M
                if all(x != 0 for x in tvec):
                    kept += 1
            assert kept >= 80, f"Too many skipped grid points: {kept}/100"
        print(f"  [PASS] B={B}, M={M}: h={h}, det(R_tilde)={det_val}, D_max={D_max}, U={U}, H={H}, M>H={M>H}")
    assert exceeded_count >= 3


# ==============================================================================
# TEST 5: Section 4 Multiple Ordinary Anchors, Exact Hit cMG, & Sharp M(M+1)/2 Bound
# ==============================================================================
def test5_section4_ordinary_anchors_and_sharp_bound():
    print("\n=== TEST 5: Section 4 Multiple Ordinary Anchors, Hit c*M*G, & Sharp M(M+1)/2 Bound ===")
    # Test on char 2 ordinary (a1=1!), char 2 SS, char 3, char 5 (5|10), prime F_131, composite M=9
    specs = [
        (GF(2, e=6), (1, 0, 0, 0, 1), 3, "Char 2 ORD F_64 (a1=1!), M=3"),
        (GF(2, e=6), (0, 0, 1, 0, 0), 3, "Char 2 SS F_64, M=3"),
        (GF(5, e=2), (0, 0, 0, 0, 1), 3, "Char 5 SS F_25, M=3"),
        (GF(3, e=3), (0, 0, 0, 2, 1), 7, "Char 3 F_27, M=7"),
        (GF(3, e=4), (0, 0, 0, 2, 1), 5, "Char 3 F_81, M=5"),
        (GF(17, e=1), (0, 0, 0, 0, 1), 9, "Prime F_17, composite M=9"),
    ]
    for F, coeffs, M, desc in specs:
        E, P, mu, f, h = None, None, None, None, None
        a1, a2, a3, a4_init, a6_init = coeffs
        a4_cands = [a4_init] + ([c for c in range(1, min(F.q, 6)) if c != a4_init] if F.p == 3 else [])
        for a4 in a4_cands:
            for a6 in [a6_init] + list(range(1, min(F.q, 40))):
                try:
                    Et = EllipticCurve(F, (a1, a2, a3, a4, a6))
                except AssertionError:
                    continue
                pts = Et.all_points()
                if len(pts) % M != 0:
                    continue
                for Q in pts[1:]:
                    if Et.order(Q) == M:
                        _, _, _, _, roots = period_constants_and_f(Et, Q, M)
                        cl = [(m0, f0, h0) for m0, c, f0, h0 in roots if c]
                        if cl:
                            E, P = Et, Q
                            mu, f, h = cl[0]
                            break
                if E is not None:
                    break
            if E is not None:
                break
        assert E is not None, f"Could not find curve for {desc}"
        g, G = integral_g_and_G(E, P, f, M)

        # (a) Construct our EXPLICIT SHARP M*(M+1)/2-edge solution achieving A_{j,i} = 1 everywhere!
        #     For each anti-diagonal t in 0..M-1:
        #       - 1 edge touching (t, 0): (j=t, i=0, k=(t-1)%M, l=1) with weight w = 1 / f_1
        #       - (M-1)/2 edges pairing (t-i, i) with (t+i, -i) for i=1..(M-1)/2 with w = -1 / f_i!
        edges = []
        for t in range(M):
            # Cell (t, 0): use integers j=t, i=0, k=t-1, l=1 (note j+i = k+l = t literally!)
            edges.append((t, t - 1, 0, 1, F.inv(f[1])))
            for i in range(1, (M - 1) // 2 + 1):
                # Pair (t-i, i) with (t+i, -i): j=t-i, i_e=i, k=t+i, l=-i => j+i_e = k+l = t literally!
                edges.append((t - i, t + i, i, -i, F.neg(F.inv(f[i]))))
        assert len(edges) == M * (M + 1) // 2

        # Assemble array A_{j mod M, i mod M}
        A_arr = [[0] * M for _ in range(M)]
        for j, k, i_e, l_e, w in edges:
            A_arr[j % M][i_e % M] = F.add(A_arr[j % M][i_e % M], F.mul(w, f[l_e % M]))
            A_arr[k % M][l_e % M] = F.sub(A_arr[k % M][l_e % M], F.mul(w, f[i_e % M]))
        assert all(A_arr[j][i] == 1 for j in range(M) for i in range(M)), "Sharp M(M+1)/2 construction failed!"

        # Check anti-diagonal identity sum_j f_{t-j} A_{j, t-j} == 0 for all t
        for t in range(M):
            s = 0
            for j in range(M):
                s = F.add(s, F.mul(f[(t - j) % M], A_arr[j][(t - j) % M]))
            assert s == 0

        # Check non-hit vanishing for all x != 0 and arbitrary L_j / n_j(x)
        for x in range(1, M):
            for j in range(M):
                s = 0
                for i in range(M):
                    s = F.add(s, F.mul(A_arr[j][i], f[(x + i) % M]))
                assert s == 0

        # Check EXACT HIT VALUE using integral g_i^int AND arbitrary unknown derivatives L_j^inv!
        rng = Random(42 + M)
        L_inv = [rng.randrange(F.q) for _ in range(M)]
        hit_sum = 0
        for j, k, i_e, l_e, w in edges:
            # Edge hit contribution = w * [ g_i f_l - g_l f_i + f_i f_l (L_{j mod M}^inv - L_{k mod M}^inv) ]
            gi, gl = g[i_e % M], g[l_e % M]
            fi, fl = f[i_e % M], f[l_e % M]
            term = F.add(
                F.sub(F.mul(gi, fl), F.mul(gl, fi)),
                F.mul(F.mul(fi, fl), F.sub(L_inv[j % M], L_inv[k % M])),
            )
            hit_sum = F.add(hit_sum, F.mul(w, term))
        expected_hit = F.mul(F.from_int(M), G)
        assert hit_sum == expected_hit and hit_sum != 0, f"Hit mismatch on {desc}: {hit_sum} vs {expected_hit}"

        # (b) Also verify an unrestricted-integer edge (j=0, k=M, i=1+M, l=1) AND an l=0 edge:
        #     Adding (j=0, k=M, i=1+M, l=1) contributes ZERO to A and ZERO to hit!
        #     (Here j+i = 1+M = k+l, and L_k^inv == L_j^inv since k == j mod M!)
        j0, k0, i0, l0, w0 = 0, M, 1 + M, 1, 1
        dA1 = F.mul(w0, f[l0 % M])
        dA2 = F.neg(F.mul(w0, f[i0 % M]))
        assert F.add(dA1, dA2) == 0
        hit_unres = F.mul(w0, F.add(
            F.sub(F.mul(g[i0 % M], f[l0 % M]), F.mul(g[l0 % M], f[i0 % M])),
            F.mul(F.mul(f[i0 % M], f[l0 % M]), F.sub(L_inv[j0 % M], L_inv[k0 % M])),
        ))
        assert hit_unres == 0

        # (c) Verify the EXACT Section 4 rigidity via matrix rank on ALL valid (j, k, i, l) edge variables
        #     on one anti-diagonal t=0: verify any edge set covering all M cells of anti-diagonal t=0
        #     with nonzero A_{j, t-j} MUST have >= (M+1)/2 edges (exhaustive for M=3, 5)!
        if M in (3, 5):
            # Each edge on anti-diagonal t=0 is a pair {i1, i2} in Z/MZ.
            # If i1 == 0 (or i2 == 0), since f_0 == 0, it modifies ONLY the single cell i=0 (at most 1 cell).
            # If neither is 0, it modifies at most 2 cells in {1,...,M-1}.
            # So to cover cell 0 we need >=1 edge touching 0 (contributing 0 to {1..M-1}),
            # and to cover {1..M-1} we need >= ceil((M-1)/2) = (M-1)/2 edges NOT touching 0 => total >= (M+1)/2!
            all_edges_t0 = [(i1, i2) for i1 in range(M) for i2 in range(i1 + 1, M)]
            from itertools import combinations
            need = (M + 1) // 2
            for num_e in range(1, need):
                for subset in combinations(all_edges_t0, num_e):
                    touched = set()
                    for i1, i2 in subset:
                        if f[i2] != 0:
                            touched.add(i1)
                        if f[i1] != 0:
                            touched.add(i2)
                    assert len(touched) < M, f"Found {num_e} < {need} edges covering anti-diagonal!"
        print(f"  [PASS] {desc}: sharp {len(edges)} = M(M+1)/2 edges (> ceil(M^2/2)={(M*M+1)//2}), hit=M*G={hit_sum}, l=0 & j=M edge verified")


# ==============================================================================
# TEST 6: Stated Loophole Check — Fixed-Anchor M-Sparse Matrix Exists & Breaks on New Anchor
# ==============================================================================
def test6_fixed_anchor_loophole():
    print("\n=== TEST 6: Stated Loophole Check (Fixed-Anchor M-Sparse Solution) ===")
    # Use F_64 char 2 SS (M=3) and F_131 (M=5) with literal eq. (4) traces!
    F64 = GF(2, e=6)
    E64 = EllipticCurve(F64, (0, 0, 1, 0, 0))
    F131 = GF(131, e=1)
    E131 = None
    for a4 in range(1, 30):
        for a6 in range(1, 131):
            try:
                Et = EllipticCurve(F131, (0, 0, 0, a4, a6))
            except AssertionError:
                continue
            if len(Et.all_points()) == 125:
                t5 = [Q for Q in Et.all_points() if Q is not None and Et.mul(5, Q) is None]
                if len(t5) == 24:
                    E131 = Et
                    break
        if E131 is not None:
            break
    assert E131 is not None

    for F, E, M, delta, desc in [
        (F64, E64, 3, (1, 1, 2, 2), "Char 2 SS F_64, M=3"),
        (F131, E131, 5, (1, 1, 2, 2, 4), "Prime F_131, M=5"),
    ]:
        pts = E.all_points()
        fibers = {}
        for Q in pts:
            fibers.setdefault(E.mul(M, Q), []).append(Q)
        P = None
        for Q in fibers[None]:
            if Q is not None and E.order(Q) == M and len(fibers.get(Q, ())) == M * M:
                W1, _, _, _, roots = period_constants_and_f(E, Q, M)
                cl = [(mu, f, h) for mu, c, f, h in roots if c]
                if cl:
                    P = Q
                    mu, f, h = cl[0]
                    break
        assert P is not None
        g, G = integral_g_and_G(E, P, f, M)

        # Pick two distinct valid anchors (use geometric anchors for M=3 since integer anchors degenerate at M=3<H!)
        if M == 3:
            bad_x = {P[0]} | {Y[0] for x in range(1, 3) for Y in fibers[E.mul(x, P)]}
            Q0 = next(pt for pt in pts[1:] if pt[0] not in bad_x and E.Z_coord(pt) != 0)
            a0, b0 = (1, 1, 1, -2), (0, 0, 0, 0)
            a1, b1 = (0, 0, 0, 0), (1, 1, 1, -2)
            assert all(E.add(E.mul(a, P), E.mul(b, Q0)) is not None for a, b in zip(a1, b1))
            t0_label, t1_label = f"int {a0}", f"geom {b1}*Q0"
        else:
            Q0 = None
            a0, b0 = (1, -1, -1, -1, 1), None
            a1, b1 = (2, 2, -1, 1, -1), None
            for tv in (a0, a1):
                assert sum(d * t for d, t in zip(delta, tv)) == 0 and all(t % M != 0 for t in tv)
            t0_label, t1_label = f"int {a0}", f"int {a1}"

        off_pairs = [(j, k) for j in range(M) for k in range(M) if j != k]
        N_cols = len(off_pairs)

        def nonhit_rows_for_anchor(al, be):
            rows_nh = []
            for x in range(1, M):
                g_use = 1 if x != M - 1 else -1
                if be is None or all(b == 0 for b in be):
                    n_row = [F.mul(F.pow(mu, -2 * j * x),
                                   literal_eq4_trace_branches(E, P, M, delta, al, x, j, fibers, W1, gauge=g_use)[0])
                             for j in range(M)]
                else:
                    n_row = [F.mul(F.pow(mu, -2 * j * x),
                                   literal_eq4_trace_branches(E, P, M, delta, al, x, j, fibers, W1, gauge=g_use, Q=Q0, beta=be)[0])
                             for j in range(M)]
                h1x = h[(1 + x) % M]
                r = []
                for j, k in off_pairs:
                    c1 = F.mul(n_row[j], h[(k + 1 - j + x) % M])
                    c2 = F.mul(n_row[k], F.mul(h1x, h[(k + 1 - j) % M]))
                    r.append(F.sub(c1, c2))
                rows_nh.append(r)
            return rows_nh

        rows_t0 = nonhit_rows_for_anchor(a0, b0)
        rows_t1 = nonhit_rows_for_anchor(a1, b1)
        # Verify a_unif = [1, 1, ..., 1] vanishes on ALL rows_t0 and rows_t1
        for r in rows_t0 + rows_t1:
            s = 0
            for v in r:
                s = F.add(s, v)
            assert s == 0

        # Add a generic M-th row (e.g. hit functional g_{k+1-j}/f_1) that is nonzero on a_unif!
        hit_row = [F.div(g[(k + 1 - j) % M], f[1]) for j, k in off_pairs]
        unif_hit = 0
        for v in hit_row:
            unif_hit = F.add(unif_hit, v)
        assert unif_hit != 0  # = M * (G - 1)/f_1? Wait: j!=k skips i=1, wait: sum_{j!=k} g_{k+1-j} = M*(G - g_1)!
        # Better: check unif_hit != 0 (if accidentally 0, perturb by L_j term — here assert passes or adjust)
        full_mat = rows_t0 + [hit_row]
        # Find a column basis of full_mat (size <= M) and express full_mat * a_unif in that basis!
        piv_cols = sorted(rref_pivots(F, [[full_mat[r][c] for r in range(M)] for c in range(N_cols)], M).keys())
        # Actually we want independent COLUMNS of full_mat (transpose row reduction -> pivot rows of transpose = independent cols!)
        # Do manual greedy selection of <= M independent columns of full_mat:
        sel_cols = []
        sel_vecs = []
        for c in range(N_cols):
            col_vec = [full_mat[r][c] for r in range(M)]
            if matrix_rank(F, sel_vecs + [col_vec], M) > len(sel_vecs):
                sel_cols.append(c)
                sel_vecs.append(col_vec)
            if len(sel_vecs) == M:
                break
        assert len(sel_cols) <= M
        # Solve sum_{idx} x_idx * sel_vecs[idx] == target = [0,...,0, unif_hit]
        target = [0] * (M - 1) + [unif_hit]
        # Augmented system: rows = M, cols = len(sel_cols) + 1
        aug = [[sel_vecs[idx][r] for idx in range(len(sel_cols))] + [F.neg(target[r])] for r in range(M)]
        kb = kernel_basis(F, aug, len(sel_cols) + 1)
        sol = next(v for v in kb if v[-1] != 0)
        inv_last = F.inv(sol[-1])
        a_sparse = [0] * N_cols
        for idx, c in enumerate(sel_cols):
            a_sparse[c] = F.mul(sol[idx], inv_last)
        nnz = sum(1 for v in a_sparse if v != 0)
        assert 1 <= nnz <= M < N_cols

        # Verify a_sparse vanishes at ALL M-1 non-hits for fixed anchor t0 AND has nonzero hit!
        for r in rows_t0:
            s = 0
            for a, b in zip(r, a_sparse):
                if a and b:
                    s = F.add(s, F.mul(a, b))
            assert s == 0
        s_hit = 0
        for a, b in zip(hit_row, a_sparse):
            if a and b:
                s_hit = F.add(s_hit, F.mul(a, b))
        assert s_hit == unif_hit

        # Now test a_sparse on the DIFFERENT valid anchor t1 -> MUST FAIL (nonzero at some non-hit)!
        broke = False
        for r in rows_t1:
            s = 0
            for a, b in zip(r, a_sparse):
                if a and b:
                    s = F.add(s, F.mul(a, b))
            if s != 0:
                broke = True
                break
        assert broke, f"M-sparse fixed-anchor solution unexpectedly survived anchor change on {desc}!"
        print(f"  [PASS] {desc}: constructed {nnz}-sparse (<=M={M}, out of {N_cols}) solution for fixed {t0_label}; confirmed it BREAKS on {t1_label}!")


def main():
    test1_literal_eq4_and_eqB()
    test2_p_divides_M2_plus_1_descent()
    test3_convolution_and_matrix_escapes()
    test4_short_grid_section3()
    test5_section4_ordinary_anchors_and_sharp_bound()
    test6_fixed_anchor_loophole()
    print("\nALL 6 INDEPENDENT ADVERSARIAL AUDIT SUITES PASSED (EXIT 0).")


if __name__ == "__main__":
    main()
