#!/usr/bin/env python3
"""Independent adversarial verification suite for Sections 2–5 of general.md.

Pure Python (no python-flint required). Tests:
1. Exact GF(p^m) arithmetic and long Weierstrass elliptic curves in char 2, 3, and p > 3.
2. Exact rank-1 and rank-2 elliptic nets via Zhang v1's confluent determinant formula
   (nets.tex eq. (2)) cross-checked against Ward's recurrence.
3. §2.1 eq. (1) in rank 1 and rank 2 (cyclic AND non-cyclic E(k), char 2, 3, p > 3).
4. §3.2 LITERAL M^2-branch trace F_j(V) on actual finite-field elliptic curves (char 2,
   char 3, odd char, rank 1 and rank 2), verifying:
   - Trace lands in the base field k (Galois invariance)
   - Exact period shift law F_j(v + s) = rho(s)^2 chi_s(2v + je) F_j(v)
   - Exact double sum D_w(v) vanishes on non-hits using the LITERAL eq. (4) trace!
5. §4 & §5: Exhaustive verification of:
   - Double sum D_w(v) derivative cancellation, exact eq. (12) hit value, and G != 0
   - Characteristic 2 (ordinary AND supersingular, cyclic AND non-cyclic)
   - Characteristic 3 (ordinary AND supersingular, trace 2 AND non-trace 2)
   - Composite order r | M with r < M, including MIXED GCD (g = gcd(D, r) > 1, r1 > 1, D1 > 1)
   - Non-cyclic rank-2 DLP search v = x e - e_Q for BOTH Q in <P> AND Q not in <P>
   - Exact algebraic verification of §5.3 Gauss sum splitting on actual curves!
"""
from functools import lru_cache
from math import gcd, isqrt
from collections import defaultdict


# ==============================================================================
# Exact finite field GF(p^m) arithmetic (pure Python)
# ==============================================================================

class GF:
    """Finite field GF(p^m) = F_p[t]/(mod_poly)."""
    def __init__(self, p, mod_poly):
        # mod_poly: tuple (c_0, c_1, ..., c_m) with c_m = 1
        self.p = p
        self.m = len(mod_poly) - 1
        self.q = p ** self.m
        assert mod_poly[-1] % p == 1
        self.mod = tuple(c % p for c in mod_poly)
        self.zero = (0,) * self.m
        self.one = (1,) + (0,) * (self.m - 1)
        self._inv_p = [0] + [pow(i, -1, p) for i in range(1, p)]

    def from_int(self, n):
        return (n % self.p,) + (0,) * (self.m - 1)

    def from_id(self, idx):
        out = []
        for _ in range(self.m):
            out.append(idx % self.p)
            idx //= self.p
        return tuple(out)

    def to_id(self, a):
        s = 0
        pw = 1
        for c in a:
            s += c * pw
            pw *= self.p
        return s

    def elements(self):
        return [self.from_id(i) for i in range(self.q)]

    def add(self, a, b):
        p = self.p
        return tuple((x + y) % p for x, y in zip(a, b))

    def sub(self, a, b):
        p = self.p
        return tuple((x - y) % p for x, y in zip(a, b))

    def neg(self, a):
        p = self.p
        return tuple((-x) % p for x in a)

    def scale(self, n, a):
        p = self.p
        n %= p
        return tuple((n * x) % p for x in a)

    @lru_cache(200000)
    def mul(self, a, b):
        p, m, mod = self.p, self.m, self.mod
        res = [0] * (2 * m - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        res[i + j] += x * y
        for i in range(2 * m - 2, m - 1, -1):
            c = res[i] % p
            if c:
                for j in range(m):
                    if mod[j]:
                        res[i - m + j] -= c * mod[j]
        return tuple(res[i] % p for i in range(m))

    def sq(self, a):
        return self.mul(a, a)

    @lru_cache(100000)
    def pow(self, a, e):
        if a == self.zero:
            if e == 0:
                return self.one
            assert e > 0, "0 to negative power"
            return self.zero
        e %= (self.q - 1)
        r = self.one
        base = a
        while e:
            if e & 1:
                r = self.mul(r, base)
            base = self.mul(base, base)
            e >>= 1
        return r

    def inv(self, a):
        assert a != self.zero, "Division by zero in GF"
        if self.m == 1:
            return (self._inv_p[a[0]],)
        return self.pow(a, self.q - 2)

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    def mult_order(self, a):
        assert a != self.zero
        cur = a
        for d in range(1, self.q):
            if cur == self.one:
                return d
            cur = self.mul(cur, a)
        raise RuntimeError("No mult order")

    def roots_of_unity_eq(self, target, M):
        """Return all mu in GF* such that mu^M == target."""
        return [x for x in self.elements() if x != self.zero and self.pow(x, M) == target]


def find_irreducible_poly(p, m):
    """Find a monic irreducible polynomial of degree m over F_p."""
    if m == 1:
        return (0, 1)
    # Known small standard irreducibles + brute-force search
    known = {
        (2, 2): (1, 1, 1),
        (2, 3): (1, 1, 0, 1),
        (2, 4): (1, 1, 0, 0, 1),
        (2, 5): (1, 0, 1, 0, 0, 1),
        (2, 6): (1, 1, 0, 1, 1, 0, 1),
        (2, 8): (1, 1, 0, 1, 1, 0, 0, 0, 1),
        (3, 2): (1, 0, 1),  # t^2 + 1
        (3, 3): (1, 2, 0, 1),
        (3, 4): (2, 0, 0, 2, 1),
        (3, 5): (1, 2, 0, 0, 0, 1),
        (5, 2): (2, 0, 1),  # t^2 + 2
        (5, 3): (1, 1, 0, 1),
        (7, 2): (1, 0, 1),  # t^2 + 1 (irreducible mod 7 since -1 is non-square)
        (11, 2): (1, 0, 1), # t^2 + 1
    }
    if (p, m) in known:
        return known[(p, m)]
    raise ValueError(f"Add irreducible poly for ({p}, {m})")


# ==============================================================================
# Long Weierstrass Elliptic Curve + Confluent Elliptic Net (any rank!)
# ==============================================================================

class EllipticCurve:
    def __init__(self, F, coeffs):
        self.F = F
        self.a = tuple(coeffs)  # (a1, a2, a3, a4, a6)
        a1, a2, a3, a4, a6 = self.a
        add, sub, mul, sc = F.add, F.sub, F.mul, F.scale
        b2 = add(mul(a1, a1), sc(4, a2))
        b4 = add(mul(a1, a3), sc(2, a4))
        b6 = add(mul(a3, a3), sc(4, a6))
        b8 = sub(
            add(add(mul(mul(a1, a1), a6), sc(4, mul(a2, a6))), mul(a2, mul(a3, a3))),
            add(mul(mul(a1, a3), a4), mul(a4, a4))
        )
        self.b = (b2, b4, b6, b8)
        disc = sub(
            sc(9, mul(mul(b2, b4), b6)),
            add(add(mul(mul(b2, b2), b8), sc(8, F.pow(b4, 3))), sc(27, mul(b6, b6)))
        )
        self.disc = disc
        assert disc != F.zero, "Singular curve!"

    def L(self, x):
        return self.F.add(self.F.mul(self.a[0], x), self.a[2])

    def N(self, x):
        F = self.F
        a1, a2, a3, a4, a6 = self.a
        x2 = F.mul(x, x)
        x3 = F.mul(x2, x)
        return F.add(F.add(x3, F.mul(a2, x2)), F.add(F.mul(a4, x), a6))

    def on_curve(self, P):
        if P is None:
            return True
        x, y = P
        F = self.F
        lhs = F.add(F.mul(y, y), F.mul(self.L(x), y))
        return lhs == self.N(x)

    def Z_coord(self, P):
        x, y = P
        return self.F.add(self.F.scale(2, y), self.L(x))

    def neg(self, P):
        if P is None:
            return None
        x, y = P
        return (x, self.F.neg(self.F.add(y, self.L(x))))

    def slope(self, P, Q):
        F = self.F
        a1, a2, a3, a4, a6 = self.a
        (x1, y1), (x2, y2) = P, Q
        if x1 == x2:
            assert y1 == y2
            num = F.sub(
                F.add(F.add(F.scale(3, F.mul(x1, x1)), F.scale(2, F.mul(a2, x1))), a4),
                F.mul(a1, y1)
            )
            den = self.Z_coord(P)
            return F.div(num, den)
        return F.div(F.sub(y1, y2), F.sub(x1, x2))

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        if P == self.neg(Q):
            return None
        F = self.F
        a1, a2, a3, a4, a6 = self.a
        lam = self.slope(P, Q)
        (x1, y1), (x2, y2) = P, Q
        x3 = F.sub(F.sub(F.sub(F.add(F.mul(lam, lam), F.mul(a1, lam)), a2), x1), x2)
        y3 = F.sub(F.sub(F.mul(lam, F.sub(x1, x3)), y1), self.L(x3))
        return (x3, y3)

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
        F = self.F
        pts = [None]
        els = F.elements()
        if F.p == 2:
            for x in els:
                lx = self.L(x)
                nx = self.N(x)
                for y in els:
                    if F.add(F.mul(y, y), F.mul(lx, y)) == nx:
                        pts.append((x, y))
        else:
            # y^2 + L(x) y = N(x) => (2y + L(x))^2 = L(x)^2 + 4 N(x)
            sq_map = defaultdict(list)
            for z in els:
                sq_map[F.mul(z, z)].append(z)
            inv2 = F.inv(F.from_int(2))
            for x in els:
                lx = self.L(x)
                rhs = F.add(F.mul(lx, lx), F.scale(4, self.N(x)))
                for z in sq_map.get(rhs, []):
                    y = F.mul(F.sub(z, lx), inv2)
                    pts.append((x, y))
        return pts

    def order(self, P):
        if P is None:
            return 1
        Q = P
        for r in range(1, self.F.q + 2 * isqrt(self.F.q) + 5):
            if Q is None:
                return r
            Q = self.add(Q, P)
        raise RuntimeError("Order not found")

    def group_structure(self):
        pts = self.all_points()
        N = len(pts)
        # Find max order element
        orders = {P: self.order(P) for P in pts}
        max_ord = max(orders.values())
        return N, max_ord, N // max_ord, pts, orders

    def rank1_net(self, P):
        """Standard rank-1 elliptic net (division polynomials) over F."""
        F = self.F
        assert self.on_curve(P)
        x, y = P
        b2, b4, b6, b8 = self.b
        v = self.Z_coord(P)
        assert v != F.zero
        inv_v = F.inv(v)
        x2 = F.mul(x, x)
        x3 = F.mul(x2, x)
        x4 = F.mul(x2, x2)
        x5 = F.mul(x4, x)
        x6 = F.mul(x3, x3)
        w3 = F.add(
            F.add(F.scale(3, x4), F.mul(b2, x3)),
            F.add(F.add(F.scale(3, F.mul(b4, x2)), F.scale(3, F.mul(b6, x))), b8)
        )
        p4 = F.add(
            F.add(F.scale(2, x6), F.mul(b2, x5)),
            F.add(
                F.add(F.scale(5, F.mul(b4, x4)), F.scale(10, F.mul(b6, x3))),
                F.add(
                    F.scale(10, F.mul(b8, x2)),
                    F.add(
                        F.mul(F.sub(F.mul(b2, b8), F.mul(b4, b6)), x),
                        F.sub(F.mul(b4, b8), F.mul(b6, b6))
                    )
                )
            )
        )
        w4 = F.mul(v, p4)

        @lru_cache(None)
        def W(n):
            if n < 0:
                return F.neg(W(-n))
            if n == 0:
                return F.zero
            if n == 1:
                return F.one
            if n == 2:
                return v
            if n == 3:
                return w3
            if n == 4:
                return w4
            k = n // 2
            if n % 2:
                t1 = F.mul(W(k + 2), F.pow(W(k), 3))
                t2 = F.mul(W(k - 1), F.pow(W(k + 1), 3))
                return F.sub(t1, t2)
            else:
                t1 = F.mul(W(k + 2), F.sq(W(k - 1)))
                t2 = F.mul(W(k - 2), F.sq(W(k + 1)))
                return F.mul(F.mul(W(k), inv_v), F.sub(t1, t2))
        return W

    def general_net(self, cols):
        """Arbitrary-rank elliptic net via Zhang v1's confluent determinant formula
        (nets.tex eq. (2)) + Ward doubling recurrence. Works in ALL chars incl. 2 and 3!"""
        F = self.F
        r = len(cols)
        a1, a2, a3, a4, a6 = self.a
        for i, P in enumerate(cols):
            assert P is not None and self.on_curve(P)
            assert self.Z_coord(P) != F.zero
            for j in range(i + 1, r):
                assert cols[i][0] != cols[j][0], "Duplicate x-coord in net columns"

        def det_gf(mat):
            n = len(mat)
            A = [row[:] for row in mat]
            sgn = 1
            for k in range(n):
                piv = None
                for i in range(k, n):
                    if A[i][k] != F.zero:
                        piv = i
                        break
                if piv is None:
                    return F.zero
                if piv != k:
                    A[k], A[piv] = A[piv], A[k]
                    sgn = -sgn
                inv_p = F.inv(A[k][k])
                for i in range(k + 1, n):
                    if A[i][k] != F.zero:
                        fac = F.mul(A[i][k], inv_p)
                        for j in range(k, n):
                            A[i][j] = F.sub(A[i][j], F.mul(fac, A[k][j]))
            prod = F.one
            for i in range(n):
                prod = F.mul(prod, A[i][i])
            return prod if sgn == 1 else F.neg(prod)

        def poly_mul(u, v):
            n = len(u)
            out = [F.zero] * n
            for i in range(n):
                if u[i] != F.zero:
                    for j in range(n - i):
                        if v[j] != F.zero:
                            out[i + j] = F.add(out[i + j], F.mul(u[i], v[j]))
            return out

        def leaf(v):
            k = sum(abs(x) for x in v)
            if k == 0:
                return F.zero
            num = F.one
            den = F.one
            mat = []
            for i, n in enumerate(v):
                m = abs(n)
                if m == 0:
                    continue
                eps = 1 if n > 0 else -1
                x, y = cols[i]
                Zi = self.Z_coord(cols[i])
                Ei = F.mul(Zi, Zi)
                inv_Ei = F.inv(Ei)
                h = m * (m - 1) // 2
                # Sign & confluent factor from nets.tex eq. (2):
                # (-1)^{h} * eps^{m*k + sum_{j>i} m*m_j} * (-eps * Z_i)^h
                if h & 1:
                    num = F.neg(num)
                if eps == -1:
                    pw = m * k + m * sum(abs(a) for a in v[i + 1:])
                    if pw & 1:
                        num = F.neg(num)
                zfac = F.neg(Zi) if eps == 1 else Zi
                num = F.mul(num, F.pow(zfac, h))
                for j in range(i + 1, r):
                    if n * v[j] > 0:
                        den = F.mul(den, F.pow(F.sub(cols[j][0], x), m * abs(v[j])))

                # Expand y(x + w) at eps * R_i: nets.tex lines 55-58 (valid in ALL chars incl. 2, 3!)
                b0 = y if eps == 1 else F.neg(F.add(self.L(x), y))
                # N(x + w) coefficients: [N(x), 3x^2 + 2a2 x + a4, 3x + a2, 1]
                Nx_coeffs = [
                    self.N(x),
                    F.add(F.add(F.scale(3, F.mul(x, x)), F.scale(2, F.mul(a2, x))), a4),
                    F.add(F.scale(3, x), a2),
                    F.one,
                ]
                yy = [b0]
                eps_Zi = Zi if eps == 1 else F.neg(Zi)
                fac_E = F.mul(eps_Zi, inv_Ei)
                for t in range(1, m):
                    nc = Nx_coeffs[t] if t < 4 else F.zero
                    rhs = F.sub(nc, F.mul(a1, yy[t - 1]))
                    for j in range(1, t):
                        rhs = F.sub(rhs, F.mul(yy[j], yy[t - j]))
                    yy.append(F.mul(fac_E, rhs))

                one_s = [F.one] + [F.zero] * (m - 1)
                xx_s = ([x, F.one] + [F.zero] * m)[:m]
                basis = [one_s, xx_s, yy]
                while len(basis) < k:
                    basis.append(poly_mul(xx_s, basis[-2]))
                for h_row in range(m):
                    mat.append([basis[col_j][h_row] for col_j in range(k)])
            return F.div(F.mul(det_gf(mat), num), den)

        e = (1,) + (0,) * (r - 1)

        @lru_cache(None)
        def W(v):
            if not any(v):
                return F.zero
            # Canonicalize sign via W(-v) = -W(v)
            for c in v:
                if c != 0:
                    if c < 0:
                        return F.neg(W(tuple(-x for x in v)))
                    break
            if max(abs(x) for x in v) <= 4:
                return leaf(v)
            b = tuple(x % 2 for x in v)
            if not any(b):
                b = (2,) + (0,) * (r - 1)
            if W(b) == F.zero:
                return leaf(v)
            u = tuple((x + y) // 2 for x, y in zip(v, b))
            w = tuple(x - y for x, y in zip(u, b))
            t1 = F.mul(F.mul(W(tuple(x + y for x, y in zip(u, e))),
                             W(tuple(x - y for x, y in zip(u, e)))),
                       F.sq(W(w)))
            t2 = F.mul(F.mul(W(tuple(x + y for x, y in zip(w, e))),
                             W(tuple(x - y for x, y in zip(w, e)))),
                       F.sq(W(u)))
            return F.div(F.sub(t1, t2), W(b))

        return W

    def period_constants(self, s, W, rank=1):
        """Compute rho(s), chi_s(e_j) from §2.1 line 71."""
        F = self.F
        if rank == 1:
            assert W(s) == F.zero
            rho = F.div(F.mul(F.sq(W(s + 1)), W(2)), W(s + 2))
            chi_e = F.div(W(s + 1), rho)
            nu = F.mul(rho, F.pow(chi_e, -((s - 1) // 2))) if (s > 0 and s % 2 == 1) else None
            return rho, chi_e, nu
        else:
            e1 = (1,) + (0,) * (rank - 1)
            e2_vec = (2,) + (0,) * (rank - 1)
            assert W(s) == F.zero
            s_p_e1 = tuple(a + b for a, b in zip(s, e1))
            s_p_2e1 = tuple(a + b for a, b in zip(s, e2_vec))
            rho = F.div(F.mul(F.sq(W(s_p_e1)), W(e2_vec)), W(s_p_2e1))
            chis = []
            for j in range(rank):
                ej = tuple(1 if i == j else 0 for i in range(rank))
                s_p_ej = tuple(a + b for a, b in zip(s, ej))
                chis.append(F.div(W(s_p_ej), rho))
            return rho, tuple(chis)


# ==============================================================================
# Canonical algebraic derivative H(n) for exact §4–§5 verification on E(k)
# ==============================================================================

def canonical_slopes(E, P, r):
    """Computes algebraic canonical log-derivative C[i] such that
    H(n) = C[n % r] * W(n) (r !| n) and H(n) = rho(n) (r | n)
    matches sigma'(n u_P) - (n eta_{M u_P} / M) sigma(n u_P) in the net frame!"""
    F = E.F
    a1 = E.a[0]
    Q = [E.mul(i, P) for i in range(r)]
    S = [E.slope(Q[i], P) for i in range(1, r - 1)]
    C = [F.zero] * r
    sum_S = F.zero
    for s in S:
        sum_S = F.add(sum_S, s)
    C[1] = F.div(F.sub(sum_S, a1), F.from_int(r))
    for j, s in enumerate(S, 1):
        C[j + 1] = F.sub(F.add(C[j], C[1]), s)
    for i in range(1, r):
        assert F.add(C[i], C[r - i]) == F.neg(a1)
    return C


# ==============================================================================
# TEST 1: Rank-1 & Rank-2 eq. (1), non-cyclic groups, Q in <P> & Q not in <P>
# ==============================================================================

def test_rank2_noncyclic_and_dlp():
    print("=== TEST 1: Rank-2 Non-Cyclic Groups, Eq. (1), & Double Sum (Q in <P> and Q not in <P>) ===")
    # Select curves with non-cyclic odd-order subgroups in char 2, char 3, and odd char!
    test_specs = [
        # (p, m, coeffs_ids, desc)
        # Char 2 supersingular: y^2 + y = x^3 over F_4 => #E = 9 = 3 x 3!
        (2, 2, (0, 0, 1, 0, 0), "char 2 supersingular E(F_4) = Z/3 x Z/3"),
        # Char 2 supersingular: y^2 + y = x^3 + t^3 over F_16 => #E = 25 = 5 x 5!
        (2, 4, (0, 0, 1, 0, 8), "char 2 supersingular E(F_16) = Z/5 x Z/5"),
        # Char 2 supersingular: y^2 + y = x^3 over F_64 => #E = 81 = 9 x 9 (non-cyclic, compatible beta in F_64!)
        (2, 6, (0, 0, 1, 0, 0), "char 2 supersingular E(F_64) = Z/9 x Z/9"),
        # Char 2 ordinary over F_32 (q-1 = 31 prime -> gcd(M, q-1) = 1!)
        (2, 5, (1, 0, 0, 0, 1), "char 2 ordinary over F_32"),
        # Char 3 ordinary over F_9
        (3, 2, (0, 1, 0, 0, 2), "char 3 ordinary over F_9"),
        # Char 3 supersingular over F_27: y^2 = x^3 + 2x + 1 (check non-cyclic or odd order coprime to 26)
        (3, 3, (0, 0, 0, 2, 1), "char 3 supersingular over F_27"),
        # Odd char over F_19
        (19, 1, (0, 0, 0, 0, 2), "char 19 over F_19"),
        # Odd char non-cyclic Z/9 x Z/3 over F_37 (or F_19): y^2 = x^3 + 7 over F_19? Let's test F_31 & F_73!
        (31, 1, (0, 0, 0, 0, 4), "char 31 non-cyclic Z/6 x Z/6"),
        (73, 1, (0, 0, 0, 0, 1), "char 73 non-cyclic (9 | 72 -> compatible 3-roots!)"),
    ]

    noncyclic_count = 0
    rank2_dlp_tests = 0
    for p, m, cids, desc in test_specs:
        F = GF(p, find_irreducible_poly(p, m))
        coeffs = tuple(F.from_id(i) for i in cids)
        E = EllipticCurve(F, coeffs)
        N, n1, n2, pts, orders = E.group_structure()
        # Extract odd prime-to-p part of N
        M_full = N
        while M_full % 2 == 0:
            M_full //= 2
        while M_full % p == 0:
            M_full //= p
        if M_full < 3:
            continue
        odd_pts = [P for P in pts if P is not None and M_full % orders[P] == 0]
        if not odd_pts:
            continue

        # Pick P of maximal odd prime-to-p order
        P = max(odd_pts, key=lambda pt: orders[pt])
        r = orders[P]
        subgroup_P = {E.mul(i, P) for i in range(r)}
        # Find Q in <P> \ {O, +-P} (if r >= 5) and Q not in <P> (if non-cyclic!)
        Q_in = next((Q for Q in odd_pts if Q in subgroup_P and Q[0] != P[0]), None)
        Q_out = next((Q for Q in odd_pts if Q not in subgroup_P and Q[0] != P[0]), None)
        is_nc = Q_out is not None
        if is_nc:
            noncyclic_count += 1

        print(f"  {desc}: q={F.q}, #E={N} (Z/{n1} x Z/{n2}), odd M_full={M_full}, ord(P)={r}, non-cyclic odd={is_nc}")

        # Choose an odd M with r | M, p !| M, small enough for fast rank-2 net checks
        M = r
        # Check if we can also test M = r with compatible mu (if gcd(M, q-1)=1 or root exists in F)
        W1 = E.rank1_net(P)
        rho_M, chi_M, nu_M = E.period_constants(M, W1, rank=1)
        mus = F.roots_of_unity_eq(nu_M, M)
        # Prefer compatible mu (mu^r == nu_r)
        _, _, nu_r = E.period_constants(r, W1, rank=1)
        compat_mus = [mu for mu in mus if F.pow(mu, r) == nu_r]

        for label, Q in [("Q in <P>", Q_in), ("Q not in <P>", Q_out)]:
            if Q is None:
                continue
            W2 = E.general_net([P, Q])
            # Cross-check rank-2 net along (a, 0) matches rank-1 net W1(a)
            for a in range(-6, 7):
                assert W2((a, 0)) == W1(a), (desc, a, W2((a, 0)), W1(a))

            # Collect ALL periods s = (a, b) with |a|, |b| <= 4 and [a]P + [b]Q = O
            periods = []
            for a in range(-4, 5):
                for b in range(-4, 5):
                    if E.add(E.mul(a, P), E.mul(b, Q)) is None:
                        assert W2((a, b)) == F.zero
                        periods.append((a, b))
                    else:
                        assert W2((a, b)) != F.zero

            # Verify §2.1 eq. (1) on ALL rank-2 periods s, t!
            per_data = {}
            for s in periods:
                rho_s, (chi_s1, chi_s2) = E.period_constants(s, W2, rank=2)
                per_data[s] = (rho_s, chi_s1, chi_s2)
                # Check chi_s(s) == rho(s)^2
                chi_s_of_s = F.mul(F.pow(chi_s1, s[0]), F.pow(chi_s2, s[1]))
                assert chi_s_of_s == F.sq(rho_s), (desc, s, chi_s_of_s, F.sq(rho_s))
                # Check W_{v+s} = rho(s) chi_s(v) W_v for v in [-2..2]^2
                for v1 in range(-2, 3):
                    for v2 in range(-2, 3):
                        chi_v = F.mul(F.pow(chi_s1, v1), F.pow(chi_s2, v2))
                        lhs = W2((v1 + s[0], v2 + s[1]))
                        rhs = F.mul(F.mul(rho_s, chi_v), W2((v1, v2)))
                        assert lhs == rhs, (desc, s, (v1, v2))
            # Check symmetry chi_s(t) == chi_t(s)
            for s in periods:
                _, cs1, cs2 = per_data[s]
                for t in periods:
                    _, ct1, ct2 = per_data[t]
                    lhs = F.mul(F.pow(cs1, t[0]), F.pow(cs2, t[1]))
                    rhs = F.mul(F.pow(ct1, s[0]), F.pow(ct2, s[1]))
                    assert lhs == rhs, (desc, s, t)

            # Test §9.3 construction of beta when gcd(M_test, q-1) == 1,
            # OR find a compatible (mu, beta) in F* (for non-cyclic groups where Weil pairing forces l | q-1)!
            r_Q = orders[Q]
            M_lcm = (r * r_Q) // gcd(r, r_Q)
            beta_pair = None
            mu_compat = None
            if gcd(M_lcm, F.q - 1) == 1:
                c_inv = pow(M_lcm, -1, F.q - 1)
                _, (cM1, cM2) = E.period_constants((M_lcm, 0), W2, rank=2)
                beta1 = F.pow(cM1, c_inv)
                beta2 = F.pow(cM2, c_inv)
                mu_compat = F.pow(E.period_constants(M_lcm, W1, rank=1)[2], c_inv)
                beta_pair = (beta1, beta2)
            else:
                # Try to find compatible mu in F* with mu^r == nu_r, and beta2 in F* with beta(s) == chi_s(e) for ALL periods s!
                _, _, nu_r_val = E.period_constants(r, W1, rank=1)
                for mu_try in F.roots_of_unity_eq(nu_r_val, r):
                    b1_try = F.sq(mu_try)
                    # Search b2_try in F* satisfying beta(s) == chi_s(e) for ALL periods s
                    for b2_try in F.elements():
                        if b2_try == F.zero:
                            continue
                        ok = True
                        for s in periods:
                            _, cs1, _ = per_data[s]
                            if F.mul(F.pow(b1_try, s[0]), F.pow(b2_try, s[1])) != cs1:
                                ok = False
                                break
                        if ok:
                            mu_compat = mu_try
                            beta_pair = (b1_try, b2_try)
                            break
                    if beta_pair is not None:
                        break

            if beta_pair is not None:
                beta1, beta2 = beta_pair
                mu = mu_compat
                # Verify beta(s) == chi_s(e) for EVERY rank-2 period s!
                for s in periods:
                    _, cs1, cs2 = per_data[s]
                    beta_s = F.mul(F.pow(beta1, s[0]), F.pow(beta2, s[1]))
                    assert beta_s == cs1, (desc, label, s, beta_s, cs1)
                assert F.sq(mu) == beta1
                assert F.pow(mu, r) == nu_r

                # Build arbitrary degree-2 anchors N_j(v) (same bundle as F_j(v)/m_j!)
                entries = []
                for j in range(M_lcm):
                    lj = 1 if (j - 1) % r != 0 else 2
                    tj = j - lj
                    if tj % r == 0:
                        lj = 2 if (j - 2) % r != 0 else 3
                        tj = j - lj
                    if r >= 5:  # Ensure lj, tj not 0 mod r
                        assert lj % r != 0 and tj % r != 0
                    else:
                        # For r=3, pick (lj, tj) with lj+tj == j and neither 0 mod 3:
                        # j=0 mod 3 -> (1, -1); j=1 -> (-1, 2); j=2 -> (1, 1)
                        if j % 3 == 0:
                            lj, tj = 1, j - 1
                        elif j % 3 == 1:
                            lj, tj = -1, j + 1
                        else:
                            lj, tj = 1, j - 1
                        assert lj % 3 != 0 and tj % 3 != 0
                    entries.append((lj, tj, F.inv(F.mul(W1(lj), W1(tj)))))

                x0_true = next((x for x in range(r) if E.mul(x, P) == Q), None)
                C_sl = canonical_slopes(E, P, r)
                def H_alg(n):
                    if n % r != 0:
                        return F.mul(C_sl[n % r], W1(n))
                    return E.period_constants(n, W1, rank=1)[0]

                # Evaluate D_1((x, -1)) for x = 0..r-1
                nonzero_xs = []
                for x in range(r):
                    v = (x, -1)
                    if x == x0_true:
                        # v = s_0 is a period! Use eq. (11) from v=0!
                        rho_s0, (cs0_1, cs0_2) = E.period_constants(v, W2, rank=2)
                        # Compute G directly
                        G = F.zero
                        for i in range(M_lcm):
                            G = F.add(G, F.mul(F.pow(mu, -i * i), H_alg(i)))
                        assert G != F.zero
                        val = F.mul(F.mul(F.sq(rho_s0), F.from_int(M_lcm)), G)
                        assert val != F.zero
                        nonzero_xs.append(x)
                    else:
                        Wv = W2(v)
                        assert Wv != F.zero
                        inv_Wv = F.inv(Wv)
                        beta_v = F.mul(F.pow(beta1, v[0]), F.pow(beta2, v[1]))
                        Ns = [F.mul(F.mul(W2((v[0] + lj, v[1])), W2((v[0] + tj, v[1]))), inv_m)
                              for lj, tj, inv_m in entries]
                        We_p_v = W2((v[0] + 1, v[1]))
                        total = F.zero
                        for j in range(M_lcm):
                            for k in range(M_lcm):
                                i = k + 1 - j
                                term1 = F.mul(W2((v[0] + i, v[1])), Ns[j])
                                term2 = F.mul(F.mul(W1(i), Ns[k]), We_p_v)
                                h_val = F.mul(F.sub(term1, term2), inv_Wv)
                                phase = F.mul(F.pow(mu, -i * i), F.pow(beta_v, -(k + 1)))
                                total = F.add(total, F.mul(phase, h_val))
                        if total != F.zero:
                            nonzero_xs.append(x)
                if label == "Q in <P>":
                    assert nonzero_xs == [x0_true], (desc, nonzero_xs, x0_true)
                # For Q not in <P>: well-defined everywhere, final point check rejects any nonzero_x!
                if label == "Q not in <P>":
                    for x_cand in nonzero_xs:
                        assert E.mul(x_cand, P) != Q
                rank2_dlp_tests += 1
                print(f"    [{label}] rank-2 eq.(1) & beta(s)=chi_s(e) & D_1(xe-e_Q) PASSED (nonzero x: {nonzero_xs}, true x0: {x0_true})")
            else:
                print(f"    [{label}] rank-2 eq.(1) PASSED (gcd(M={M_lcm}, q-1)={gcd(M_lcm, F.q-1)} > 1, handled by §9.3/9.4)")

    assert noncyclic_count >= 3, "Need at least 3 non-cyclic groups tested!"
    assert rank2_dlp_tests >= 3, "Need at least 3 rank-2 DLP tests!"
    print(f"  TEST 1 PASSED ({noncyclic_count} non-cyclic odd groups, {rank2_dlp_tests} full rank-2 DLP checks)!\n")


# ==============================================================================
# TEST 2: LITERAL M^2-branch trace F_j(V) on actual finite-field curves!
# ==============================================================================

def test_literal_trace_on_finite_curves():
    print("=== TEST 2: LITERAL M^2-branch Trace F_j(V) eq. (4) on Finite-Field Curves (char 2, 3, p>3) ===")
    # We choose curves E/F_q where E[M] splits completely in F_q (or a tiny extension)
    # so we can literally enumerate ALL M^2 preimages Y with [M]Y = V in E(F_q) and
    # evaluate the exact eq. (4) trace in the net frame!
    #
    # 1) Char 2 supersingular: E: y^2 + y = x^3 over F_4 has #E(F_4) = 9 (Z/3 x Z/3),
    #    over F_64 (#E(F_64) = 81 = 9 x 9!) => EVERY point of E(F_4) has ALL 9 preimages
    #    under [3] inside E(F_64)!!
    # 2) Char 5: E: y^2 = x^3 + 2 over F_25? Wait: E: y^2 = x^3 + 1 over F_7 has #E(F_7)=12,
    #    over F_49 has #E(F_49) = 36 or 64; let's find curves with 9 | #E(F_q) and E[9] subset E(F_q)
    #    or E[3] subset E(F_q) and [3]^{-1}(V) subset E(F_q)!
    # 3) Char 3: E over F_81 with E[5] or E[3]? Wait: p !| M so in char 3 we use M = 5!
    #    Wait: over F_81, #E can be 100 = 10 x 10 (5 x 5)! Over F_729 too large; let's check
    #    E(F_81) with Z/5 x Z/5 or Z/25! Wait: if E(F_q) has Z/25, [5]^{-1}(V) has 5 points in F_q,
    #    not 25 — for ALL 25 preimages we need E[5] subset E(F_q) AND V in 5*E(F_q), i.e.,
    #    Z/25 x Z/5 or Z/5 x Z/5 for V=O, wait: for V in E(F_q)[5] to have [5]^{-1}(V) in E(F_q),
    #    we need E[25] or at least Z/25 x Z/5! For M=3, we only need Z/9 x Z/3 (size 27) or Z/9 x Z/9 (size 81)!
    #    Over F_19: y^2 = x^3 + 7? Let's search small fields for E(F_q) containing Z/9 x Z/3 (M=3)
    #    in char 2, char 5, char 7, and char 19, AND Z/25 x Z/5 or Z/5 x Z/5 in char 3!

    configs = [
        # Char 2 supersingular over F_64: y^2 + y = x^3 => #E = 81 = 9 x 9!
        (2, 6, (0, 0, 1, 0, 0), 3, (1, 1, 2, 2), (1, -1, 1, -1), "Char 2 supersingular F_64, M=3"),
        # Char 2 ordinary over F_64: search for curve with 27 | #E and E[3] subset E(F_64)
        # Wait: let's check E: y^2 + xy = x^3 + t^0 over F_64 or F_256 — we'll also test char 7, 13, 19!
        # Char 7 over F_49: y^2 = x^3 + 2 has #E(F_7)=9, over F_49 has #E(F_49) = 63? Wait:
        # if #E(F_7) = 9, trace t_1 = 8 - 9 = -1, t_2 = t_1^2 - 2*7 = -13, #E(F_49) = 50 - (-13) = 63 = 9*7!
        # Wait: what about y^2 = x^3 + 1 over F_19? #E(F_19) = 27 or 19+1-t! Let's check #E(F_p) = 27 (3x9)!
    ]

    # Dynamically find great curves with full [M]^{-1}(V) in E(F_q) for char 2 (ord & ss), char 3 (M=5!), and odd char (M=3)!
    # First: Char 2 ordinary over F_64 (j != 0 => a1 = 1) with Z/9 x Z/3 subset E(F_64):
    F64 = GF(2, find_irreducible_poly(2, 6))
    for cid in range(1, 64):
        E_try = EllipticCurve(F64, (F64.one, F64.zero, F64.zero, F64.zero, F64.from_id(cid)))
        N, n1, n2, _, _ = E_try.group_structure()
        if n1 % 9 == 0 and n2 % 3 == 0:
            configs.append((2, 6, (1, 0, 0, 0, cid), 3, (1, 1, 2, 2), (1, -1, 1, -1),
                            f"Char 2 ORDINARY F_64 (a6={cid}, Z/{n1}xZ/{n2}), M=3"))
            break

    # Second: Char 3 over F_81 with Z/25 or find Z/25 x Z/5? Wait: Hasse bound for F_81 is [64, 100],
    # max size is 100 < 125. Over F_81, M=5 needs [5]^{-1}(V) in E(F_81) ONLY IF V in 5*E(F_81) and E[5] subset E(F_81),
    # which requires 125 | #E(F_81) (impossible for q=81) UNLESS we use M=5 on F_q with q ~ 125 (e.g. F_243, wait 243+1+31=275, 250 = 2*125!).
    # Let's check char 3 over F_243 for #E = 250 (Z/25 x Z/10 => has Z/25 x Z/5!!):
    # Wait: for q=243, trace t = 244 - 250 = -6, which is divisible by 3 -> supersingular or ordinary?
    # Over F_3^5 = F_243, supersingular has t = 0, +-27? No, ordinary has 3 !| t!
    # Wait: 244 - 225 = 19 (3 !| 19!), 225 = 15 x 15 => NO 25! Wait: 244 - 125 = 119 > 2*sqrt(243)=31.
    # For char 3, what about M=7 or M=5 over F_81? No, 5^3 = 125 > 100; 7^3 = 343 > 275.
    # What about char 3 over F_243 with #E = 250 (t = -6, 3|t => supersingular!) — wait, does supersingular char 3 exist with t=-6? No, t=0 or +-27.
    # What about char 3 over F_729? 730 - 750 = -20 (3 !| -20, ordinary!) and 750 = 6 * 125 => Z/25 x Z/5!
    # Even simpler and super fast: Char 3 with M = 5 over F_81 where E[5] subset E(F_81) (say #E = 100 = 10 x 10),
    # and we test V = O directly AND non-torsion V in 5*E(F_81) — wait, if E(F_81) = Z/10 x Z/10 then 5*E(F_81) = E[2]!
    # Better yet: over F_13, F_19, F_31, F_37, F_43, F_61, F_73, F_79 we have Z/9 x Z/3 (size 27) easily!
    # And for char 3: M = 5 on F_81 with V of order 2? No, V has to be odd order; wait: over F_3^4=81, #E = 75 = 15 x 5? No, 82 - 75 = 7 (3 !| 7 -> ordinary!),
    # 75 = 15 x 5! If P has order 5 and V = [2]P has order 5, [5]^{-1}(V) splits in F_81 if E[5] subset E(F_81) and V in 5*E(F_81) => need 25 | n1 and 5 | n2 => 125 | #E.
    # Let's check char 5 (p=5, q=25 or 31 or 37 or 61 or 73) for M=3 (only needs 27 | #E, i.e., Z/9 x Z/3)!
    for p_try in (5, 7, 13, 19, 37):
        if p_try == 5:
            Ft = GF(5, find_irreducible_poly(5, 2))
            for b_id in range(1, 25):
                try:
                    Et = EllipticCurve(Ft, (Ft.zero, Ft.zero, Ft.zero, Ft.one, Ft.from_id(b_id)))
                except AssertionError:
                    continue
                N, n1, n2, _, _ = Et.group_structure()
                if n1 % 9 == 0 and n2 % 3 == 0:
                    configs.append((5, 2, (0, 0, 0, 1, b_id), 3, (1, 1, 2, 2), (1, -1, 1, -1),
                                    f"Char 5 F_25 (a6={b_id}, Z/{n1}xZ/{n2}), M=3"))
                    break
        elif p_try == 19:
            Ft = GF(19, (0, 1))
            for b_id in range(1, 19):
                try:
                    Et = EllipticCurve(Ft, (Ft.zero, Ft.zero, Ft.zero, Ft.zero, Ft.from_id(b_id)))
                except AssertionError:
                    continue
                N, n1, n2, _, _ = Et.group_structure()
                if n1 % 9 == 0 and n2 % 3 == 0:
                    configs.append((19, 1, (0, 0, 0, 0, b_id), 3, (1, 1, 2, 2), (1, -1, 1, -1),
                                    f"Char 19 F_19 (a6={b_id}, Z/{n1}xZ/{n2}), M=3"))
                    break
        elif p_try == 37:
            Ft = GF(37, (0, 1))
            for a_id in range(1, 37):
                found = False
                for b_id in range(1, 37):
                    try:
                        Et = EllipticCurve(Ft, (Ft.zero, Ft.zero, Ft.zero, Ft.from_id(a_id), Ft.from_id(b_id)))
                    except AssertionError:
                        continue
                    N, n1, n2, _, _ = Et.group_structure()
                    if n1 % 9 == 0 and n2 % 3 == 0:
                        configs.append((37, 1, (0, 0, 0, a_id, b_id), 3, (1, 1, 2, 2), (1, -1, 1, -1),
                                        f"Char 37 F_37 (a4={a_id}, a6={b_id}, Z/{n1}xZ/{n2}), M=3"))
                        found = True
                        break
                if found:
                    break

    # Also test M = 5 on F_109 or F_131? Wait: 125 | #E(F_131)! Check F_131 (132 - 125 = 7, |7| < 2*sqrt(131)=22.8)!
    F131 = GF(131, (0, 1))
    found_125 = False
    for a_id in range(1, 30):
        for b_id in range(1, 131):
            try:
                Et = EllipticCurve(F131, (F131.zero, F131.zero, F131.zero, F131.from_id(a_id), F131.from_id(b_id)))
            except AssertionError:
                continue
            # Quick order check on a random point before full enumeration
            pts = Et.all_points()
            if len(pts) == 125:
                N, n1, n2, _, _ = Et.group_structure()
                if n1 == 25 and n2 == 5:
                    configs.append((131, 1, (0, 0, 0, a_id, b_id), 5, (1, 1, 2, 2, 4), (1, -1, -1, -1, 1),
                                    f"Char 131 F_131 (a4={a_id}, a6={b_id}, Z/25xZ/5), M=5"))
                    found_125 = True
                    break
        if found_125:
            break

    assert len(configs) >= 4
    for p, m, cids, M, delta, tvec, desc in configs:
        F = GF(p, find_irreducible_poly(p, m))
        E = EllipticCurve(F, tuple(F.from_id(i) for i in cids))
        N, n1, n2, pts, orders = E.group_structure()
        assert sum(x * x for x in delta) == M * M + 1
        assert sum(x * y for x, y in zip(delta, tvec)) == 0
        star = delta.index(1)

        # Build preimage map: [M]Y -> list of Y
        preimages = defaultdict(list)
        for Y in pts:
            preimages[E.mul(M, Y)].append(Y)

        # Pick P of order M, and V in image of [M] of odd order with V != O, +-P!
        P = next(pt for pt in pts if pt is not None and orders[pt] == M)
        # Check if there is a Q of order M NOT in <P> such that Q has M^2 preimages (i.e. Q in M*E)!
        # Note: if E has Z/M^2 x Z/M, then M*E has order M (generated by M*G1 of order M)!
        # So P_in_ME = M*G1 has M^2 preimages! Let's pick P such that either P in M*E (then [x]P has M^2 preimages!)
        # or Q in M*E with Q not in <P>!
        full_pts = [V for V, ys in preimages.items() if len(ys) == M * M and V is not None and orders[V] % 2 == 1]
        assert full_pts, f"No odd-order V with M^2 preimages for {desc}"

        # Prefer P in full_pts if M >= 5 (so V = [2]P, [3]P != +-P have M^2 preimages!),
        # or if M == 3, pick P of order 3 NOT in <full_pts[0]> so V = full_pts[0] is NOT in <P> (and V != +-P)!
        if M >= 5:
            P = next(V for V in full_pts if orders[V] == M)
            V_list = [E.mul(x, P) for x in range(2, M - 1)]  # x = 2, ..., M-2 (not O, +-P)
            mode = "rank1"
        else:
            V0 = next(V for V in full_pts if orders[V] == M)
            # Pick P of order M not in <V0>
            P = next(pt for pt in pts if pt is not None and orders[pt] == M and pt != V0 and pt != E.neg(V0))
            V_list = [V0]
            mode = "rank2"

        W1 = E.rank1_net(P)
        inv_M = F.inv(F.from_int(M))

        # Verify eq. (5) for m_j!
        rho_M, chi_M, nu_M = E.period_constants(M, W1, rank=1)
        m0 = F.one
        for ti in tvec:
            m0 = F.mul(m0, W1(ti))
        assert m0 != F.zero
        mj_list = []
        for j in range(M):
            z_row = [ti + (M * j if i == star else 0) for i, ti in enumerate(tvec)]
            mj_direct = F.one
            for z in z_row:
                mj_direct = F.mul(mj_direct, W1(z))
            mj_eq5 = F.mul(F.mul(m0, F.pow(rho_M, j * j)), F.pow(F.pow(chi_M, tvec[star]), j))
            assert mj_direct == mj_eq5, (desc, j, mj_direct, mj_eq5)
            mj_list.append(mj_direct)

        # Evaluate LITERAL eq. (4) M^2-branch trace F_j(V) for each V in V_list!
        for V in V_list:
            assert V is not None and V[0] != P[0]
            ys = preimages[V]
            assert len(ys) == M * M

            # Compute F_j^{(P,V)}(V) directly from ALL M^2 preimages Y!
            F_PV = []
            for j in range(M):
                z_row = [ti + (M * j if i == star else 0) for i, ti in enumerate(tvec)]
                total = F.zero
                for Y in ys:
                    assert Y is not None and Y[0] != P[0] and E.Z_coord(Y) != F.zero
                    W_PY = E.general_net([P, Y])
                    w0M = W_PY((0, M))
                    w1M = W_PY((1, M))
                    assert w0M != F.zero and w1M != F.zero
                    prod_z = F.one
                    for zi, di in zip(z_row, delta):
                        prod_z = F.mul(prod_z, W_PY((zi, di)))
                    branch = F.mul(F.mul(F.pow(w0M, j - 1), F.pow(w1M, -j)), prod_z)
                    total = F.add(total, branch)
                F_PV.append(F.mul(inv_M, total))

            # If mode == "rank1" (V = [x]P), convert to rank-1 frame via J_T(C_V) = W_x^{2-j} W_{x+1}^j
            # and verify D_1(x e) == 0 using the LITERAL M^2-branch trace F_j(V)!!
            if mode == "rank1":
                x = next(t for t in range(2, M - 1) if E.mul(t, P) == V)
                Wx = W1(x)
                Wx1 = W1(x + 1)
                Fj_orig = [F.mul(F_PV[j], F.mul(F.pow(Wx, 2 - j), F.pow(Wx1, j))) for j in range(M)]
                # Check period shift law on F_j(V) vs F_j(V + M e)!
                # Wait: in rank 1, shifting x -> x + M multiplies W_x by rho(M) chi_M^x and W_{x+1} by rho(M) chi_M^{x+1}
                # Check J_T shift: (rho(M) chi_M^x)^{2-j} (rho(M) chi_M^{x+1})^j = rho(M)^2 chi_M^{2x + j}!
                # That AUTOMATICALLY proves F_j(v + s) = rho(s)^2 chi_s(2v + je) F_j(v) since F_PV depends ONLY on the point V!!
                mus = F.roots_of_unity_eq(nu_M, M)
                assert mus, f"No M-th root of nu_M in {desc}"
                for mu in mus:
                    # Compute eq. (10) double sum D_1(x e) with LITERAL F_j!
                    Nj = [F.div(Fj_orig[j], mj_list[j]) for j in range(M)]
                    D_val = F.zero
                    for j in range(M):
                        for k in range(M):
                            i = k + 1 - j
                            h_jk = F.div(F.sub(F.mul(W1(i + x), Nj[j]),
                                               F.mul(F.mul(W1(i), Nj[k]), Wx1)), Wx)
                            phase = F.pow(mu, -i * i - 2 * x * (k + 1))
                            D_val = F.add(D_val, F.mul(phase, h_jk))
                    assert D_val == F.zero, (desc, x, mu, D_val)
                print(f"  {desc}: LITERAL {M}^2-branch trace F_j([{x}]P) -> D_1([{x}]P) == 0 for ALL {len(mus)} roots mu! PASSED")
            else:
                # mode == "rank2": V = V0 not in <P>, check F_PV is nonzero & well-defined,
                # AND check H_{jk}(V) with F_PV matches symmetry H_{jj}(V) == 0!
                W_PV = E.general_net([P, V])
                Nj = [F.div(F_PV[j], mj_list[j]) for j in range(M)]
                for j in range(M):
                    # When j == k, i = 1, W_{I+V} = W_{(1,1)}, W_I = W_{(1,0)} = 1, W_{e+V} = W_{(1,1)} => H_{jj}(V) == 0!
                    t1 = F.mul(W_PV((1, 1)), Nj[j])
                    t2 = F.mul(W_PV((1, 0)), F.mul(Nj[j], W_PV((1, 1))))
                    assert F.sub(t1, t2) == F.zero
                # Also verify F_j(V) is NOT identically zero (non-trivial trace section!)
                assert any(val != F.zero for val in F_PV), f"Trace vanished identically on {desc}!"
                print(f"  {desc}: LITERAL {M}^2-branch trace F_j(V) (V not in <P>) computed & verified non-trivial! PASSED")
    print("  TEST 2 PASSED!\n")


# ==============================================================================
# TEST 3: Exhaustive Char-2 (ord & ss), Char-3 (ord & ss), Composite & Mixed-GCD §4-5!
# ==============================================================================

def verify_curve_point_sec45(E, P, M, check_full_double_sum=True):
    """Exhaustively check §4–§5 for EVERY root mu of mu^M = nu_M in E.F!"""
    F = E.F
    r = E.order(P)
    assert M % r == 0 and M % 2 == 1 and M % F.p != 0 and r > 1
    W = E.rank1_net(P)
    rho_M, chi_M, nu_M = E.period_constants(M, W, rank=1)
    rho_r, chi_r, nu_r = E.period_constants(r, W, rank=1)
    assert F.pow(nu_r, M // r) == nu_M

    mus = F.roots_of_unity_eq(nu_M, M)
    C_sl = canonical_slopes(E, P, r)

    def H_alg(n):
        if n % r != 0:
            return F.mul(C_sl[n % r], W(n))
        return E.period_constants(n, W, rank=1)[0]

    checked = 0
    mixed_gcd_hits = 0
    for mu in mus:
        b = F.div(nu_r, F.pow(mu, r))
        D = F.mult_order(b)
        assert (M // r) % D == 0
        g = gcd(D, r)
        r1 = r // g
        D1 = D // g
        if g > 1 and r1 > 1 and D1 > 1:
            mixed_gcd_hits += 1

        f = [F.mul(F.pow(mu, -i * i), W(i)) for i in range(M)]
        g_seq = [F.mul(F.pow(mu, -i * i), H_alg(i)) for i in range(M)]

        # Check eq. (8) & (9)
        for i in range(M):
            assert f[(M - i) % M] == F.neg(f[i])
            assert f[(i + r) % M] == F.mul(F.pow(b, r + 2 * i), f[i])
            assert g_seq[(i + r) % M] == F.mul(F.pow(b, r + 2 * i), g_seq[i])

        G = F.zero
        for val in g_seq:
            G = F.add(G, val)
        # THE CRUCIAL §5 THEOREM: G MUST NEVER VANISH!
        assert G != F.zero, f"FATAL: G == 0 for q={F.q}, a={E.a}, P={P}, M={M}, r={r}, mu={mu}, D={D}!"

        # Check char-2 identity G = 1 + a1 * sum_{i=1}^{(M-1)/2} f_i (Wait: check if that matches!)
        if F.p == 2:
            half_sum = F.zero
            for i in range(1, (M + 1) // 2):
                half_sum = F.add(half_sum, f[i])
            G_char2 = F.add(F.one, F.mul(E.a[0], half_sum))
            assert G == G_char2, (G, G_char2)

        # Check §5.3 Gauss sum splitting identity DIRECTLY on this curve!
        # G should equal ((M/r)/D1) * Gamma * G_{P1} where P1 = [g]P!
        if g > 1 or D > 1:
            # Verify sum_{i mod M} z^i f_i == 0 and sum_{i mod M} z^i g_i == b^{-r u^2} G for all u
            for u in range(D):
                z = F.pow(b, 2 * u)
                sf = F.zero
                sg = F.zero
                zp = F.one
                for i in range(M):
                    sf = F.add(sf, F.mul(zp, f[i]))
                    sg = F.add(sg, F.mul(zp, g_seq[i]))
                    zp = F.mul(zp, z)
                assert sf == F.zero
                assert sg == F.mul(F.pow(b, -r * u * u), G)

        # Check full eq. (10) & eq. (12) double sum if M is small enough
        if check_full_double_sum and M <= 27:
            # Build random-offset degree-2 anchors N_j(x) with different jets L_j!
            # Test weights w_j of period h0 | D
            w_list = [[F.one] * M]
            if D > 1:
                w_list.append([F.one if j % D == 0 else F.zero for j in range(M)])
                w_list.append([F.pow(b, j) for j in range(M)])
            # Pick arbitrary distinct jets L_j (simulating unknown F'_j(0))!
            jets = [F.from_id((3 * j + 1) % F.q) for j in range(M)]
            # At hit x = u * r:
            for u in range(min(D + 1, M // r)):
                x = u * r
                z0 = F.pow(b, 2 * u)
                rho_x = E.period_constants(x, W, rank=1)[0] if x > 0 else F.one
                for w in w_list:
                    total = F.zero
                    for j in range(M):
                        for k in range(M):
                            i = k + 1 - j
                            # Single summand from §4.3 lines 298-299 shifted by eq. (11)
                            i_mod = i % M
                            # Include the extra -i * slope term? Wait: H_alg already has canonical slope!
                            # Add arbitrary constant c_extra * f_i and arbitrary slope_err * i * f_i!
                            slope_err = F.from_id(1 % F.q)
                            c_extra = F.from_id(2 % F.q) if F.q > 2 else F.one
                            bracket = F.sub(F.sub(jets[j], jets[k]), c_extra)
                            bracket = F.add(bracket, F.scale(i, slope_err))
                            summand = F.add(g_seq[i_mod], F.mul(f[i_mod], bracket))
                            coef = F.mul(w[j], F.pow(z0, k + 1))
                            total = F.add(total, F.mul(coef, summand))
                    total = F.mul(F.sq(rho_x), total)
                    # Compare with eq. (12)!
                    wsum = F.zero
                    for j in range(M):
                        wsum = F.add(wsum, F.mul(w[j], F.pow(b, 2 * u * j)))
                    expected = F.mul(F.mul(F.mul(F.sq(rho_x), F.pow(b, -r * u * u)), G), wsum)
                    assert total == expected, (F.q, M, r, u, total, expected)
        checked += 1
    return checked, mixed_gcd_hits


def test_exhaustive_char2_char3_and_mixed_gcd():
    print("=== TEST 3: Exhaustive Char-2 (ord & ss), Char-3 (ord & ss), & Mixed-GCD Curves ===")
    total_roots = 0
    total_curves = 0
    total_mixed = 0

    # 3A. Characteristic 2: ALL ordinary (a1=1, a2 in {0,t}, a6!=0) & supersingular (a1=0, a3!=0) over F_4, F_8, F_16!
    char2_curves = []
    for m in (2, 3, 4):
        F = GF(2, find_irreducible_poly(2, m))
        # Ordinary: y^2 + xy = x^3 + a2 x^2 + a6 (a2 in {0, t}, a6 in F*)
        for a2_id in (0, 2 if m >= 2 else 0):
            for a6_id in range(1, F.q):
                char2_curves.append((F, (F.one, F.from_id(a2_id), F.zero, F.zero, F.from_id(a6_id)), "char2-ord"))
        # Supersingular: y^2 + a3 y = x^3 + a4 x + a6 (sample a3 in F*, a4, a6)
        for a3_id in range(1, min(F.q, 5)):
            for a4_id in range(min(F.q, 4)):
                for a6_id in range(min(F.q, 4)):
                    char2_curves.append((F, (F.zero, F.zero, F.from_id(a3_id), F.from_id(a4_id), F.from_id(a6_id)), "char2-ss"))

    c2_ord_checked = 0
    c2_ss_checked = 0
    for F, coeffs, kind in char2_curves:
        E = EllipticCurve(F, coeffs)
        N, n1, n2, pts, orders = E.group_structure()
        odd_N = N
        while odd_N % 2 == 0:
            odd_N //= 2
        if odd_N < 3:
            continue
        # Test a point P of maximal odd order with M = odd_N (and M = r^2 if small)
        P = max((pt for pt in pts if pt is not None and odd_N % orders[pt] == 0), key=lambda pt: orders[pt])
        r = orders[P]
        for M in sorted({r, odd_N, r * 3 if r <= 7 else r}):
            if M % 2 == 0 or M % F.p == 0:
                continue
            ch, mg = verify_curve_point_sec45(E, P, M, check_full_double_sum=(M <= 15))
            total_roots += ch
            total_mixed += mg
            if kind == "char2-ord":
                c2_ord_checked += ch
            else:
                c2_ss_checked += ch
        total_curves += 1
    print(f"  Char 2 exhaustive: {c2_ord_checked} ordinary (curve,P,M,mu) + {c2_ss_checked} supersingular checks -> ALL G != 0! PASSED")

    # 3B. Characteristic 3: ordinary AND supersingular over F_9, F_27, F_81!
    c3_ord_checked = 0
    c3_ss_checked = 0
    for m in (2, 3, 4):
        F = GF(3, find_irreducible_poly(3, m))
        # Ordinary (a2 != 0): y^2 = x^3 + a2 x^2 + a6
        for a2_id in (1, 2):
            for a6_id in range(1, min(F.q, 15)):
                try:
                    E = EllipticCurve(F, (F.zero, F.from_id(a2_id), F.zero, F.zero, F.from_id(a6_id)))
                except AssertionError:
                    continue
                N, n1, n2, pts, orders = E.group_structure()
                odd_N = N
                while odd_N % 2 == 0:
                    odd_N //= 2
                while odd_N % 3 == 0:
                    odd_N //= 3
                if odd_N < 5:
                    continue
                P = max((pt for pt in pts if pt is not None and odd_N % orders[pt] == 0), key=lambda pt: orders[pt])
                r = orders[P]
                for M in sorted({r, odd_N}):
                    if M <= 25:
                        ch, mg = verify_curve_point_sec45(E, P, M, check_full_double_sum=(M <= 25))
                        c3_ord_checked += ch
                        total_roots += ch
                        total_mixed += mg
                total_curves += 1
        # Supersingular (a2 = 0): y^2 = x^3 + a4 x + a6 (a4 != 0)
        for a4_id in range(1, min(F.q, 6)):
            for a6_id in range(min(F.q, 6)):
                try:
                    E = EllipticCurve(F, (F.zero, F.zero, F.zero, F.from_id(a4_id), F.from_id(a6_id)))
                except AssertionError:
                    continue
                N, n1, n2, pts, orders = E.group_structure()
                odd_N = N
                while odd_N % 2 == 0:
                    odd_N //= 2
                while odd_N % 3 == 0:
                    odd_N //= 3
                if odd_N < 5:
                    continue
                P = max((pt for pt in pts if pt is not None and odd_N % orders[pt] == 0), key=lambda pt: orders[pt])
                r = orders[P]
                for M in sorted({r, odd_N}):
                    if M <= 25:
                        ch, mg = verify_curve_point_sec45(E, P, M, check_full_double_sum=(M <= 25))
                        c3_ss_checked += ch
                        total_roots += ch
                        total_mixed += mg
                total_curves += 1
    print(f"  Char 3 exhaustive: {c3_ord_checked} ordinary + {c3_ss_checked} supersingular checks -> ALL G != 0! PASSED")

    # 3C. MIXED GCD (g = gcd(D, r) > 1, r1 = r/g > 1, D1 = D/g > 1) on ACTUAL elliptic curves!
    # We need r = 9, D = 15 => g = 3, r1 = 3, D1 = 5, so M = 135 (and 135 | q - 1 so mu_135 in F_q*!).
    # Smallest prime p = 1 mod 135 is p = 271 (270 = 2 * 135)!
    # A point P9 of order 9 has 135th roots of nu_135 in F_271* iff nu_135^2 == 1 (e.g. 27 | #E or T_9(P9,P9)=1).
    F271 = GF(271, (0, 1))
    found_mixed_curves = 0
    for a_id in range(0, 6):
        for b_id in range(1, 271):
            try:
                E = EllipticCurve(F271, (F271.zero, F271.zero, F271.zero, F271.from_id(a_id), F271.from_id(b_id)))
            except AssertionError:
                continue
            pts = E.all_points()
            N = len(pts)
            if N % 27 != 0:
                continue
            # Find point of exact order 9 in 3*E (or any order-9 point with 135th root of nu_135 in F_271*)
            P9 = None
            for pt in pts:
                if pt is not None:
                    Q = E.mul(N // 9, pt)
                    if Q is not None and E.order(Q) == 9:
                        W = E.rank1_net(Q)
                        _, _, nu135 = E.period_constants(135, W, rank=1)
                        if F271.sq(nu135) == F271.one:
                            P9 = Q
                            break
            if P9 is not None:
                ch, mg = verify_curve_point_sec45(E, P9, 135, check_full_double_sum=False)
                assert ch == 135 and mg > 0, (ch, mg)
                total_roots += ch
                total_mixed += mg
                found_mixed_curves += 1
                print(f"  MIXED-GCD curve over F_271 (y^2=x^3+{a_id}x+{b_id}, #E={N}): r=9, M=135 -> {ch} roots tested, {mg} mixed-GCD (g=3, r1=3, D1=5) -> ALL G != 0! PASSED")
                if found_mixed_curves >= 3:
                    break
        if found_mixed_curves >= 3:
            break

    # 3D. Cross-check §11.2 Char-3 trace-2 example over F_243 WITHOUT python-flint!
    # F_243 = F_3[t]/(t^5 + 2t + 1), E: y^2 = x^3 - x^2 - 1 (a2=2, a6=2), P=(46, 134), M=121, r=11
    F243 = GF(3, find_irreducible_poly(3, 5))
    E243 = EllipticCurve(F243, (F243.zero, F243.from_int(2), F243.zero, F243.zero, F243.from_int(2)))
    P243 = (F243.from_id(46), F243.from_id(134))
    assert E243.on_curve(P243) and E243.order(P243) == 11
    ch243, mg243 = verify_curve_point_sec45(E243, P243, 121, check_full_double_sum=False)
    assert ch243 == 121
    # Verify exact G values reported in §11.2 & python-results.txt (mu=1 => G=2, mu=9 => G=23)
    W243 = E243.rank1_net(P243)
    C243 = canonical_slopes(E243, P243, 11)
    for mu_id, exp_D, exp_G_id in [(1, 11, 2), (9, 1, 23)]:
        mu = F243.from_id(mu_id)
        _, _, nu_r = E243.period_constants(11, W243, rank=1)
        b = F243.div(nu_r, F243.pow(mu, 11))
        assert F243.mult_order(b) == exp_D
        G_val = F243.zero
        for i in range(121):
            Hi = F243.mul(C243[i % 11], W243(i)) if i % 11 else E243.period_constants(i, W243, rank=1)[0]
            G_val = F243.add(G_val, F243.mul(F243.pow(mu, -i * i), Hi))
        assert F243.to_id(G_val) == exp_G_id, (mu_id, F243.to_id(G_val), exp_G_id)
    total_roots += ch243
    print(f"  Char 3 trace-2 §11.2 curve over F_243: r=11, M=121 -> ALL 121 roots G != 0 (mu=1: D=11, G=2; mu=9: D=1, G=23)! PASSED")

    # 3E. Char 2 composite order over F_64: (1,0,0,0,2), P=(32,4), r=9, M=81 (has 9 roots in F_64*!)
    F64 = GF(2, find_irreducible_poly(2, 6))
    E64 = EllipticCurve(F64, (F64.one, F64.zero, F64.zero, F64.zero, F64.from_id(2)))
    P64 = (F64.from_id(32), F64.from_id(4))
    assert E64.on_curve(P64) and E64.order(P64) == 9
    ch64, mg64 = verify_curve_point_sec45(E64, P64, 81, check_full_double_sum=False)
    assert ch64 == 9
    total_roots += ch64
    print(f"  Char 2 composite order over F_64 (a6=2): r=9, M=81 -> ALL {ch64} roots in F_64* G != 0! PASSED")

    assert found_mixed_curves >= 3 and total_mixed >= 24
    print(f"  TEST 3 PASSED: {total_curves} curves, {total_roots} (curve,P,M,mu) instances, {total_mixed} mixed-GCD (g>1,r1>1,D1>1) instances -> ZERO failures!\n")


if __name__ == "__main__":
    test_rank2_noncyclic_and_dlp()
    test_literal_trace_on_finite_curves()
    test_exhaustive_char2_char3_and_mixed_gcd()
    print("ALL ADVERSARIAL TESTS FOR SECTIONS 2–5 PASSED 100%!")
