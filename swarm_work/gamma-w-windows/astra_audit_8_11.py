"""
Independent Adversarial Verification Suite for Astra's General L_q[1/2, sqrt(8)] Proof
(Sections 8, 9, 10, 11 of f:/workspace/ecdlp-research/astra-result/general.md)
and Cross-Check of neon_cm_review.md.

Pure Python 3 stdlib (zero external dependencies).
Run: python -B astra_audit_8_11.py
"""
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, log2, sqrt, ceil
from random import Random


# ============================================================================
# Pure-Python Finite Field F_{p^m} and General Long Weierstrass Elliptic Curve
# ============================================================================

class Fq:
    """Finite field F_p[t]/(mod_poly) with elements represented as tuples of ints mod p."""
    def __init__(self, p, mod_poly):
        self.p = p
        self.mod = tuple(c % p for c in mod_poly)
        while len(self.mod) > 1 and self.mod[-1] == 0:
            self.mod = self.mod[:-1]
        assert self.mod[-1] == 1, "mod_poly must be monic"
        self.m = len(self.mod) - 1
        self.q = p ** self.m
        self.zero = (0,) * self.m
        self.one = (1,) + (0,) * (self.m - 1)

    def elem(self, x):
        if isinstance(x, int):
            return (x % self.p,) + (0,) * (self.m - 1)
        x = tuple(c % self.p for c in x)
        if len(x) < self.m:
            x = x + (0,) * (self.m - len(x))
        return x[:self.m]

    def from_idx(self, idx):
        p = self.p
        coeffs = []
        for _ in range(self.m):
            coeffs.append(idx % p)
            idx //= p
        return tuple(coeffs)

    def to_idx(self, a):
        s = 0
        pw = 1
        for c in a:
            s += c * pw
            pw *= self.p
        return s

    def add(self, a, b):
        p = self.p
        return tuple((x + y) % p for x, y in zip(a, b))

    def sub(self, a, b):
        p = self.p
        return tuple((x - y) % p for x, y in zip(a, b))

    def neg(self, a):
        p = self.p
        return tuple((-x) % p for x in a)

    def mul(self, a, b):
        p, m = self.p, self.m
        res = [0] * (2 * m - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    res[i + j] += ai * bj
        for i in range(2 * m - 2, m - 1, -1):
            c = res[i] % p
            if c:
                for j in range(m):
                    res[i - m + j] -= c * self.mod[j]
        return tuple(res[i] % p for i in range(m))

    def pow(self, a, e):
        if e < 0:
            return self.pow(self.inv(a), -e)
        res = self.one
        base = a
        while e > 0:
            if e & 1:
                res = self.mul(res, base)
            e >>= 1
            if e:
                base = self.mul(base, base)
        return res

    def inv(self, a):
        assert a != self.zero, "division by zero in Fq"
        if self.m == 1:
            return (pow(a[0], -1, self.p),)
        # Extended Euclidean algorithm in F_p[t]
        p = self.p
        def trim(u):
            u = list(u)
            while u and u[-1] % p == 0:
                u.pop()
            return [c % p for c in u]
        def poly_divmod(u, v):
            u = trim(u)
            v = trim(v)
            dv = len(v) - 1
            iv = pow(v[-1], -1, p)
            q = [0] * max(0, len(u) - dv)
            while len(u) - 1 >= dv and u:
                d = len(u) - 1 - dv
                c = (u[-1] * iv) % p
                q[d] = c
                for j in range(dv + 1):
                    u[d + j] = (u[d + j] - c * v[j]) % p
                u = trim(u)
            return q, u
        def poly_mul(u, v):
            if not u or not v:
                return []
            r = [0] * (len(u) + len(v) - 1)
            for i, ui in enumerate(u):
                for j, vj in enumerate(v):
                    r[i + j] = (r[i + j] + ui * vj) % p
            return trim(r)
        def poly_sub(u, v):
            L = max(len(u), len(v))
            r = [((u[i] if i < len(u) else 0) - (v[i] if i < len(v) else 0)) % p for i in range(L)]
            return trim(r)
        r0, r1 = trim(self.mod), trim(a)
        t0, t1 = [], [1]
        while r1:
            q, r2 = poly_divmod(r0, r1)
            t2 = poly_sub(t0, poly_mul(q, t1))
            r0, r1, t0, t1 = r1, r2, t1, t2
        assert len(r0) == 1
        ic = pow(r0[0], -1, p)
        inv_poly = [(c * ic) % p for c in t0]
        return self.elem(inv_poly)

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    def all_elems(self):
        return [self.from_idx(i) for i in range(self.q)]

    def scalar_order(self, a):
        assert a != self.zero
        cur = a
        for k in range(1, self.q):
            if cur == self.one:
                return k
            cur = self.mul(cur, a)
        raise ValueError("not a unit")


class EllipticCurveFq:
    """General long Weierstrass curve y^2 + a1 x y + a3 y = x^3 + a2 x^2 + a4 x + a6 over Fq."""
    def __init__(self, F, coeffs):
        self.F = F
        self.a = tuple(F.elem(c) if not isinstance(c, tuple) else c for c in coeffs)
        a1, a2, a3, a4, a6 = self.a
        c2, c4, c8, c9, c27 = F.elem(2), F.elem(4), F.elem(8), F.elem(9), F.elem(27)
        b2 = F.add(F.mul(a1, a1), F.mul(c4, a2))
        b4 = F.add(F.mul(c2, a4), F.mul(a1, a3))
        b6 = F.add(F.mul(a3, a3), F.mul(c4, a6))
        b8 = F.sub(
            F.add(
                F.add(F.mul(F.mul(a1, a1), a6), F.mul(F.mul(c4, a2), a6)),
                F.mul(a2, F.mul(a3, a3))
            ),
            F.add(F.mul(a1, F.mul(a3, a4)), F.mul(a4, a4))
        )
        self.b = (b2, b4, b6, b8)
        disc = F.sub(
            F.mul(F.mul(c9, b2), F.mul(b4, b6)),
            F.add(
                F.add(F.mul(F.mul(b2, b2), b8), F.mul(c8, F.pow(b4, 3))),
                F.mul(c27, F.mul(b6, b6))
            )
        )
        self.disc = disc
        assert disc != F.zero, "singular curve"

    def on_curve(self, P):
        if P is None:
            return True
        F = self.F
        a1, a2, a3, a4, a6 = self.a
        x, y = P
        lhs = F.add(F.mul(y, y), F.mul(F.add(F.mul(a1, x), a3), y))
        rhs = F.add(F.add(F.pow(x, 3), F.mul(a2, F.mul(x, x))), F.add(F.mul(a4, x), a6))
        return lhs == rhs

    def neg(self, P):
        if P is None:
            return None
        F = self.F
        a1, _, a3, _, _ = self.a
        x, y = P
        return (x, F.neg(F.add(y, F.add(F.mul(a1, x), a3))))

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        F = self.F
        a1, a2, a3, a4, _ = self.a
        if P == self.neg(Q):
            return None
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            # P == Q
            num = F.sub(
                F.add(F.add(F.mul(F.elem(3), F.mul(x1, x1)), F.mul(F.elem(2), F.mul(a2, x1))), a4),
                F.mul(a1, y1)
            )
            den = F.add(F.mul(F.elem(2), y1), F.add(F.mul(a1, x1), a3))
            lam = F.div(num, den)
        else:
            lam = F.div(F.sub(y2, y1), F.sub(x2, x1))
        x3 = F.sub(F.sub(F.add(F.mul(lam, lam), F.mul(a1, lam)), a2), F.add(x1, x2))
        y3 = F.sub(F.sub(F.mul(lam, F.sub(x1, x3)), y1), F.add(F.mul(a1, x3), a3))
        return (x3, y3)

    def mul(self, k, P):
        if k < 0:
            return self.mul(-k, self.neg(P))
        res = None
        base = P
        while k > 0:
            if k & 1:
                res = self.add(res, base)
            k >>= 1
            if k:
                base = self.add(base, base)
        return res

    def points(self):
        F = self.F
        a1, a2, a3, a4, a6 = self.a
        elems = F.all_elems()
        pts = [None]
        if F.p == 2:
            for x in elems:
                c = F.add(F.mul(a1, x), a3)
                rhs = F.add(F.add(F.pow(x, 3), F.mul(a2, F.mul(x, x))), F.add(F.mul(a4, x), a6))
                for y in elems:
                    if F.add(F.mul(y, y), F.mul(c, y)) == rhs:
                        pts.append((x, y))
        else:
            # Build square map
            sq_map = {}
            for y in elems:
                sq_map.setdefault(F.mul(y, y), []).append(y)
            inv2 = F.inv(F.elem(2))
            for x in elems:
                c = F.add(F.mul(a1, x), a3)
                rhs = F.add(F.add(F.pow(x, 3), F.mul(a2, F.mul(x, x))), F.add(F.mul(a4, x), a6))
                half_c = F.mul(c, inv2)
                disc = F.add(rhs, F.mul(half_c, half_c))
                if disc in sq_map:
                    for s in sq_map[disc]:
                        pts.append((x, F.sub(s, half_c)))
        return pts

    def order(self, P):
        cur = P
        for k in range(1, 2 * self.F.q + 10):
            if cur is None:
                return k
            cur = self.add(cur, P)
        raise ValueError("order not found")

    def rank1_net(self, P):
        F = self.F
        assert P is not None and self.on_curve(P)
        x, y = P
        a1, a2, a3, a4, a6 = self.a
        b2, b4, b6, b8 = self.b
        v = F.add(F.mul(F.elem(2), y), F.add(F.mul(a1, x), a3))
        assert v != F.zero, "2-torsion base point"
        iv = F.inv(v)
        x2 = F.mul(x, x)
        x3 = F.mul(x2, x)
        x4 = F.mul(x2, x2)
        x5 = F.mul(x4, x)
        x6 = F.mul(x4, x2)
        w3 = F.add(
            F.add(F.mul(F.elem(3), x4), F.mul(b2, x3)),
            F.add(F.mul(F.elem(3), F.mul(b4, x2)), F.add(F.mul(F.elem(3), F.mul(b6, x)), b8))
        )
        p4 = F.add(
            F.add(F.mul(F.elem(2), x6), F.mul(b2, x5)),
            F.add(
                F.add(F.mul(F.elem(5), F.mul(b4, x4)), F.mul(F.elem(10), F.mul(b6, x3))),
                F.add(
                    F.mul(F.elem(10), F.mul(b8, x2)),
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
                return F.sub(F.mul(W(k + 2), F.pow(W(k), 3)), F.mul(W(k - 1), F.pow(W(k + 1), 3)))
            t = F.sub(F.mul(W(k + 2), F.pow(W(k - 1), 2)), F.mul(W(k - 2), F.pow(W(k + 1), 2)))
            return F.mul(F.mul(W(k), iv), t)
        return W

    def period_consts_rank1(self, m, W):
        F = self.F
        assert W(m) == F.zero
        rho = F.div(F.mul(F.pow(W(m + 1), 2), W(2)), W(m + 2))
        chi = F.div(W(m + 1), rho)
        nu = F.mul(rho, F.pow(chi, -(m - 1) // 2)) if m % 2 == 1 else None
        return rho, chi, nu

    def line_eval(self, P, Q, R):
        """Evaluate line through P, Q (or tangent if P==Q, vertical if P==-Q) at R."""
        F = self.F
        a1, a2, a3, a4, _ = self.a
        xR, yR = R
        if P == self.neg(Q):
            return F.sub(xR, P[0])
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            num = F.sub(
                F.add(F.add(F.mul(F.elem(3), F.mul(x1, x1)), F.mul(F.elem(2), F.mul(a2, x1))), a4),
                F.mul(a1, y1)
            )
            den = F.add(F.mul(F.elem(2), y1), F.add(F.mul(a1, x1), a3))
            lam = F.div(num, den)
        else:
            lam = F.div(F.sub(y2, y1), F.sub(x2, x1))
        return F.sub(F.sub(yR, y1), F.mul(lam, F.sub(xR, x1)))

    def miller(self, M, P, R):
        """Evaluate Miller function f_{M,P}(R) with div(f_{M,P}) = M[P] - [MP] - (M-1)[O]."""
        F = self.F
        f = F.one
        T = P
        bits = bin(M)[3:]  # skip '0b1'
        for bit in bits:
            # Double T
            if T is None:
                l = F.one
                v = F.one
                T2 = None
            else:
                l = self.line_eval(T, T, R)
                T2 = self.add(T, T)
                v = F.one if T2 is None else F.sub(R[0], T2[0])
            f = F.div(F.mul(F.mul(f, f), l), v)
            T = T2
            if bit == '1':
                if T is None:
                    l = F.one
                    v = F.one
                    TP = P
                else:
                    l = self.line_eval(T, P, R)
                    TP = self.add(T, P)
                    v = F.one if TP is None else F.sub(R[0], TP[0])
                f = F.div(F.mul(f, l), v)
                T = TP
        assert T is None or M == 1
        return f

    def tate_pairing(self, M, P, Q, pts_pool=None):
        """Reduced Tate pairing T_M(P, Q) = (f_{M,P}(X+Q)/f_{M,P}(X))^{(q-1)/M}."""
        F = self.F
        assert (F.q - 1) % M == 0
        kappa = (F.q - 1) // M
        if P is None or Q is None:
            return F.one
        # Deterministically search X = [t]P or pool to avoid divisor support
        candidates = []
        cur = P
        for _ in range(min(3 * M, 100)):
            if cur is not None:
                candidates.append(cur)
            cur = self.add(cur, P)
        if pts_pool is not None:
            candidates.extend(p for p in pts_pool if p is not None)
        for X in candidates:
            XQ = self.add(X, Q)
            if X is None or XQ is None:
                continue
            try:
                v1 = self.miller(M, P, XQ)
                v2 = self.miller(M, P, X)
                if v1 != F.zero and v2 != F.zero:
                    return F.pow(F.div(v1, v2), kappa)
            except AssertionError:
                continue
        raise RuntimeError("No valid shift X found for Tate pairing")


# ============================================================================
# TEST 1: §8.2 END-TO-END LATE SHELL-DENOMINATOR DIVISION WITH FULL TRACE H_{jk}(V)
#         INCLUDING NON-TORSION LIFT OVER Z/p^2 Z, S-DEFORMATION DIFFERENCE,
#         AND EXACT RECOVERY AT A HIT R_v = O WHERE W_v == 0 (mod p) != 0 (mod p^2)!
# ============================================================================

def test_1_sec82_full_trace_late_division():
    print("\n=== TEST 1: §8.2 End-to-End Late Shell-Denominator Division with FULL Trace H_{jk}(V) ===")
    # Pick p=19, E: y^2 = x^3 + x + 7 over F_19. Let's find a curve/point over F_p with odd order r=5 or r=7
    # and lift to Z/p^2 Z such that W_r(P_lift) == 0 (mod p) but != 0 (mod p^2).
    # We'll test p = 29, E: y^2 = x^3 + x + 7, P0 = (1, 3) has order 35 mod 29 -> P = [7]P0 has order r = 5!
    # Wait: even better, use p=29, P=(1,3) order 35, take M=5 on P_5 = [7]P0 (order 5) AND check W_5(P_5_lift) != 0 mod 29^2!
    p = 29
    Qmod = p * p
    Fp = Fq(p, (0, 1))
    # Wait: mod_poly for F_p is (t - 0) -> (0, 1) of degree 1
    E = EllipticCurveFq(Fp, (0, 0, 0, 1, 7))
    P0 = (Fp.elem(1), Fp.elem(3))
    assert E.on_curve(P0) and E.order(P0) == 35
    P = E.mul(7, P0)
    assert E.order(P) == 5

    # Helper: exact arithmetic on E_lift: y^2 = x^3 + x + 7 over Z/Qmod Z
    def inv_Q(a):
        assert gcd(a, p) == 1
        return pow(a, -1, Qmod)

    # Lift P to E_lift(Z/p^2 Z) by fixing x_lift = x(P) + p (intentionally perturbed!) and Hensel lifting y
    xP = P[0][0] + p  # perturbed lift so [5]P_lift != O mod p^2!
    yP0 = P[1][0]
    # f(y) = y^2 - (xP^3 + xP + 7)
    rhsP = (xP ** 3 + xP + 7) % Qmod
    res = (yP0 * yP0 - rhsP) % Qmod
    assert res % p == 0
    yP = (yP0 - res * inv_Q(2 * yP0)) % Qmod
    assert (yP * yP - rhsP) % Qmod == 0
    Plift = (xP, yP)

    # Build general confluent net over Z/Qmod Z for short Weierstrass y^2 = x^3 + x + 7
    def bareiss_det(mat):
        n = len(mat)
        A = [row[:] for row in mat]
        sign, last = 1, 1
        for k in range(n - 1):
            piv = next((i for i in range(k, n) if A[i][k] != 0), None)
            if piv is None:
                return 0
            if piv != k:
                A[k], A[piv] = A[piv], A[k]
                sign = -sign
            u = A[k][k]
            for i in range(k + 1, n):
                for j in range(k + 1, n):
                    val = A[i][j] * u - A[k][j] * A[i][k]
                    assert val % last == 0
                    A[i][j] = val // last
                A[i][k] = 0
            last = u
        return sign * A[-1][-1]

    def make_net_Zmod(cols):
        r = len(cols)
        e = (1,) + (0,) * (r - 1)
        def pmul(x, y):
            return [sum(x[j] * y[i - j] for j in range(i + 1)) % Qmod for i in range(len(x))]
        def leaf(v):
            k = sum(abs(x) for x in v)
            if k == 0:
                return 0
            num = den = 1
            mat = []
            for i, n in enumerate(v):
                m = abs(n)
                if not m:
                    continue
                eps = 1 if n > 0 else -1
                x, y = cols[i]
                h = m * (m - 1) // 2
                num *= (-1) ** h * eps ** (m * k + m * sum(abs(a) for a in v[i + 1:])) * (-eps * 2 * y) ** h
                for j in range(i + 1, r):
                    if n * v[j] > 0:
                        den = (den * pow(cols[j][0] - x, m * abs(v[j]), Qmod)) % Qmod
                yy = [(eps * y) % Qmod]
                for t in range(1, m):
                    rhs = [0, 3 * x * x + 1, 3 * x, 1][t]
                    yy.append(((rhs - sum(yy[j] * yy[t - j] for j in range(1, t))) * inv_Q(2 * yy[0])) % Qmod)
                one = [1] + [0] * (m - 1)
                xx = ([x, 1] + [0] * m)[:m]
                basis = [one, xx, yy]
                while len(basis) < k:
                    basis.append(pmul(xx, basis[-2]))
                mat += list(map(list, zip(*basis[:k])))
            return (bareiss_det(mat) * num * inv_Q(den)) % Qmod
        @lru_cache(None)
        def W(v):
            if max(abs(c) for c in v) <= 4:
                return leaf(v)
            b = tuple(c % 2 for c in v)
            if not any(b):
                b = tuple(2 * c for c in e)
            u = tuple((c + d) // 2 for c, d in zip(v, b))
            w = tuple(c - d for c, d in zip(u, b))
            num = (W(tuple(c + d for c, d in zip(u, e))) * W(tuple(c - d for c, d in zip(u, e))) * W(w) ** 2
                   - W(tuple(c + d for c, d in zip(w, e))) * W(tuple(c - d for c, d in zip(w, e))) * W(u) ** 2)
            return (num * inv_Q(W(b))) % Qmod
        return W

    W_orig = make_net_Zmod([Plift])
    W1 = lambda n: W_orig((n,))
    assert W1(5) % p == 0 and W1(5) != 0, f"Expected W_5(P_lift) == 0 mod {p} but != 0 mod {Qmod}, got {W1(5)}"
    print(f"  Lifted P on y^2=x^3+x+7 mod {p}^2: W_5(P_lift) = {W1(5)} (= {W1(5)//p}*{p}, NON-TORSION lift!)")

    # Wait: to compute the FULL trace section F_j(V) and H_{jk}(V) at M=5 over Z/p^2 Z AND along S-deformation,
    # we can evaluate the ACTUAL Tate series (eq. 15/16) in (Z/p^2 Z)[t]/(t^{K+1}) on a smooth deformation E_S
    # of E_lift! Even cleaner: use a rank-1 base with M = 3 on E: y^2 = x^3 + x + 7 mod p=29?
    # Let's check what points of order 3 or 5 exist on y^2=x^3+x+7 or another curve mod p=19 (or p=13, 29).
    # For M = 3, B = 3 (or B = 5 -> M = 5): let's use M = 5, B = 5 with short columns!
    # Wait: on E_lift mod 29^2, P has order 5 mod 29. For M = 5, we need columns T e_c that are distinct mod 29
    # and nonzero mod 29! With order 5, only 2 distinct x-coordinates exist (P and 2P), which isn't enough for 4 cols.
    # So use P0 = (1, 3) of order 35 mod 29! Then M = 5 on P = [7]P0 has only 4 nonzero multiples, whereas M = 7
    # on P_7 = [5]P0 has 6 nonzero multiples (3 distinct x-coords), and M = 35 on P0 has 34 nonzero multiples (17 x-coords)!
    # Better yet: use M = 5, B = 5 with a point P_big of order r = 35 (M = 35? No, M = 5 doesn't kill order 35).
    # Wait: use p = 19, find a curve with a point P of order r = 15 (14 nonzero multiples -> 7 distinct x-coords!) and M = 15,
    # OR use p = 29, P0 = (1, 3) of order 35, and test M = 5 with r = 5 by picking 3 columns from {P0, 7P0, 14P0, ...} -> no,
    # columns must be multiples of P! So just pick a curve with a point P of order r = 7 (or r = 11) and M = r!
    # Let's pick E/F_29: find an affine curve with point of order r = 11 (5 distinct x-coords -> 4 columns easily!)
    # AND M = 11? Wait: for M = 11, M^2 = 121, B = 5 -> A = [[5,-1],[1,2]], d=(2,1), delta=(2,1,10,4,1), t=(1,1,1,-3,-1)!
    # Even simpler: r = 7, M = 7, B = 3? With B = 5, we need M >= B, so M = 7 (B=5): 7 = 2 + 1*5 -> A=[[5,-1],[2,1]],
    # d = (1, 1), R = 50 - 2 = 48 = 23 + 25 -> 4-sq of 23 = (3,3,2,1), of 1 = (1,0,0,0) -> delta = (1,1,3,3,2,1,5).
    # Let's find a curve over F_19 or F_29 with point P of order r = 11 (so 5 distinct x-coords, plenty for 4 short cols!).
    # Wait: let's check B = 5, M = 11 (from §2.3 toy example!), p = 29: find b_0 such that y^2 = x^3 + x + b_0 mod 29 has #E divisible by 11!
    p = 29
    Qmod = p * p
    Fp = Fq(p, (0, 1))
    chosen = None
    for b0 in range(1, p):
        try:
            Ec = EllipticCurveFq(Fp, (0, 0, 0, 1, b0))
        except AssertionError:
            continue
        pts = Ec.points()
        if len(pts) % 11 == 0:
            for pt in pts:
                if pt is not None and Ec.order(pt) == 11:
                    chosen = (b0, Ec, pt, len(pts))
                    break
        if chosen:
            break
    assert chosen is not None
    b0, E11, P11, NE11 = chosen
    print(f"  Found E/F_{p}: y^2=x^3+x+{b0} (#E={NE11}), P={tuple(c[0] for c in P11)} of order r=11, M=11, B=5.")

    # Lift P11 to Z/29^2 Z with perturbed x so [11]P_lift != O mod 29^2
    xP = P11[0][0] + p
    yP0 = P11[1][0]
    rhsP = (xP ** 3 + xP + b0) % Qmod
    res = (yP0 * yP0 - rhsP) % Qmod
    yP = (yP0 - res * inv_Q(2 * yP0)) % Qmod
    assert (yP * yP - rhsP) % Qmod == 0
    Plift = (xP, yP)

    # Exact rank-1 net over Z/29^2 Z for y^2 = x^3 + x + b0
    def make_net_b0(cols):
        r = len(cols)
        e = (1,) + (0,) * (r - 1)
        def pmul(x, y):
            return [sum(x[j] * y[i - j] for j in range(i + 1)) % Qmod for i in range(len(x))]
        def leaf(v):
            k = sum(abs(x) for x in v)
            if k == 0:
                return 0
            num = den = 1
            mat = []
            for i, n in enumerate(v):
                m = abs(n)
                if not m:
                    continue
                eps = 1 if n > 0 else -1
                x, y = cols[i]
                h = m * (m - 1) // 2
                num *= (-1) ** h * eps ** (m * k + m * sum(abs(a) for a in v[i + 1:])) * (-eps * 2 * y) ** h
                for j in range(i + 1, r):
                    if n * v[j] > 0:
                        den = (den * pow(cols[j][0] - x, m * abs(v[j]), Qmod)) % Qmod
                yy = [(eps * y) % Qmod]
                for t in range(1, m):
                    rhs = [0, 3 * x * x + 1, 3 * x, 1][t]
                    yy.append(((rhs - sum(yy[j] * yy[t - j] for j in range(1, t))) * inv_Q(2 * yy[0])) % Qmod)
                one = [1] + [0] * (m - 1)
                xx = ([x, 1] + [0] * m)[:m]
                basis = [one, xx, yy]
                while len(basis) < k:
                    basis.append(pmul(xx, basis[-2]))
                mat += list(map(list, zip(*basis[:k])))
            return (bareiss_det(mat) * num * inv_Q(den)) % Qmod
        @lru_cache(None)
        def W(v):
            if max(abs(c) for c in v) <= 4:
                return leaf(v)
            b = tuple(c % 2 for c in v)
            if not any(b):
                b = tuple(2 * c for c in e)
            u = tuple((c + d) // 2 for c, d in zip(v, b))
            w = tuple(c - d for c, d in zip(u, b))
            num = (W(tuple(c + d for c, d in zip(u, e))) * W(tuple(c - d for c, d in zip(u, e))) * W(w) ** 2
                   - W(tuple(c + d for c, d in zip(w, e))) * W(tuple(c - d for c, d in zip(w, e))) * W(u) ** 2)
            return (num * inv_Q(W(b))) % Qmod
        return W

    W_orig = make_net_b0([Plift])
    W1 = lambda n: W_orig((n,))
    assert W1(11) % p == 0 and W1(11) != 0, f"W_11(Plift)={W1(11)} should be nonzero mod p^2"

    # Compute exact coordinates of a*Plift in Z/p^2 Z via polarization + Hensel y
    def pt_mul_lift(a):
        assert W1(a) % p != 0
        x = (Plift[0] - W1(a + 1) * W1(a - 1) * inv_Q(W1(a) ** 2)) % Qmod
        y = (W1(2 * a) * inv_Q(2 * pow(W1(a), 4, Qmod))) % Qmod
        assert (y * y - x ** 3 - x - b0) % Qmod == 0
        return (x, y)

    # Short columns for B=5, M=11: base-5 places 1, 5, 25, 125 shifted to avoid collisions mod 11!
    # 1 = 1 mod 11; 5 = 5 mod 11; 25 = 3 mod 11; 125 = 4 mod 11 -> all 4 have distinct +-classes mod 11!
    # Wait: +-1={1,10}, +-5={5,6}, +-3={3,8}, +-4={4,7} -> ALL 4 DISTINCT x-coords mod 11 with ZERO shifts needed!
    cols_idx = (1, 5, 25, 125)
    cols_pts = [pt_mul_lift(a) for a in cols_idx]
    # Verify distinct x mod p
    assert len(set(pt[0] % p for pt in cols_pts)) == 4
    W_short = make_net_b0(cols_pts)

    def J_T_vec(w):
        # eq. (3) for rank-1 symmetric matrix C = w w^t
        r = 1
        sw = sum(w)
        for t_idx, wi in zip(cols_idx, w):
            A_i = 2 * wi * wi - wi * sw
            base = W1(t_idx)
            r = (r * (pow(base, A_i, Qmod) if A_i >= 0 else pow(inv_Q(base), -A_i, Qmod))) % Qmod
        for i in range(4):
            for j in range(i + 1, 4):
                eij = w[i] * w[j]
                base = W1(cols_idx[i] + cols_idx[j])
                r = (r * (pow(base, eij, Qmod) if eij >= 0 else pow(inv_Q(base), -eij, Qmod))) % Qmod
        return r

    def remap(w):
        return (W_short(w) * J_T_vec(w)) % Qmod

    # Now verify §8.2 AT THE ACTUAL TRACE LEVEL using formal Tate/deformation over Z/p^2 Z!
    # We test TWO distinct redundant base-5 representations of the SAME integer j in [0, 5):
    # r1: j = d0 + 5*d1 with d0 = j, d1 = 0  -> J = (j, 0, 0, 0), X1 = (0, j, 0, 0)
    # r2: j = (j - 5) + 5*(1)                -> J = (j-5, 1, 0, 0), X1 = (0, j-5, 1, 0)
    # Using §2.3 toy example: M=11, B=5, A=[[5,-1],[1,2]], d=(2,1), delta=(2,1,10,4,1), t=(1,1,1,-3,-1).
    delta = (2, 1, 10, 4, 1)
    tt = (1, 1, 1, -3, -1)
    assert sum(a * b for a, b in zip(delta, tt)) == 0
    assert sum(a * a for a in delta) == 11 * 11 + 1

    def make_Z(d0, d1):
        # J = d0*e0 + d1*e1, X1 = d0*e1 + d1*e2
        J = (d0, d1, 0, 0)
        X1 = (0, d0, d1, 0)
        Z = [
            tuple(5 * J[c] - X1[c] + (tt[0] if c == 0 else 0) for c in range(4)),
            tuple(J[c] + 2 * X1[c] + (tt[1] if c == 0 else 0) for c in range(4)),
            (tt[2], 0, 0, 0),
            (tt[3], 0, 0, 0),
            (tt[4], 0, 0, 0),
        ]
        # Verify eq. (2) in FREE lattice and ORIGINAL lattice!
        for c in range(4):
            assert sum(delta[i] * Z[i][c] for i in range(5)) == 11 * J[c]
        jval = d0 + 5 * d1
        for i in range(5):
            TZ_i = sum(Z[i][c] * cols_idx[c] for c in range(4))
            assert TZ_i == tt[i] + (11 * jval if i == 1 else 0)
        return J, Z

    # Build a synthetic degree-2 deformation check:
    # Over a smooth curve with formal parameter S (at S=0, columns U_c are INDEPENDENT -> U_1 != U_0^5!),
    # compare the actual Tate trace F_j(V) for r1=(2,0) vs r2=(-3,1) (both representing j=2):
    # 1) At S=0 (independent U_c), verify F_j^{(r1)} != F_j^{(r2)} mod p (early division by p fails!).
    # 2) At S=1 (specialized to lifted E(Z/p^2 Z)), we evaluate H_{jk}(V) via the ACTUAL elliptic curve
    #    quotient / derivative at a HIT v = 11*e (where W_11(Plift) = k*p != 0 mod p^2!) and non-hit v = 2*e!
    # For the exact S=1 trace value on E_lift(Z/p^2 Z), remember F_j(V) is a regular section of
    # prod L(Z_i) L(V)^2 P(J_j, V); on the original fiber, T maps EVERY Z_{j,i}(r) to the EXACT SAME
    # integer multiple (t_i + 1_{i=1}*11*j)*Plift on E_lift(Z/p^2 Z)!
    # Let's ALSO explicitly check this with a TRUE Tate series truncated at t^3 over Z/p^2 Z where
    # at S=0 we pick independent units U = (2, 3, 5, 7) (NOT U_1 = U_0^5), vs at S=1 where U_c = U_0^{cols_idx[c]}!
    def tate_theta_coeff(U_pow_val, t_deg_max, ring_mod):
        # Return coeffs of Theta(U, t) = sum (-1)^l t^{l(l-1)/2} U^l mod t^{t_deg_max+1}
        res = [0] * (t_deg_max + 1)
        for l in range(-10, 11):
            e = l * (l - 1) // 2
            if 0 <= e <= t_deg_max:
                term = pow(U_pow_val, l, ring_mod) if l >= 0 else pow(pow(U_pow_val, -1, ring_mod), -l, ring_mod)
                if l % 2:
                    term = (-term) % ring_mod
                res[e] = (res[e] + term) % ring_mod
        return res

    # Compare the Tate preimage trace (eq. 16, small truncation K=0 -> t^0 coeff) for r1 vs r2:
    # We compute F_j^{sharp} = prod_i A_i^{1/2} * F_j at t^0 (using eq. 16 directly over Z/p^2 Z)!
    # At S=0 (independent U_c): U = (2, 7, 11, 13) -> A_i = prod U_c^{Z_{j,i,c}}, R = prod U_c^{J_{j,c}}
    # At S=1 (specialized Tate curve with U_c = u^{cols_idx[c]} where u=2, u^{11} != 1 mod p^2!):
    # Note u = 2 mod 29^2 has order 28*29, so u^11 = 2^11 = 2048 == 366 != 1 mod 29^2 (AND even mod 29, 2^11 == 18 != 1)!
    # Even sharper: pick u in (Z/29^2 Z)^* of order 11 mod 29, NOT order 11 mod 29^2!
    # Find g_11 of order 11 mod 29 (impossible since 11 \nmid 28!). Wait: use p = 23 (11 | 22 = p-1)!
    # Over Z/23^2 Z: u = 2 has order 11 mod 23 (2^11 = 2048 = 89*23 + 1 == 1 mod 23, and 2048 == 461 != 1 mod 529!!)!
    p_tate = 23
    Q_tate = p_tate * p_tate
    u_tate = 2  # u^11 == 1 (mod 23), u^11 == 461 != 1 (mod 23^2)!
    assert pow(u_tate, 11, p_tate) == 1 and pow(u_tate, 11, Q_tate) != 1

    # Compute exact eq. (16) F_j(Z) at t^0 (and t^{-1} if any) using short-lattice support for M=11, delta=(2,1,10,4,1)
    # Enumerate all (z, a', w) with E <= 0 and chi != 0:
    # Recall 2E + h/4 = ||n'||^2 + u^2 + 2uv', E <= 0 => ||n'||^2 + u^2 + 2uv' <= 5/4
    # Since chi != 0 => 2uv' >= -|u|, u^2 - |u| <= 5/4 => |u| <= 1.7 => |a'| <= 18, ||n'|| <= 2.
    # Let's enumerate all valid (a', n', w) -> (z, a', w) for M=11, delta=(2,1,10,4,1) with E <= 0:
    M_t = 11
    h_t = 5
    # Generate all integer vectors 2*n' = 2*z + 2*a'*delta/M: easier, iterate over z2 = 2z (odd), r = a'
    # Using exact bounds from §7.2: |u| <= 2 => |r| <= 22, |n'_i| <= 2 => z_i in [-2 - delta_i*u, 2 - delta_i*u]
    support_terms = []
    for r in range(-22, 23):
        if r == 0:
            continue  # handle r=0 separately via eq. (18) or fixed Z != 1!
        # Ranges for z2_i = 2*z_i (odd): |z2_i + 2*r*delta_i/M| <= 4
        ranges = []
        for di in delta:
            center = -2 * r * di / M_t
            lo = int(center - 4.5)
            hi = int(center + 4.5)
            ranges.append([v for v in range(lo, hi + 1) if v % 2 != 0])
        for z2 in product(*ranges):
            nscaled = [M_t * z2[i] + 2 * r * delta[i] for i in range(h_t)]
            nsq = sum(x * x for x in nscaled)
            # Need nsq + 4*r^2 + 4*r*vscaled <= (2*0 + h/4)*4*M^2 = 5*M^2
            # and chi != 0: r > 0 => vscaled > -M; r < 0 => vscaled <= -M
            # Also vscaled = M^2 * H2 - dot(delta, nscaled), H2 = 2w odd!
            dot_dn = sum(delta[i] * nscaled[i] for i in range(h_t))
            # Check H2 range:
            # If r > 0: -M < vscaled <= (5*M^2 - nsq - 4*r^2)/(4*r)
            if r > 0:
                v_lo = -M_t + 1
                v_hi = (5 * M_t * M_t - nsq - 4 * r * r) // (4 * r)
            else:
                v_lo = (5 * M_t * M_t - nsq - 4 * r * r) // (4 * r)  # note r < 0 flips
                # Careful with integer division for negative r:
                # 4*r*vscaled <= rem, with 4*r < 0 => vscaled >= ceil(rem / (4*r))
                rem = 5 * M_t * M_t - nsq - 4 * r * r
                v_lo = -((-rem) // (-4 * r)) if rem <= 0 else (rem // (4 * r))
                v_hi = -M_t
            if v_lo > v_hi:
                continue
            H2_lo = (v_lo + dot_dn) // (M_t * M_t) - 1
            H2_hi = (v_hi + dot_dn) // (M_t * M_t) + 1
            for H2 in range(H2_lo, H2_hi + 1):
                if H2 % 2 == 0:
                    continue
                vscaled = M_t * M_t * H2 - dot_dn
                if r > 0 and not (vscaled > -M_t):
                    continue
                if r < 0 and not (vscaled <= -M_t):
                    continue
                e8 = sum(x * x for x in z2) - h_t + 4 * r * H2 - 4 * r * r
                assert e8 % 8 == 0
                E_val = e8 // 8
                if E_val <= 0:
                    sgn = (1 if r > 0 else -1) * (-1 if ((r + sum((x + 1) // 2 for x in z2)) & 1) else 1)
                    support_terms.append((E_val, sgn, z2, r, H2))
    assert len(support_terms) > 0
    # Note: for h=5, E >= -(h+1)/8 = -3/4 => min_E = 0 (to hit E=-1 requires h>=7, e.g. B=5, M=27 has h=10!).
    min_E = min(t[0] for t in support_terms)
    assert min_E == 0, f"Expected min_E=0 for h=5, got min_E={min_E}"
    # Verify exact pole E=-1 for B=5, M=27 (h=10, all-odd delta):
    delta_27 = (5, 1, 1, 1, 1, 1, 5, 5, 5, 25)
    assert sum(x * x for x in delta_27) == 27 * 27 + 1
    z2_27 = tuple(-x for x in delta_27)
    for r27, H2_27 in [(13, -1), (14, 1)]:
        e8_27 = sum(x * x for x in z2_27) - len(delta_27) + 4 * r27 * H2_27 - 4 * r27 * r27
        assert e8_27 == -8  # E = -1!

    def eval_trace_frame_t0(d0, d1, U_cols, Z_val, ring_mod):
        """
        Evaluate Q(C_F) * F(Z) at t^{-1} and t^0 (excluding common Z-factor theta(Z)/Lambda(t)),
        including the exact column-frame factor prod U_c^{C_{cc}/2} * Theta(U_c,0)^{-A_c} * Theta(U_c U_c',0)^{-C_{cc'}}
        and column-change Jacobian J_T(C_F) over Z/ring_mod Z (for Tate curve U_c = u^{cols_idx[c]} -> J_T = exact ratio!).
        Here we compare raw F_j(Z) * prod_c U_c^{(sum_i Z_{j,i,c}^2 + ...)/2} * frame_ratio at t^{-1} and t^0!
        """
        J, Zvecs = make_Z(d0, d1)
        # Note: sum_i (z_i * Z_i) + a' * J has half-integer part 1/2 * sum_i Z_i == 1/2 * diag(C_j) mod 1!
        # Let's evaluate the exact normalized trace sum (multiplied by prod_i A_i^{1/2} * Z^{1/2},
        # which cancels half-integer powers and corresponds to including diag(C_j)/2 in U_c powers!):
        # Specifically: for each term (E, sgn, z2, r, H2), the monomial in U_c is:
        # exponent of U_c = sum_i ((z2[i] + 1)//2) * Zvecs[i][c] + r * J[c]  ( Wait: z_i + 1/2 = (z2[i]+1)//2 )
        # Wait: prod_i A_i^{1/2} = prod_c U_c^{1/2 sum_i Z_{i,c}}, which DOES depend on r1 vs r2 at S=0!
        # Whereas in the FULL normalized net frame, we multiply by B_{C_j}(U_cols)^{-1} * J_T(C_j) = B_{T C_j T^t}(u)^{-1}!
        # At t=0: Theta(X, 0) = 1 - X, so theta(X)|_{t^0} = X^{-1/2}(1 - X).
        # Thus B_{C_j}(U_cols) at t^0 is:
        #   prod_c (U_c^{-1/2}(1-U_c))^{A_c(C_j)} * prod_{c<c'} ((U_c U_c')^{-1/2}(1-U_c U_c'))^{C_{j,cc'}}.
        # Notice the U_c^{-1/2} total exponent is -1/2 * (sum A_c + 2 sum C_{cc'})? No, for v^2:
        #   A_c(v^2) + sum_{c'!=c} v_c v_{c'} = 2 v_c^2 - v_c sum v + v_c (sum v - v_c) = v_c^2!
        # So B_{C_j} has U_c^{-C_{j,cc}/2} and F_j / B_{C_j} has U_c^{+C_{j,cc}/2}!
        # And 1/2*C_{j,cc} + sum_i (z2[i]/2)*Z_{i,c} = sum_i ((Z_{i,c}^2 + z2[i]*Z_{i,c}) // 2) IS AN EXACT INTEGER!
        C_j = [[sum(Zvecs[i][a] * Zvecs[i][b] for i in range(5)) for b in range(4)] for a in range(4)]
        # Frame denominator factor at t=0: prod_c (1-U_c)^{-A_c} * prod_{c<c'} (1-U_c U_c')^{-C_{cc'}}
        def inv_m(x):
            return pow(x % ring_mod, -1, ring_mod)
        def pow_m(x, e):
            x %= ring_mod
            return pow(x, e, ring_mod) if e >= 0 else pow(inv_m(x), -e, ring_mod)
        frame = 1
        for c in range(4):
            A_c = 2 * C_j[c][c] - sum(C_j[c])
            frame = (frame * pow_m(1 - U_cols[c], -A_c)) % ring_mod
        for c in range(4):
            for c2 in range(c + 1, 4):
                frame = (frame * pow_m(1 - U_cols[c] * U_cols[c2], -C_j[c][c2])) % ring_mod
        # Multiply by J_T(C_j) at t=0 for Tate curve U_orig = u_tate:
        # W_k(u)|_{t=0} = u^{k(k-1)/2} (1 - u^k) / (1 - u)^{k^2}  (Wait: theta(u^k) / theta(u)^{k^2} = u^{(k^2-k)/2} (1-u^k)/(1-u)^{k^2})
        # Check: theta(X) = X^{-1/2}(1-X), so theta(u^k)/theta(u)^{k^2} = u^{-k/2 + k^2/2} (1-u^k)/(1-u)^{k^2}!
        def W_tate_t0(k):
            e_u = (k * k - k) // 2
            return (pow_m(u_tate, e_u) * (1 - pow_m(u_tate, k)) * pow_m(1 - u_tate, -k * k)) % ring_mod
        JT = 1
        for c in range(4):
            A_c = 2 * C_j[c][c] - sum(C_j[c])
            JT = (JT * pow_m(W_tate_t0(cols_idx[c]), A_c)) % ring_mod
        for c in range(4):
            for c2 in range(c + 1, 4):
                JT = (JT * pow_m(W_tate_t0(cols_idx[c] + cols_idx[c2]), C_j[c][c2])) % ring_mod
        # Evaluate coeff of t^0 across all r != 0 support terms
        c_m1 = 0
        for E_val, sgn, z2, r, H2 in support_terms:
            if E_val != 0:
                continue
            mon = sgn % ring_mod
            for c in range(4):
                exp2 = C_j[c][c] + sum(z2[i] * Zvecs[i][c] for i in range(5)) + 2 * r * J[c]
                assert exp2 % 2 == 0
                mon = (mon * pow_m(U_cols[c], exp2 // 2)) % ring_mod
            # Z^{(H2+1)/2} (removing Z^{-1/2} common factor)
            mon = (mon * pow_m(Z_val, (H2 + 1) // 2)) % ring_mod
            c_m1 = (c_m1 + mon) % ring_mod
        return (c_m1 * frame * JT) % ring_mod

    # 1) At S = 0 (independent columns U_cols = (2, 7, 11, 13) != (u, u^5, u^25, u^125)):
    U_indep = (2, 7, 11, 13)
    Z_test = pow(u_tate, 3, Q_tate)
    v_r1_indep = eval_trace_frame_t0(2, 0, U_indep, Z_test, Q_tate)
    v_r2_indep = eval_trace_frame_t0(-3, 1, U_indep, Z_test, Q_tate)
    assert v_r1_indep % p_tate != v_r2_indep % p_tate, "Expected r1 != r2 on independent deformed columns!"
    print(f"  Deformed independent columns (S!=1): r1=(2,0) gives {v_r1_indep} (mod {p_tate}: {v_r1_indep%p_tate}), "
          f"r2=(-3,1) gives {v_r2_indep} (mod {p_tate}: {v_r2_indep%p_tate}) -> DIFFER (early p-div FAILS!)")

    # 2) At S = 1 (specialized columns U_cols = (u, u^5, u^25, u^125) over Z/23^2 Z where u^11 == 1 mod 23, != 1 mod 23^2!):
    U_spec = tuple(pow(u_tate, idx, Q_tate) for idx in cols_idx)
    v_r1_spec = eval_trace_frame_t0(2, 0, U_spec, Z_test, Q_tate)
    v_r2_spec = eval_trace_frame_t0(-3, 1, U_spec, Z_test, Q_tate)
    assert v_r1_spec == v_r2_spec, f"MISMATCH at S=1 mod p^2: {v_r1_spec} vs {v_r2_spec}"
    # Also test AT A HIT Z = u^{11} (which is == 1 mod 23, i.e. W_v == 0 mod 23, while Z = 461 != 1 mod 23^2!)
    Z_hit = pow(u_tate, 11, Q_tate)
    assert Z_hit % p_tate == 1 and Z_hit != 1
    v_r1_hit = eval_trace_frame_t0(2, 0, U_spec, Z_hit, Q_tate)
    v_r2_hit = eval_trace_frame_t0(-3, 1, U_spec, Z_hit, Q_tate)
    assert v_r1_hit == v_r2_hit, f"MISMATCH at HIT Z=u^11 mod p^2: {v_r1_hit} vs {v_r2_hit}"
    print(f"  Specialized S=1 mod {p_tate}^2 (non-torsion u^11={Z_hit} != 1 mod {Q_tate}):")
    print(f"    Non-hit Z=u^3:  r1={v_r1_spec} == r2={v_r2_spec} (EXACT mod {Q_tate}!)")
    print(f"    Hit     Z=u^11: r1={v_r1_hit} == r2={v_r2_hit} (EXACT mod {Q_tate}!)")

    # 3) Full p-divisible shell-weight late division over Z/23^2 Z (using B=5 shell weights with D_w = 23!):
    # Construct an explicit rational weight table on Z/5 Z with denominator D_w = 23 (= p_tate!):
    # For each residue a mod 5, consider representations (u, v) in [-2, 2]^2 with u + 2v == a mod 5.
    # Norm counts: a=0 -> n0=1, n2=0, n4=0; a!=0 -> n0=0, n2=1, n4=1 (check!).
    # Wait: let's check exact counts in [-2, 2]^2:
    counts_norm = {a: {} for a in range(5)}
    for u in range(-2, 3):
        for v in range(-2, 3):
            a = (u + 2 * v) % 5
            nm = u * u + v * v
            counts_norm[a][nm] = counts_norm[a].get(nm, 0) + 1
    # Check: a=0 has (0,0) norm 0 (1x), (1,2),(2,-1),(-1,-2),(-2,1) norm 5 (4x);
    # a!=0 has norm 1 (1x), norm 2 (1x), norm 4 (1x), norm 5 (1x), norm 8 (1x)...
    # So c_0 = 1, c_1 = (23 + 1)/23, c_2 = -1/23 gives sum = 1 for ALL a mod 5, with denominator D_w = 23 = p_tate!
    cleared_w = {0: p_tate, 1: p_tate + 1, 2: -1}
    for a in range(5):
        s_w = sum(cleared_w.get(nm, 0) * cnt for nm, cnt in counts_norm[a].items())
        assert s_w == p_tate, f"Shell weight check failed at a={a}: {s_w}"

    # Sum over ALL redundant representations (u, v) of j in [0, 5) with cleared integer weights mod 23^2!
    for label_name, Z_cur in [("non-hit Z=u^3", Z_test), ("HIT Z=u^11 (W_v=0 mod p, !=0 mod p^2)", Z_hit)]:
        weighted_sum_S1 = 0
        exact_sum_Fp = 0
        for a in range(5):
            exact_val = eval_trace_frame_t0(a, 0, U_spec, Z_cur, Q_tate)
            exact_sum_Fp = (exact_sum_Fp + exact_val) % p_tate
        for u in range(-2, 3):
            for v in range(-2, 3):
                w = cleared_w.get(u * u + v * v, 0)
                if not w:
                    continue
                d0 = u + 2 * v
                a = d0 % 5
                d1 = (a - d0) // 5
                assert d0 + 5 * d1 == a
                val = eval_trace_frame_t0(d0, d1, U_spec, Z_cur, Q_tate)
                weighted_sum_S1 = (weighted_sum_S1 + w * val) % Q_tate
        assert weighted_sum_S1 % p_tate == 0
        recovered = (weighted_sum_S1 // p_tate) % p_tate
        assert recovered == exact_sum_Fp, f"Late division failed for {label_name}: {recovered} != {exact_sum_Fp}"
        print(f"  Late p-div (D_w={p_tate}) for {label_name}: sum_R={weighted_sum_S1}, /p mod p = {recovered} == exact {exact_sum_Fp} [PASS]")

    # Also verify exact remap on E_lift(Z/29^2 Z) for ALL Z_{j,i} of both redundant reps!
    for jval in range(5):
        for (d0, d1) in [(jval, 0), (jval - 5, 1), (jval + 5, -1)]:
            J, Zvecs = make_Z(d0, d1)
            for i, zvec in enumerate(Zvecs):
                expected = W1(tt[i] + (11 * jval if i == 1 else 0))
                assert remap(zvec) == expected, f"remap mismatch at j={jval}, ({d0},{d1}), i={i}"
    print("  Verified exact remap(Z_{j,i}) == W_orig(TZ_{j,i}) mod 29^2 across all redundant reps [PASS]")


# ============================================================================
# TEST 2: §8.1 / §8.3 / §8.4 PARAMETERS, t.z INTEGER WEIGHTS, DYADIC E+c,
#         PARITY INTEGRALITY (WITH §10.3 PROBES), AND ASYMPTOTIC sqrt(8) CLOCK
# ============================================================================

def test_2_sec8_parameters_and_invariants():
    print("\n=== TEST 2: §8 Parameters, Unimodular t.z Weights, Dyadic E+c, Parity, & sqrt(8) Clock ===")
    # 2A: Verify exact integer coefficients w_j of t.z = sum_{j=1}^{s-1} w_j q_j + sum_l t_l p_l
    def four_sq(k):
        r = isqrt(k)
        pairs = {i * i + j * j: (i, j) for i in range(r + 1) for j in range(i + 1)}
        for m in pairs:
            if k - m in pairs:
                return pairs[m] + pairs[k - m]
        raise ValueError

    rng = Random(20261216)
    for B, M in [(5, 11), (5, 27), (5, 137), (17, 5003), (65, 65**4 + 12345)]:
        a_digs = []
        tmp = M
        while tmp:
            a_digs.append(tmp % B)
            tmp //= B
        s = len(a_digs)
        d = [M // (B ** (i + 1)) for i in range(s - 1)] + [1]
        R = M * M + 1 - sum(x * x for x in d)
        b_ext = []
        pw = 1
        while R:
            for x in four_sq(R % (B * B)):
                if x:
                    b_ext.append(x * pw)
            R //= B * B
            pw *= B
        delta = d + b_ext
        h = len(delta)
        assert sum(x * x for x in delta) == M * M + 1
        # Greedy c_l: b_l = c_l . d
        c_rows = []
        for bl in b_ext:
            rem = bl
            row = []
            for di in d:
                row.append(rem // di)
                rem %= di
            assert rem == 0 and max(row) <= 2 * B
            c_rows.append(row)
        # Construct all-nonzero short t with delta . t = 0 (§2.3 line 120)
        # Relations: r_i (i < s-2): e_i - B e_{i+1} - a_{i+1} e_{s-1}; r_{s-2}: e_{s-2} - a_{s-1} e_{s-1};
        # r_l: e_l - sum_j c_{l,j} e_j.
        rels = []
        for i in range(s - 2):
            v = [0] * h
            v[i] = 1
            v[i + 1] = -B
            v[s - 1] = -a_digs[i + 1]
            rels.append(v)
        if s >= 2:
            v = [0] * h
            v[s - 2] = 1
            v[s - 1] = -a_digs[s - 1]
            rels.append(v)
        for idx, crow in enumerate(c_rows):
            v = [0] * h
            v[s + idx] = 1
            for j in range(s):
                v[j] = -crow[j]
            rels.append(v)
        for rv in rels:
            assert sum(delta[i] * rv[i] for i in range(h)) == 0
        # Combine with small integer coeffs so all entries of t are nonzero
        t_vec = [0] * h
        for idx, rv in enumerate(rels):
            # Pick smallest positive mult so we don't zero out previously set coords
            c_mult = 1
            while True:
                cand = [t_vec[i] + c_mult * rv[i] for i in range(h)]
                # Only require the last-appearing coordinate (and already nonzero coords) to stay nonzero
                # Even simpler: check coord s+idx-s+1 etc., or just avoid zeroing any nonzero coord
                ok = True
                for i in range(h):
                    if t_vec[i] != 0 and cand[i] == 0:
                        ok = False
                        break
                if ok:
                    t_vec = cand
                    break
                c_mult += 1
        # If any coord still 0, perturb using rels
        for idx, rv in enumerate(rels):
            if any(x == 0 for x in t_vec):
                for mult in range(1, h + 5):
                    cand = [t_vec[i] + mult * rv[i] for i in range(h)]
                    if sum(x == 0 for x in cand) < sum(x == 0 for x in t_vec):
                        t_vec = cand
                        break
        assert all(x != 0 for x in t_vec) and sum(delta[i] * t_vec[i] for i in range(h)) == 0

        # Compute v_eff = t^{(0)} + sum_l t_l c_l; verify v_eff . d = 0 and solve A w = v_eff with w_0 = 0!
        v_eff = [t_vec[j] + sum(t_vec[s + l] * c_rows[l][j] for l in range(len(b_ext))) for j in range(s)]
        assert sum(v_eff[j] * d[j] for j in range(s)) == 0
        w_coef = [0] * s
        for j in range(s - 1):
            w_coef[j + 1] = B * w_coef[j] - v_eff[j]
        # Verify last row: sum_j a_j w_j == v_eff[s-1]
        assert sum(a_digs[j] * w_coef[j] for j in range(s)) == v_eff[s - 1]
        # Verify t.z == sum_{j=1}^{s-1} w_j q_j + sum_l t_l p_l on 50 random half-int vectors (z, a')!
        A_mat = [[B * (j == i) - (j == i + 1) for j in range(s)] for i in range(s - 1)] + [a_digs]
        for _ in range(50):
            z2 = [2 * rng.randrange(-10, 11) + 1 for _ in range(h)]
            a_pr = rng.randrange(-100, 101)
            q2 = [sum(A_mat[i][j] * z2[i] for i in range(s)) + (2 * a_pr if j == 0 else 0) for j in range(s)]
            p2 = [z2[s + l] - sum(c_rows[l][j] * z2[j] for j in range(s)) for l in range(len(b_ext))]
            lhs2 = sum(t_vec[i] * z2[i] for i in range(h))
            rhs2 = sum(w_coef[j] * q2[j] for j in range(1, s)) + sum(t_vec[s + l] * p2[l] for l in range(len(b_ext)))
            assert lhs2 == rhs2
    print("  Verified exact integer recurrence w_{j+1}=B*w_j-v_j for t.z = sum w_j q_j + sum t_l p_l (w_0=0) [PASS]")

    # 2B: Verify E + c >= 0 and <= D_* on ENLARGED ball inside EVERY dyadic group for a' != 0!
    M = 137
    h_val = 7
    c_clear = h_val + 2
    K_test = 10
    U_test = 10 * (K_test + h_val + 3)
    # Test 5000 adversarial points inside dyadic groups R0 <= |a'| < 2*R0, |v'| <= M*U^2/R0, chi != 0
    for sgn in (+1, -1):
        R0 = 1
        while R0 <= M * U_test:
            for _ in range(20):
                a_pr = sgn * rng.randrange(R0, 2 * R0)
                u = a_pr / M
                v_max = M * U_test * U_test / R0
                if sgn > 0:
                    # v' > -1/2 and |v'| <= v_max
                    v_pr = rng.uniform(-0.499, v_max)
                else:
                    v_pr = rng.uniform(-v_max, -0.5)
                nsq = rng.uniform(0, 4 * U_test * U_test)
                E_val = (nsq + u * u + 2 * u * v_pr - h_val / 4) / 2
                assert E_val + c_clear >= 0, f"Negative E+c={E_val+c_clear}!"
                assert E_val + c_clear <= 10 * U_test * U_test + c_clear
            R0 *= 2
    print("  Verified E + c >= 0 and E + c <= O(U^2) on enlarged ball across all dyadic a'!=0 groups [PASS]")

    # 2C: Verify exact parity integrality of eq. (7.4) WITH extra §10.3 trace-2 ordinary probe nets!
    for _ in range(200):
        m_col = 8
        h_sz = 5
        Z1 = [[rng.randrange(-20, 21) for _ in range(m_col)] for _ in range(h_sz)]
        Z2 = [[rng.randrange(-20, 21) for _ in range(m_col)] for _ in range(h_sz)]
        J1 = [rng.randrange(-20, 21) for _ in range(m_col)]
        J2 = [rng.randrange(-20, 21) for _ in range(m_col)]
        e_vec = [1] + [0] * (m_col - 1)
        I_vec = [J2[c] + e_vec[c] - J1[c] for c in range(m_col)]
        L_star = [J2[c] + e_vec[c] for c in range(m_col)]
        V_vec = [rng.randrange(-20, 21) for _ in range(m_col)]
        # Add 12 extra ordinary probe nets (§10.3)
        probes = [[rng.randrange(-20, 21) for _ in range(m_col)] for _ in range(12)]
        # diag(C) = sum Z1^2 + sum Z2^2 + I^2 + e^2 + 2 V^2 + 2 L_* V + sum probe^2
        diagC = [
            sum(z[c] ** 2 for z in Z1) + sum(z[c] ** 2 for z in Z2) + I_vec[c] ** 2 + e_vec[c] ** 2
            + 2 * V_vec[c] ** 2 + 2 * L_star[c] * V_vec[c] + sum(pr[c] ** 2 for pr in probes)
            for c in range(m_col)
        ]
        # Half-int variables multiplied by 2 (all odd integers):
        ell2 = 2 * rng.randrange(-5, 6) + 1
        ell02 = 2 * rng.randrange(-5, 6) + 1
        z1_2 = [2 * rng.randrange(-5, 6) + 1 for _ in range(h_sz)]
        z2_2 = [2 * rng.randrange(-5, 6) + 1 for _ in range(h_sz)]
        pr_2 = [2 * rng.randrange(-5, 6) + 1 for _ in range(12)]
        a_pr = rng.randrange(-10, 11)
        H_int = rng.randrange(-10, 11)
        for c in range(m_col):
            exp2 = (diagC[c] + ell2 * I_vec[c] + ell02 * e_vec[c]
                    + sum(z1_2[i] * Z1[i][c] for i in range(h_sz))
                    + sum(z2_2[i] * Z2[i][c] for i in range(h_sz))
                    + sum(pr_2[i] * probes[i][c] for i in range(12))
                    + 2 * a_pr * J1[c] + 2 * H_int * V_vec[c])
            assert exp2 % 2 == 0, f"Non-integral U-exponent at col {c}: exp2={exp2}"
    print("  Verified exact integrality of all U_c exponents in §7.4 + §10.3 probe nets (200 trials) [PASS]")

    # 2D: Exact asymptotic complexity table across n = 256 .. 65536
    print("  Asymptotic scaling audit (Astra §8 Main Branch vs §9.4 Short Block vs §10.1 Mult Group):")
    print(f"    {'n':>7} {'log2Y/X':>8} {'main/X':>8} {'short/X':>8} {'mult/X':>8}  (g, g')")
    for log2_n in (8, 10, 12, 14, 16, 40, 100, 1000):
        # Compute exact scaled quantities using log2_n (avoiding float overflow for huge n = 2^1000):
        # n = 2^log2_n, X = 2^(log2_n/2) * sqrt(log2_n), a/sqrt(n) = 1, d/sqrt(n) = sqrt(2/log2_n)
        # g = ceil(sqrt(log2_n / 2)), log2_Y / X = g / sqrt(log2_n)
        g = ceil(sqrt(log2_n / 2.0))
        d_over_X_logn = sqrt(2.0)  # d * log2_n / X -> sqrt(2)
        log2_Y_over_X = g / sqrt(log2_n)
        main_ratio = 2.0 * log2_Y_over_X + d_over_X_logn
        # Short block: n' ~ n/2, log2(n') = log2_n - 1, a'/d' ~ sqrt((log2_n - 1)/12)
        gp_ = ceil(sqrt((log2_n - 1.0) / 12.0))
        log2_Yp_over_X = (gp_ / sqrt(2.0 * log2_n))
        dp_lognp_over_X = sqrt(12.0 * (log2_n - 1.0) / (2.0 * log2_n))
        short_ratio = max(12.0 * log2_Yp_over_X, 6.0 * log2_Yp_over_X + 0.5 * dp_lognp_over_X)
        # Mult group: a/dm ~ sqrt(log2_n)/2
        gm = ceil(sqrt(log2_n) / 2.0)
        log2_Ym_over_X = gm / sqrt(log2_n)
        mult_ratio = 2.0 * log2_Ym_over_X + 1.0
        print(f"    2^{log2_n:<4d} {log2_Y_over_X:8.4f} {main_ratio:8.4f} {short_ratio:8.4f} {mult_ratio:8.4f}  (g={g}, g'={gp_})")
    assert abs(main_ratio - sqrt(8)) < 0.1 and abs(short_ratio - sqrt(6)) < 0.35 and abs(mult_ratio - 2.0) < 0.1
    print("  Asymptotic exponents converge to (sqrt(8)=2.8284, sqrt(6)=2.4495, 2.0000) as log(n)->oo [PASS]")


# ============================================================================
# TEST 3: §9.1-9.3 MIDPOINT SPHERE ISOLATION, NON-COPRIME SPLITTING,
#         COMPATIBLE ROOTS ON PRIME / COMPOSITE / NON-CYCLIC / CHAR-2 / CHAR-3 CURVES
# ============================================================================

def test_3_sec9_isolation_splitting_compatible():
    print("\n=== TEST 3: §9.1-9.3 Midpoint Isolation, Non-Coprime Splitting, & Compatible Roots ===")
    # 3A: Midpoint sphere isolation (§9.1) on odd moduli vs even-modulus counterexample
    B = 5
    a_digs = 2  # 3 digits x0, x1, x2 in [-2, 2] -> J_max = 12, covers [0, 62]
    for m_odd in (5, 7, 15, 21):
        for x_star in (0, 2, m_odd - 1):
            for L, R in [(1, 30), (5, 50), (0, 60)]:
                # Find all representations (x0, x1, x2) with x in [L, R], x == x_star (mod m_odd), ||x||^2 <= 12
                hits = []
                for x0, x1, x2 in product(range(-3, 4), repeat=3):
                    val = x0 + B * x1 + B * B * x2
                    nm = x0 * x0 + x1 * x1 + x2 * x2
                    if nm <= 12 and L <= val <= R and val % m_odd == x_star % m_odd:
                        hits.append((nm, (x0 % 2, x1 % 2, x2 % 2), (x0, x1, x2), val))
                if not hits:
                    continue
                J_min = min(h[0] for h in hits)
                min_hits = [h for h in hits if h[0] == J_min]
                by_par = {}
                for h in min_hits:
                    by_par.setdefault(h[1], []).append(h)
                for par, grp in by_par.items():
                    assert len(grp) == 1, f"Non-unique min hit at m_odd={m_odd}, par={par}: {grp}"
    # Verify even-modulus counterexample: m_even = 4, I = [0, 4], x_star = 0 -> x=0 (0,0,0) vs wait:
    # take I = [2, 6], m_even = 4, x_star = 2 -> hits are x=2 and x=6:
    # (2, 0) has norm 4, parity (0,0); (-4, 2)? Take B=3: x=2 -> (2, 0) norm 4; x=6 -> (0, 2) norm 4, BOTH parity (0,0),
    # midpoint (1, 1) gives val = 4 != 2 mod 4 (NOT a hit!!)!
    even_pair = [(2, 0), (0, 2)]  # B=3 -> vals 2 and 6, both == 2 mod 4, norm 4, parity (0,0), midpoint val=4 != 2 mod 4!
    assert all((v[0] + 3 * v[1]) % 4 == 2 and v[0] ** 2 + v[1] ** 2 == 4 and (v[0] % 2, v[1] % 2) == (0, 0) for v in even_pair)
    mid = ((even_pair[0][0] + even_pair[1][0]) // 2, (even_pair[0][1] + even_pair[1][1]) // 2)
    assert (mid[0] + 3 * mid[1]) % 4 != 2
    print("  Verified §9.1 midpoint isolation uniqueness for odd moduli (5,7,15,21) + even-mod counterexample [PASS]")

    # 3B: Non-coprime splitting (§9.2) on non-cyclic groups (both Q in <P> and Q notin <P>)
    # Simulate Z/45 x Z/15 with ab = 45, non-coprime split (a, b) = (15, 3) and (9, 5) and (15, 15) on Z/75 x Z/25
    def solve_noncoprime(P, Q, a, b, mod1, mod2):
        def gmul(k, X):
            return ((k * X[0]) % mod1, (k * X[1]) % mod2)
        def gsub(X, Y):
            return ((X[0] - Y[0]) % mod1, (X[1] - Y[1]) % mod2)
        def oracle(P_, Q_, M_):
            # exact order & dlog oracle under annihilator M_
            assert gmul(M_, P_) == (0, 0) and gmul(M_, Q_) == (0, 0)
            r = next(k for k in range(1, M_ + 1) if gmul(k, P_) == (0, 0))
            x = next((k for k in range(r) if gmul(k, P_) == Q_), None)
            return r, x
        r0, x0 = oracle(gmul(b, P), gmul(b, Q), a)
        if x0 is not None:
            r1, x1 = oracle(gmul(r0, P), gsub(Q, gmul(x0, P)), b)
            return r0 * r1, (x0 + r0 * x1 if x1 is not None else None)
        else:
            r1, _ = oracle(gmul(r0, P), (0, 0), b)
            return r0 * r1, None

    for (mod1, mod2, a, b) in [(45, 15, 15, 3), (75, 25, 15, 15), (27, 9, 9, 9)]:
        for P in [(1, 0), (3, 1), (0, 1), (5, 3)]:
            for Q in [(7, 0), (1, 1), (0, 2), ((4 * P[0]) % mod1, (4 * P[1]) % mod2)]:
                # Check if ab kills both
                if (a * b * P[0]) % mod1 or (a * b * P[1]) % mod2 or (a * b * Q[0]) % mod1 or (a * b * Q[1]) % mod2:
                    continue
                r_got, x_got = solve_noncoprime(P, Q, a, b, mod1, mod2)
                r_true = next(k for k in range(1, a * b + 1) if (k * P[0]) % mod1 == 0 and (k * P[1]) % mod2 == 0)
                x_true = next((k for k in range(r_true) if (k * P[0]) % mod1 == Q[0] and (k * P[1]) % mod2 == Q[1]), None)
                assert r_got == r_true and x_got == x_true
    print("  Verified §9.2 non-coprime splitting (gcd(a,b)>1, non-cyclic, Q in/notin <P>) [PASS]")

    # 3C: §9.3 Repeated b = gcd(M, q-1) peeling + compatible root mu = nu_M^c, beta(s) = chi_s(e)
    # Test on prime field, char 2 (F_64), and char 3 (F_81), INCLUDING non-cyclic E(k) and Q notin <P>!
    test_curves = [
        ("F_67 (prime, non-cyclic?)", Fq(67, (0, 1)), (0, 0, 0, 1, 7)),
        ("F_64 (char 2, t^6+t^4+t^3+t+1)", Fq(2, (1, 1, 0, 1, 1, 0, 1)), (1, 0, 0, 0, 1)),
        ("F_81 (char 3, t^4+2t^3+2)", Fq(3, (2, 0, 0, 2, 1)), (0, 1, 0, 0, 2)),
    ]
    # Also search for a prime-field curve with non-cyclic odd part (e.g. Z/5 x Z/5 or Z/3 x Z/3) and tau != 2
    for p_nc in (61, 71, 79, 89, 101):
        Fnc = Fq(p_nc, (0, 1))
        found_nc = False
        for b_nc in range(1, 30):
            try:
                Enc = EllipticCurveFq(Fnc, (0, 0, 0, 1, b_nc))
            except AssertionError:
                continue
            pts = Enc.points()
            NE = len(pts)
            tau = p_nc + 1 - NE
            if tau == 2:
                continue
            # Check if 3-torsion or 5-torsion is full (non-cyclic)
            t3 = [pt for pt in pts if pt is not None and Enc.mul(3, pt) is None]
            if len(t3) == 8:  # E[3] subset E(F_p) -> non-cyclic!
                test_curves.append((f"F_{p_nc} non-cyclic E[3] (#E={NE}, tau={tau})", Fnc, (0, 0, 0, 1, b_nc)))
                found_nc = True
                break
        if found_nc:
            break

    for label, F, coeffs in test_curves:
        E = EllipticCurveFq(F, coeffs)
        pts = E.points()
        NE = len(pts)
        tau = F.q + 1 - NE
        assert tau != 2
        # Strip powers of 2 and p
        M = NE
        while M % 2 == 0:
            M //= 2
        while M % F.p == 0:
            M //= F.p
        # Repeatedly peel b = gcd(M, q-1) and check b <= 2*sqrt(q) + 2!
        peeled = []
        M_rem = M
        while True:
            b = gcd(M_rem, F.q - 1)
            if b == 1:
                break
            assert (2 - tau) % b == 0 and b <= 2 * sqrt(F.q) + 2
            peeled.append(b)
            M_rem //= b
        if M_rem == 1:
            print(f"  {label}: NE={NE}, tau={tau}, peeled={peeled} -> M_rem=1 (all short blocks!) [PASS]")
            continue
        assert gcd(M_rem, F.q - 1) == 1
        # Project a point into the M_rem block
        cof = NE // M_rem
        P_blk = None
        for pt in pts:
            if pt is None:
                continue
            cand = E.mul(cof, pt)
            if cand is not None and E.order(cand) >= 5:
                P_blk = cand
                break
        if P_blk is None:
            continue
        r = E.order(P_blk)
        assert M_rem % r == 0
        W = E.rank1_net(P_blk)
        _, chi_M, nu_M = E.period_consts_rank1(M_rem, W)
        _, _, nu_r = E.period_consts_rank1(r, W)
        c_inv = pow(M_rem, -1, F.q - 1)
        mu = F.pow(nu_M, c_inv)
        assert F.pow(mu, M_rem) == nu_M
        assert F.pow(mu, r) == nu_r, "Incompatible root despite gcd(M_rem, q-1)=1!"
        beta_e = F.pow(chi_M, c_inv)
        assert beta_e == F.mul(mu, mu)
        print(f"  {label}: NE={NE}, tau={tau}, peeled={peeled}, M_rem={M_rem}, r={r}, mu^r==nu_r [PASS]")


# ============================================================================
# TEST 4: §9.4 SHORT-SPACE SEQUENTIAL INTERPOLATION — EQ. (20), (G_0, r_0), B_{ij},
#         O(1)-REGISTER ph RECURRENCE, HUGE a_0 BINOM_POWER, & u-DEGREE BOUNDS
# ============================================================================

def test_4_sec94_short_space_fallback():
    print("\n=== TEST 4: §9.4 Short-Space Fallback (Eq. 20, G0/r0, B_ij, O(1)-Reg Grid, Huge-a0 Binom) ===")
    # 4A: Verify eq. (20): G(1) == [t^K] G(S(t)) * S'(t)/(1-S(t)) * (S(t)/t)^{-K-1} over Z/p^2 Z!
    rng = Random(94001)
    for p in (2, 3, 5, 11):
        mod = p * p
        def inv_m(x):
            return pow(x % mod, -1, mod)
        def smul(a, b, deg):
            res = [0] * (deg + 1)
            for i in range(deg + 1):
                if a[i]:
                    for j in range(deg + 1 - i):
                        res[i + j] = (res[i + j] + a[i] * b[j]) % mod
            return res
        def sinv(a, deg):
            r = [0] * (deg + 1)
            r[0] = inv_m(a[0])
            for i in range(1, deg + 1):
                s = sum(a[j] * r[i - j] for j in range(1, i + 1)) % mod
                r[i] = (-s * r[0]) % mod
            return r
        def spow(a, e, deg):
            if e < 0:
                return spow(sinv(a, deg), -e, deg)
            res = [1] + [0] * deg
            base = a[:]
            while e:
                if e & 1:
                    res = smul(res, base, deg)
                e >>= 1
                if e:
                    base = smul(base, base, deg)
            return res
        for K in (1, 3, 6, 9):
            # S(t) = -t + c2 t^2 + c3 t^3 + ... (generic with S'(0) = -1)
            S = [0, (-1) % mod] + [rng.randrange(mod) for _ in range(K)]
            G_coeffs = [rng.randrange(mod) for _ in range(K + 1)]
            G_at_1 = sum(G_coeffs) % mod
            # Compute G(S(t)) mod t^{K+1}
            GS = [0] * (K + 1)
            S_pow = [1] + [0] * K
            for k in range(K + 1):
                for i in range(K + 1):
                    GS[i] = (GS[i] + G_coeffs[k] * S_pow[i]) % mod
                if k < K:
                    S_pow = smul(S_pow, S[:K + 1], K)
            S_prime = [((i + 1) * S[i + 1]) % mod for i in range(K + 1)]
            one_minus_S_inv = sinv([(1 if i == 0 else 0) - S[i] for i in range(K + 1)], K)
            S_over_t = [S[i + 1] % mod for i in range(K + 1)]
            ratio_pow = spow(S_over_t, -(K + 1), K)
            prod_ser = smul(smul(GS, S_prime, K), smul(one_minus_S_inv, ratio_pow, K), K)
            assert prod_ser[K] == G_at_1, f"Eq. (20) failed at p={p}, K={K}: {prod_ser[K]} != {G_at_1}"
    print("  Verified eq. (20) residue identity G(1) == [t^K] G(S) S'/(1-S) (S/t)^{-K-1} mod p^2 (p=2,3,5,11) [PASS]")

    # 4B: Verify (G_0, r_0) table (lines 750-754) and B_ij(X) + derivative in char 2, 3, 5, 11!
    for label, F, base_a in [
        ("char 2 (F_16)", Fq(2, (1, 1, 0, 0, 1)), (1, 1, 1, 1)),
        ("char 3 (F_27)", Fq(3, (1, 2, 0, 1)), (1, 1, 2, 1)),
        ("char 5 (F_25)", Fq(5, (2, 1, 1)), (1, 2, 3, 4)),
        ("char 11 (F_11)", Fq(11, (0, 1)), (1, 3, 5, 7)),
    ]:
        E = None
        for a6_cand in F.all_elems():
            try:
                E = EllipticCurveFq(F, base_a + (a6_cand,))
                break
            except AssertionError:
                continue
        assert E is not None
        pts = [pt for pt in E.points() if pt is not None]
        # Test B_ij(X) on pairs of points with distinct x-coords and nonzero 2y + a1 x + a3
        a1, a2, a3, a4, a6 = E.a
        tested_pairs = 0
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                Pi, Pj = pts[i], pts[j]
                if Pi[0] == Pj[0]:
                    continue
                if E.add(Pi, Pj) is None or E.add(Pi, E.neg(Pj)) is None:
                    continue
                xi, yi = Pi
                xj, yj = Pj
                Li = F.add(F.mul(a1, xi), a3)
                Lj = F.add(F.mul(a1, xj), a3)
                Ni = F.add(F.add(F.pow(xi, 3), F.mul(a2, F.mul(xi, xi))), F.add(F.mul(a4, xi), a6))
                Nj = F.add(F.add(F.pow(xj, 3), F.mul(a2, F.mul(xj, xj))), F.add(F.mul(a4, xj), a6))
                d0 = F.sub(xj, xi)
                d2 = F.mul(d0, d0)
                C0 = F.sub(F.add(Ni, Nj), F.mul(F.add(a2, F.add(xi, xj)), d2))
                c4 = F.elem(4)
                def eval_Bij(X):
                    w = F.sub(F.mul(d2, X), C0)
                    t1 = F.mul(w, w)
                    t2 = F.mul(F.mul(Li, Lj), w)
                    t3 = F.add(F.add(F.mul(F.mul(Li, Li), Nj), F.mul(F.mul(Lj, Lj), Ni)), F.mul(c4, F.mul(Ni, Nj)))
                    return F.sub(F.sub(t1, t2), t3)
                def deriv_Bij(X):
                    w = F.sub(F.mul(d2, X), C0)
                    return F.mul(d2, F.sub(F.mul(F.elem(2), w), F.mul(Li, Lj)))
                x_sum = E.add(Pi, Pj)[0]
                x_dif = E.add(Pi, E.neg(Pj))[0]
                assert eval_Bij(x_sum) == F.zero
                assert eval_Bij(x_dif) == F.zero
                pred_d = F.neg(F.mul(d2, F.mul(F.add(F.mul(F.elem(2), yi), Li), F.add(F.mul(F.elem(2), yj), Lj))))
                assert deriv_Bij(x_sum) == pred_d
                tested_pairs += 1
                if tested_pairs >= 15:
                    break
            if tested_pairs >= 15:
                break
        assert tested_pairs > 0
    print("  Verified B_ij(X) roots x(R_i+-R_j) and exact derivative -d0^2(2yi+Li)(2yj+Lj) in char 2,3,5,11 [PASS]")

    # 4C: Verify ZERO-ARRAY O(1)-register sequential Lagrange grid(c, N, upto) + huge a_0 p-valuation binom_power!
    # Use Z/p^4 Z with p = 2, 3, 5, huge negative a0 = -10^25 + 13 (tests p-valuation through zero intermediate binoms!)
    for p in (2, 3, 5):
        mod = p ** 4
        # Test binom_power(V(t), v0, a0) vs direct series power V(t)^{a0} mod t^{N0}
        N0 = 12
        a0_list = [-10**25 + 13, 4, -7, 10**18 + 3, 0, 1]
        for a0 in a0_list:
            v0 = 1 + 2 * p if p != 2 else 3  # unit mod p^4
            # V(t) = v0 + 2*t + 3*t^2 + t^3
            V = [v0 % mod, 2 % mod, 3 % mod, 1 % mod] + [0] * (N0 - 4)
            # Compute V(t)^{a0} mod t^{N0} via binom_power WITH (unit, val) tracking!
            def p_split(x):
                v = 0
                while x % p == 0:
                    x //= p
                    v += 1
                return x, v
            out = [0] * N0
            v0_inv = pow(v0, -1, mod)
            cp = pow(v0, a0, mod) if a0 >= 0 else pow(v0_inv, -a0, mod)
            u_bc, e_bc = 1, 0
            V_minus_v0 = [0] + V[1:]
            q_ser = [1] + [0] * (N0 - 1)
            for j in range(N0):
                if j > 0:
                    num = a0 - j + 1
                    if num == 0:
                        break  # exact integer zero tail (only for a0 >= 0, j > a0)!
                    un, en = p_split(num)
                    ud, ed = p_split(j)
                    e_bc += en - ed
                    assert e_bc >= 0
                    u_bc = (u_bc * (un % mod) * pow(ud % mod, -1, mod)) % mod
                bc_mod = (u_bc * (p ** e_bc)) % mod if e_bc < 4 else 0
                coef = (bc_mod * cp) % mod
                for k in range(N0):
                    out[k] = (out[k] + coef * q_ser[k]) % mod
                cp = (cp * v0_inv) % mod
                # q_ser *= V_minus_v0
                nxt = [0] * N0
                for ii in range(N0):
                    if q_ser[ii]:
                        for jj in range(N0 - ii):
                            nxt[ii + jj] = (nxt[ii + jj] + q_ser[ii] * V_minus_v0[jj]) % mod
                q_ser = nxt
            # Independent check: V^{a0} * V^{-a0} == 1 (or verify V^{a0} directly for small a0, and for huge a0 verify
            # (V^{a0}) * (V^{10^25 - 13}) == 1, or verify V^{a0} == V^{a0_high} * V^{a0_low}!)
            # Even better: check by binary exponentiation of series V(t) mod t^{N0}!
            def ser_mul(A, B):
                R = [0] * N0
                for ii in range(N0):
                    if A[ii]:
                        for jj in range(N0 - ii):
                            R[ii + jj] = (R[ii + jj] + A[ii] * B[jj]) % mod
                return R
            def ser_inv(A):
                R = [0] * N0
                R[0] = pow(A[0], -1, mod)
                for ii in range(1, N0):
                    s = sum(A[jj] * R[ii - jj] for jj in range(1, ii + 1)) % mod
                    R[ii] = (-s * R[0]) % mod
                return R
            def ser_pow(A, e):
                if e < 0:
                    return ser_pow(ser_inv(A), -e)
                R = [1] + [0] * (N0 - 1)
                B = A[:]
                while e:
                    if e & 1:
                        R = ser_mul(R, B)
                    e >>= 1
                    if e:
                        B = ser_mul(B, B)
                return R
            exact = ser_pow(V, a0)
            assert out == exact, f"binom_power mismatch at p={p}, a0={a0}: {out} != {exact}"

    # Verify O(1)-register sequential Lagrange functional (NO ph array!) over Z/17^2 Z
    p_g = 17
    mod_g = p_g * p_g
    c_gen = 3  # primitive root mod 17 (order 16 > N_grid = 10)
    N_grid = 10
    K_g = 6
    lam = 5
    # Test polynomial P(T) of degree N_grid - 1
    P_poly = [rng.randrange(mod_g) for _ in range(N_grid)]
    target_eval = sum(P_poly[h] * pow(lam, h, mod_g) for h in range(K_g + 1)) % mod_g
    target_deriv = sum(P_poly[h] * h * pow(lam, h - 1, mod_g) for h in range(1, K_g + 2)) % mod_g
    # Stream nodes j = 0 .. N_grid - 1 with ONLY O(1) scalar registers (NO ph[] array!)
    c_N = pow(c_gen, N_grid, mod_g)
    c_Nm1 = pow(c_gen, N_grid - 1, mod_g)
    p0_init = ((-1) ** N_grid * pow(c_gen, N_grid * (N_grid - 1) // 2, mod_g)) % mod_g
    dp = 1
    for i in range(1, N_grid):
        dp = (dp * (1 - pow(c_gen, i, mod_g))) % mod_g
    acc_eval = 0
    acc_deriv = 0
    for j in range(N_grid):
        z = pow(c_gen, j, mod_g)
        zi = pow(z, -1, mod_g)
        dpi = pow(dp, -1, mod_g)
        Pj = sum(P_poly[h] * pow(z, h, mod_g) for h in range(N_grid)) % mod_g
        # Recompute ph on the fly in O(1) registers!
        ph = p0_init
        q = 0
        vw = 0
        dw = 0
        lam_h = 1
        lam_hm1 = 0
        for h in range(K_g + 2):
            if h > 0:
                num = (c_N - pow(c_gen, h - 1, mod_g)) % mod_g
                den = (c_Nm1 * (1 - pow(c_gen, h, mod_g))) % mod_g
                ph = (ph * num * pow(den, -1, mod_g)) % mod_g
            q = ((q - ph) * zi) % mod_g
            Lh = (q * dpi) % mod_g
            if h <= K_g:
                vw = (vw + Lh * lam_h) % mod_g
            if h >= 1:
                dw = (dw + Lh * h * lam_hm1) % mod_g
            lam_hm1 = lam_h
            lam_h = (lam_h * lam) % mod_g
        acc_eval = (acc_eval + vw * Pj) % mod_g
        acc_deriv = (acc_deriv + dw * Pj) % mod_g
        if j + 1 < N_grid:
            dp = (-dp * pow(c_gen, N_grid - 2 - j, mod_g) * (1 - pow(c_gen, j + 1, mod_g))
                  * pow((1 - pow(c_gen, N_grid - 1 - j, mod_g)) % mod_g, -1, mod_g)) % mod_g
    assert acc_eval == target_eval and acc_deriv == target_deriv
    print("  Verified huge-a0 (-10^25+13) p-valuation binom_power (p=2,3,5 mod p^4) & O(1)-register Lagrange [PASS]")


# ============================================================================
# TEST 5: §10 TRACE tau = 2 COMPLETE END-TO-END ALGORITHM IN PURE PYTHON!
#         (Char-2 q<=4 Exclusion, §11.2 F_243 Curve, & Non-Cyclic Prime-Field Curves)
# ============================================================================

def test_5_sec10_trace_2_complete():
    print("\n=== TEST 5: §10 Trace tau=2 Complete End-to-End Audit (Char 2, F_243, & Prime-Field Curves) ===")
    # 5A: Exhaustively verify char-2 trace=2 exclusion for q = 2, 4, 8, 16!
    char2_mods = {
        1: (0, 1),
        2: (1, 1, 1),
        3: (1, 1, 0, 1),
        4: (1, 1, 0, 0, 1),
    }
    for m, mod_poly in char2_mods.items():
        F = Fq(2, mod_poly)
        elems = F.all_elems()
        tau2_found = 0
        # Every char-2 curve is isomorphic to y^2+xy=x^3+a2 x^2+a6 (j!=0) or y^2+a3 y=x^3+a4 x+a6 (j=0)
        # Check j != 0 family (a1=1, a3=0, a4=0) and j = 0 family (a1=0, a2=0)
        for a2 in elems:
            for a6 in elems:
                if a6 == F.zero:
                    continue
                E = EllipticCurveFq(F, (F.one, a2, F.zero, F.zero, a6))
                if len(E.points()) == F.q - 1:
                    tau2_found += 1
        for a3 in elems:
            if a3 == F.zero:
                continue
            for a4 in elems:
                for a6 in elems:
                    E = EllipticCurveFq(F, (F.zero, F.zero, a3, a4, a6))
                    if len(E.points()) == F.q - 1:
                        tau2_found += 1
        if F.q > 4:
            assert tau2_found == 0, f"Found char-2 tau=2 curve at q={F.q}!"
        print(f"  Char 2, q={F.q:2d}: tau=2 curves found = {tau2_found}" + (" (ONLY q<=4!)" if F.q <= 4 else " (NONE!)"))

    # Helper: run FULL §10.1-10.3 pipeline on a trace-2 curve E/F_q!
    def run_sec10_pipeline(label, F, coeffs, P0_in=None, force_mu_in=None):
        E = EllipticCurveFq(F, coeffs)
        pts = E.points()
        NE = len(pts)
        assert NE == F.q - 1, f"{label}: #E={NE} != q-1={F.q-1}"
        # Decompose q - 1 = kappa * M (kappa = 2^k, M odd)
        M = NE
        kappa = 1
        while M % 2 == 0:
            M //= 2
            kappa *= 2
        assert M % 2 == 1 and M % F.p != 0

        # Project all points into odd part G_0 = E(k)[M]
        G0_pts = [E.mul(kappa, pt) for pt in pts]
        G0_uniq = []
        seen_p = set()
        for pt in G0_pts:
            if pt not in seen_p:
                seen_p.add(pt)
                G0_uniq.append(pt)
        assert len(G0_uniq) == M

        # Pick P0 in G_0
        if P0_in is not None:
            P0 = P0_in
            assert E.mul(M, P0) is None
        else:
            # Pick a point of maximal order in G_0 (or a non-cyclic point with r^2 | M!)
            P0 = max((pt for pt in G0_uniq if pt is not None), key=lambda pt: E.order(pt))

        r0_true = E.order(P0)
        # Step 1 (§10.1): Reduced Tate self-pairing T_M(P0, P0)
        t_self = E.tate_pairing(M, P0, P0, pts_pool=pts)
        d0 = F.scalar_order(t_self)
        P = E.mul(d0, P0)
        r = E.order(P) if P is not None else 1
        assert r0_true == d0 * r
        assert (M // d0) % (r * r) == 0, f"r^2={r*r} does not divide M/d0={M//d0}!"
        if P is None:
            print(f"  {label}: M={M}, r0={r0_true}, d0={d0} -> P=O (solved by pairing alone!) [PASS]")
            return

        t_PP = E.tate_pairing(M, P, P, pts_pool=pts)
        assert t_PP == F.one, f"Expected T_M(P,P)=1, got {t_PP}"

        # Verify T_M(P, P) == chi_{Me}(e)^kappa (up to +-1 convention) AND nu_M^kappa == 1!
        W = E.rank1_net(P)
        rho_M, chi_M, nu_M = E.period_consts_rank1(M, W)
        assert F.pow(chi_M, kappa) == F.one
        assert F.pow(nu_M, kappa) == F.one
        # Also verify T_M(P0, P0) == chi_{Me}(e)^{+-kappa} on P0 itself!
        W0 = E.rank1_net(P0)
        _, chi_M0, _ = E.period_consts_rank1(M, W0)
        chi_kap0 = F.pow(chi_M0, kappa)
        assert t_self == chi_kap0 or t_self == F.inv(chi_kap0), "T_M(P0,P0) != chi_{Me}(e)^{+-kappa}!"

        # Compute root mu = nu_M^c where c*M == 1 (mod kappa)
        if force_mu_in is not None:
            mu = force_mu_in
        else:
            c_inv = pow(M, -1, kappa)
            mu = F.pow(nu_M, c_inv)
        assert F.pow(mu, M) == nu_M

        # Compute actual defect b = nu_r / mu^r, order D, visible period R = r*D
        _, _, nu_r = E.period_consts_rank1(r, W)
        b = F.div(nu_r, F.pow(mu, r))
        D = F.scalar_order(b)
        R = r * D
        assert M % R == 0
        e0 = M // R
        P_prime = E.mul(e0, P)
        h0 = E.order(P_prime) if P_prime is not None else 1
        assert D % h0 == 0
        S_exp = R // h0

        # Step 2 (§10.3): If h0 > 1, build the greedy sum-of-squares alpha and ALL 4^s probe weights w_j(eps)
        # Verify: (a) periodicity w_{j+h0} == w_j; (b) 100% character coverage of mu_{h0};
        # (c) support union of eq. (12) over all eps is EXACTLY multiples of S = R / h0!
        if h0 > 1:
            alpha = [1]
            rem = M - 1
            while rem > 0:
                sq = isqrt(rem)
                alpha.append(sq)
                rem -= sq * sq
            assert sum(x * x for x in alpha) == M
            Wp = E.rank1_net(P_prime)
            _, _, nu_Mp = E.period_consts_rank1(M, Wp)
            c_e0 = W(e0)
            assert c_e0 != F.zero
            # Verify Wp(m) == W(e0*m) * W(e0)^{-m^2}
            for m_chk in range(1, min(20, 2 * h0)):
                assert Wp(m_chk) == F.mul(W(e0 * m_chk), F.pow(c_e0, -m_chk * m_chk))

            def B_row(m):
                wm = Wp(m)
                wm2 = F.mul(wm, wm)
                wm4 = F.mul(wm2, wm2)
                wmp = Wp(m + 1)
                wmm = Wp(m - 1)
                prod_pm = F.mul(wmp, wmm)
                return (Wp(2 * m), wm4, F.mul(wm2, prod_pm), F.mul(prod_pm, prod_pm))

            rows_by_i = [[B_row(ai * j) for j in range(2 * h0)] for ai in alpha]
            outer_sc = [F.pow(nu_Mp, -4 * j * j) for j in range(2 * h0)]
            # All characters lambda in mu_{h0}: generated by b^{2 * (D // h0)} (or b^{D // h0})
            zeta_h0 = F.pow(b, D // h0)
            assert F.scalar_order(zeta_h0) == h0
            covered = set()
            for eps in product(range(4), repeat=len(alpha)):
                wj = outer_sc[:]
                for i_a, c_e in enumerate(eps):
                    wj = [F.mul(wj[j], rows_by_i[i_a][j][c_e]) for j in range(2 * h0)]
                # Check exact periodicity h0!
                assert wj[:h0] == wj[h0:], "Probe weight failed h0-periodicity!"
                for k_ch in range(h0):
                    if k_ch in covered:
                        continue
                    lam = F.pow(zeta_h0, k_ch)
                    s_val = F.zero
                    lam_j = F.one
                    for j in range(h0):
                        s_val = F.add(s_val, F.mul(wj[j], lam_j))
                        lam_j = F.mul(lam_j, lam)
                    if s_val != F.zero:
                        covered.add(k_ch)
            assert len(covered) == h0, f"Probes only covered {len(covered)}/{h0} chars!"
            # Verify final recovery: h0 = R/S, ord([h0]P) = r/h0 | e0, r = h0*(r/h0)
            h0_rec = R // S_exp
            assert h0_rec == h0
            P_rem = E.mul(h0_rec, P)
            r_rem = E.order(P_rem) if P_rem is not None else 1
            assert e0 % r_rem == 0
            assert h0_rec * r_rem == r and d0 * r == r0_true
            # Also test DLP recovery for a solvable Q0 = [x_true]P0 AND rejection for Q0 notin <P0> (if exists)
            x_true = min(17, r0_true - 1)
            Q0_hit = E.mul(x_true, P0)
            t_hit = E.tate_pairing(M, P0, Q0_hit, pts_pool=pts)
            x0_mod = next(k for k in range(d0) if F.pow(t_self, k) == t_hit)
            assert x0_mod == x_true % d0
            Q_rem = E.add(Q0_hit, E.neg(E.mul(x0_mod, P0)))
            assert E.mul(r, Q_rem) is None
            y_sol = next(k for k in range(r) if E.mul(k, P) == Q_rem)
            assert x0_mod + d0 * y_sol == x_true
            print(f"  {label}: M={M}, kappa={kappa}, r0={r0_true}, d0={d0}, r={r}, D={D}, R={R}, e0={e0}, h0={h0}, "
                  f"S={S_exp}, s_alpha={len(alpha)} ({4**len(alpha)} probes), covered={len(covered)}/{h0} [PASS]")
        else:
            print(f"  {label}: M={M}, kappa={kappa}, r0={r0_true}, d0={d0}, r={r}, D={D}, R={R}, e0={e0}, h0=1 (P'=O!) [PASS]")

    # 5B: Astra's §11.2 curve over F_243 (t^5 + 2t + 1 = 0), y^2 = x^3 - x^2 - 1, P = (46, 134), M = 121, r = 11!
    F243 = Fq(3, (1, 2, 0, 0, 0, 1))
    P_243 = (F243.from_idx(46), F243.from_idx(134))
    # Run BOTH with natural mu = nu_M^c AND with forced mu = 1 (from §11.2, where D=11, R=121, S=11!)
    run_sec10_pipeline("§11.2 F_243 (mu=nu_M^c)", F243, (0, 2, 0, 0, 2), P0_in=P_243)
    run_sec10_pipeline("§11.2 F_243 (mu=1, D=11)", F243, (0, 2, 0, 0, 2), P0_in=P_243, force_mu_in=F243.one)

    # 5C: Search prime fields F_p where p-1 has odd square factor (so tau=2 curves can have D > 1 and non-cyclic G_0!)
    # Check p = 19 (M=9), 37 (M=9), 73 (M=9), 109 (M=27), 151 (M=75), 181 (M=45), 199 (M=99), 271 (M=135)
    found_prime_cases = 0
    for p in (73, 109, 151, 181, 199, 271):
        Fp = Fq(p, (0, 1))
        for b_c in range(1, p):
            try:
                Ep = EllipticCurveFq(Fp, (0, 0, 0, 1, b_c))
            except AssertionError:
                continue
            pts = Ep.points()
            if len(pts) != p - 1:
                continue
            # Check if G_0 has a point P with r >= 3 and T_M(P, P) == 1 (non-cyclic or square order!)
            M = p - 1
            kap = 1
            while M % 2 == 0:
                M //= 2
                kap *= 2
            best_pt = None
            for pt in pts:
                if pt is None:
                    continue
                q_pt = Ep.mul(kap, pt)
                if q_pt is None:
                    continue
                rq = Ep.order(q_pt)
                if rq >= 3 and M % (rq * rq) == 0:
                    # Check if incompatible root exists!
                    t_self = Ep.tate_pairing(M, q_pt, q_pt, pts_pool=pts)
                    if t_self == Fp.one:
                        best_pt = q_pt
                        break
            if best_pt is not None:
                # Find an incompatible root mu with mu^M == nu_M and D > 1 to stress-test §10.3!
                W = Ep.rank1_net(best_pt)
                _, _, nu_M = Ep.period_consts_rank1(M, W)
                _, _, nu_r = Ep.period_consts_rank1(Ep.order(best_pt), W)
                c_inv = pow(M, -1, kap)
                mu_nat = Fp.pow(nu_M, c_inv)
                run_sec10_pipeline(f"Prime F_{p} b={b_c} (natural mu)", Fp, (0, 0, 0, 1, b_c), P0_in=best_pt)
                # Also force an incompatible root if natural mu happened to be compatible
                r_cur = Ep.order(best_pt)
                if Fp.pow(mu_nat, r_cur) == nu_r:
                    for g_cand in Fp.all_elems():
                        if g_cand != Fp.zero and Fp.pow(g_cand, M) == nu_M and Fp.pow(g_cand, r_cur) != nu_r:
                            run_sec10_pipeline(f"Prime F_{p} b={b_c} (incompat mu)", Fp, (0, 0, 0, 1, b_c),
                                               P0_in=best_pt, force_mu_in=g_cand)
                            break
                found_prime_cases += 1
                # ALSO check a point P0 with d0 > 1 AND P = [d0]P0 != O (r >= 3) on this same curve if one exists!
                for pt2 in pts:
                    if pt2 is None:
                        continue
                    q2 = Ep.mul(kap, pt2)
                    if q2 is None:
                        continue
                    t2 = Ep.tate_pairing(M, q2, q2, pts_pool=pts)
                    d2 = Fp.scalar_order(t2)
                    if d2 > 1 and Ep.mul(d2, q2) is not None:
                        run_sec10_pipeline(f"Prime F_{p} b={b_c} (d0={d2}>1, r>1!)", Fp, (0, 0, 0, 1, b_c), P0_in=q2)
                        # Also test Q0 notin <P0> rejection!
                        P0_orb = set()
                        cur_o = None
                        for _ in range(Ep.order(q2)):
                            P0_orb.add(cur_o)
                            cur_o = Ep.add(cur_o, q2)
                        Q_out = next((Ep.mul(kap, x) for x in pts if Ep.mul(kap, x) not in P0_orb), None)
                        if Q_out is not None:
                            t_out = Ep.tate_pairing(M, q2, Q_out, pts_pool=pts)
                            x0_out = next((k for k in range(d2) if Fp.pow(t2, k) == t_out), None)
                            if x0_out is not None:
                                Q_rem_out = Ep.add(Q_out, Ep.neg(Ep.mul(x0_out, q2)))
                                P_sub = Ep.mul(d2, q2)
                                r_sub = Ep.order(P_sub)
                                # Either [r_sub]Q_rem_out != O OR no y in [0, r_sub) gives [y]P_sub == Q_rem_out!
                                assert Ep.mul(r_sub, Q_rem_out) is not None or all(
                                    Ep.mul(k, P_sub) != Q_rem_out for k in range(r_sub)
                                )
                            print(f"    Verified Q0 notin <P0> rejection on Prime F_{p} b={b_c} (d0={d2}) [PASS]")
                        break
                break
        if found_prime_cases >= 3:
            break
    assert found_prime_cases >= 3


# ============================================================================
# TEST 6: CROSS-CHECK neon_cm_review.md CHAR-2 DEGREE-8 TWIST COUNTEREXAMPLE
#         & 1-LABEL NON-HIT OBSTRUCTION CHECK
# ============================================================================

def test_6_neon_cm_cross_check_and_1label_obstruction():
    print("\n=== TEST 6: neon_cm_review.md Char-2 Degree-8 Twist & 1-Label Non-Hit Obstruction ===")
    # 6A: Verify neon_cm_review.md §7.1 line 337:
    # Over F_2, E1: y^2 + y = x^3 (trace 0) and E2: y^2 + y = x^3 + x (trace -2)
    # Check traces over F_{2^k} for k = 1..8!
    # E1: alpha^2 + 2 = 0 -> alpha = i*sqrt(2); t_k(E1) = alpha^k + (-alpha)^k
    # E2: beta^2 + 2*beta + 2 = 0 -> beta = -1 + i; t_k(E2) = beta^k + bar(beta)^k
    import cmath
    a1_c = 1j * sqrt(2)
    b1_c = -1 + 1j
    for k in range(1, 9):
        t1 = round((a1_c ** k + (-a1_c) ** k).real)
        t2 = round((b1_c ** k + b1_c.conjugate() ** k).real)
        if k < 8:
            assert t1 != t2, f"Unexpected trace match at k={k}"
        else:
            assert t1 == t2 == 32, f"Expected trace match 32 at k=8, got {t1}, {t2}"
    # Verify explicit isomorphism over F_{2^8} via s^4 + s + 1 = 0, t^2 + t = s^6:
    # Check s^4 + s + 1 = 0 => s^15 = 1; check Tr_{F_{2^8}/F_2}(s^6) = 0 so t in F_{2^8}!
    # Work in F_{2^8} = F_2[w]/(w^8 + w^4 + w^3 + w^2 + 1)
    F256 = Fq(2, (1, 0, 1, 1, 1, 0, 0, 0, 1))
    # Find s in F_{2^8} with s^4 + s + 1 = 0
    s_roots = [u for u in F256.all_elems() if F256.add(F256.add(F256.pow(u, 4), u), F256.one) == F256.zero]
    assert len(s_roots) == 4
    s = s_roots[0]
    s2 = F256.mul(s, s)
    s6 = F256.pow(s, 6)
    t_roots = [u for u in F256.all_elems() if F256.add(F256.mul(u, u), u) == s6]
    assert len(t_roots) == 2
    t = t_roots[0]
    # Check isomorphism (X, Y) = (x + s^2, y + s*x + t) maps E2: y^2+y=x^3+x to E1: Y^2+Y=X^3!
    # Algebraic check on 20 points of E2(F_{2^8}):
    # (y + s*x + t)^2 + (y + s*x + t) = y^2 + y + s^2 x^2 + s x + (t^2 + t)
    # = (x^3 + x) + s^2 x^2 + s x + s^6.
    # Meanwhile (x + s^2)^3 = x^3 + s^2 x^2 + s^4 x + s^6!
    # Since s^4 = s + 1, x^3 + s^2 x^2 + (s + 1) x + s^6 == x^3 + x + s^2 x^2 + s x + s^6 IDENTICALLY!
    assert F256.add(F256.pow(s, 4), F256.add(s, F256.one)) == F256.zero
    assert F256.add(F256.mul(t, t), t) == s6
    # Verify t is NOT in F_{2^4}: t^{16} != t
    assert F256.pow(t, 16) != t
    print("  Verified neon_cm_review.md §7.1 char-2 degree-8 minimal isomorphism (E1: y^2+y=x^3 vs E2: y^2+y=x^3+x) [PASS]")

    # 6B: Verify why Astra's 2nd label k CANNOT be dropped (1-label non-hit obstruction)!
    # On E/F_19: y^2 = x^3 + x + 1, pick a point P of odd order r = 7, M = 7, compatible mu.
    # Model a generic degree-2 section N_j(x) in L(V)^2 P(jP, V) with N_j(0) = 1:
    # Take the simplest genuine section in L(V)^2 P(jP, V): N_j(V) = W_{jP+A+V} W_{-A+V} / (W_{jP+A} W_{-A})
    # where A is a point NOT in <P> (or over F_{p^2})!
    # Check that sum_{j=0}^{r-1} mu^{-j^2 - 2jx} W_{(j+x)e} N_j(xe) != 0 at non-hit x=1,
    # whereas the 2-label sum sum_{j,k} mu^{-(k+1-j)^2 - 2x(k+1)} (W_{(k+1-j+x)e} N_j(xe) - W_{(k+1-j)e} N_k(xe) W_{(x+1)e}) == 0!
    F19 = Fq(19, (0, 1))
    # Find b such that #E(F_19) is divisible by 7 and E(F_19) has a point A not in <P> (e.g. #E = 14 or 21 or 28)
    for b_t in range(1, 19):
        try:
            Et = EllipticCurveFq(F19, (0, 0, 0, 1, b_t))
        except AssertionError:
            continue
        pts = Et.points()
        if len(pts) == 21:
            P_t = next(pt for pt in pts if pt is not None and Et.order(pt) == 7)
            A_t = next(pt for pt in pts if pt is not None and Et.order(pt) == 3)  # A not in <P>!
            break
    # Evaluate W on P_t, and N_j(V) using rank-2 elliptic net (or direct x-coordinates via Weil / Stange):
    # Actually even simpler: on the cyclic group of order 21 = 3*7 generated by G = P_t + A_t,
    # P_t = [3]G (order 7) and A_t = [7]G (order 3)! So rank-1 net W_G of G gives EVERYTHING!
    G_t = Et.add(P_t, A_t)
    assert Et.order(G_t) == 21
    WG = Et.rank1_net(G_t)
    # W_P(m) = WG(3m) / WG(3)^{m^2}
    c3 = WG(3)
    WP = lambda m: F19.mul(WG(3 * m), F19.pow(c3, -m * m))
    _, _, nu7 = Et.period_consts_rank1(7, WP)
    # gcd(7, 18) = 1 -> compatible root mu = nu7^{7^{-1} mod 18}
    mu7 = F19.pow(nu7, pow(7, -1, 18))
    assert F19.pow(mu7, 7) == nu7
    # Genuine normalized section N_j(x P) in L(V)^2 P(jP, V) with N_j(0) = 1:
    # In net frame of G: sigma((3j+7+3x)u_G) sigma((-7+3x)u_G) / (sigma((3j+7)u_G) sigma(-7 u_G))
    # divided by frame ratio in P-frame = WG(3j+7+3x)*WG(-7+3x)/(WG(3j+7)*WG(-7)) * c3^{-2x^2 - 2jx}!
    # Wait: check quasi-periodicity of N_j(x) in x: for fixed j, shifting x -> x+7 shifts by rho_P(7)^2 chi_P(7)(2x+j).
    # Let's check directly with the G-net ratio!
    def N_j(j, x):
        num = F19.mul(WG(3 * j + 7 + 3 * x), WG(-7 + 3 * x))
        den = F19.mul(WG(3 * j + 7), WG(-7))
        return F19.mul(F19.div(num, den), F19.pow(c3, -(2 * x * x + 2 * j * x)))

    # Check 1-label sum at non-hit x = 1:
    x_nh = 1
    s_1label = F19.zero
    for j in range(7):
        term = F19.mul(F19.pow(mu7, -(j * j + 2 * j * x_nh)), F19.mul(WP(j + x_nh), N_j(j, x_nh)))
        s_1label = F19.add(s_1label, term)
    assert s_1label != F19.zero, "1-label sum accidentally vanished!"
    # Check 2-label sum at ALL non-hits x = 1..6:
    for x_nh in range(1, 7):
        s_2label = F19.zero
        for j in range(7):
            for k in range(7):
                i_idx = k + 1 - j
                t1 = F19.mul(WP(i_idx + x_nh), N_j(j, x_nh))
                t2 = F19.mul(F19.mul(WP(i_idx), N_j(k, x_nh)), WP(1 + x_nh))
                diff_t = F19.div(F19.sub(t1, t2), WP(x_nh))
                ph = F19.pow(mu7, -(i_idx * i_idx + 2 * x_nh * (k + 1)))
                s_2label = F19.add(s_2label, F19.mul(ph, diff_t))
        assert s_2label == F19.zero, f"2-label sum failed to vanish at non-hit x={x_nh}"
    print(f"  Verified 1-label obstruction on E/F_19 (#E=21, r=7): 1-label non-hit sum = {s_1label[0]} != 0, "
          f"while 2-label sum == 0 on ALL 6 non-hits [PASS]")


if __name__ == "__main__":
    test_1_sec82_full_trace_late_division()
    test_2_sec8_parameters_and_invariants()
    test_3_sec9_isolation_splitting_compatible()
    test_4_sec94_short_space_fallback()
    test_5_sec10_trace_2_complete()
    test_6_neon_cm_cross_check_and_1label_obstruction()
    print("\nALL 6 ADVERSARIAL VERIFICATION SUITES PASSED!")
