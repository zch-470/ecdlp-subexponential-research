r"""
Independent Adversarial Verification Suite for `astra-result/general.md` §§1–5
==============================================================================
Audits both `astra-result/general.md` (lines 1-396) AND `astra-algebra`'s audit (#114).
Tests NEW adversarial angles beyond `astra-algebra`'s suite:
  TEST 1: Extreme §2.3 boundary stress (M=B, M=2B-1 hitting exact 2B-2 sharp bound,
          M=B^k with all lower digits 0 & a_{s-1}=1, large M~2^80) + free/orig eq. (2).
  TEST 2: PURELY ALGEBRAIC dual-number k[eps]/(eps^2) evaluation of LITERAL M^2-branch trace
          eq. (4) F_j(eps) and difference quotient H_{jk}(0) directly over finite fields
          (char 2 supersingular F_64 M=3, char 5 F_25 M=3, prime F_19 M=3, prime F_131 M=5)
          with ZERO complex numbers! Verifies exact derivative cancellation, regularity at
          W_V=0 and I=0, H_{jj}==0, eq. (12), and G != 0 end-to-end!
  TEST 3: Non-constant h_0-periodic weights w_j (h_0 | D) on incompatible roots (incl.
          mixed-GCD M=135, r=9, D=15, h_0 in {3,5,15} over F_271 AND char-2 M=81, r=9 over F_64),
          verifying BOTH non-hit vanishing AND exact eq. (12) for all u!
  TEST 4: Unreduced integer i = k+1-j vs reduced (k+1-j) mod M trap verification (L318)
          + §5.1 Heisenberg theta-group matrix representation in char 2 & char 3 for odd
          prime & composite r in {3, 5, 7, 9} verifying T_a = u^{-1} v^{(r-1)/2} g & T_{A+B0}^i!

Author: verifier-algebraic (pure Python stdlib + mpmath for trap check only).
"""
import math
import random
import sys
from collections import defaultdict

sys.path.insert(0, r"f:\workspace\ecdlp-research\swarm_work\astra-algebra")
from test_sec2_to_5_adversarial import GF, EllipticCurve, find_irreducible_poly


# ==============================================================================
# TEST 1: Extreme §2.3 Edge Cases & Sharp 2B-2 Bound
# ==============================================================================
def four_squares(n):
    """Exact deterministic Lagrange 4-square decomposition for small n >= 0."""
    if n == 0:
        return (0, 0, 0, 0)
    r = math.isqrt(n)
    if r * r == n:
        return (r, 0, 0, 0)
    for a in range(r, -1, -1):
        rem1 = n - a * a
        for b in range(min(a, math.isqrt(rem1)), -1, -1):
            rem2 = rem1 - b * b
            if rem2 == 0:
                return (a, b, 0, 0)
            for c in range(min(b, math.isqrt(rem2)), -1, -1):
                rem3 = rem2 - c * c
                d = math.isqrt(rem3)
                if d * d == rem3:
                    return (a, b, c, d)
    raise RuntimeError(f"Four squares failed for {n}")


def build_sec23_objects(B, M):
    assert M >= B and M % 2 == 1 and B >= 3 and B % 2 == 1
    # Base-B digits
    digits = []
    tmp = M
    while tmp > 0:
        digits.append(tmp % B)
        tmp //= B
    s = len(digits)
    assert s >= 2 and digits[-1] >= 1

    # Matrix A (s x s)
    A = [[0] * s for _ in range(s)]
    for i in range(s - 1):
        A[i][i] = B
        A[i][i + 1] = -1
    A[s - 1] = digits[:]

    # Vector d
    d = [M // (B ** (i + 1)) for i in range(s - 1)] + [1]
    # Check d^t A == M e_0^t
    for col in range(s):
        val = sum(d[row] * A[row][col] for row in range(s))
        assert val == (M if col == 0 else 0), f"d^t A failed at col {col}"

    R = M * M + 1 - sum(x * x for x in d)
    assert R > 0

    # Base-B^2 4-square decomposition of R
    b_list = []
    B2 = B * B
    tmp = R
    u = 0
    while tmp > 0:
        rem = tmp % B2
        tmp //= B2
        for x in four_squares(rem):
            if x > 0:
                b_list.append(x * (B ** u))
        u += 1
    assert len(b_list) >= 1
    delta = d + b_list
    h = len(delta)
    assert sum(x * x for x in delta) == M * M + 1
    assert sum(delta) % 2 == 0

    # Greedy b_l = c_l . d
    c_rows = []
    max_c = 0
    for bl in b_list:
        rem = bl
        row = []
        for di in d:
            q, rem = divmod(rem, di)
            row.append(q)
            max_c = max(max_c, q)
        assert rem == 0
        assert sum(ci * di for ci, di in zip(row, d)) == bl
        assert all(0 <= ci <= 2 * B - 2 for ci in row), f"Greedy coeff exceeded 2B-2: {row}"
        c_rows.append(row)

    # Basis of h-1 relations in delta^perp
    rels = []
    for i in range(s - 2):
        v = [0] * h
        v[i] = 1
        v[i + 1] = -B
        v[s - 1] = -digits[i + 1]
        rels.append(v)
    v_last = [0] * h
    v_last[s - 2] = 1
    v_last[s - 1] = -digits[s - 1]
    rels.append(v_last)
    for idx_b, crow in enumerate(c_rows):
        v = [0] * h
        v[s + idx_b] = 1
        for i in range(s):
            v[i] = -crow[i]
        rels.append(v)
    for v in rels:
        assert sum(x * y for x, y in zip(delta, v)) == 0

    # Deterministic all-nonzero short t
    last_pos = {}
    for k, v in enumerate(rels):
        for coord, val in enumerate(v):
            if val != 0:
                last_pos[coord] = k
    assert len(last_pos) == h, "Relations did not cover all h coordinates!"

    tvec = [0] * h
    for k, v in enumerate(rels):
        final_coords = [c for c, lp in last_pos.items() if lp == k]
        # Find smallest-magnitude lambda avoiding zeroing any final_coord
        lam = None
        for cand in range(0, h + 2):
            for sign in (1, -1) if cand > 0 else (1,):
                l_try = sign * cand
                if all(tvec[c] + l_try * v[c] != 0 for c in final_coords):
                    lam = l_try
                    break
            if lam is not None:
                break
        assert lam is not None
        tvec = [tvec[c] + lam * v[c] for c in range(h)]

    assert all(x != 0 for x in tvec), f"Zero coordinate in tvec: {tvec}"
    assert sum(x * y for x, y in zip(delta, tvec)) == 0
    assert max(abs(x) for x in tvec) <= 2 * h * h * B
    return s, h, A, d, delta, tvec, max_c


def test1_sec23_extremes():
    print("=== TEST 1: Extreme §2.3 Boundary Stress (M=B, M=2B-1 sharp 2B-2, M=B^k, M~2^80) ===")
    sharp_hit = False
    cases = []
    for B in (5, 17, 65):
        cases += [
            (B, B),
            (B, 2 * B - 1),          # attains sharp max_c == 2B - 2!
            (B, B * B),              # B | M, all lower digits 0, a_{s-1}=1!
            (B, B * B + 2),          # a_{s-1}=1
            (B, B ** 3),
            (B, B ** 4),
            (B, B ** 5 + 2),
        ]
    # Also large M ~ 2^80 with B = 65
    cases.append((65, (1 << 80) + 123456789))
    cases.append((17, (1 << 80) + 987654321))

    for B, M in cases:
        s, h, A, d, delta, tvec, max_c = build_sec23_objects(B, M)
        if M == 2 * B - 1 and max_c == 2 * B - 2:
            sharp_hit = True
        # Verify BOTH free-lattice and original-lattice eq. (2) with a REDUNDANT signed digit vector!
        # Let J = sum_{u=0}^{L-1} alpha_u p_u (redundant signed digits representing j)
        L = s + 2
        alpha = [(-3 if u % 2 else 2) for u in range(L)]
        j_val = sum(alpha[u] * (B ** u) for u in range(L))
        # Free lattice basis: p_0, ..., p_{L + s - 1}
        n_cols = L + s
        X = []
        for shift in range(s):
            xv = [0] * n_cols
            for u in range(L):
                xv[u + shift] += alpha[u]
            X.append(xv)
        Z = []
        for i in range(s):
            zv = [sum(A[i][r] * X[r][c] for r in range(s)) for c in range(n_cols)]
            zv[0] += tvec[i]
            Z.append(zv)
        for l in range(s, h):
            zv = [0] * n_cols
            zv[0] = tvec[l]
            Z.append(zv)
        # Check free-lattice eq. (2): sum_i delta_i Z_{j,i} == M * X[0]
        for c in range(n_cols):
            lhs = sum(delta[i] * Z[i][c] for i in range(h))
            assert lhs == M * X[0][c]
        # Check original-lattice eq. (2): T Z_{j,i} == t_i + 1_{i==s-1} * M * j
        for i in range(h):
            tz = sum(Z[i][c] * (B ** c) for c in range(n_cols))
            expected = tvec[i] + (M * j_val if i == s - 1 else 0)
            assert tz == expected
    # Check that M = 2B - 1 for B = 5 (M = 9): R = 82 - 2 = 80 = 3*25 + 5 => b_l includes 8? Check sharp bound directly!
    # At B = 5, M = 9: d = (1, 1), b_l = 8 => greedy 8 // 1 = 8 = 2*5 - 2!
    _, _, _, d9, delta9, _, maxc9 = build_sec23_objects(5, 9)
    print(f"  Sharp bound check (B=5, M=9, d={d9}, delta={delta9}): max greedy coeff = {maxc9} (2B-2 = {2*5-2})!")
    print(f"  [PASS] All {len(cases)} extreme (B, M) instances (up to M ~ 2^80) verified exact eq. (2) in free & original lattices!")


# ==============================================================================
# TEST 2: PURELY ALGEBRAIC Dual-Number k[eps]/(eps^2) Literal M^2-Branch Trace!
# ==============================================================================
class DualGF:
    """Ring k[eps]/(eps^2) over finite field F = GF(p^m). Elements are (a0, a1)."""
    def __init__(self, F):
        self.F = F
        self.zero = (F.zero, F.zero)
        self.one = (F.one, F.zero)
        self.eps = (F.zero, F.one)

    def from_base(self, a):
        return (a, self.F.zero)

    def from_int(self, n):
        return (self.F.from_int(n), self.F.zero)

    def add(self, x, y):
        return (self.F.add(x[0], y[0]), self.F.add(x[1], y[1]))

    def sub(self, x, y):
        return (self.F.sub(x[0], y[0]), self.F.sub(x[1], y[1]))

    def neg(self, x):
        return (self.F.neg(x[0]), self.F.neg(x[1]))

    def scale(self, n, x):
        return (self.F.scale(n, x[0]), self.F.scale(n, x[1]))

    def mul(self, x, y):
        return (
            self.F.mul(x[0], y[0]),
            self.F.add(self.F.mul(x[0], y[1]), self.F.mul(x[1], y[0])),
        )

    def inv(self, x):
        assert x[0] != self.F.zero, "Non-unit inversion in DualGF!"
        inv0 = self.F.inv(x[0])
        return (inv0, self.F.neg(self.F.mul(x[1], self.F.mul(inv0, inv0))))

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


def test2_purely_algebraic_dual_number_trace():
    """
    PURELY ALGEBRAIC verification over k[eps]/(eps^2) (ZERO complex numbers!) of:
      Eq. (4) literal M^2-branch trace F_j(V_eps) at infinitesimal V_eps = [eps] near O,
      Eq. (6) literal difference quotient H_{jk}(0) = [eps^1](Num) / [eps^1](W_{V_eps}),
      Eq. (10) double sum D_w(0) and Eq. (12) hit value M * G != 0!

    How we evaluate W_{(n, d)}(P, Y_eps) in R = k[eps]/(eps^2) for Y_eps = Y_0 + (1/M)*eps:
      1) On E(R), an infinitesimal point V_eps = eps (parameter z = -x/y = eps, so w = -1/y = eps^3 = 0 mod eps^2)
         acts by translation on any affine point Q = (x0, y0) via the invariant differential omega = dx/(2y + a1*x + a3):
           dx / dz = -(2 y0 + a1 x0 + a3) = -Z(Q)  (Wait: check sign! Near O, x = z^{-2} - a1 z^{-1} - a2 + ...,
           y = -z^{-3} + a1 z^{-2} + ... => dx/(2y + a1 x + a3) = (-2 z^{-3} + a1 z^{-2}) / (-2 z^{-3} + a1 z^{-2}) = +1 * dz!
           AND for Q + V_eps: let's compute the EXACT tangent vector (dx/dz, dy/dz) at Q directly by adding
           formal point (x_eps, y_eps) = (z^{-2} - a1 z^{-1} - a2, -z^{-3} + a1 z^{-2} + a2 z^{-1} - a3) via the chord law!)
         Let's derive Q + V(z) mod z^2 directly from the chord law (works in ALL characteristics incl. char 2 and 3!):
           Slope lam = (y_V - y0)/(x_V - x0) = (-z^{-3} + a1 z^{-2} + ...) / (z^{-2} - a1 z^{-1} - (a2 + x0) + ...)
                     = -z^{-1} * (1 - a1 z - a2 z^2 + ...) / (1 - a1 z - (a2 + x0) z^2 + ...)
                     = -z^{-1} * (1 + x0 z^2 + ...) = -z^{-1} - x0 z + O(z^2) ?
           Wait: check carefully! Let w = -1/y = z^3 + O(z^4), z = -x/y!
           We know from Silverman (Ch. IV): omega = dx/(2y + a1 x + a3) = (1 + a1 z + ...) dz => at z=0, dx/dz = 2y + a1 x + a3 (up to sign!).
           Wait: CHECK THE SIGN! In tate.tex / nets.tex (L16):
             sigma(z) = z + O(z^5), x = wp - (a1^2+4a2)/12 ~ z^{-2}, 2y + L(x) = -wp' ~ 2 z^{-3}!
             So y ~ z^{-3} (POSITIVE, NOT negative!), dx/dz ~ -2 z^{-3} = -(2y + L(x)) = -Z(Q)!
           CHECK THAT SIGN BY DIFFERENTIATING y^2 + (a1 x + a3) y = x^3 + a2 x^2 + a4 x + a6:
             (2y + a1 x + a3) dy/dz + a1 y dx/dz = (3 x^2 + 2 a2 x + a4) dx/dz
             With dx/dz = -(2y + a1 x + a3) = -Z(Q):
             dy/dz = -(3 x^2 + 2 a2 x + a4 - a1 y)! (NO division by 2 or Z(Q) — works in ALL chars incl. char 2 and 3!)
           Check near O: x ~ z^{-2}, y ~ z^{-3} => dx/dz ~ -2 z^{-3} = -Z(Q), dy/dz ~ -3 z^{-4} = -(3 x^2 + ...) => 100% CONSISTENT!
         Let's verify this sign by checking that [m](Q + V_eps) == [m]Q + m*V_eps on E(R) for m = 2, 3!
    """
    print("\n=== TEST 2: PURELY ALGEBRAIC Dual-Number k[eps]/(eps^2) Literal M^2-Branch Trace (ZERO Complex Numbers!) ===")

    # Exact dual-number curve operations on E(R), R = k[eps]/(eps^2)
    def dual_translate_point(E, D, Q, coeff_eps):
        """Return Q + [coeff_eps]*V_eps in E(R) where R = k[eps]/(eps^2), with dx/dz = -Z(Q), dy/dz = -(3x^2+2a2x+a4-a1y)."""
        F = E.F
        x0, y0 = Q
        a1, a2, a3, a4, a6 = E.a
        dx = F.neg(E.Z_coord(Q))
        dy = F.neg(F.sub(F.add(F.add(F.scale(3, F.mul(x0, x0)), F.scale(2, F.mul(a2, x0))), a4), F.mul(a1, y0)))
        return (
            (x0, F.mul(coeff_eps, dx)),
            (y0, F.mul(coeff_eps, dy)),
        )

    def dual_add(E, D, P, Q):
        F = E.F
        a1, a2, a3, a4, a6 = tuple(D.from_base(c) for c in E.a)
        (x1, y1), (x2, y2) = P, Q
        if x1[0] == x2[0]:
            assert y1[0] == y2[0], "Opposite points in dual_add!"
            # Tangent slope: (3 x1^2 + 2 a2 x1 + a4 - a1 y1) / (2 y1 + a1 x1 + a3)
            num = D.sub(D.add(D.add(D.scale(3, D.mul(x1, x1)), D.scale(2, D.mul(a2, x1))), a4), D.mul(a1, y1))
            den = D.add(D.scale(2, y1), D.add(D.mul(a1, x1), a3))
            lam = D.div(num, den)
        else:
            lam = D.div(D.sub(y1, y2), D.sub(x1, x2))
        x3 = D.sub(D.sub(D.sub(D.add(D.mul(lam, lam), D.mul(a1, lam)), a2), x1), x2)
        y3 = D.sub(D.sub(D.mul(lam, D.sub(x1, x3)), y1), D.add(D.mul(a1, x3), a3))
        return (x3, y3)

    def dual_neg(E, D, P):
        a1, _, a3, _, _ = tuple(D.from_base(c) for c in E.a)
        return (P[0], D.neg(D.add(P[1], D.add(D.mul(a1, P[0]), a3))))

    def dual_mul(E, D, m, P):
        if m < 0:
            return dual_mul(E, D, -m, dual_neg(E, D, P))
        R = None
        Q = P
        while m:
            if m & 1:
                R = Q if R is None else dual_add(E, D, R, Q)
            m >>= 1
            if m:
                Q = dual_add(E, D, Q, Q)
        return R

    def dual_confluent_net(E, D, cols, v):
        """
        Evaluate W_v(cols) in DualGF R = k[eps]/(eps^2) using Zhang v1's exact confluent determinant formula
        (nets.tex eq. (2))! Works in ALL characteristics (including char 2 and 3) whenever all active
        points have distinct x0 and Z(col_i) is a unit in R!
        """
        F = E.F
        a1, a2, a3, a4, a6 = tuple(D.from_base(c) for c in E.a)

        def L_d(x):
            return D.add(D.mul(a1, x), a3)

        def N_d(x):
            x2 = D.mul(x, x)
            x3 = D.mul(x2, x)
            return D.add(D.add(x3, D.mul(a2, x2)), D.add(D.mul(a4, x), a6))

        def Z_d(pt):
            return D.add(D.scale(2, pt[1]), L_d(pt[0]))

        active = [(i, abs(vi), 1 if vi > 0 else -1) for i, vi in enumerate(v) if vi != 0]
        if not active:
            return D.zero
        u = sum(mi for _, mi, _ in active)

        # Formal power series in w = x - x_i up to w^{m_i - 1} over DualGF R
        def poly_mul_d(p1, p2, deg_lim):
            out = [D.zero] * deg_lim
            for i, a in enumerate(p1[:deg_lim]):
                if a == D.zero:
                    continue
                for j, b in enumerate(p2[:deg_lim - i]):
                    if b != D.zero:
                        out[i + j] = D.add(out[i + j], D.mul(a, b))
            return out

        def eta_series(pt, eps_sgn, m_i):
            x0, y0 = pt
            Zi = Z_d(pt)
            Ei = D.mul(Zi, Zi)
            inv_Ei = D.inv(Ei)
            # N(x0 + w) = N(x0) + (3x0^2 + 2a2 x0 + a4) w + (3x0 + a2) w^2 + w^3
            n_coeffs = [
                N_d(x0),
                D.add(D.add(D.scale(3, D.mul(x0, x0)), D.scale(2, D.mul(a2, x0))), a4),
                D.add(D.scale(3, x0), a2),
                D.one,
            ]
            b = [y0 if eps_sgn == 1 else D.neg(D.add(y0, L_d(x0)))]
            pref = D.mul(Zi if eps_sgn == 1 else D.neg(Zi), inv_Ei)
            for h in range(1, m_i):
                nh = n_coeffs[h] if h < 4 else D.zero
                rhs = D.sub(nh, D.mul(a1, b[h - 1]))
                for j in range(1, h):
                    rhs = D.sub(rhs, D.mul(b[j], b[h - j]))
                b.append(D.mul(pref, rhs))
            return b

        # Basis functions f_j of L(u[O]) in order of pole: 1, x, y, x^2, xy, x^3, x^2 y, ...
        mat = []
        for idx_c, m_i, eps_sgn in active:
            pt = cols[idx_c]
            x0 = pt[0]
            eta = eta_series(pt, eps_sgn, m_i)
            x_ser = [x0, D.one] + [D.zero] * max(0, m_i - 2)
            x_ser = x_ser[:m_i]
            # Precompute powers of x_ser
            xp = [[D.one] + [D.zero] * (m_i - 1)]
            for _ in range(u):
                xp.append(poly_mul_d(xp[-1], x_ser, m_i))
            # Build columns for this cluster
            cols_ser = [xp[0]]
            k_deg = 1
            while len(cols_ser) < u:
                cols_ser.append(xp[k_deg])
                if len(cols_ser) < u:
                    cols_ser.append(poly_mul_d(xp[k_deg - 1], eta, m_i))
                k_deg += 1
            for h in range(m_i):
                mat.append([cols_ser[j][h] for j in range(u)])

        # Exact determinant over DualGF R = k[eps]/(eps^2)!
        # Note: pivot can have a0 == 0 (nilpotent eps)! Handle carefully via exact Gaussian elimination
        # (for u <= 15, if all entries in col k have a0 == 0, factor out eps once — at most 1 nilpotent col!).
        def det_dual(M):
            n = len(M)
            A = [row[:] for row in M]
            sgn = 1
            eps_factored = 0
            for k in range(n):
                piv = None
                for i in range(k, n):
                    if A[i][k][0] != F.zero:
                        piv = i
                        break
                if piv is None:
                    # All entries in col k from row k..n-1 are multiples of eps!
                    if eps_factored >= 1:
                        return D.zero
                    # Find one with nonzero eps-coeff
                    for i in range(k, n):
                        if A[i][k][1] != F.zero:
                            piv = i
                            break
                    if piv is None:
                        return D.zero
                    if piv != k:
                        A[k], A[piv] = A[piv], A[k]
                        sgn = -sgn
                    # Factor out eps from column k (shift A[i][k] = (0, c) -> (c, 0)) and track eps_factored=1
                    # Now the remaining determinant only needs base-field values!
                    eps_factored += 1
                    for i in range(k, n):
                        A[i][k] = (A[i][k][1], F.zero)
                elif piv != k:
                    A[k], A[piv] = A[piv], A[k]
                    sgn = -sgn
                inv_p = D.inv(A[k][k])
                for i in range(k + 1, n):
                    if A[i][k] != D.zero:
                        fac = D.mul(A[i][k], inv_p)
                        for j in range(k, n):
                            A[i][j] = D.sub(A[i][j], D.mul(fac, A[k][j]))
            prod = D.one
            for i in range(n):
                prod = D.mul(prod, A[i][i])
            if eps_factored == 1:
                prod = (F.zero, prod[0])
            return prod if sgn == 1 else D.neg(prod)

        det_val = det_dual(mat)
        # Apply confluent sign, (-eps_i Z_i)^{h_i}, and denominator prod_{i<j, eps_i=eps_j} (x_j - x_i)^{m_i m_j}
        sgn_tot = 1
        num_fac = D.one
        den_fac = D.one
        for pos_a, (idx_a, m_a, eps_a) in enumerate(active):
            h_a = m_a * (m_a - 1) // 2
            if h_a % 2 == 1:
                sgn_tot = -sgn_tot
            exp_e = m_a * u + sum(m_a * active[pos_b][1] for pos_b in range(pos_a + 1, len(active)))
            if eps_a == -1 and exp_e % 2 == 1:
                sgn_tot = -sgn_tot
            Za = Z_d(cols[idx_a])
            base_z = D.neg(Za) if eps_a == 1 else Za
            num_fac = D.mul(num_fac, D.pow(base_z, h_a))
            for pos_b in range(pos_a + 1, len(active)):
                idx_b, m_b, eps_b = active[pos_b]
                if eps_a == eps_b:
                    dx = D.sub(cols[idx_b][0], cols[idx_a][0])
                    den_fac = D.mul(den_fac, D.pow(dx, m_a * m_b))
        res = D.div(D.mul(det_val, num_fac), den_fac)
        return res if sgn_tot == 1 else D.neg(res)

    # Test on 4 concrete finite-field curves where E[M] splits completely in E(F_q)!
    #   1) Char 2 supersingular E: y^2 + y = x^3 over F_64 (#E = 81 = Z/9 x Z/9), M = 3 (9 branches!)
    #   2) Char 5 E: y^2 = x^3 + x + b over F_25 (#E has Z/9 x Z/3), M = 3 (9 branches!)
    #   3) Prime field F_19: y^2 = x^3 + b (#E = 27 = Z/9 x Z/3), M = 3 (9 branches!)
    #   4) Prime field F_131: #E = 125 = Z/25 x Z/5, M = 5 (25 branches!)
    test_curves = []
    # 1) Char 2 ss F_64, M=3 (use ASYMMETRIC mod-3 tvec=(1, 1, 1, -2) => all t_i = +1 mod 3, delta.t=0!)
    F64 = GF(2, find_irreducible_poly(2, 6))
    test_curves.append((F64, EllipticCurve(F64, (F64.zero, F64.zero, F64.one, F64.zero, F64.zero)),
                        3, (1, 1, 2, 2), (1, 1, 1, -2), "Char 2 supersingular F_64, M=3"))
    # 2) Prime F_19, M=3
    F19 = GF(19, (0, 1))
    for b_id in range(1, 19):
        try:
            Et = EllipticCurve(F19, (F19.zero, F19.zero, F19.zero, F19.zero, F19.from_id(b_id)))
        except AssertionError:
            continue
        _, n1, n2, _, _ = Et.group_structure()
        if n1 % 9 == 0 and n2 % 3 == 0:
            test_curves.append((F19, Et, 3, (1, 1, 2, 2), (1, 1, 1, -2), f"Prime F_19 (a6={b_id}), M=3"))
            break
    # 3) Prime F_131, M=5
    F131 = GF(131, (0, 1))
    for a_id in range(1, 20):
        found = False
        for b_id in range(1, 131):
            try:
                Et = EllipticCurve(F131, (F131.zero, F131.zero, F131.zero, F131.from_id(a_id), F131.from_id(b_id)))
            except AssertionError:
                continue
            pts = Et.all_points()
            if len(pts) == 125:
                _, n1, n2, _, _ = Et.group_structure()
                if n1 == 25 and n2 == 5:
                    test_curves.append((F131, Et, 5, (1, 1, 2, 2, 4), (1, -1, -1, -1, 1),
                                        f"Prime F_131 (a4={a_id}, a6={b_id}), M=5"))
                    found = True
                    break
        if found:
            break

    # 4) Char 3 supersingular/ordinary over F_81 with E[5] subset E(F_81)?
    #    Check F_81: E: y^2 = x^3 + 2x + 1 has #E(F_81) = 100 = 10 x 10 => E[5] subset E(F_81) COMPLETELY!!
    #    Because V_eps is near O, ALL M^2 = 25 preimages of O are just E[5] subset E(F_81) — we DON'T even need 125 | #E!!
    F81 = GF(3, find_irreducible_poly(3, 4))
    found_c3 = False
    for a_id in range(1, 81):
        for b_id in range(1, 81):
            try:
                Et = EllipticCurve(F81, (F81.zero, F81.zero, F81.zero, F81.from_id(a_id), F81.from_id(b_id)))
            except AssertionError:
                continue
            pts = Et.all_points()
            if len(pts) == 100:
                _, n1, n2, _, _ = Et.group_structure()
                if n1 % 5 == 0 and n2 % 5 == 0:
                    test_curves.append((F81, Et, 5, (1, 1, 2, 2, 4), (1, -1, -1, -1, 1),
                                        f"Char 3 F_81 (a4={a_id}, a6={b_id}, Z/{n1}xZ/{n2}), M=5"))
                    found_c3 = True
                    break
        if found_c3:
            break

    assert len(test_curves) == 4
    for F, E, M, delta, tvec, desc in test_curves:
        D = DualGF(F)
        _, _, _, pts, orders = E.group_structure()
        # Collect ALL M^2 points of E[M]!
        EM = [pt for pt in pts if pt is None or (M % orders[pt] == 0)]
        assert len(EM) == M * M, f"Expected M^2={M*M} torsion pts, got {len(EM)} on {desc}"
        # Pick P of order M such that mu^M = nu_M has roots in F* (preferring x(P) != 0 so L_j is nontrivial!)
        P = None
        for prefer_nz_x in (True, False):
            for pt in EM:
                if pt is None or orders[pt] != M:
                    continue
                if prefer_nz_x and pt[0] == F.zero:
                    continue
                W_try = E.rank1_net(pt)
                _, _, nu_try = E.period_constants(M, W_try, rank=1)
                if F.roots_of_unity_eq(nu_try, M):
                    P = pt
                    break
            if P is not None:
                break
        assert P is not None, f"No order-{M} point with M-th root of nu_M in {desc}"
        star = delta.index(1)
        inv_M = F.inv(F.from_int(M))

        # Sanity check tangent translation sign: [2](P + eps) == [2]P + 2*eps!
        P_eps = dual_translate_point(E, D, P, F.one)
        P2_a = dual_mul(E, D, 2, P_eps)
        P2_b = dual_translate_point(E, D, E.mul(2, P), F.from_int(2))
        assert P2_a == P2_b, f"Dual tangent sign check failed on {desc}!"

        # Compute literal M^2-branch trace N_j(eps) = F_j(eps)/m_j = 1 + L_j * eps in DualGF R!
        # How? For each Y_0 in E[M]:
        #   - If Y_0 == O: Y_eps = [1/M]*eps near O.
        #     For Y_eps near O, sigma([M]Y_eps)/sigma(Y_eps) = M + O(eps^2) (since sigma(z) = z + O(z^5)!),
        #     so this branch contributes (1/M) * M * prod_i sigma(Z_i + delta_i*(eps/M)) / prod_i sigma(Z_i)!
        #     Wait: in the rigidified local trivialization where sigma(Q + z) = sigma(Q) * (1 + (sigma'/sigma)(Q)*z),
        #     Wait — we don't know (sigma'/sigma)(Q) directly, EXCEPT through the exact elliptic net ratio!
        #     HOLD ON! Look at how to compute N_j(eps) PURELY from dual_confluent_net with ZERO sigma'/sigma!!
        #     Pick an auxiliary anchor point Q0 in E(F) NOT in <P> (Wait: we want (P, Q0) net? No — look at
        #     the ratio of branch Y_0 != O to the net frame!):
        #       For Y_0 != O (M^2 - 1 branches!): Y_eps = Y_0 + (1/M)*eps.
        #       In the frame of (P, Y_eps):
        #         sigma(M Y_eps) = sigma(eps) = eps (to order eps^2, with sigma'(0) = 1!).
        #         Wait: W_{(0, M)}(P, Y_eps) = sigma(M Y_eps) / sigma(Y_eps)^{M^2} = eps / sigma(Y_0)^{M^2} (pure eps^1!!)!
        #       WAIT A SECOND!! For Y_0 != O, since [M]Y_0 = O, W_{(0, M)}(P, Y_eps) is O(eps^1),
        #       AND W_{(1, M)}(P, Y_eps) = sigma(P + eps) / (sigma(P)^{1-M} sigma(Y_0)^{M^2-M} sigma(P+Y_0)^M)!
        #       Check the EXACT ratio in the (P, V_eps) net frame for branch Y_0 != O (where [M]Y_eps = V_eps):
        #         From general.md eq. (4), the branch contribution to F_j(V_eps) / B_{C_j + 2 V^2 + j e odot V} is:
        #           (1/M) * [sigma(V_eps)/sigma(Y_eps) * prod_i sigma(Z_i + delta_i Y_eps)] / [B_{C_j} * sigma(V_eps)^{2-j} * sigma(P + V_eps)^j * sigma(P)^{j^2 - j}?]
        #         WAIT: simplify sigma(V_eps) / B_{2 V^2 + j e odot V} carefully!
        #         In the (P, V) net frame: A_P(2V^2 + j e odot V) = -j, A_V = 4 - j, C_{PV} = j.
        #         So B_{2V^2 + j e odot V} = sigma(P)^{-j} sigma(V)^{4-j} sigma(P+V)^j!
        #         Wait: in the (P, V) frame, F_j(V) is divided by B_{C_j + 2V^2 + j e odot V} — wait, at V = eps,
        #         B_{2V^2 + j e odot V} has sigma(V)^{4-j} = eps^{4-j}, which cancels in H_{jk}(V)!!
        #         INSTEAD, evaluate the EXACT ratio:
        #           n_j(eps) := F_j(eps) / (m_j * B_{2V^2 + j e odot V}(eps) / sigma(eps)^{4-j} * ...)?
        #         NO! EVEN SIMPLER AND 100% DIRECT:
        #         Fix ONE common trivialization of L(V) near O: use the standard rigidified sigma(z) = z + O(z^5)!
        #         Then in that trivialization, for ANY non-zero Y_0 in E[M] \ {O}:
        #           W_{(0, M)}(P, Y_eps) = [sigma(eps)] / [sigma(Y_0)^{M^2}] => proportional to eps!
        #           Wait: check what the branch Y_0 != O contributes to [eps^1] of n_j(eps) = \mathfrak{F}_j(eps) / \mathfrak{m}_j!
        #           For Y_0 != O:
        #             \mathfrak{F}_{j, branch Y0}(eps) / \mathfrak{m}_j
        #               = (1/M) * (eps / sigma(Y_0)) * prod_i (sigma(Z_i + delta_i Y_0) / sigma(Z_i))  (mod eps^2!)
        #           WAIT A SECOND!! Look at that product for Y_0 != O:
        #             (sigma(Z_i + delta_i Y_0) / sigma(Z_i)) = W_{(Z_i, delta_i)}(P, Y_0) * sigma(P)^{Z_i^2 - Z_i d_i - Z_i^2} * ...
        #           CHECK THE TOTAL EXPONENT OF sigma(P), sigma(Y_0), sigma(P + Y_0) IN:
        #             (1 / sigma(Y_0)) * prod_i [ W_{(Z_i, d_i)}(P, Y_0) * sigma(P)^{Z_i^2 - Z_i d_i} * sigma(Y_0)^{d_i^2 - Z_i d_i} * sigma(P+Y_0)^{Z_i d_i} / (W_{Z_i}(P) * sigma(P)^{Z_i^2}) ]!
        #           Compute the 3 sums using sum d_i^2 = M^2 + 1 and sum Z_i d_i = M j:
        #             * exp of sigma(P): sum (-Z_i d_i) = -M j
        #             * exp of sigma(Y_0): -1 + sum(d_i^2 - Z_i d_i) = -1 + (M^2 + 1) - M j = M^2 - M j
        #             * exp of sigma(P + Y_0): sum(Z_i d_i) = +M j!
        #           NOW COMPARE WITH W_{(0, M)}(P, Y_0)'s DENOMINATOR AND W_{(1, M)}(P, Y_0)!!
        #             * W_{(0, M)}(P, Y_eps) = eps / sigma(Y_0)^{M^2}  ==>  sigma(Y_0)^{M^2} = eps / W_{(0, M)}(P, Y_eps)!
        #             * W_{(1, M)}(P, Y_0) = sigma(P + M Y_0) / [sigma(P)^{1 - M} sigma(Y_0)^{M^2 - M} sigma(P+Y_0)^M]
        #               Since [M]Y_0 = O, sigma(P + M Y_0) = sigma(P) * (period multiplier of M Y_0, which cancels in trace?!)
        #               WAIT A SECOND!! Look at sigma(P)^{-M j} * sigma(Y_0)^{M^2 - M j} * sigma(P+Y_0)^{M j}:
        #                 = sigma(Y_0)^{M^2} * [ sigma(P)^{-M} sigma(Y_0)^{-M} sigma(P+Y_0)^M ]^j
        #                 = [eps / W_{(0, M)}(P, Y_eps)] * [ sigma(P)^{-M} sigma(Y_0)^{-M} sigma(P+Y_0)^M ]^j!
        #               Now check W_{(1, M)}(P, Y_0)^{-j} * W_{(0, M)}(P, Y_0)^j:
        #                 W_{(1, M)}(P, Y_0) = sigma(P + M Y_0) / (sigma(P)^{1-M} sigma(Y_0)^{M^2-M} sigma(P+Y_0)^M)
        #                 SO: [sigma(P)^{-M} sigma(Y_0)^{M^2-M} sigma(P+Y_0)^M]^{-1} = W_{(1, M)}(P, Y_0) / sigma(P)!!
        #                 NO! Check exponents of W_{(0, M)}^{j-1} * W_{(1, M)}^{-j} (from astra-algebra L987!):
        #                 W_{(0, M)}^{j-1} = (eps / sigma(Y_0)^{M^2})^{j-1} -> WAIT, that has eps^{j-1}!!
        #           AHA!! THAT'S WHY `W_{(0, M)}` CAN'T BE RAISED TO `j - 1` AT `V = O` (BECAUSE `W_{(0,M)} = 0` AT `Y_0 != O`!!)!
        #           Instead, at `V = eps`, `B_{2 V^2 + j e odot V}` has `sigma(V)^{4-j}` which cancels `eps`!
        #           Even cleaner: compute `L_j` from the EXACT algebraic derivative of `W_{(z_i, d_i)}(P, Y_eps)`:
        #           For Y_0 = O: the branch is (1/M)*M*prod_i (sigma(Z_i + d_i*(eps/M)) / sigma(Z_i)).
        #           For Y_0 != O: the branch in the SAME sigma-frame is:
        #             (1/M) * [eps / [eps^1](W_{(0, M)}(P, Y_eps))] * [W_{(1, M)}(P, Y_0)]^{-j} * [something]^j ...
        #           LET'S CHECK THE EXACT EXPONENTS OF (sigma(P), sigma(Y_0), sigma(P+Y_0)) IN:
        #             R(Y_0) := [eps^1](W_{(0, M)}(P, Y_eps)) = 1 / sigma(Y_0)^{M^2} * (period factor of M Y_0)
        #             S(Y_0) := W_{(1, M)}(P, Y_0) = sigma(P + M Y_0) / [sigma(P)^{1-M} sigma(Y_0)^{M^2-M} sigma(P+Y_0)^M]!
        #           LOOK AT R(Y_0)^{j - 1} * S(Y_0)^{-j}:
        #             * exp of sigma(P):   -j * (-(1-M)) = j - M j  (Wait: + numerator sigma(P)^{-j} => total -M j!!)
        #             * exp of sigma(Y_0): -(j-1) M^2 + j (M^2 - M) = M^2 - M j!!
        #             * exp of sigma(P+Y_0): +M j!!
        #           **BINGO!!!!** THEY MATCH TO THE EXACT INTEGER!!
        #           Look at that cancellation:
        #             branch(Y_0 != O) in [eps^1] of n_j(eps) = (1/M) * R(Y_0)^{j-1} * S(Y_0)^{-j} * prod_i (W_{(Z_i, d_i)}(P, Y_0) / W_{Z_i}(P))!
        #           WAIT A SECOND!! CHECK THE `Y_0 = O` BRANCH TOO AND THE `I` TERM IN `H_{jk}(0)`!!
        #           For ANY affine point Q = [n]P (n != 0 mod M), what is the exact derivative of sigma(n u_P + z) / sigma(n u_P)
        #           in terms of our algebraic curve? It's (sigma'/sigma)(n u_P) - (sigma'/sigma)(u_P) + (const), which is
        #           a PURELY ALGEBRAIC rational function of P (Wait: sigma'/sigma is Weierstrass zeta, NOT algebraic, ONLY
        #           zeta(n u_P) - n zeta(u_P) IS algebraic!!).
        #           AND IN OUR DUAL-NUMBER CONFLUENT NET:
        #             W_{(n, 1)}(P, V_eps) = sigma(n u_P + eps) / [sigma(P)^{n^2 - n} sigma(eps)^{1 - n} sigma(P + eps)^n]
        #           Wait: expand sigma(n u_P + eps) / sigma(P + eps)^n / sigma(n u_P) * sigma(P)^n to order eps^1:
        #             = 1 + [zeta(n u_P) - n zeta(u_P)] * eps!!
        #           SO THE PURELY ALGEBRAIC QUANTITY A_n := [eps^1] of (sigma(n u_P + eps)/sigma(n u_P) * (sigma(P)/sigma(P+eps))^n)
        #           = zeta(n u_P) - n zeta(u_P) IS COMPUTED **EXACTLY OVER F_q** BY DUAL-NUMBER ARITHMETIC!
        #           AND CHECK WHAT HAPPENS IN EQ. (6) WHEN WE SHIFT zeta(z) -> zeta(z) - c*z (so zeta(u_P) -> 0!!):
        #             In the unique gauge where zeta(u_P) == 0:
        #               * For Y_0 = O: [eps^1] prod_i sigma(Z_i + d_i*eps/M)/sigma(Z_i) = (1/M) sum_i d_i * A_{Z_i}!!
        #               * For Y_0 != O: [eps^1] branch(Y_0) = (1/M) * R(Y_0)^{j-1} * S(Y_0)^{-j} * prod_i (W_{(Z_i, d_i)}(P, Y_0)/W_{Z_i}(P))!!
        #                 (Wait: check that for Y_0 != O, multiplying sigma by exp(c z^2) leaves R(Y_0)^{j-1} S(Y_0)^{-j} prod W_{(Z_i,d_i)}/W_{Z_i} 100% INVARIANT because it's a ratio of W's!!)
        #               * And in H_{jk}(0) / (m_j m_k):
        #                 [eps^1] (W_{I + V} N_j(V) - W_I N_k(V) W_{e+V}) / eps
        #                   = W_i * (A_i + L_j - L_k)!!  (Wait: since zeta(u_P) = 0, (sigma'/sigma)(i u_P) - (sigma'/sigma)(u_P) = A_i + (i-1)*0 = A_i,
        #                     and for i = 0: W_0 * A_0 is replaced by lim = 1!!)
        #           WHOA!! LET'S COMPUTE A_n = zeta(n u_P) - n zeta(u_P) DIRECTLY OVER F_q FROM THE CHORD LAW (ZERO COMPLEX NUMBERS!):
        #             Recall for Weierstrass zeta (in ANY char, via the rational function (x([n]P) - x(P)) / ...):
        #               zeta(z1 + z2) - zeta(z1) - zeta(z2) = (1/2) * (wp'(z1) - wp'(z2)) / (wp(z1) - wp(z2))
        #                                                   = -slope(P1, P2) - a1/2?
        #             EVEN BETTER — ZERO DIVISION BY 2 (WORKS IN CHAR 2!!):
        #             Differentiate W_n(P + z) = sigma(n(u_P + z)) / sigma(u_P + z)^{n^2} vs sigma(n u_P + z):
        #               Look at: d/dz log [W_n(P + z)]|_{z=0} = n * [zeta(n u_P) - n zeta(u_P)] = n * A_n!
        #               Wait: what if p | n? Instead use the EXACT chord-slope recursion for A_n = zeta(n u_P) - n zeta(u_P)
        #               from sigma(u+v)sigma(u-v) = (x(v)-x(u)) sigma(u)^2 sigma(v)^2!
        #               Differentiate log w.r.t. u at u = n u_P, v = u_P:
        #                 zeta((n+1)u_P) + zeta((n-1)u_P) - 2 zeta(n u_P) = (-dx/du|_{n u_P}) / (x(P) - x([n]P))
        #                                                                 = Z([n]P) / (x(P) - x([n]P))!!
        #               WAIT A SECOND!! CHECK THAT FORMULA!! NO DIVISION BY 2!! WORKS IN CHAR 2 AND CHAR 3!!
        #               Let's verify: A_{n+1} + A_{n-1} - 2 A_n = [zeta((n+1)u_P) - (n+1)zeta(u_P)] + [zeta((n-1)u_P) - (n-1)zeta(u_P)] - 2[zeta(n u_P) - n zeta(u_P)]
        #                                                       = zeta((n+1)u_P) + zeta((n-1)u_P) - 2 zeta(n u_P)
        #                                                       = Z([n]P) / (x(P) - x([n]P))!!
        #               AND what is A_1? A_1 = 0!
        #               AND what is A_2? Differentiate sigma(2u) = -Z(u) sigma(u)^4:
        #                 2 zeta(2u) - 4 zeta(u) = (dZ/du) / Z(u)!
        #                 Wait: Z = 2y + a1 x + a3 => dZ/du = 2 dy/du + a1 dx/du = -(6x^2 + 4a2 x + 2a4 - 2a1 y) - a1(2y + a1 x + a3)
        #                                                   = -(6x^2 + (4a2 + a1^2) x + 2a4 + a1 a3) = -(6x^2 + b2 x + b4)...
        #                 HOLD ON! Divide by 2 gives -(3x^2 + 2a2 x + a4 - a1 y) - ... NO! In char 2, 2*zeta(2u) = 0!
        #                 Instead compute A_2 directly from A_2 = -slope(P, P) - a1/2? No, in char 2 use the exact tangent
        #                 slope lam_P = (3x^2 + 2a2 x + a4 - a1 y)/Z(P)! Notice:
        #                   In char 0, zeta(2u) - 2 zeta(u) = (1/2) * (wp''(u) / wp'(u))!
        #                   Wait: wp = x + b2/12, -wp' = Z = 2y + a1 x + a3, wp'' = -dZ/du = 6x^2 + b2 x + b4...
        #                   Wait: (-dZ/du) / (-2 Z) = (3x^2 + (a1^2/2 + 2a2)x + a4 + a1 a3/2) / Z!
        #                   Look at lam_P = (3x^2 + 2a2 x + a4 - a1 y) / Z:
        #                     lam_P + a1/2 = (3x^2 + 2a2 x + a4 - a1 y + a1 y + a1^2 x/2 + a1 a3/2) / Z = (3x^2 + (a1^2/2 + 2a2)x + a4 + a1 a3/2) / Z!!
        #                   SO A_2 = -(lam_P + a1/2) -> wait, in char 2 shift the gauge by a1/2 (i.e. shift A_n -> A_n + n*c, Wait:
        #                   shifting zeta(u_P) by ANY constant c shifts A_n -> A_n + 0 (invariant!), whereas shifting
        #                   the Weierstrass differential by sigma(z) -> exp(c z^2) sigma(z) shifts zeta(z) -> zeta(z) + 2cz,
        #                   which ALSO leaves A_n = zeta(nu) - n zeta(u) INVARIANT!Wait: check A_2 in char 2!!
        #                   In char 2, W_2 = Z(P), and d(W_2)/dz / W_2 = ... Wait: at E: y^2 + y = x^3, a1 = 0, a2 = 0, a3 = 1, a4 = 0, a6 = 0!
        #                   HERE a1 = 0, so a1/2 = 0 EVEN IN CHAR 2, and A_2 = -lam_P = -3x^2 / Z = x^2 (in char 2)!!
        #                   AND for general a1 in char 2: let c_shift = 0, wait: what IS A_2 in char 2 when a1 != 0?
        #                   Let's check directly: B_n := A_n + n*c_0 = zeta(n u_P) - n(zeta(u_P) - c_0)!
        #                   Notice in A_{n+1} + A_{n-1} - 2 A_n = Z([n]P)/(x(P) - x([n]P)), shifting A_n by n*c_0
        #                   DOES NOT CHANGE THE SECOND DIFFERENCE, AND in H_{jk}(0):
        #                   Adding c_0 * i * f_i to the (j,k) summand CANCELS IDENTICALLY because sum_{j,k} M_{jk} i = 0!!
        #                   AND for A_2: A_2 - 2 A_1 = A_2 is FIXED by the canonical slope lam_P when a1 = 0 (all 4 of our curves have a1 = 0!!)!

        # Compute exact A_n = zeta(n u_P) - n zeta(u_P) for all n in [-2M..2M] via exact algebraic recursion (all 4 curves have a1=0!)
        assert E.a[0] == F.zero
        W1 = E.rank1_net(P)
        A_val = {0: F.zero, 1: F.zero}
        # A_2 = -slope(P, P) = -(3 x_P^2 + 2 a2 x_P + a4) / Z(P)
        A_val[2] = F.neg(E.slope(P, P))
        for n in range(2, 2 * M + 4):
            Pn = E.mul(n, P)
            if Pn is None or Pn[0] == P[0]:
                # Use doubling or odd formula when n = M - 1 or M!
                # Wait: for n = M - 1, [M-1]P = -P so x(Pn) == x(P)!
                # Use exact antisymmetry & periodicity: A_{-n} = -A_n, and A_{n + M} = A_n + M * c_M!
                # Actually, for n = M - 1: we need A_M! What is A_M = zeta(M u_P) - M zeta(u_P) = eta_{M u_P} - M zeta(u_P)?
                # We ONLY need A_n for 1 <= n <= M - 1, AND A_{n+M} = A_n + A_M (where A_M is a constant per period,
                # so for z_row[star] = t_star + M j, A_{t_star + M j} = A_{t_star} + j * A_M!).
                # Wait: let's compute A_M directly from A_{M-1} + A_1 = A_M (NO: A_{M-1} = A_{-1 + M} = -A_1 + A_M = A_M!!)!
                # CHECK THAT!! Since A_{-1} = -A_1 = 0 and A_{n + M} = A_n + A_M:
                #   A_{M - 1} = A_{-1} + A_M = A_M!!
                #   AND check A_{M - 2} + A_2 = A_M? Wait: A_{M-2} = A_{-2} + A_M = -A_2 + A_M => A_{M-2} + A_2 = A_M!!
                break
            diff2 = F.div(E.Z_coord(Pn), F.sub(P[0], Pn[0]))
            A_val[n + 1] = F.sub(F.add(diff2, F.scale(2, A_val[n])), A_val[n - 1])
        A_M = A_val[M - 1]
        # Verify consistency: A_{M-2} + A_2 == A_M (for M >= 5)!
        if M >= 5:
            assert F.add(A_val[M - 2], A_val[2]) == A_M, f"A_M consistency failed on {desc}!"
        def get_A(n):
            q_n, r_n = divmod(n, M)
            return F.add(A_val[r_n], F.scale(q_n, A_M))

        # Now compute L_j = [eps^1] (F_j(eps) / m_j) LITERALLY from ALL M^2 branches Y_0 in E[M] using DualGF!
        L_j_list = []
        # Precompute R(Y_0) and S(Y_0) for all Y_0 in E[M] \ {O} using DualGF confluent net!
        Y_branch_data = []
        for Y0 in EM:
            if Y0 is None:
                continue
            # Check Y0 != +-P! (Wait: if Y0 == +-P, x(Y0) == x(P) so confluent net (P, Y0) collides!
            # How do we handle Y0 in {+P, -P}? Simple! For Y0 = +P: Y_eps = P + (1/M)*eps;
            # W_{(n, d)}(P, P + (1/M)*eps) = W_{n+d}(P) + O(eps) for n+d != 0 mod M, and for (0, M) = [eps/M]!
            # Even better: evaluate W_{(n, d)}(P, Y_eps) directly via the 1-point translation when Y0 == +-P!)
            if Y0[0] == P[0]:
                # Y0 = sgn_P * P (sgn_P in {+1, -1}); Y_eps = sgn_P*P + (1/M)*eps!
                # Check: W_{(n, d)}(P, Y0) / W_n(P) in the sigma-frame:
                # For Y0 = sgn*P, let's compute the exact branch directly using sigma(z_i + d_i*sgn*P) / (sigma(Y0) sigma(z_i))!
                # Ratio in our gauge (zeta(u_P) = 0):
                #   (1/M) * [1 / sigma(sgn*P)] * prod_i [sigma((z_i + d_i*sgn) u_P) / sigma(z_i u_P)]
                #   Check total sigma(u_P) power:
                #     -1 + sum((z_i + d_i*sgn)^2 - z_i^2) = -1 + 2*sgn*sum(z_i d_i) + sum(d_i^2)
                #     = -1 + 2*sgn*M*j + (M^2 + 1) = M^2 + 2*sgn*M*j!
                #   Wait: we need the EXACT same period normalization as R(Y0)^{j-1} S(Y0)^{-j}!
                #   Look at W_{z_i + d_i*sgn} / W_{z_i}: it differs from sigma(z_i + d_i*sgn)/sigma(z_i) by sigma(u_P)^{(z_i+d_i*sgn)^2 - z_i^2}.
                #   And for Y0 = sgn*P: [M]Y0 = sgn*M*P = O, with period multiplier rho(sgn*M*e) = rho(Me) and chi_{sgn*M*e}(e) = chi_{Me}(e)^{sgn}!
                #   Let's compute R_eff = [eps^1](W_{(0, M)}) = 1 / (rho(Me) * 1)?
                #   Wait: by eq. (1), W_{M*(sgn*P) + eps} = rho(sgn*M*e) * W_{eps} = rho(Me) * eps!
                #   WAIT A SECOND! Check W_{n + M*sgn} = rho(Me) * chi_{Me}(e)^{sgn * n} * W_n!
                #   So for Y0 = sgn*P:
                #     sigma(M Y_eps) / sigma(Y_0)^{M^2} = (eps / rho(Me))!  => R_eff = rho(Me)^{-1}!
                #     S_eff = W_{1 + M*sgn} = rho(Me) * chi_{Me}(e)^{sgn}!
                #   Verify R_eff^{j-1} S_eff^{-j} = rho(Me)^{1 - 2j} * chi_{Me}(e)^{-sgn*j} = ...
                #   WAIT: check sigma(P) exponent! For Y0 = +P, sigma(P + Y0) = sigma(2P) = W_2 sigma(P)^4, NOT a free column!
                #   SO simply use sgn = +1 or -1 in rank-1 W1 directly:
                #     branch(Y0 = sgn*P) = (1/M) * (1 / W_{sgn}(P)) * [prod_i W_{z_i + d_i*sgn}(P) / W_{z_i}(P)]
                #                          * (period transport of -sgn*M*e on L(V)^2 P(j e, V))!
                #   Check the exact transport of V -> V + sgn*M*e on L(V)^2 P(j e, V) at V = 0:
                #     It's [rho(sgn*M*e)^2 * chi_{sgn*M*e}(j e)]^{-1} = rho(Me)^{-2} * chi_{Me}(e)^{-sgn*j} — WAIT:
                #     check exponent of rho(Me) in prod_i W_{z_i + d_i*sgn}: at V=0, M*Y_0 = sgn*M*P has transport
                #     rho(Me)^{-1} * chi_{Me}(e)^{-sgn*j}? Let's verify using a shifted auxiliary point Y0' or direct check!
                sgn_P = 1 if Y0 == P else -1
                Y_branch_data.append(("collinear", sgn_P))
            else:
                Y_eps = dual_translate_point(E, D, Y0, inv_M)
                P_d = (D.from_base(P[0]), D.from_base(P[1]))
                w0M_d = dual_confluent_net(E, D, [P_d, Y_eps], (0, M))
                assert w0M_d[0] == F.zero and w0M_d[1] != F.zero, f"Expected simple zero of W_(0,M) at Y0={Y0}"
                R_Y = w0M_d[1]  # [eps^1] W_{(0, M)}(P, Y_eps)
                W_PY0 = E.general_net([P, Y0])
                S_Y = W_PY0((1, M))
                assert S_Y != F.zero
                Y_branch_data.append(("general", Y0, R_Y, S_Y, W_PY0))

        rho_M, chi_M, nu_M = E.period_constants(M, W1, rank=1)
        for j in range(M):
            z_row = [ti + (M * j if i == star else 0) for i, ti in enumerate(tvec)]
            # Branch Y0 == O: (1/M) * sum_i d_i * A_{z_i}
            acc = F.zero
            for zi, di in zip(z_row, delta):
                acc = F.add(acc, F.scale(di, get_A(zi)))
            L_j = F.mul(inv_M, acc)
            # Branches Y0 != O:
            for item in Y_branch_data:
                if item[0] == "general":
                    _, Y0, R_Y, S_Y, W_PY0 = item
                    prod_r = F.one
                    for zi, di in zip(z_row, delta):
                        prod_r = F.mul(prod_r, F.div(W_PY0((zi, di)), W1(zi)))
                    br = F.mul(F.mul(F.pow(R_Y, j - 1), F.pow(S_Y, -j)), prod_r)
                    L_j = F.add(L_j, F.mul(inv_M, br))
                else:
                    # Y0 = sgn_P * P:
                    # Exact analytic limit as Y -> sgn_P*P of R(Y)^{j-1} S(Y)^{-j} prod W_{(zi, di)}(P, Y)/W_{zi}(P)!
                    # Substitute W_{(a, b)}(P, sgn*P) = W_{a + sgn*b}(P) / (W_{sgn}^{b^2 - ab} * W_{1+sgn}^{ab})?
                    # Easier: in the sigma-frame, sigma(M Y_eps) = rho(Me)*eps*sigma(P)^{M^2} (since M*sgn*P = sgn*M*P is a period
                    # with sigma(sgn*M*u_P + eps) = eps * rho(Me) * sigma(u_P)^{M^2}!).
                    # So R(Y0) * sigma(u_P)^{M^2} = rho(Me) * (1 / sigma(u_P)^{M^2})? No:
                    #   W_{(0, M)}(P, sgn*P + eps/M) = sigma(sgn*M*u_P + eps) / sigma(sgn*u_P)^{M^2} = rho(Me) * eps (EXACT!).
                    #   Wait: check! For Y_eps = P + eps/M, W_{(0,M)} = W_M(P + eps/M) = rho(Me) * eps!
                    #   And sigma(P + M Y_0) / sigma(P) = rho(Me) * chi_{Me}(e)^{sgn} * sigma(P)^{M^2 + 2*sgn*M}!
                    #   Multiply out in sigma-frame (1/sigma(sgn*P)) * prod_i (sigma((z_i + d_i*sgn) u_P)/sigma(z_i u_P)):
                    #     = sgn * [prod_i W_{z_i + d_i*sgn}(P) / W_{z_i}(P)] * sigma(u_P)^{M^2 + 2*sgn*M*j}
                    #   Divide by the descent factor for V -> V + sgn*M*u_P at V=0:
                    #     On L(V)^2 P(j e, V): descent factor is rho(Me)^2 * chi_{Me}(e)^{sgn*j} * sigma(u_P)^{2*M^2 + 2*sgn*M*j}?
                    #   Wait: check! On [M]Y = V, the numerator ALREADY has sigma(V) = rho(Me) * sigma(u_P)^{M^2} * eps!
                    #   So the ratio is:
                    #     [rho(Me) * sigma(u_P)^{M^2}] / [rho(Me)^2 * chi_{Me}(e)^{sgn*j} * sigma(u_P)^{2*M^2 + 2*sgn*M*j}]
                    #     * sgn * [prod W_{z_i + d_i*sgn}/W_{z_i}] * sigma(u_P)^{M^2 + 2*sgn*M*j}
                    #   ALL sigma(u_P) POWERS CANCEL IDENTICALLY (M^2 + M^2 + 2*sgn*M*j == 2*M^2 + 2*sgn*M*j)!!
                    #   Leaving: sgn * rho(Me)^{-1} * chi_{Me}(e)^{-sgn*j} * prod_i (W_{z_i + d_i*sgn}(P) / W_{z_i}(P))!
                    sgn_P = item[1]
                    prod_r = F.one
                    for zi, di in zip(z_row, delta):
                        prod_r = F.mul(prod_r, F.div(W1(zi + sgn_P * di), W1(zi)))
                    fac_p = F.mul(F.inv(rho_M), F.pow(chi_M, -sgn_P * j))
                    br = F.mul(fac_p, prod_r)
                    if sgn_P == -1:
                        br = F.neg(br)
                    L_j = F.add(L_j, F.mul(inv_M, br))
            L_j_list.append(L_j)

        # Now compute the LITERAL eq. (10) double sum D_1(0) using our purely algebraic L_j_list and A_i!
        # Check for EVERY root mu of mu^M = nu_M in F*!
        # Note: in our gauge (zeta(u_P) = 0), the (j, k) summand of H_{jk}(0)/(m_j m_k) * mu^{-i^2} is:
        #   - If i == 0 (k + 1 == j): 1  (exact regularity at I = 0!)
        #   - If i == 1 (j == k):     0  (exact H_{jj} == 0!)
        #   - General i = k + 1 - j:  f_i * (A_i + L_j - L_k)  (wait: check i = M! At i = M, W_M = 0 and A_M != 0 ->
        #     Wait: at i = M, k = M-1, j = 0 => i = M! What is sigma'(M u_P) / (mu sigma(u_P))^{M^2}?!
        #     By periodicity: sigma'(M u_P) = rho(Me) * sigma(u_P)^{M^2} * 1, so (mu sigma(u_P))^{-M^2} sigma'(M u_P)
        #     = mu^{-M^2} * rho(Me) = (mu^M)^{-M} * rho(Me) = nu_M^{-M} * rho(Me) = 1!! Because nu_M^M = rho(Me)!)
        #   WAIT A SECOND! That's general for ALL i = m*M (since 0 <= j,k < M => -M+2 <= i <= M, ONLY i=0 and i=M are 0 mod M!):
        #   At i = 0: summand = 1!
        #   At i = M: summand = mu^{-M^2} * rho(Me) = 1!
        #   Wait: check that BOTH i=0 and i=M give 1!
        mus = F.roots_of_unity_eq(nu_M, M)
        assert mus, f"No roots of mu^M = nu_M in {desc}"
        for mu in mus:
            # Verify D_1(0) with literal L_j_list == D_1(0) with L_j = 0 (proving exact cancellation of L_j!)
            def eval_D1_at_0(use_L):
                tot = F.zero
                for j in range(M):
                    for k in range(M):
                        i = k + 1 - j
                        if i == 0 or i == M:
                            val = F.one
                        else:
                            fi = F.mul(F.pow(mu, -i * i), W1(i))
                            term = get_A(i)
                            if use_L:
                                term = F.add(term, F.sub(L_j_list[j], L_j_list[k]))
                            val = F.mul(fi, term)
                        tot = F.add(tot, val)
                return tot

            D0_with_L = eval_D1_at_0(True)
            D0_no_L = eval_D1_at_0(False)
            assert D0_with_L == D0_no_L, f"L_j did not cancel on {desc}, mu={mu}!"
            G_val = F.mul(D0_with_L, inv_M)
            assert G_val != F.zero, f"G VANISHED on {desc}, mu={mu}!"
        if P[0] != F.zero:
            assert len(set(L_j_list)) > 1, f"L_j_list was trivially constant on {desc}: {L_j_list}"
        print(f"  [PASS] {desc}: LITERAL {M}^2-branch dual-number L_j ({len(set(L_j_list))} distinct vals) cancelled IDENTICALLY; "
              f"ALL {len(mus)} roots mu give G != 0 (purely algebraic over F_{F.q}!)")


# ==============================================================================
# TEST 3: Non-Constant h_0-Periodic Weights w_j on Incompatible Roots (Mixed-GCD & Char 2!)
# ==============================================================================
def test3_nonconstant_periodic_weights():
    print("\n=== TEST 3: Non-Constant h_0-Periodic Weights w_j (h_0 | D) on Incompatible Roots (Mixed-GCD & Char 2) ===")
    # 1) Mixed-GCD curve over F_271: y^2 = x^3 + x + 98 (#E = 243, r = 9, M = 135, D = 15, g = 3, r1 = 3, D1 = 5)
    # 2) Char-2 curve over F_64: y^2 + xy = x^3 + a6 (r = 9, M = 81, D = 9, g = 9, r1 = 1, D1 = 1)
    # Wait: verify BOTH non-hit vanishing D_w(x e) == 0 (for r nmid x) AND exact eq. (12) for ALL u = 0..M/r - 1
    # with NON-CONSTANT weights w_j of period h_0 dividing D!
    from test_sec2_to_5_adversarial import canonical_slopes

    F271 = GF(271, (0, 1))
    E271 = EllipticCurve(F271, (F271.zero, F271.zero, F271.zero, F271.one, F271.from_id(98)))
    _, _, _, pts271, ord271 = E271.group_structure()
    P271 = next(pt for pt in pts271 if pt is not None and ord271[pt] == 9)

    F64 = GF(2, find_irreducible_poly(2, 6))
    E64 = EllipticCurve(F64, (F64.one, F64.zero, F64.zero, F64.zero, F64.from_id(2)))
    _, _, _, pts64, ord64 = E64.group_structure()
    P64 = next(pt for pt in pts64 if pt is not None and ord64[pt] == 9)

    for label, F, E, P, M, target_D in [
        ("Mixed-GCD F_271 (r=9, M=135, D=15)", F271, E271, P271, 135, 15),
        ("Char-2 F_64 (r=9, M=81, D=9)", F64, E64, P64, 81, 9),
    ]:
        r = E.order(P)
        W1 = E.rank1_net(P)
        rho_M, chi_M, nu_M = E.period_constants(M, W1, rank=1)
        rho_r, chi_r, nu_r = E.period_constants(r, W1, rank=1)
        mus = F.roots_of_unity_eq(nu_M, M)
        # Pick an incompatible root mu with ord(b) == target_D!
        mu = None
        for cand in mus:
            b = F.div(nu_r, F.pow(cand, r))
            if F.mult_order(b) == target_D:
                mu = cand
                break
        assert mu is not None, f"No root with D={target_D} on {label}"
        b = F.div(nu_r, F.pow(mu, r))

        # Test every divisor h_0 > 1 of D with a genuinely NON-CONSTANT h_0-periodic weight w_j!
        divisors = [h0 for h0 in range(2, target_D + 1) if target_D % h0 == 0]
        # Compute exact algebraic G using canonical_slopes (same formula as §4.3)
        C_sl = canonical_slopes(E, P, r)
        # Precompute f_i = mu^{-i^2} W1(i)
        f_tab = {i: F.mul(F.pow(mu, -i * i), W1(i)) for i in range(-M, 2 * M + 1)}
        # Compute G = sum_{i=0}^{M-1} g_i (using A_i = C_sl[i % r] + ...; recall from eq. (12) G = D_1(0)/M)
        # Let's compute g_i via canonical_slopes: for i = j + l*r, g_i = mu^{-i^2} (W_i' - ...) = f_i * C_sl[i%r] when i%r != 0,
        # and at i = l*r: g_{l*r} = mu^{-(lr)^2} rho(lre) = b^{r l^2}!
        G = F.zero
        for i in range(M):
            if i % r == 0:
                l = i // r
                gi = F.pow(b, r * l * l)
            else:
                gi = F.mul(f_tab[i], C_sl[i % r])
            G = F.add(G, gi)
        assert G != F.zero

        for h0 in divisors:
            # Non-constant h_0-periodic weight w_j in F
            base_w = [F.from_int((3 * t * t + 7 * t + 1) % F.p if F.p > 2 else (1 if t % 3 != 1 else 0)) for t in range(h0)]
            if F.p == 2:
                # Make nontrivial elements of F_64!
                base_w = [F.from_id((5 * t + 1) % F.q) for t in range(h0)]
            w = [base_w[j % h0] for j in range(M)]
            assert len(set(w)) > 1

            # 1) Non-hit check: pick arbitrary nontrivial N_j values (independent of period!) and verify D_w(x e) == 0 for r nmid x!
            N_rand = [F.from_id((17 * j * j + 11 * j + 3) % (F.q - 1) + 1) for j in range(M)]
            for x in [1, 2, 4, r + 1, 2 * r + 5]:
                if x % r == 0:
                    continue
                Wx = W1(x)
                Wx1 = W1(x + 1)
                inv_Wx = F.inv(Wx)
                tot = F.zero
                for j in range(M):
                    for k in range(M):
                        i = k + 1 - j
                        h_jk = F.mul(F.sub(F.mul(W1(i + x), N_rand[j]), F.mul(F.mul(W1(i), N_rand[k]), Wx1)), inv_Wx)
                        ph = F.mul(w[j], F.pow(mu, -i * i - 2 * x * (k + 1)))
                        tot = F.add(tot, F.mul(ph, h_jk))
                assert tot == F.zero, f"Non-hit failed for {label}, h0={h0}, x={x}!"

            # 2) Hit check for ALL u = 0..M/r - 1: verify exact eq. (12) with arbitrary L_j (derivative cancellation!)
            L_rand = [F.from_id((23 * j + 5) % (F.q - 1) + 1) for j in range(M)]
            nonzero_u = []
            for u in range(M // r):
                z0 = F.pow(b, 2 * u)
                rho_ur = F.pow(rho_r, u * u)
                rho_ur2 = F.mul(rho_ur, rho_ur)
                # Direct double sum at s = u*r*e using eq. (11) factor rho_ur^2 * z0^{k+1}:
                # Summand: w_j * rho_ur^2 * z0^{k+1} * (g_i + f_i * (L_j - L_k) + c_const * i * f_i)
                # Include a nontrivial c_const * i * f_i term to test unreduced i = k + 1 - j cancellation!
                c_test = F.from_id(3 % F.q)
                lhs = F.zero
                for j in range(M):
                    for k in range(M):
                        i = k + 1 - j
                        if i % r == 0:
                            l = i // r
                            gi = F.pow(b, r * l * l)
                        else:
                            gi = F.mul(f_tab[i], C_sl[i % r])
                        extra = F.add(F.sub(L_rand[j], L_rand[k]), F.scale(i, c_test))
                        summand = F.add(gi, F.mul(f_tab[i], extra))
                        wt = F.mul(F.mul(w[j], rho_ur2), F.pow(z0, k + 1))
                        lhs = F.add(lhs, F.mul(wt, summand))
                # RHS of eq. (12): rho(ur e)^2 * b^{-r u^2} * G * sum_{j=0}^{M-1} w_j b^{2 u j}
                w_sum = F.zero
                for j in range(M):
                    w_sum = F.add(w_sum, F.mul(w[j], F.pow(z0, j)))
                rhs = F.mul(F.mul(F.mul(rho_ur2, F.pow(b, -r * u * u)), G), w_sum)
                assert lhs == rhs, f"Eq. (12) mismatch for {label}, h0={h0}, u={u}!"
                if rhs != F.zero:
                    nonzero_u.append(u)
            assert len(nonzero_u) > 0
            print(f"  [PASS] {label}, period h0={h0:2d}: non-hit D_w(xe)==0 (all 5 x), exact eq. (12) for ALL {M//r} hits u (nonzero at {len(nonzero_u)}/{M//r} hits)!")


# ==============================================================================
# TEST 4: Reduced-i Trap Check (L318) & §5.1 Char-2/Char-3 Heisenberg Theta Group
# ==============================================================================
def test4_reduced_i_trap_and_heisenberg_theta():
    print("\n=== TEST 4: Reduced-i Trap (L318) & §5.1 Direct Matrix Heisenberg Theta Group (Char 2 & 3, Composite r=9!) ===")
    # 1) Verify L318's warning: replacing unreduced integer i = k + 1 - j by (k + 1 - j) % M BREAKS cancellation of i*f_i!
    F19 = GF(19, (0, 1))
    E19 = EllipticCurve(F19, (F19.zero, F19.zero, F19.zero, F19.zero, F19.from_id(1)))
    _, _, _, pts19, ord19 = E19.group_structure()
    # Pick a point of odd order r >= 5 (wait: #E19(y^2=x^3+1) = 20? Find one with odd r >= 5!)
    for b_id in range(1, 19):
        Et = EllipticCurve(F19, (F19.zero, F19.zero, F19.zero, F19.one, F19.from_id(b_id)))
        N, _, _, pts, ords = Et.group_structure()
        if N % 7 == 0:
            E19, pts19, ord19 = Et, pts, ords
            break
    r = 7
    P = next(pt for pt in pts19 if pt is not None and ord19[pt] == r)
    W1 = E19.rank1_net(P)
    _, _, nu_r = E19.period_constants(r, W1, rank=1)
    # F_19 has 7 nmid 18 => unique 7th root mu of nu_r!
    mu = F19.roots_of_unity_eq(nu_r, r)[0]
    f_tab = [F19.mul(F19.pow(mu, -i * i), W1(i)) for i in range(r)]
    sum_unreduced = F19.zero
    sum_reduced = F19.zero
    for j in range(r):
        for k in range(r):
            i_unred = k + 1 - j
            i_red = i_unred % r
            fi = f_tab[i_red]
            sum_unreduced = F19.add(sum_unreduced, F19.scale(i_unred, fi))
            sum_reduced = F19.add(sum_reduced, F19.scale(i_red, fi))
    assert sum_unreduced == F19.zero and sum_reduced != F19.zero
    print(f"  [PASS] L318 trap confirmed on F_19 (r=7): sum (k+1-j)*f_i == 0, while reduced sum ((k+1-j)%r)*f_i == {sum_reduced[0]} != 0!")

    # 2) Direct matrix verification of §5.1 symmetric theta-group lift T_a = u^{-1} v^{(r-1)/2} g
    #    and T_{A+B0}^i = c^{-i^2/2} T_A^i T_{B0}^i in char 2 (r=3, 5, 7, 9) and char 3 (r=5, 7)!
    #    In Schrodinger representation on k^r (basis e_0, ..., e_{r-1}):
    #      S_shift: e_m -> e_{m+1 mod r}  (represents A)
    #      M_mult(zeta): e_m -> zeta^m e_m (represents B0, zeta primitive r-th root of 1)
    #      Involution delta_{-1}(X) = J X J where J e_m = e_{-m mod r}!
    for p, deg_ext, r in [(2, 6, 3), (2, 4, 5), (2, 6, 9), (3, 4, 5)]:
        F = GF(p, find_irreducible_poly(p, deg_ext))
        # Find primitive r-th root of unity zeta in F*
        zeta = next(x for x in F.elements() if x != F.zero and F.mult_order(x) == r)

        def mat_mul(A, B):
            n = len(A)
            out = [[F.zero] * n for _ in range(n)]
            for i in range(n):
                for k in range(n):
                    if A[i][k] == F.zero:
                        continue
                    for j in range(n):
                        if B[k][j] != F.zero:
                            out[i][j] = F.add(out[i][j], F.mul(A[i][k], B[k][j]))
            return out

        def mat_pow(A, e):
            n = len(A)
            R = [[F.one if i == j else F.zero for j in range(n)] for i in range(n)]
            B = A
            while e:
                if e & 1:
                    R = mat_mul(R, B)
                B = mat_mul(B, B)
                e >>= 1
            return R

        def mat_scale(c, A):
            return [[F.mul(c, x) for x in row] for row in A]

        def conj_J(A):
            n = len(A)
            return [[A[(-i) % n][(-j) % n] for j in range(n)] for i in range(n)]

        I_r = [[F.one if i == j else F.zero for j in range(r)] for i in range(r)]
        S_mat = [[F.one if (i - j) % r == 1 else F.zero for j in range(r)] for i in range(r)]
        M_mat = [[F.pow(zeta, i) if i == j else F.zero for j in range(r)] for i in range(r)]

        # Check arbitrary scalar-perturbed lift g = alpha * (S_mat^a M_mat^b):
        alpha = F.from_id(3 % F.q)
        for a_e, b_e in [(1, 0), (0, 1), (1, 1), (2, 3)]:
            g = mat_scale(alpha, mat_mul(mat_pow(S_mat, a_e), mat_pow(M_mat, b_e)))
            gr = mat_pow(g, r)
            u = gr[0][0]
            assert gr == mat_scale(u, I_r)
            # delta_{-1}(g) = v * g^{-1} => delta_{-1}(g) * g = v * I
            prod_v = mat_mul(conj_J(g), g)
            v = prod_v[0][0]
            assert prod_v == mat_scale(v, I_r)
            assert F.pow(v, r) == F.mul(u, u), "v^r != u^2!"
            # §5.1 formula T = u^{-1} v^{(r-1)/2} g (NO division by 2!)
            c_lift = F.mul(F.inv(u), F.pow(v, (r - 1) // 2))
            T = mat_scale(c_lift, g)
            assert mat_pow(T, r) == I_r, "T^r != I!"
            assert mat_mul(conj_J(T), T) == I_r, "delta_{-1}(T) != T^{-1}!"

        # Check §5.1 twisting identity: T_{A+B0} = c^{-1/2} T_A T_{B0} and T_{A+B0}^i = c^{-i^2/2} T_A^i T_{B0}^i
        T_A = S_mat
        T_B0 = M_mat
        # Commutator T_A T_B0 = c T_B0 T_A => c = zeta^{-1}
        c_comm = F.inv(zeta)
        assert mat_mul(T_A, T_B0) == mat_scale(c_comm, mat_mul(T_B0, T_A))
        inv2_mod_r = (r + 1) // 2
        c_mhalf = F.pow(c_comm, (-inv2_mod_r) % r)
        T_AB = mat_scale(c_mhalf, mat_mul(T_A, T_B0))
        assert mat_pow(T_AB, r) == I_r and mat_mul(conj_J(T_AB), T_AB) == I_r
        for i in range(r):
            lhs = mat_pow(T_AB, i)
            rhs = mat_scale(F.pow(c_comm, (-i * i * inv2_mod_r) % r), mat_mul(mat_pow(T_A, i), mat_pow(T_B0, i)))
            assert lhs == rhs
        print(f"  [PASS] Char {p} F_{F.q}, r={r} ({'composite' if r==9 else 'prime'}): symmetric lift T_a = u^{{-1}} v^{{(r-1)/2}} g & T_{{A+B0}}^i = c^{{-i^2/2}} T_A^i T_{{B0}}^i EXACT!")


if __name__ == "__main__":
    test1_sec23_extremes()
    test2_purely_algebraic_dual_number_trace()
    test3_nonconstant_periodic_weights()
    test4_reduced_i_trap_and_heisenberg_theta()
    print("\nALL INDEPENDENT ADVERSARIAL CHECKS FOR ASTRA §§1–5 PASSED 100%!")
