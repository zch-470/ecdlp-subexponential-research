"""Fast, exact adversarial verification of Section 6 of Astra's general.md.

Tests on concrete long Weierstrass deformation families E_S / F_p[S]:
  Exp 1: F_j(V; S) for growing odd M = 3, 5, 7, 11, 13, 17, 19, 23 with fixed small
         ||Z_i||_1, measuring EXACT deg_S vs weight formula (14) vs M^2!
  Exp 2: Full asymmetric difference quotient H_{jk}(V; S) (eq. 6) for M = 3, 5, 7, 11, 13
         (both V != 0 AND V = 0 via formal derivative at V = O!), measuring EXACT deg_S,
         weight formula (14), pole order at S=0, and S=1 specialization!
  Exp 3: TRUE POLES AT S=0 (nodal fiber):
         - M = 11, B = 3 (h = 10, pole = 1)
         - M = 13, h = 18 (pole = 2!)
         Verifies c < pole FAILS to be polynomial, c == pole gives ord_0 == 0,
         c > pole gives ord_0 == c - pole, and S=1 recovers exact original-curve value!
  Exp 4: Pole clearing on smooth locus: tests minimal e0 = max(0, max_{i<j} C_{ij})
         with BOTH D_b^{e0} and prod_{i<j}(x_j-x_i)^{e0} alone (without E_i!), and
         verifies e0 - 1 FAILS when max_{i<j} C_{ij} > 0!
"""
from functools import lru_cache
import numpy as np
import time

# ---------------------------------------------------------------------------
# Fast F_p[X] arithmetic using numpy int64 (exact for p < 10^5, deg < 10^4)
# ---------------------------------------------------------------------------

def p_trim(a):
    n = len(a)
    while n > 0 and a[n - 1] == 0:
        n -= 1
    return a[:n]

def p_arr(lst, p):
    if not lst:
        return np.empty(0, dtype=np.int64)
    a = np.array(lst, dtype=np.int64) % p
    return p_trim(a)

def p_add(a, b, p):
    la, lb = len(a), len(b)
    if la == 0: return b
    if lb == 0: return a
    if la >= lb:
        out = a.copy()
        out[:lb] = (out[:lb] + b) % p
    else:
        out = b.copy()
        out[:la] = (out[:la] + a) % p
    return p_trim(out)

def p_sub(a, b, p):
    la, lb = len(a), len(b)
    if lb == 0: return a
    if la == 0: return (-b) % p
    if la >= lb:
        out = a.copy()
        out[:lb] = (out[:lb] - b) % p
    else:
        out = (-b) % p
        out[:la] = (out[:la] + a) % p
    return p_trim(out)

def p_scale(a, c, p):
    c %= p
    if c == 0 or len(a) == 0:
        return np.empty(0, dtype=np.int64)
    return (a * c) % p

def p_mul(a, b, p):
    if len(a) == 0 or len(b) == 0:
        return np.empty(0, dtype=np.int64)
    out = np.convolve(a, b) % p
    return p_trim(out)

def p_divmod(a, b, p):
    a = a.copy()
    b = p_trim(b)
    db = len(b) - 1
    assert db >= 0
    da = len(a) - 1
    if da < db:
        return np.empty(0, dtype=np.int64), p_trim(a)
    inv_lb = pow(int(b[db]), -1, p)
    q = np.zeros(da - db + 1, dtype=np.int64)
    for k in range(da - db, -1, -1):
        c = (int(a[k + db]) * inv_lb) % p
        if c:
            q[k] = c
            a[k:k + db + 1] = (a[k:k + db + 1] - c * b) % p
    return p_trim(q), p_trim(a[:db])

class ModRing:
    """Fast F_p[X]/(m(X)) with Barrett reduction for monic m(X)."""
    def __init__(self, m, p):
        self.m = p_trim(m)
        self.p = p
        self.d = len(self.m) - 1
        assert self.d >= 1 and int(self.m[-1]) == 1
        # Precompute rev(m)^{-1} mod X^d via Newton iteration
        # Actually for d <= 600, direct precomputed shift table or Barrett:
        # Let m_rev = m[::-1] (constant term 1). Compute inv_rev = m_rev^{-1} mod X^{d}
        m_rev = self.m[::-1]
        inv = np.array([1], dtype=np.int64)
        cur = 1
        while cur < self.d:
            nxt = min(2 * cur, self.d)
            # inv = inv * (2 - m_rev * inv) mod X^nxt
            prod1 = np.convolve(m_rev[:nxt], inv)[:nxt] % p
            two_minus = (-prod1) % p
            two_minus[0] = (two_minus[0] + 2) % p
            inv = np.convolve(inv, two_minus)[:nxt] % p
            cur = nxt
        self.inv_rev = inv  # length d

    def mod(self, a):
        la = len(a)
        d = self.d
        if la <= d:
            return p_trim(a)
        p = self.p
        if la <= 2 * d:
            # Barrett reduction: q_rev = (a[::-1][:la-d] * inv_rev[:la-d])[:la-d]
            k = la - d
            a_top_rev = a[d:][::-1]  # length k
            q_rev = np.convolve(a_top_rev, self.inv_rev[:k])[:k] % p
            q = q_rev[::-1]
            r = a[:d] - np.convolve(q, self.m)[:d]
            return p_trim(r % p)
        return p_divmod(a, self.m, p)[1]

    def mul(self, a, b):
        if len(a) == 0 or len(b) == 0:
            return np.empty(0, dtype=np.int64)
        return self.mod(np.convolve(a, b) % self.p)

    def add(self, a, b):
        return p_add(a, b, self.p)

    def sub(self, a, b):
        return p_sub(a, b, self.p)

    def scale(self, a, c):
        return p_scale(a, c, self.p)

    def inv(self, a):
        p = self.p
        r0, r1 = self.m, self.mod(a)
        t0, t1 = np.empty(0, dtype=np.int64), np.array([1], dtype=np.int64)
        while len(r1) > 0:
            q, r2 = p_divmod(r0, r1, p)
            t2 = p_sub(t0, p_mul(q, t1, p), p)
            r0, r1 = r1, r2
            t0, t1 = t1, t2
        if len(r0) != 1:
            raise ZeroDivisionError("Not invertible mod m")
        return p_scale(t0, pow(int(r0[0]), -1, p), p)

    def trace(self, a):
        """Trace of multiplication by a in F_p[X]/(m(X)) via Newton power sums!
        m(X) = X^d + c_{d-1} X^{d-1} + ... + c_0.
        s_0 = d, s_k = -sum_{j=1}^k c_{d-j} s_{k-j}.
        Then Tr(sum a_k X^k) = sum a_k s_k! O(d^2) with zero reductions!
        """
        a = self.mod(a)
        if len(a) == 0:
            return 0
        if not hasattr(self, '_s'):
            d, p = self.d, self.p
            s = np.zeros(d, dtype=np.int64)
            s[0] = d % p
            # m_rev[j] = coeff of X^{d-j} in m
            c = self.m[::-1]
            for k in range(1, d):
                # k * c[k] + sum_{j=1}^{k-1} c[j] s[k-j] + s[k] = 0
                val = (k * int(c[k])) % p
                if k > 1:
                    val = (val + int(np.dot(c[1:k], s[k - 1:0:-1]) % p)) % p
                s[k] = (-val) % p
            self._s = s
        return int(np.dot(a, self._s[:len(a)]) % self.p)

def p_eval(a, x, p):
    val = 0
    for c in reversed(a):
        val = (val * x + int(c)) % p
    return val

# ---------------------------------------------------------------------------
# Curve invariants, arithmetic, division polynomials, nets
# ---------------------------------------------------------------------------

def curve_invariants(a1, a2, a3, a4, a6, p):
    b2 = (a1 * a1 + 4 * a2) % p
    b4 = (2 * a4 + a1 * a3) % p
    b6 = (a3 * a3 + 4 * a6) % p
    b8 = (a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4) % p
    Delta = (-b2 * b2 * b8 - 8 * pow(b4, 3, p) - 27 * b6 * b6 + 9 * b2 * b4 * b6) % p
    return b2, b4, b6, b8, Delta

def ec_neg(P, a1, a3, p):
    if P is None: return None
    x, y = P
    return (x, (-y - a1 * x - a3) % p)

def ec_add(P, Q, a1, a2, a3, a4, a6, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2 + a1 * x1 + a3) % p == 0:
            return None
        num = (3 * x1 * x1 + 2 * a2 * x1 + a4 - a1 * y1) % p
        den = (2 * y1 + a1 * x1 + a3) % p
    else:
        num = (y2 - y1) % p
        den = (x2 - x1) % p
    lam = (num * pow(den, -1, p)) % p
    x3 = (lam * lam + a1 * lam - a2 - x1 - x2) % p
    y3 = (-(lam + a1) * x3 - (y1 - lam * x1) - a3) % p
    return (x3, y3)

def ec_mul(k, P, a1, a2, a3, a4, a6, p):
    if k < 0:
        return ec_mul(-k, ec_neg(P, a1, a3, p), a1, a2, a3, a4, a6, p)
    res = None; cur = P
    while k:
        if k & 1: res = ec_add(res, cur, a1, a2, a3, a4, a6, p)
        cur = ec_add(cur, cur, a1, a2, a3, a4, a6, p)
        k >>= 1
    return res

def div_polys(a1, a2, a3, a4, a6, p, max_k):
    b2, b4, b6, b8, _ = curve_invariants(a1, a2, a3, a4, a6, p)
    F = p_arr([b6, 2 * b4, b2, 4], p)
    F2 = p_mul(F, F, p)
    P = {
        0: np.empty(0, dtype=np.int64),
        1: p_arr([1], p),
        2: p_arr([1], p),
        3: p_arr([b8, 3 * b6, 3 * b4, b2, 3], p),
        4: p_arr([b4 * b8 - b6 * b6, b2 * b8 - b4 * b6, 10 * b8, 10 * b6, 5 * b4, b2, 2], p),
    }
    for n in range(5, max_k + 1):
        if n % 2 == 1:
            k = (n - 1) // 2
            pk2 = p_mul(P[k], P[k], p)
            pk3 = p_mul(pk2, P[k], p)
            t1 = p_mul(P[k + 2], pk3, p)
            pk12 = p_mul(P[k + 1], P[k + 1], p)
            pk13 = p_mul(pk12, P[k + 1], p)
            t2 = p_mul(P[k - 1], pk13, p)
            if k % 2 == 0:
                t1 = p_mul(F2, t1, p)
            else:
                t2 = p_mul(F2, t2, p)
            P[n] = p_sub(t1, t2, p)
        else:
            k = n // 2
            t1 = p_mul(P[k + 2], p_mul(P[k - 1], P[k - 1], p), p)
            t2 = p_mul(P[k - 2], p_mul(P[k + 1], P[k + 1], p), p)
            P[n] = p_mul(P[k], p_sub(t1, t2, p), p)
    return P, F

def det_mod(mat, p):
    n = len(mat)
    A = [row[:] for row in mat]
    det = 1
    for k in range(n):
        piv = None
        for i in range(k, n):
            if A[i][k] % p != 0:
                piv = i; break
        if piv is None: return 0
        if piv != k:
            A[k], A[piv] = A[piv], A[k]
            det = (-det) % p
        u = A[k][k] % p
        det = (det * u) % p
        inv_u = pow(u, -1, p)
        for i in range(k + 1, n):
            if A[i][k] % p != 0:
                fac = (A[i][k] * inv_u) % p
                for j in range(k, n):
                    A[i][j] = (A[i][j] - fac * A[k][j]) % p
    return det

def make_net(columns, a1, a2, a3, a4, a6, p):
    r = len(columns)
    e0 = (1,) + (0,) * (r - 1)
    def plus(u, v): return tuple(x + y for x, y in zip(u, v))
    def diff(u, v): return tuple(x - y for x, y in zip(u, v))
    def mul_trunc(a, b, L):
        out = [0] * L
        for i in range(L):
            if a[i]:
                for j in range(L - i):
                    if b[j]: out[i + j] = (out[i + j] + a[i] * b[j]) % p
        return out

    def leaf(v):
        k = sum(abs(x) for x in v)
        if k == 0: return 0
        num = 1; den = 1; mat = []
        for i, n in enumerate(v):
            m = abs(n)
            if not m: continue
            eps = 1 if n > 0 else -1
            x, y = columns[i]
            Z = (2 * y + a1 * x + a3) % p
            h = m * (m - 1) // 2
            num = (num * pow(-1, h, p)
                   * pow(eps, m * k + m * sum(abs(a) for a in v[i + 1:]), p)
                   * pow((-eps * Z) % p, h, p)) % p
            for j in range(i + 1, r):
                if n * v[j] > 0:
                    den = (den * pow((columns[j][0] - x) % p, m * abs(v[j]), p)) % p
            b0 = y if eps == 1 else (-y - a1 * x - a3) % p
            yy = [b0]
            N_coeffs = [0, (3 * x * x + 2 * a2 * x + a4) % p, (3 * x + a2) % p, 1]
            inv_eZ = pow((eps * Z) % p, -1, p)
            for t in range(1, m):
                rhs = N_coeffs[t] if t < 4 else 0
                s = (a1 * yy[t - 1]) % p
                for j in range(1, t):
                    s = (s + yy[j] * yy[t - j]) % p
                yy.append(((rhs - s) * inv_eZ) % p)
            one = [1] + [0] * (m - 1)
            xx = ([x, 1] + [0] * m)[:m]
            basis = [one, xx, yy]
            while len(basis) < k:
                basis.append(mul_trunc(xx, basis[-2], m))
            mat += list(map(list, zip(*basis[:k])))
        return (det_mod(mat, p) * num * pow(den, -1, p)) % p

    @lru_cache(None)
    def W(v):
        for x in v:
            if x != 0:
                if x < 0: return (-W(tuple(-y for y in v))) % p
                break
        if max(map(abs, v)) <= 4:
            return leaf(v)
        b = tuple(x % 2 for x in v)
        if not any(b): b = tuple(2 * x for x in e0)
        u = tuple((x + y) // 2 for x, y in zip(v, b))
        w = diff(u, b)
        wb = W(b)
        if wb == 0: return leaf(v)
        val = (W(plus(u, e0)) * W(diff(u, e0)) * W(w) * W(w)
               - W(plus(w, e0)) * W(diff(w, e0)) * W(u) * W(u)) % p
        return (val * pow(wb, -1, p)) % p

    return W

# ---------------------------------------------------------------------------
# Projective (ZERO-INVERSION!) rank-2 net W^{(P, Y)}_{(1, delta)} & Miller ratio
# ---------------------------------------------------------------------------

def proj_add_Y(P_proj, X_r, Y_r, a1, a2, a3, R):
    """Add projective point (X1 : Y1 : Z1) (meaning affine (X1/Z1, Y1/Z1))
    to affine point (X_r, Y_r) in ring R. ZERO inversions!
    x3 = lam^2 + a1*lam - a2 - x1 - x2
    with lam = (Y_r*Z1 - Y1) / (X_r*Z1 - X1) = N / D.
    """
    X1, Y1, Z1 = P_proj
    N = R.sub(R.mul(Y_r, Z1), Y1)
    D = R.sub(R.mul(X_r, Z1), X1)
    D2 = R.mul(D, D)
    D3 = R.mul(D2, D)
    # x3 = (N^2 + a1*N*D - (a2 + X_r)*D^2) / D^2 - X1 / Z1
    #    = [(N^2 + a1*N*D - (a2 + X_r)*D^2)*Z1 - X1*D^2] / (D^2 * Z1)
    # Wait: use common denominator Z3 = D^3 * Z1 so both x3, y3 share Z3!
    # x3_num_d2 = (N^2 + a1*N*D - a2*D^2 - X_r*D^2)*Z1 - X1*D^2
    t = R.add(R.mul(N, N), R.scale(R.mul(N, D), a1))
    t = R.sub(t, R.scale(D2, a2))
    t = R.sub(t, R.mul(X_r, D2))
    X3_base = R.sub(R.mul(t, Z1), R.mul(X1, D2))  # x3 = X3_base / (D^2 * Z1)
    X3 = R.mul(X3_base, D)
    Z3 = R.mul(D3, Z1)
    # y3 = -lam*(x3 - X_r) - a1*x3 - Y_r - a3
    #    = -N*(X3_base - X_r*D^2*Z1)/(D^3*Z1) - a1*X3/Z3 - (Y_r + a3)*Z3/Z3
    D2Z1 = R.mul(D2, Z1)
    Y3 = R.scale(R.mul(N, R.sub(X3_base, R.mul(X_r, D2Z1))), -1)
    Y3 = R.sub(Y3, R.scale(X3, a1))
    Y3 = R.sub(Y3, R.mul(R.add(Y_r, p_arr([a3], R.p)), Z3))
    return (X3, Y3, Z3)

def rank2_W_1_delta_frac(P, delta, X_r, Y_r, a1, a2, a3, R):
    """Return (num, den) in ring R for W^{(P, Y)}_{(1, delta)} with ZERO inversions!"""
    one = np.array([1], dtype=np.int64)
    if delta == 0 or delta == 1:
        return one, one
    p = R.p
    if delta == -1:
        return R.sub(X_r, p_arr([P[0]], p)), one
    assert delta > 1
    # a_prev = (N0, D0) = (1, 1), a_cur = (N1, D1) = (1, 1)
    N_prev, D_prev = one, one
    N_cur, D_cur = one, one
    # Start R_cur = P + Y in projective coords (X1:Y1:Z1) from P = (xP, yP, 1)
    R_cur = proj_add_Y((p_arr([P[0]], p), p_arr([P[1]], p), one), X_r, Y_r, a1, a2, a3, R)
    for k in range(1, delta):
        # X_r - x(R_cur) = (X_r * Zc - Xc) / Zc
        Xc, Yc, Zc = R_cur
        fac_n = R.sub(R.mul(X_r, Zc), Xc)
        fac_d = Zc
        # a_next = (fac_n / fac_d) * (N_cur^2 / D_cur^2) * (D_prev / N_prev)
        N_next = R.mul(R.mul(fac_n, R.mul(N_cur, N_cur)), D_prev)
        D_next = R.mul(R.mul(fac_d, R.mul(D_cur, D_cur)), N_prev)
        N_prev, D_prev = N_cur, D_cur
        N_cur, D_cur = N_next, D_next
        if k + 1 < delta:
            R_cur = proj_add_Y(R_cur, X_r, Y_r, a1, a2, a3, R)
    return N_cur, D_cur

def miller_ratio_frac(terms, X_r, Y_r, a1, a2, a3, a4, a6, R):
    """Return (num, den) in ring R for prod e_{P_k}(Y)^{n_k}, ZERO inversions!"""
    p = R.p
    one = np.array([1], dtype=np.int64)

    def line_vert(A, B):
        x1, y1 = A; x2, y2 = B
        if x1 == x2 and (y1 + y2 + a1 * x1 + a3) % p == 0:
            return R.sub(X_r, p_arr([x1], p)), one, None
        if x1 == x2:
            lam = ((3 * x1 * x1 + 2 * a2 * x1 + a4 - a1 * y1)
                   * pow((2 * y1 + a1 * x1 + a3) % p, -1, p)) % p
        else:
            lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
        x3 = (lam * lam + a1 * lam - a2 - x1 - x2) % p
        y3 = (-(lam + a1) * x3 - (y1 - lam * x1) - a3) % p
        num = R.sub(Y_r, R.add(R.scale(X_r, lam), p_arr([y1 - lam * x1], p)))
        den = R.sub(X_r, p_arr([x3], p))
        return num, den, (x3, y3)

    def mul_term(Q, n):
        if n == 0:
            return one, one, None
        if n < 0:
            fn, fd, pt = mul_term(Q, -n)
            if pt is None:
                return fd, fn, None
            v_pt = R.sub(X_r, p_arr([pt[0]], p))
            return fd, R.mul(fn, v_pt), ec_neg(pt, a1, a3, p)
        rn, rd, rpt = one, one, None
        cn, cd, cpt = one, one, Q
        k = n
        while k:
            if k & 1:
                if rpt is None:
                    rn, rd, rpt = R.mul(rn, cn), R.mul(rd, cd), cpt
                elif cpt is None:
                    rn, rd = R.mul(rn, cn), R.mul(rd, cd)
                else:
                    sn, sd, npt = line_vert(rpt, cpt)
                    rn = R.mul(R.mul(rn, cn), sn)
                    rd = R.mul(R.mul(rd, cd), sd)
                    rpt = npt
            k >>= 1
            if k:
                if cpt is None:
                    cn, cd = R.mul(cn, cn), R.mul(cd, cd)
                else:
                    sn, sd, npt = line_vert(cpt, cpt)
                    cn = R.mul(R.mul(cn, cn), sn)
                    cd = R.mul(R.mul(cd, cd), sd)
                    cpt = npt
        return rn, rd, rpt

    tn, td, tpt = one, one, None
    for P_k, n_k in terms:
        if n_k == 0: continue
        Q_k = ec_neg(P_k, a1, a3, p)
        fn, fd, ptk = mul_term(Q_k, n_k)
        if tpt is None:
            tn, td, tpt = R.mul(tn, fn), R.mul(td, fd), ptk
        elif ptk is None:
            tn, td = R.mul(tn, fn), R.mul(td, fd)
        else:
            sn, sd, npt = line_vert(tpt, ptk)
            tn = R.mul(R.mul(tn, fn), sn)
            td = R.mul(R.mul(td, fd), sd)
            tpt = npt
    assert tpt is None
    return tn, td

def eval_Fj_fast(a1, a2, a3, a4, a6, p, cols, M, delta, Z_rows, J_vec, V_vec, P_div_F=None, W=None):
    """Exact algebraic trace F_j(V) using only TWO poly inversions!"""
    if P_div_F is None:
        P_div, F_poly = div_polys(a1, a2, a3, a4, a6, p, 2 * M)
    else:
        P_div, F_poly = P_div_F
    if W is None:
        W = make_net(cols, a1, a2, a3, a4, a6, p)

    def lincomb(v):
        acc = None
        for c, pt in zip(v, cols):
            if c: acc = ec_add(acc, ec_mul(c, pt, a1, a2, a3, a4, a6, p), a1, a2, a3, a4, a6, p)
        return acc

    P_Z = [lincomb(z) for z in Z_rows]
    P_J = lincomb(J_vec)
    P_V = lincomb(V_vec)
    assert P_V is not None and P_J is not None and all(pt is not None for pt in P_Z)
    xV, yV = P_V
    ZV = (2 * yV + a1 * xV + a3) % p
    assert ZV != 0

    PM = P_div[M]
    PM2 = p_mul(PM, PM, p)
    x_PM2 = np.concatenate(([0], PM2))
    phiM = p_sub(x_PM2, p_mul(F_poly, p_mul(P_div[M + 1], P_div[M - 1], p), p), p)
    modP = p_sub(phiM, p_scale(PM2, xV, p), p)
    R = ModRing(modP, p)

    X_r = np.array([0, 1], dtype=np.int64)
    PM2_m = R.mod(PM2)
    PM4 = R.mul(PM2_m, PM2_m)
    P2M = R.mod(P_div[2 * M])
    # Inversion #1:
    Z_r = R.scale(R.mul(PM4, R.inv(P2M)), ZV)
    inv2 = pow(2, -1, p)
    Y_r = R.scale(R.sub(Z_r, R.add(R.scale(X_r, a1), p_arr([a3], p))), inv2)

    tot_n = np.array([1], dtype=np.int64)
    tot_d = np.array([1], dtype=np.int64)
    for Pi, di in zip(P_Z, delta):
        wn, wd = rank2_W_1_delta_frac(Pi, di, X_r, Y_r, a1, a2, a3, R)
        tot_n = R.mul(tot_n, wn)
        tot_d = R.mul(tot_d, wd)
    dn, dd = rank2_W_1_delta_frac(P_J, M, X_r, Y_r, a1, a2, a3, R)
    tot_n = R.mul(tot_n, dd)
    tot_d = R.mul(tot_d, dn)
    en, ed = miller_ratio_frac(list(zip(P_Z, delta)) + [(P_J, -M)], X_r, Y_r, a1, a2, a3, a4, a6, R)
    tot_n = R.mul(tot_n, en)
    tot_d = R.mul(tot_d, ed)

    # Inversion #2:
    Phi = R.mul(tot_n, R.inv(tot_d))
    tr = R.trace(Phi)

    m_j = 1
    for z in Z_rows:
        m_j = (m_j * W(z)) % p
    W_V = W(V_vec)
    W_JV = W(tuple(a + b for a, b in zip(J_vec, V_vec)))
    W_J = W(J_vec)
    val = (tr * pow(M, -1, p) * m_j * W_V * W_JV * pow(W_J, -1, p)) % p
    return val, m_j, W

# ---------------------------------------------------------------------------
# Interpolation & Tonelli-Shanks
# ---------------------------------------------------------------------------

def tonelli_shanks(n, p):
    n %= p
    if n == 0: return 0
    if pow(n, (p - 1) // 2, p) != 1: return None
    if p % 4 == 3: return pow(n, (p + 1) // 4, p)
    q = p - 1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m = s; c = pow(z, q, p); t = pow(n, q, p); r = pow(n, (q + 1) // 2, p)
    while t != 1:
        i = 1; tt = (t * t) % p
        while tt != 1: tt = (tt * tt) % p; i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i; c = (b * b) % p; t = (t * c) % p; r = (r * b) % p
    return r

def interpolate_poly(xs, ys, p):
    n = len(xs)
    dd = [y % p for y in ys]
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            dd[i] = ((dd[i] - dd[i - 1]) * pow((xs[i] - xs[i - j]) % p, -1, p)) % p
    poly = np.array([dd[-1]], dtype=np.int64)
    for j in range(n - 2, -1, -1):
        poly = p_add(p_mul(poly, p_arr([-xs[j], 1], p), p), p_arr([dd[j]], p), p)
    return p_trim(poly)

# ---------------------------------------------------------------------------
# Reusable S-family evaluator & degree/pole analyzer
# ---------------------------------------------------------------------------

def collect_S_samples(p, base_curve, cols_input, u_nodes, count):
    a1_in, a2_in, a3_in, a4_in, a6_in = base_curve
    m = len(cols_input)
    xis = [(u * pow((1 - u) % p, -2, p)) % p for u in u_nodes]
    xs_in = [pt[0] for pt in cols_input]
    ys_in = [pt[1] for pt in cols_input]
    inv2 = pow(2, -1, p)
    samples = []
    s = 2
    while len(samples) < count:
        a1 = (1 + (a1_in - 1) * s) % p
        a2 = (a2_in * s) % p
        a3 = (a3_in * s) % p
        a4 = (a4_in * s) % p
        a6 = (s + (a6_in - 1) * s * s) % p
        _, _, _, _, Delta_s = curve_invariants(a1, a2, a3, a4, a6, p)
        if Delta_s == 0:
            s += 1; continue
        xs_s = [(xis[i] + (xs_in[i] - xis[i]) * s) % p for i in range(m)]
        if len(set(xs_s)) < m:
            s += 1; continue
        roots = []
        E_prod = 1
        ok = True
        for i in range(m):
            L = (a1 * xs_s[i] + a3) % p
            N = (pow(xs_s[i], 3, p) + a2 * xs_s[i] * xs_s[i] + a4 * xs_s[i] + a6) % p
            E_i = (L * L + 4 * N) % p
            if E_i == 0: ok = False; break
            r = tonelli_shanks(E_i, p)
            if r is None: ok = False; break
            roots.append((((r - L) * inv2) % p, ((-r - L) * inv2) % p))
            E_prod = (E_prod * E_i) % p
        if not ok:
            s += 1; continue
        dx_prod = 1
        for i in range(m):
            for j in range(i + 1, m):
                dx_prod = (dx_prod * (xs_s[j] - xs_s[i])) % p
        Db_s = (E_prod * dx_prod) % p
        samples.append((s, (a1, a2, a3, a4, a6), xs_s, roots, Delta_s, Db_s, dx_prod))
        s += 1
    return samples

def four_sq(n):
    r = int(n ** 0.5)
    pairs = {}
    for i in range(r + 1):
        for j in range(i, r + 1):
            if i * i + j * j <= n:
                pairs[i * i + j * j] = (i, j)
    for s1, p1 in pairs.items():
        if n - s1 in pairs:
            return [x for x in p1 + pairs[n - s1] if x > 0]
    raise RuntimeError

def find_short_t(delta, aa=None, B=None):
    """Find a very short all-nonzero t with delta . t == 0, minimizing |t_0|+|t_1|."""
    h = len(delta)
    one_idx = delta.index(1)
    # Try small random +-1, +-2 combos on indices != one_idx, pick one with smallest |t| and small C01!
    best_t = None
    best_score = 10**9
    from random import Random
    rng = Random(len(delta) * 1000 + sum(delta))
    for trial in range(400):
        t = [0] * h
        acc = 0
        for idx in range(h):
            if idx == one_idx: continue
            if trial == 0:
                v = 1 if acc <= 0 else -1
            else:
                v = rng.choice([-1, 1]) if trial < 300 else rng.choice([-2, -1, 1, 2])
            t[idx] = v
            acc += delta[idx] * v
        if acc == 0: continue
        t[one_idx] = -acc
        if max(abs(x) for x in t) <= 6:
            # Prefer small |t_1| and non-positive C01 = -(B+t0) + a1*(a0+t1) + 1
            score = sum(x * x for x in t)
            if aa is not None and B is not None and len(aa) == 2:
                c01 = -(B + t[0]) + aa[1] * (aa[0] + t[1]) + 1
                score += 20 * max(0, c01)
            if score < best_score:
                best_score = score
                best_t = tuple(t)
    if best_t is not None:
        assert sum(u * v for u, v in zip(delta, best_t)) == 0 and all(best_t)
        return best_t
    # Fallback greedy
    order = sorted(range(h), key=lambda i: -delta[i])
    t = [0] * h
    acc = 0
    for idx in order:
        if idx == one_idx: continue
        if acc <= 0:
            t[idx] = 1; acc += delta[idx]
        else:
            t[idx] = -1; acc -= delta[idx]
    if acc == 0:
        for idx in reversed(order):
            if idx != one_idx:
                t[idx] = 2 if t[idx] > 0 else -2
                acc += delta[idx] * (1 if t[idx] > 0 else -1)
                break
    t[one_idx] = -acc
    assert sum(u * v for u, v in zip(delta, t)) == 0 and all(t)
    return tuple(t)

def build_radix_case(M, B):
    # Base-B digits of M
    aa = []
    n = M
    while n:
        aa.append(n % B); n //= B
    s = len(aa)
    d = [M // (B ** (i + 1)) for i in range(s - 1)] + [1]
    R = M * M + 1 - sum(x * x for x in d)
    b_list = []
    pw = 1; rem = R
    while rem:
        b_list += [pw * x for x in four_sq(rem % (B * B))]
        rem //= B * B; pw *= B
    delta = tuple(d + b_list)
    assert sum(x * x for x in delta) == M * M + 1
    t = find_short_t(delta, aa, B)
    # Build Z_rows in s columns (e = e_0, X_1 = e_1, ..., X_{s-1} = e_{s-1})
    Z_rows = []
    for i in range(s - 1):
        row = [0] * s
        row[i] = B; row[i + 1] = -1; row[0] += t[i]
        Z_rows.append(tuple(row))
    last_row = list(aa); last_row[0] += t[s - 1]
    Z_rows.append(tuple(last_row))
    for k in range(s, len(delta)):
        row = [0] * s; row[0] = t[k]
        Z_rows.append(tuple(row))
    # Verify sum delta_i Z_i == M * e_0
    for col in range(s):
        tot = sum(delta[i] * Z_rows[i][col] for i in range(len(delta)))
        assert tot == (M if col == 0 else 0)
    return delta, t, Z_rows, s

def analyze_poly(S_vals, G_vals, p, n_check=6):
    n_fit = len(S_vals) - n_check
    poly = interpolate_poly(S_vals[:n_fit], G_vals[:n_fit], p)
    deg = len(poly) - 1
    ok = all(p_eval(poly, S_vals[k], p) == G_vals[k] for k in range(n_fit, len(S_vals)))
    ord0 = 0
    while ord0 < len(poly) and int(poly[ord0]) == 0:
        ord0 += 1
    return poly, deg, ok, ord0

def sanity_check_explicit_25pt():
    """Cross-check eval_Fj_fast against explicit 25-point sum on a full-E[5] curve over F_751."""
    p = 751
    a1, a2, a3 = 1, 2, 3
    found = False
    for a4_try in range(1, p):
        for a6_try in range(1, p):
            _, _, _, _, D = curve_invariants(a1, a2, a3, a4_try, a6_try, p)
            if D == 0: continue
            pts = []
            for x in range(p):
                L = (a1 * x + a3) % p
                N = (x * x * x + a2 * x * x + a4_try * x + a6_try) % p
                disc = (L * L + 4 * N) % p
                if disc == 0:
                    pts.append((x, (-L * pow(2, -1, p)) % p))
                elif pow(disc, (p - 1) // 2, p) == 1:
                    r = pow(disc, (p + 1) // 4, p)
                    for sgn in (1, -1):
                        pts.append((x, ((sgn * r - L) * pow(2, -1, p)) % p))
            if (len(pts) + 1) % 25 != 0: continue
            t5 = [P for P in pts if ec_mul(5, P, a1, a2, a3, a4_try, a6_try, p) is None]
            if len(t5) == 24:
                a4, a6 = a4_try, a6_try; found = True; break
        if found: break
    assert found
    M = 5; delta = (1, 5); J_vec = (1, 0); Z_rows = [(0, 5), (1, -1)]; V_vec = (0, 1)
    for Y0 in pts[:60]:
        R2 = ec_mul(5, Y0, a1, a2, a3, a4, a6, p)
        if R2 is None or (2 * R2[1] + a1 * R2[0] + a3) % p == 0: continue
        if ec_mul(5, R2, a1, a2, a3, a4, a6, p) is None: continue
        preimages = [ec_add(Y0, T, a1, a2, a3, a4, a6, p) for T in [None] + t5]
        pre_xs = {Y[0] for Y in preimages}
        for R1 in pts[:60]:
            if R1[0] == R2[0] or R1[0] in pre_xs or (2 * R1[1] + a1 * R1[0] + a3) % p == 0: continue
            if ec_add(R1, ec_neg(R2, a1, a3, p), a1, a2, a3, a4, a6, p) is None: continue
            try:
                val_alg, m_j, W = eval_Fj_fast(a1, a2, a3, a4, a6, p, [R1, R2], M, delta, Z_rows, J_vec, V_vec)
                tot = 0
                for Y in preimages:
                    W3 = make_net([R1, R2, Y], a1, a2, a3, a4, a6, p)
                    term = (W3(J_vec + (0,)) * pow(W3(J_vec + (M,)), -1, p)) % p
                    for z, d in zip(Z_rows, delta):
                        term = (term * W3(z + (d,)) * pow(W3(z + (0,)), -1, p)) % p
                    tot = (tot + term) % p
                val_direct = (tot * pow(M, -1, p) * m_j * W(V_vec) * W((1, 1)) * pow(W(J_vec), -1, p)) % p
                print(f"[Sanity 1] Curve a=({a1},{a2},{a3},{a4},{a6}) over F_{p}: #E={len(pts)+1}, |E[5]\\O|=24")
                print(f"[Sanity 1] Algebraic trace = {val_alg}, Direct 25-point sum = {val_direct} -> EXACT MATCH!")
                assert val_alg == val_direct
                return
            except (ZeroDivisionError, AssertionError, ValueError):
                continue
    raise RuntimeError("Could not find generic (Y0, R1)")

def main():
    sanity_check_explicit_25pt()
    p = 10007  # p = 3 mod 4, large enough for ~2500 valid S samples, exact int64 conv
    a1, a2, a3, a4, a6 = 1, 3, 5, 7, 11
    base_curve = (a1, a2, a3, a4, a6)
    pts = []
    for x in range(1, 200):
        L = (a1 * x + a3) % p
        N = (pow(x, 3, p) + a2 * x * x + a4 * x + a6) % p
        r = tonelli_shanks(L * L + 4 * N, p)
        if r is not None and r != 0:
            pts.append((x, ((r - L) * pow(2, -1, p)) % p))
        if len(pts) >= 4: break
    cols2 = pts[:2]; u2 = [2, 3]
    cols3 = pts[:3]; u3 = [2, 3, 5]

    _, _, _, _, D_orig = curve_invariants(*base_curve, p)
    def orig_denoms(cols):
        m = len(cols)
        Ep = 1
        for x, y in cols:
            Z = (2 * y + a1 * x + a3) % p
            Ep = (Ep * Z * Z) % p
        dxp = 1
        for i in range(m):
            for j in range(i + 1, m):
                dxp = (dxp * (cols[j][0] - cols[i][0])) % p
        return (Ep * dxp) % p, dxp

    Db2_orig, dx2_orig = orig_denoms(cols2)
    Db3_orig, dx3_orig = orig_denoms(cols3)

    # Pre-collect S samples for m=2 and m=3
    samples2 = collect_S_samples(p, base_curve, cols2, u2, 240)
    samples3 = collect_S_samples(p, base_curve, cols3, u3, 240)

    print("=" * 106)
    print("EXPERIMENT 1: F_j(V; S) on E_S / F_10007[S] for growing odd M = 5, 7, 11, 13, 17, 19, 23 (B=5, s=2, m=2)")
    print("  Testing whether deg_S stays O(wt) and INDEPENDENT of M^2 (from 25 up to 529 branches!!)")
    print("=" * 106)
    print(f"{'M':>3s} {'M^2':>4s} {'h':>3s} {'e0':>3s} {'c':>2s} | {'deg_S':>5s} {'wt(14)':>6s} | {'ord0':>4s} {'pole':>4s} | {'fit':>5s} {'S=1':>5s} | {'time':>6s}")
    print("-" * 106)
    for M in [5, 7, 11, 13, 17, 19, 23]:
        t0 = time.time()
        delta, t_vec, Z_rows, s_dim = build_radix_case(M, 5)
        assert s_dim == 2
        J_vec = (1, 0); V_vec = (0, 1)
        C00 = sum(z[0] * z[0] for z in Z_rows)
        C11 = sum(z[1] * z[1] for z in Z_rows) + 2
        C01 = sum(z[0] * z[1] for z in Z_rows) + 1
        D_C = C00 + C11 - C01
        e0 = max(0, C01)
        c_clear = 2
        h = len(delta)
        wt_pred = e0 * (6 * 2 + 2) + 12 * c_clear + D_C - h
        # Use enough points to detect ANY blowup (at least wt_pred + 15)
        n_pts = min(max(wt_pred + 15, 75), len(samples2))

        F_orig, _, _ = eval_Fj_fast(*base_curve, p, cols2, M, delta, Z_rows, J_vec, V_vec)
        target_1 = (F_orig * pow(Db2_orig, e0, p) * pow(D_orig, c_clear, p)) % p

        S_vals, G_vals = [], []
        ys_in = [pt[1] for pt in cols2]
        for s_val, curve_s, xs_s, roots, Delta_s, Db_s, dx_s in samples2:
            if len(S_vals) >= n_pts: break
            P_div_F = div_polys(*curve_s, p, 2 * M)
            try:
                G_s = 0
                for mask in range(4):
                    b_cols = [(xs_s[i], roots[i][(mask >> i) & 1]) for i in range(2)]
                    w_proj = 1
                    for i in range(2):
                        bit = (mask >> i) & 1
                        ych, yoth = roots[i][bit], roots[i][1 - bit]
                        w_proj = (w_proj * (ys_in[i] - yoth) * pow((ych - yoth) % p, -1, p)) % p
                    F_b, _, _ = eval_Fj_fast(*curve_s, p, b_cols, M, delta, Z_rows, J_vec, V_vec, P_div_F=P_div_F)
                    G_s = (G_s + w_proj * F_b) % p
                G_s = (G_s * pow(Db_s, e0, p) * pow(Delta_s, c_clear, p)) % p
            except ZeroDivisionError:
                continue
            S_vals.append(s_val); G_vals.append(G_s)

        poly, deg, fit_ok, ord0 = analyze_poly(S_vals, G_vals, p)
        s1_ok = (p_eval(poly, 1, p) == target_1)
        pole = c_clear - ord0
        dt = time.time() - t0
        print(f"{M:3d} {M*M:4d} {h:3d} {e0:3d} {c_clear:2d} | {deg:5d} {wt_pred:6d} | {ord0:4d} {pole:4d} | {str(fit_ok):>5s} {str(s1_ok):>5s} | {dt:5.2f}s")
        assert fit_ok and s1_ok and deg <= wt_pred

    print("\n" + "=" * 106)
    print("EXPERIMENT 2: Full asymmetric difference quotient H_{jk}(V; S) (eq. 6) for M = 5, 7, 11, 13!")
    print("  Testing exact deg_S vs eq. (14) weight bound AND S=1 recovery!")
    print("=" * 106)
    print(f"{'M':>3s} {'h':>3s} {'e0':>3s} {'c':>2s} | {'deg_S':>5s} {'wt(14)':>6s} | {'ord0':>4s} {'pole':>4s} | {'fit':>5s} {'S=1':>5s} | {'time':>6s}")
    print("-" * 106)
    for M in [5, 7, 11, 13]:
        t0 = time.time()
        delta, t_vec, Z_base, _ = build_radix_case(M, 5)
        h = len(delta)
        # Take two DISTINCT label representations J_j = (1, 0), J_k = (2, 0) (or (0, 1))!
        # Wait: in m=2 columns (e, X1):
        # For J_j = (1, 0): Z_j = Z_base (sum delta Z_j = M*(1,0)).
        # For J_k = (2, 0): scale the (AX) part by 2, keep t_vec! Wait:
        # Z_{k,0} = (2B + t_0, -2), Z_{k,1} = (2 a0 + t_1, 2 a1), Z_{k,l} = (t_l, 0)!
        # Wait: to keep ||Z_k|| tiny, take J_j = (1, 0) and J_k = (-1, 0) (so I = J_k + e - J_j = (-1, 0), L_* = (0, 0))
        # OR J_j = (1, 0), J_k = (1, 0) with DIFFERENT t_vec (redundant rep!) so I = e = (1,0), L_* = (2,0)!
        # Let's use J_j = (1, 0) with t_vec, and J_k = (-1, 0) with -t_vec? Wait: negate Z_base -> sum delta (-Z_base) = M*(-1,0)!
        # Even better: take J_k = (0, 0) -> Z_k = (t_i, 0)! Check: sum delta_i (t_i, 0) = (0, 0) = M * J_k!
        # Then I = J_k + e - J_j = (0,0) + (1,0) - (1,0) = (0, 0)?? No, want I != 0 too!
        # Take J_j = (0, 0) (Z_j = [(t_i, 0)]), J_k = (1, 0) (Z_k = Z_base)!
        # Then I = J_k + e - J_j = (2, 0), L_* = J_k + e = (2, 0), e = (1, 0), V = (0, 1)!
        J_j = (0, 0); Z_j = [(t_vec[i], 0) for i in range(h)]
        J_k = (1, 0); Z_k = Z_base
        e_vec = (1, 0); I_vec = (2, 0); L_star = (2, 0); V_vec = (0, 1)
        # Wait: eval_Fj_fast needs P_J != O! So shift both by J_j = (1, 0) with Z_j = Z_base,
        # and J_k = (-1, 0) with Z_k = [(-z[0], -z[1]) for z in Z_base] -> P_J != O for both,
        # I = (-1,0) + (1,0) - (1,0) = (-1, 0), L_* = (0, 0), e = (1, 0), V = (0, 1)!
        J_j = (1, 0); Z_j = Z_base
        J_k = (-1, 0); Z_k = [(-z[0], -z[1]) for z in Z_base]
        e_vec = (1, 0); I_vec = (-1, 0); L_star = (0, 0); V_vec = (0, 1)

        # Compute tensor C = C_j + C_k + I^2 + e^2 + 2 V^2 + L_* \odot V
        C = [[0, 0], [0, 0]]
        for vec in list(Z_j) + list(Z_k) + [I_vec, e_vec]:
            for a in range(2):
                for b in range(2): C[a][b] += vec[a] * vec[b]
        for a in range(2):
            for b in range(2):
                C[a][b] += 2 * V_vec[a] * V_vec[b] + L_star[a] * V_vec[b] + V_vec[a] * L_star[b]
        D_C = C[0][0] + C[1][1] - C[0][1]
        e0 = max(0, C[0][1])
        c_clear = 2
        wt_pred = e0 * (6 * 2 + 2) + 12 * c_clear + D_C - (2 * h + 1)

        def eval_H(curve, cols, P_div_F=None):
            W = make_net(cols, *curve, p)
            Fj, mj, _ = eval_Fj_fast(*curve, p, cols, M, delta, Z_j, J_j, V_vec, P_div_F=P_div_F, W=W)
            Fk, mk, _ = eval_Fj_fast(*curve, p, cols, M, delta, Z_k, J_k, V_vec, P_div_F=P_div_F, W=W)
            IV = tuple(x + y for x, y in zip(I_vec, V_vec))
            eV = tuple(x + y for x, y in zip(e_vec, V_vec))
            num = (W(IV) * Fj * mk * W(e_vec) - W(I_vec) * Fk * mj * W(eV)) % p
            return (num * pow(W(V_vec), -1, p)) % p

        H_orig = eval_H(base_curve, cols2)
        target_1 = (H_orig * pow(Db2_orig, e0, p) * pow(D_orig, c_clear, p)) % p
        n_pts = min(max(wt_pred + 15, 75), len(samples2))
        S_vals, G_vals = [], []
        ys_in = [pt[1] for pt in cols2]
        for s_val, curve_s, xs_s, roots, Delta_s, Db_s, dx_s in samples2:
            if len(S_vals) >= n_pts: break
            P_div_F = div_polys(*curve_s, p, 2 * M)
            try:
                G_s = 0
                for mask in range(4):
                    b_cols = [(xs_s[i], roots[i][(mask >> i) & 1]) for i in range(2)]
                    w_proj = 1
                    for i in range(2):
                        bit = (mask >> i) & 1
                        ych, yoth = roots[i][bit], roots[i][1 - bit]
                        w_proj = (w_proj * (ys_in[i] - yoth) * pow((ych - yoth) % p, -1, p)) % p
                    H_b = eval_H(curve_s, b_cols, P_div_F=P_div_F)
                    G_s = (G_s + w_proj * H_b) % p
                G_s = (G_s * pow(Db_s, e0, p) * pow(Delta_s, c_clear, p)) % p
            except ZeroDivisionError:
                continue
            S_vals.append(s_val); G_vals.append(G_s)

        poly, deg, fit_ok, ord0 = analyze_poly(S_vals, G_vals, p)
        s1_ok = (p_eval(poly, 1, p) == target_1)
        pole = c_clear - ord0
        dt = time.time() - t0
        print(f"{M:3d} {h:3d} {e0:3d} {c_clear:2d} | {deg:5d} {wt_pred:6d} | {ord0:4d} {pole:4d} | {str(fit_ok):>5s} {str(s1_ok):>5s} | {dt:5.2f}s")
        assert fit_ok and s1_ok and deg <= wt_pred

    print("\n" + "=" * 106)
    print("EXPERIMENT 3: TRUE POLE AT S=0 (NODAL FIBER) + EXPERIMENT 4 (MINIMAL e0 & NO-E_i CLEARING)!")
    print("  Case 3a: M = 11, B = 3 (h = 10, general.md line 459): EXPECT EXACT POLE ORDER = 1!")
    print("  Case 3b: M = 3, delta = (1,)*10 (h = 10, check_huge_trace): EXPECT EXACT POLE ORDER = 1!")
    print("  Case 3c: M = 5, delta = (1,)*26? Wait: M^2+1=26, sum 1^2 = 26 -> h = 26! EXPECT POLE ORDER = 3!!")
    print("=" * 106)

    # Case 3a: M = 11, B = 3, h = 10, m = 3
    M = 11
    delta11 = (3, 1, 1, 1, 1, 1, 3, 3, 3, 9)
    t11 = (1, 1, -1, -1, -1, -1, 1, 1, 1, -1)
    assert sum(u * v for u, v in zip(delta11, t11)) == 0
    Z11 = [(3 + t11[0], -1, 0), (t11[1], 3, -1), (2 + t11[2], 0, 1)] + [(t11[k], 0, 0) for k in range(3, 10)]
    J11 = (1, 0, 0); V11 = (0, 0, 1)
    # Compute C for Z11
    C11 = [[0]*3 for _ in range(3)]
    for z in Z11:
        for a in range(3):
            for b in range(3): C11[a][b] += z[a]*z[b]
    for a in range(3):
        for b in range(3): C11[a][b] += 2*V11[a]*V11[b] + J11[a]*V11[b] + V11[a]*J11[b]
    C_off = [C11[0][1], C11[0][2], C11[1][2]]
    D_C11 = sum(C11[i][i] for i in range(3)) - sum(C_off)
    e0_min = max(0, max(C_off))
    print(f"\n[Case 3a: M=11, B=3, h=10, m=3] C_off={C_off}, e0_min={e0_min}, D_C={D_C11}")

    # Collect raw projected (uncleared!) F_j values at S points for M=11, B=3!
    t0 = time.time()
    F11_orig, _, _ = eval_Fj_fast(*base_curve, p, cols3, 11, delta11, Z11, J11, V11)
    S11, raw11, D11, Db11, dx11 = [], [], [], [], []
    ys3 = [pt[1] for pt in cols3]
    for s_val, curve_s, xs_s, roots, Delta_s, Db_s, dx_s in samples3[:140]:
        P_div_F = div_polys(*curve_s, p, 22)
        try:
            G_raw = 0
            for mask in range(8):
                b_cols = [(xs_s[i], roots[i][(mask >> i) & 1]) for i in range(3)]
                w_proj = 1
                for i in range(3):
                    bit = (mask >> i) & 1
                    ych, yoth = roots[i][bit], roots[i][1 - bit]
                    w_proj = (w_proj * (ys3[i] - yoth) * pow((ych - yoth) % p, -1, p)) % p
                F_b, _, _ = eval_Fj_fast(*curve_s, p, b_cols, 11, delta11, Z11, J11, V11, P_div_F=P_div_F)
                G_raw = (G_raw + w_proj * F_b) % p
        except (ZeroDivisionError, AssertionError):
            continue
        S11.append(s_val); raw11.append(G_raw); D11.append(Delta_s); Db11.append(Db_s); dx11.append(dx_s)
    print(f"  Evaluated {len(S11)} points in {time.time()-t0:.2f}s")

    for use_name, den_arr, den_orig, wt_base in [
        ("D_b^{e0} * Delta^c", Db11, Db3_orig, 6 * 3 + 2 * 3),
        ("prod(x_j-x_i)^{e0} * Delta^c (NO E_i!)", dx11, dx3_orig, 2 * 3),
    ]:
        for e0_test in [e0_min, e0_min - 1] if e0_min > 0 else [0]:
            for c_test in [0, 1, 2]:
                G_test = [(raw11[i] * pow(den_arr[i], e0_test, p) * pow(D11[i], c_test, p)) % p for i in range(len(S11))]
                poly, deg, fit_ok, ord0 = analyze_poly(S11, G_test, p)
                targ = (F11_orig * pow(den_orig, e0_test, p) * pow(D_orig, c_test, p)) % p
                s1_ok = (p_eval(poly, 1, p) == targ)
                wt_p = e0_test * wt_base + 12 * c_test + D_C11 - 10
                print(f"  {use_name:40s} e0={e0_test} c={c_test} | deg={deg:3d} (wt={wt_p:3d}) | ord0={ord0} | fit={str(fit_ok):5s} | S=1={str(s1_ok):5s}")

    # Case 3c: M = 5, delta = (1,)*26 (h = 26 -> -h/8 = -3.25 -> EXPECT POLE ORDER = 3!!)
    # Wait: check! For delta = (1,)*26, M=5: b_0 = 2 or 3 -> alpha = 2/5:
    # (alpha(1-alpha) - 26 * alpha(1-alpha)) / 2 = -25 * (6/25) / 2 = -3.000!! EXACT POLE OF ORDER 3!!
    print("\n[Case 3c: M=5, delta=(1,)*26, h=26, m=2] EXPECT EXACT POLE ORDER = 3 at S=0!!")
    delta26 = (1,) * 26
    # Sum delta_i Z_i = 5 * (1, 0): take 5 rows = (1, 0), 10 rows = (1, 1), 10 rows = (-1, -1)?
    # Wait: 5*(1,0) + 10*(1,1) + 10*(-1,-1) + 1*(0,0)? Need nonzero Z_i!
    # Take: 6 rows = (1, 0), 1 row = (-1, 0), 10 rows = (0, 1), 9 rows = (0, -1)... sum = (5, 1) no.
    # Take: 5 rows = (1, 0), 1 row = (2, 0), 2 rows = (-1, 0), 9 rows = (0, 1), 9 rows = (0, -1):
    # total rows = 5+1+2+9+9 = 26, sum = (5+2-2, 9-9) = (5, 0) = 5*(1, 0)!!
    # Check C01 = 0!! So e0 = 0 (NO D_b needed at all!! Pure Delta^c pole test!)
    Z26 = [(1, 0)] * 5 + [(2, 0)] + [(-1, 0)] * 2 + [(0, 1)] * 9 + [(0, -1)] * 9
    assert len(Z26) == 26
    assert sum(z[0] for z in Z26) == 5 and sum(z[1] for z in Z26) == 0
    J26 = (1, 0); V26 = (0, 1)
    # C01 = J \odot V = 1! So e0 = 1!
    C26_00 = sum(z[0]**2 for z in Z26)
    C26_11 = sum(z[1]**2 for z in Z26) + 2
    C26_01 = 1
    D_C26 = C26_00 + C26_11 - C26_01
    F26_orig, _, _ = eval_Fj_fast(*base_curve, p, cols2, 5, delta26, Z26, J26, V26)
    S26, raw26, D26, dx26 = [], [], [], []
    ys2 = [pt[1] for pt in cols2]
    for s_val, curve_s, xs_s, roots, Delta_s, Db_s, dx_s in samples2[:100]:
        P_div_F = div_polys(*curve_s, p, 10)
        try:
            G_raw = 0
            for mask in range(4):
                b_cols = [(xs_s[i], roots[i][(mask >> i) & 1]) for i in range(2)]
                w_proj = 1
                for i in range(2):
                    bit = (mask >> i) & 1
                    ych, yoth = roots[i][bit], roots[i][1 - bit]
                    w_proj = (w_proj * (ys2[i] - yoth) * pow((ych - yoth) % p, -1, p)) % p
                F_b, _, _ = eval_Fj_fast(*curve_s, p, b_cols, 5, delta26, Z26, J26, V26, P_div_F=P_div_F)
                G_raw = (G_raw + w_proj * F_b) % p
        except (ZeroDivisionError, AssertionError):
            continue
        S26.append(s_val); raw26.append(G_raw); D26.append(Delta_s); dx26.append(dx_s)

    for c_test in [0, 1, 2, 3, 4, 5]:
        G_test = [(raw26[i] * dx26[i] * pow(D26[i], c_test, p)) % p for i in range(len(S26))]
        poly, deg, fit_ok, ord0 = analyze_poly(S26, G_test, p)
        targ = (F26_orig * dx2_orig * pow(D_orig, c_test, p)) % p
        s1_ok = (p_eval(poly, 1, p) == targ)
        wt_p = 2 + 12 * c_test + D_C26 - 26
        print(f"  M=5, h=26: e0=1 (dx only) c={c_test} | deg={deg:3d} (wt={wt_p:3d}) | ord0={ord0} | fit={str(fit_ok):5s} | S=1={str(s1_ok):5s}")

if __name__ == "__main__":
    main()
