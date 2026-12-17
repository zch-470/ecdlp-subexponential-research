"""
Independent Adversarial Verification Suite for Astra's general.md Sections 6 & 7.
Author: verifier-deep (written 100% from scratch from general.md equations).

Tests:
  [TEST 1A] EXACT EQUIVALENCE: Direct Quotient-Ring Trace Eq.(15) vs Sec 7 Short-Lattice
            Eq.(16) + Eq.(18) + Sec 7.4 Char-2 Integral Exponents (F_101, char-2 F_64,
            char-3 F_81; V != 0 and V == 0!).
  [TEST 1B] LIVE END-TO-END ALGEBRAIC CURVE E_S POLYNOMIALITY, M-INDEPENDENT deg_S,
            NEGATIVE-POLE NECESSITY, AND EXACT S=1 EVALUATION (F_101, F_109, char-2 F_64,
            char-3 F_81; FULL literal D_b^{e0} Delta^{h+2}; growing M = 3..27, M^2 = 9..729!).
  [TEST 2]  60-DIGIT COMPLEX WEIERSTRASS SIGMA AUDIT OF EQ. (4), (6), (15), (16), (18)
            (including opposite-sign test on t^{b0^2} Z^{2b0} R^{b0} and V -> 0 derivative).
  [TEST 3]  ADVERSARIAL STRESS-TEST OF SEC 7.2 UNIMODULAR EQ. (17), ||(A^t)^{-1}||,
            DYADIC RELAXATION |E| <= D_* AT HUGE M ~ 10^36, BINOMIAL-BASIS INTEGRALITY,
            EXACT chi BOUNDARIES, AND SEC 7.3 a'=0 TAIL-PAIRING HORIZON.
  [TEST 4]  NEGATIVE t-POWER SHARPNESS & NECESSITY OF Delta^c ACROSS LEGAL (B, M).
"""

from collections import defaultdict
from math import isqrt
from random import Random
import mpmath as mp


# ==============================================================================
# PART 0: GENERIC FINITE FIELD & POWER SERIES ARITHMETIC (ALL CHARS, INCL. 2, 3)
# ==============================================================================

class FinField:
    """Exact finite field F_p or F_{p^k} = F_p[x]/(irred), using int-indexed lookup tables for q <= 256."""
    def __init__(self, p, irred=None):
        self.p = p
        self.zero = 0
        self.one = 1
        if irred is None:
            self.deg = 1
            self.q = p
            self.irred = None
            self.use_tab = False
        else:
            self.deg = len(irred) - 1
            assert irred[-1] % p == 1
            self.irred = tuple(c % p for c in irred)
            self.q = p ** self.deg
            self.use_tab = True
            # Encode tuple (c0, c1, ..., c_{d-1}) as int sum c_i p^i
            q = self.q
            d = self.deg
            def to_tup(n):
                t = []
                for _ in range(d):
                    t.append(n % p)
                    n //= p
                return t
            def from_tup(t):
                v = 0
                for c in reversed(t):
                    v = v * p + c
                return v
            tups = [to_tup(i) for i in range(q)]
            self.add_tab = [[0] * q for _ in range(q)]
            self.sub_tab = [[0] * q for _ in range(q)]
            self.mul_tab = [[0] * q for _ in range(q)]
            self.neg_tab = [0] * q
            for i in range(q):
                ti = tups[i]
                self.neg_tab[i] = from_tup([(-x) % p for x in ti])
                for j in range(q):
                    tj = tups[j]
                    self.add_tab[i][j] = from_tup([(x + y) % p for x, y in zip(ti, tj)])
                    self.sub_tab[i][j] = from_tup([(x - y) % p for x, y in zip(ti, tj)])
                    res = [0] * (2 * d - 1)
                    for a_i, ai in enumerate(ti):
                        if ai:
                            for b_j, bj in enumerate(tj):
                                if bj:
                                    res[a_i + b_j] += ai * bj
                    for k in range(2 * d - 2, d - 1, -1):
                        c = res[k] % p
                        if c:
                            for r in range(d):
                                res[k - d + r] -= c * self.irred[r]
                    self.mul_tab[i][j] = from_tup([res[r] % p for r in range(d)])
            self.inv_tab = [0] * q
            for i in range(1, q):
                for j in range(1, q):
                    if self.mul_tab[i][j] == 1:
                        self.inv_tab[i] = j
                        break
                assert self.inv_tab[i] != 0

    def of_int(self, n):
        return n % self.p

    def add(self, a, b):
        return self.add_tab[a][b] if self.use_tab else (a + b) % self.p

    def sub(self, a, b):
        return self.sub_tab[a][b] if self.use_tab else (a - b) % self.p

    def neg(self, a):
        return self.neg_tab[a] if self.use_tab else (-a) % self.p

    def mul(self, a, b):
        return self.mul_tab[a][b] if self.use_tab else (a * b) % self.p

    def pow(self, a, e):
        if e < 0:
            a = self.inv(a)
            e = -e
        res = 1
        base = a
        if self.use_tab:
            mt = self.mul_tab
            while e > 0:
                if e & 1:
                    res = mt[res][base]
                base = mt[base][base]
                e >>= 1
            return res
        return pow(a, e, self.p)

    def inv(self, a):
        assert a != 0, "Division by zero in FinField"
        return self.inv_tab[a] if self.use_tab else pow(a, -1, self.p)

    def is_zero(self, a):
        return a == 0

    def all_elems(self):
        return list(range(self.q))


class SeriesOps:
    """Truncated power series arithmetic in F[[X]]/(X^{N+1})."""
    def __init__(self, F, N):
        self.F = F
        self.N = N
        self.zero = [F.zero] * (N + 1)
        self.one = [F.one] + [F.zero] * N

    def const(self, c):
        out = [self.F.zero] * (self.N + 1)
        out[0] = c
        return out

    def add(self, a, b):
        F = self.F
        return [F.add(x, y) for x, y in zip(a, b)]

    def sub(self, a, b):
        F = self.F
        return [F.sub(x, y) for x, y in zip(a, b)]

    def neg(self, a):
        F = self.F
        return [F.neg(x) for x in a]

    def scale(self, a, c):
        F = self.F
        if F.is_zero(c):
            return list(self.zero)
        return [F.mul(x, c) for x in a]

    def mul(self, a, b):
        F = self.F
        N = self.N
        out = [0] * (N + 1)
        if not F.use_tab:
            p = F.p
            for i, ai in enumerate(a):
                if ai:
                    for j in range(N + 1 - i):
                        bj = b[j]
                        if bj:
                            out[i + j] += ai * bj
            return [x % p for x in out]
        at, mt = F.add_tab, F.mul_tab
        for i, ai in enumerate(a):
            if ai:
                mt_i = mt[ai]
                for j in range(N + 1 - i):
                    bj = b[j]
                    if bj:
                        out[i + j] = at[out[i + j]][mt_i[bj]]
        return out

    def inv(self, a):
        F = self.F
        N = self.N
        assert not F.is_zero(a[0]), "Cannot invert non-unit series"
        inv0 = F.inv(a[0])
        res = [F.zero] * (N + 1)
        res[0] = inv0
        for k in range(1, N + 1):
            s = F.zero
            for j in range(1, k + 1):
                if not F.is_zero(a[j]) and not F.is_zero(res[k - j]):
                    s = F.add(s, F.mul(a[j], res[k - j]))
            res[k] = F.mul(F.neg(s), inv0)
        return res

    def pow(self, a, e):
        if e == 0:
            return list(self.one)
        if e < 0:
            a = self.inv(a)
            e = -e
        res = list(self.one)
        base = list(a)
        while e > 0:
            if e & 1:
                res = self.mul(res, base)
            e >>= 1
            if e:
                base = self.mul(base, base)
        return res

    def shift(self, a, k):
        F = self.F
        N = self.N
        if k == 0:
            return list(a)
        if k > 0:
            if k > N:
                return list(self.zero)
            return [F.zero] * k + a[:N + 1 - k]
        m = -k
        for i in range(min(m, N + 1)):
            assert F.is_zero(a[i]), f"Nonzero coeff at order {i} when shifting by {k}"
        return a[m:] + [F.zero] * min(m, N + 1)

    def compose(self, f, g):
        F = self.F
        assert F.is_zero(g[0]), "compose requires g(0) == 0"
        N = self.N
        res = self.const(f[0])
        gp = list(self.one)
        for k in range(1, N + 1):
            gp = self.mul(gp, g)
            fk = f[k]
            if not F.is_zero(fk):
                for j in range(k, N + 1):
                    if not F.is_zero(gp[j]):
                        res[j] = F.add(res[j], F.mul(fk, gp[j]))
        return res

    def rev(self, g):
        F = self.F
        N = self.N
        assert F.is_zero(g[0]) and not F.is_zero(g[1])
        inv1 = F.inv(g[1])
        gp = [F.mul(g[k], F.of_int(k)) for k in range(1, N + 1)] + [F.zero]
        h = [F.zero] * (N + 1)
        h[1] = inv1
        prec = 1
        while prec < N:
            nxt = min(2 * prec, N)
            od = SeriesOps(F, nxt)
            hd = h[:nxt + 1]
            gh = od.compose(g[:nxt + 1], hd)
            gh[1] = F.sub(gh[1], F.one)
            gph = od.compose(gp[:nxt + 1], hd)
            h[:nxt + 1] = od.sub(hd, od.mul(gh, od.inv(gph)))
            prec = nxt
        return h

    def eval_at_one(self, f):
        F = self.F
        s = F.zero
        for c in f:
            s = F.add(s, c)
        return s

    def degree(self, f):
        F = self.F
        for i in range(len(f) - 1, -1, -1):
            if not F.is_zero(f[i]):
                return i
        return -1


# ==============================================================================
# PART 1: LEGAL (B, M) RADIX MATRIX, 4-SQUARES, GREEDY c_l, SHORT NONZERO t
# ==============================================================================

def four_squares_small(n):
    r = isqrt(n)
    if r * r == n:
        return [r] if r > 0 else []
    pairs = {}
    for a in range(r + 1):
        a2 = a * a
        for b in range(a, r + 1):
            s = a2 + b * b
            if s <= n and s not in pairs:
                pairs[s] = (a, b)
    if n in pairs:
        return [x for x in pairs[n] if x > 0]
    for s, (a, b) in pairs.items():
        if n - s in pairs:
            c, d = pairs[n - s]
            return [x for x in (a, b, c, d) if x > 0]
    raise RuntimeError(f"4-squares failed for {n}")


def build_legal_radix_data(M, B):
    assert M >= B and M % 2 == 1 and B >= 3
    digits = []
    tmp = M
    while tmp:
        digits.append(tmp % B)
        tmp //= B
    s = len(digits)
    assert s >= 2 and digits[-1] > 0

    A = []
    for i in range(s - 1):
        row = [0] * s
        row[i] = B
        row[i + 1] = -1
        A.append(row)
    A.append(list(digits))

    d = [M // (B ** (i + 1)) for i in range(s - 1)] + [1]
    for j in range(s):
        assert sum(d[i] * A[i][j] for i in range(s)) == (M if j == 0 else 0)

    R_val = M * M + 1 - sum(x * x for x in d)
    assert R_val > 0
    b = []
    rem = R_val
    Bpow = 1
    B2 = B * B
    while rem > 0:
        dig = rem % B2
        rem //= B2
        if dig > 0:
            for u in four_squares_small(dig):
                b.append(u * Bpow)
        Bpow *= B
    delta = d + b
    h = len(delta)
    assert sum(x * x for x in delta) == M * M + 1
    assert sum(delta) % 2 == 0

    c_rows = []
    for bl in b:
        row = []
        v = bl
        for di in d:
            q, v = divmod(v, di)
            row.append(q)
        assert v == 0 and all(0 <= q < 2 * B for q in row)
        assert sum(q * di for q, di in zip(row, d)) == bl
        c_rows.append(row)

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
    for l, crow in enumerate(c_rows):
        v = [0] * h
        v[s + l] = 1
        for u in range(s):
            v[u] = -crow[u]
        rels.append(v)

    last_rel = {}
    for idx, v in enumerate(rels):
        for coord, val in enumerate(v):
            if val != 0:
                last_rel[coord] = idx
    assert len(last_rel) == h

    t_vec = [0] * h
    for idx, v in enumerate(rels):
        critical = [c for c, lr in last_rel.items() if lr == idx]
        best_m, best_norm = None, None
        for mag in range(1, h + 3):
            for mult in (mag, -mag):
                cand = [t_vec[c] + mult * v[c] for c in range(h)]
                if any(cand[c] == 0 for c in critical):
                    continue
                nm = sum(x * x for x in cand)
                if best_norm is None or nm < best_norm:
                    best_norm, best_m = nm, mult
            if best_m is not None:
                break
        for c in range(h):
            t_vec[c] += best_m * v[c]

    assert all(x != 0 for x in t_vec)
    assert sum(x * y for x, y in zip(t_vec, delta)) == 0
    return {
        "M": M, "B": B, "s": s, "h": h, "digits": digits,
        "A": A, "d": d, "b": b, "delta": delta, "c_rows": c_rows, "t_vec": t_vec
    }


# ==============================================================================
# PART 2: FAST NEWTON TATE DEFORMATION E_S + TWO INDEPENDENT TRACE ENGINES
#   Engine A: Exact Quotient-Ring Trace F((t))[Y]/(Y^M - Z t^{b0}) (Eq. 15, ALL chars!)
#   Engine B: Direct Section 7 Short-Lattice Formula (Eq. 16 + Eq. 18 + Sec 7.4)
# ==============================================================================

def compute_tate_E_S(F, N, curve_a, x_vals, u_vals):
    ops = SeriesOps(F, N)
    a1, a2, a3, a4, a6 = curve_a
    m = len(x_vals)

    xi = []
    for u in u_vals:
        om = F.sub(F.one, u)
        xi.append(F.mul(u, F.inv(F.mul(om, om))))

    def lin(c0, c1):
        s = list(ops.zero)
        s[0] = c0
        if N >= 1:
            s[1] = c1
        return s

    a1_S = lin(F.one, F.sub(a1, F.one))
    a2_S = lin(F.zero, a2)
    a3_S = lin(F.zero, a3)
    a4_S = lin(F.zero, a4)
    a6_S = list(ops.zero)
    if N >= 1:
        a6_S[1] = F.one
    if N >= 2:
        a6_S[2] = F.sub(a6, F.one)
    a_S = (a1_S, a2_S, a3_S, a4_S, a6_S)
    x_S = [lin(xi[j], F.sub(x_vals[j], xi[j])) for j in range(m)]

    S3 = [0] * (N + 1)
    S5 = [0] * (N + 1)
    for k in range(1, N + 1):
        k3 = k ** 3
        k5 = k ** 5
        for mult in range(k, N + 1, k):
            S3[mult] += k3
            S5[mult] += k5
    A4_t = [F.of_int(-5 * S3[k]) for k in range(N + 1)]
    A6_t = [F.of_int(-(5 * S3[k] + 7 * S5[k]) // 12) for k in range(N + 1)]
    A4p_t = [F.mul(A4_t[k], F.of_int(k)) for k in range(1, N + 1)] + [F.zero]
    A6p_t = [F.mul(A6_t[k], F.of_int(k)) for k in range(1, N + 1)] + [F.zero]

    gamma = list(ops.one)
    w, r, z, t = list(ops.zero), list(ops.zero), list(ops.zero), list(ops.zero)
    prec = 0
    while prec < N:
        nxt = min(max(2 * prec, 1), N)
        od = SeriesOps(F, nxt)
        gd, wd, rd, zd, td = gamma[:nxt+1], w[:nxt+1], r[:nxt+1], z[:nxt+1], t[:nxt+1]
        a1d, a2d, a3d, a4d, a6d = (s[:nxt+1] for s in a_S)
        r2 = od.mul(rd, rd)
        r3 = od.mul(r2, rd)
        w2 = od.mul(wd, wd)
        z2 = od.mul(zd, zd)
        rw = od.mul(rd, wd)
        rz = od.mul(rd, zd)
        wz = od.mul(wd, zd)
        g2 = od.mul(gd, gd)
        g3 = od.mul(g2, gd)
        g4 = od.mul(g2, g2)
        g5 = od.mul(g4, gd)
        g6 = od.mul(g4, g2)
        A4_c = od.compose(A4_t[:nxt+1], td)
        A6_c = od.compose(A6_t[:nxt+1], td)
        A4p_c = od.compose(A4p_t[:nxt+1], td)
        A6p_c = od.compose(A6p_t[:nxt+1], td)

        F1 = od.sub(od.add(a1d, od.scale(wd, F.of_int(2))), gd)
        F2 = od.sub(od.add(a2d, od.scale(rd, F.of_int(3))), od.add(od.mul(wd, a1d), w2))
        F3 = od.add(od.add(a3d, od.mul(rd, a1d)), od.scale(zd, F.of_int(2)))
        F4 = od.sub(
            od.add(od.add(a4d, od.scale(od.mul(rd, a2d), F.of_int(2))), od.scale(r2, F.of_int(3))),
            od.add(od.add(od.mul(wd, a3d), od.mul(od.add(zd, rw), a1d)),
                   od.add(od.scale(wz, F.of_int(2)), od.mul(g4, A4_c)))
        )
        F5 = od.sub(
            od.add(od.add(a6d, od.mul(rd, a4d)), od.add(od.mul(r2, a2d), r3)),
            od.add(od.add(od.mul(zd, a3d), od.mul(rz, a1d)), od.add(z2, od.mul(g6, A6_c)))
        )
        J = [
            [od.const(F.neg(F.one)), od.const(F.of_int(2)), od.zero, od.zero, od.zero],
            [od.zero, od.neg(od.add(a1d, od.scale(wd, F.of_int(2)))), od.const(F.of_int(3)), od.zero, od.zero],
            [od.zero, od.zero, a1d, od.const(F.of_int(2)), od.zero],
            [od.neg(od.scale(od.mul(g3, A4_c), F.of_int(4))),
             od.neg(od.add(a3d, od.add(od.mul(rd, a1d), od.scale(zd, F.of_int(2))))),
             od.sub(od.add(od.scale(a2d, F.of_int(2)), od.scale(rd, F.of_int(6))), od.mul(wd, a1d)),
             od.neg(od.add(a1d, od.scale(wd, F.of_int(2)))),
             od.neg(od.mul(g4, A4p_c))],
            [od.neg(od.scale(od.mul(g5, A6_c), F.of_int(6))),
             od.zero,
             od.sub(od.add(a4d, od.add(od.scale(od.mul(rd, a2d), F.of_int(2)), od.scale(r2, F.of_int(3)))),
                    od.mul(zd, a1d)),
             od.neg(od.add(a3d, od.add(od.mul(rd, a1d), od.scale(zd, F.of_int(2))))),
             od.neg(od.mul(g6, A6p_c))],
        ]
        rhs = [F1, F2, F3, F4, F5]
        for col in range(5):
            inv_piv = od.inv(J[col][col])
            for j in range(col, 5):
                J[col][j] = od.mul(J[col][j], inv_piv)
            rhs[col] = od.mul(rhs[col], inv_piv)
            for row in range(5):
                if row != col and any(not F.is_zero(c) for c in J[row][col]):
                    fac = J[row][col]
                    for j in range(col, 5):
                        J[row][j] = od.sub(J[row][j], od.mul(fac, J[col][j]))
                    rhs[row] = od.sub(rhs[row], od.mul(fac, rhs[col]))
        gamma[:nxt+1] = od.sub(gd, rhs[0])
        w[:nxt+1] = od.sub(wd, rhs[1])
        r[:nxt+1] = od.sub(rd, rhs[2])
        z[:nxt+1] = od.sub(zd, rhs[3])
        t[:nxt+1] = od.sub(td, rhs[4])
        prec = nxt

    assert t[0] == F.zero and t[1] == F.neg(F.one)
    S_t = ops.rev(t)

    b2 = ops.add(ops.mul(a1_S, a1_S), ops.scale(a2_S, F.of_int(4)))
    b4 = ops.add(ops.scale(a4_S, F.of_int(2)), ops.mul(a1_S, a3_S))
    b6 = ops.add(ops.mul(a3_S, a3_S), ops.scale(a6_S, F.of_int(4)))
    b8 = ops.sub(
        ops.add(ops.add(ops.mul(ops.mul(a1_S, a1_S), a6_S),
                        ops.scale(ops.mul(a2_S, a6_S), F.of_int(4))),
                ops.mul(a2_S, ops.mul(a3_S, a3_S))),
        ops.add(ops.mul(ops.mul(a1_S, a3_S), a4_S), ops.mul(a4_S, a4_S))
    )
    Delta_S = ops.add(
        ops.sub(ops.sub(ops.neg(ops.mul(ops.mul(b2, b2), b8)),
                        ops.scale(ops.pow(b4, 3), F.of_int(8))),
                ops.scale(ops.mul(b6, b6), F.of_int(27))),
        ops.scale(ops.mul(ops.mul(b2, b4), b6), F.of_int(9))
    )
    assert Delta_S[0] == F.zero and Delta_S[1] == F.neg(F.one)

    Db_S = list(ops.one)
    for j in range(m):
        xj = x_S[j]
        xj2 = ops.mul(xj, xj)
        xj3 = ops.mul(xj2, xj)
        L = ops.add(ops.mul(a1_S, xj), a3_S)
        R_poly = ops.add(ops.add(xj3, ops.mul(a2_S, xj2)),
                         ops.add(ops.mul(a4_S, xj), a6_S))
        Db_S = ops.mul(Db_S, ops.add(ops.mul(L, L), ops.scale(R_poly, F.of_int(4))))
    for i in range(m):
        for j in range(i + 1, m):
            Db_S = ops.mul(Db_S, ops.sub(x_S[j], x_S[i]))
    assert not F.is_zero(Db_S[0])

    gamma_t = ops.compose(gamma, S_t)
    w_t = ops.compose(w, S_t)
    r_t = ops.compose(r, S_t)
    z_t = ops.compose(z, S_t)
    g2_t = ops.mul(gamma_t, gamma_t)
    g3_t = ops.mul(g2_t, gamma_t)
    x_t_list = [ops.compose(xs, S_t) for xs in x_S]

    def eval_tate_X_and_dX(U_series, d_max):
        od = SeriesOps(F, d_max)
        U = U_series[:d_max + 1]
        omU = od.sub(od.one, U)
        inv_omU = od.inv(omU)
        inv_omU2 = od.mul(inv_omU, inv_omU)
        inv_omU3 = od.mul(inv_omU2, inv_omU)
        res = od.mul(U, inv_omU2)
        dres = od.mul(od.add(od.one, U), inv_omU3)
        U_inv = od.inv(U)
        Uk, Uik = list(od.one), list(od.one)
        for k in range(1, d_max + 1):
            Uk = od.mul(Uk, U)
            Uik = od.mul(Uik, U_inv)
            coeff = [F.zero] * (d_max + 1)
            ck = F.of_int(k)
            for ak in range(k, d_max + 1, k):
                coeff[ak] = ck
            res = od.add(res, od.mul(coeff, od.sub(od.add(Uk, Uik), od.const(F.of_int(2)))))
            dres = od.add(dres, od.mul(coeff, od.scale(od.mul(U_inv, od.sub(Uk, Uik)), ck)))
        return res, dres

    def eval_tate_Y(U_series):
        U = U_series
        omU = ops.sub(ops.one, U)
        res = ops.mul(ops.mul(U, U), ops.inv(ops.pow(omU, 3)))
        U_inv = ops.inv(U)
        Uk, Uik = list(ops.one), list(ops.one)
        for k in range(1, N + 1):
            Uk = ops.mul(Uk, U)
            Uik = ops.mul(Uik, U_inv)
            coeff = [F.zero] * (N + 1)
            for ak in range(k, N + 1, k):
                coeff[ak] = F.one
            term = ops.add(
                ops.sub(ops.scale(Uk, F.of_int(k * (k - 1) // 2)),
                        ops.scale(Uik, F.of_int(k * (k + 1) // 2))),
                ops.const(F.of_int(k))
            )
            res = ops.add(res, ops.mul(coeff, term))
        return res

    U_t_branches, Y_S_branches = [], []
    inv_g2_t = ops.inv(g2_t)
    for j in range(m):
        u_pair, y_pair = [], []
        target = ops.mul(ops.sub(x_t_list[j], r_t), inv_g2_t)
        for eps_u in (u_vals[j], F.inv(u_vals[j])):
            U = [F.zero] * (N + 1)
            U[0] = eps_u
            prec_u = 0
            while prec_u < N:
                nxt = min(max(2 * prec_u, 1), N)
                od = SeriesOps(F, nxt)
                X_val, dX_val = eval_tate_X_and_dX(U, nxt)
                U[:nxt + 1] = od.sub(U[:nxt + 1], od.mul(od.sub(X_val, target[:nxt + 1]), od.inv(dX_val)))
                prec_u = nxt
            Yt = eval_tate_Y(U)
            Xt, _ = eval_tate_X_and_dX(U, N)
            assert Xt == target
            yt_val = ops.add(ops.add(ops.mul(g3_t, Yt), ops.mul(ops.mul(w_t, g2_t), Xt)), z_t)
            yS_val = ops.compose(yt_val, t)
            lhs_eq = ops.add(ops.mul(yS_val, yS_val), ops.mul(ops.add(ops.mul(a1_S, x_S[j]), a3_S), yS_val))
            xj = x_S[j]
            rhs_eq = ops.add(ops.add(ops.pow(xj, 3), ops.mul(a2_S, ops.mul(xj, xj))),
                             ops.add(ops.mul(a4_S, xj), a6_S))
            assert lhs_eq == rhs_eq
            u_pair.append(U)
            y_pair.append(yS_val)
        U_t_branches.append(tuple(u_pair))
        Y_S_branches.append(tuple(y_pair))

    return {
        "t_S": t, "S_t": S_t, "gamma_t": gamma_t, "a_S": a_S, "x_S": x_S,
        "Db_S": Db_S, "Delta_S": Delta_S,
        "U_t_branches": U_t_branches, "Y_S_branches": Y_S_branches,
    }


def eval_theta_series(ops, U_t, deriv=False):
    """Theta(U, t) or (U d/dU) Theta(U, t) mod t^{N+1}."""
    F = ops.F
    N = ops.N
    U_inv = ops.inv(U_t)
    out = list(ops.zero)
    if not deriv:
        out[0] = F.one
    Ul = list(ops.one)
    l = 1
    while True:
        e = l * (l - 1) // 2
        if e > N:
            break
        Ul = ops.mul(Ul, U_t)
        c = F.of_int(((-1) if (l & 1) else 1) * (l if deriv else 1))
        out = ops.add(out, ops.shift(ops.scale(Ul, c), e))
        l += 1
    Uil = list(ops.one)
    l = -1
    while True:
        e = l * (l - 1) // 2
        if e > N:
            break
        Uil = ops.mul(Uil, U_inv)
        c = F.of_int(((-1) if (l & 1) else 1) * (l if deriv else 1))
        out = ops.add(out, ops.shift(ops.scale(Uil, c), e))
        l -= 1
    return out


def eval_lambda_series(ops):
    F = ops.F
    N = ops.N
    out = list(ops.one)
    for k in range(1, N + 1):
        for _ in range(3):
            for i in range(N, k - 1, -1):
                out[i] = F.sub(out[i], out[i - k])
    return out


def eval_F_sharp_quotient_ring(ops_src, N_out, delta, A_list, R_t, Z_t, c_pow, deriv_at_Z1=False):
    """
    ENGINE A (100% direct eq. 15 via quotient ring F((t))[Y] / (Y^M - Z t^{b0})):
    Computes t^{c_pow} * F^sharp(Z, t) mod t^{N_out+1}, using input series of precision ops_src.N >= N_out + h + 3.
    """
    F = ops_src.F
    N_src = ops_src.N
    N = N_out
    ops = SeriesOps(F, N_out)
    A_list_out = [a[:N_out + 1] for a in A_list]
    R_t_out = R_t[:N_out + 1]
    Z_t_out = Z_t[:N_out + 1]
    h = len(delta)
    M = isqrt(sum(d * d for d in delta) - 1)
    assert sum(d * d for d in delta) == M * M + 1
    e_Y = (1 - M - sum(delta)) // 2
    assert 2 * e_Y == 1 - M - sum(delta)
    invM = F.inv(F.of_int(M))

    Z_is_one = (Z_t_out == ops.one)
    if deriv_at_Z1:
        assert Z_is_one

    R_pows = {0: list(ops.one)}
    for b0 in range(1, M):
        R_pows[b0] = ops.mul(R_pows[b0 - 1], R_t_out)

    total_out = list(ops.zero)

    # --- CASE b0 = 0 (Y^M = Z) ---
    if Z_is_one:
        if not deriv_at_Z1:
            m_prod = list(ops.one)
            for At in A_list_out:
                m_prod = ops.mul(m_prod, eval_theta_series(ops, At))
            total_out = ops.add(total_out, ops.shift(m_prod, c_pow))
        else:
            th_A = [eval_theta_series(ops, At) for At in A_list_out]
            dth_A = [eval_theta_series(ops, At, deriv=True) for At in A_list_out]
            m_prod = list(ops.one)
            for s_a in th_A:
                m_prod = ops.mul(m_prod, s_a)
            pref_p = [list(ops.one)]
            for s_a in th_A:
                pref_p.append(ops.mul(pref_p[-1], s_a))
            suff_p = [list(ops.one)] * (h + 1)
            for i in range(h - 1, -1, -1):
                suff_p[i] = ops.mul(suff_p[i + 1], th_A[i])
            der_sum = ops.scale(m_prod, F.of_int(-(sum(delta) // 2)))
            for i in range(h):
                piece = ops.mul(ops.mul(pref_p[i], dth_A[i]), suff_p[i + 1])
                der_sum = ops.add(der_sum, ops.scale(piece, F.of_int(delta[i])))
            total_out = ops.add(total_out, ops.shift(ops.scale(der_sum, invM), c_pow))

            vec = [list(ops.zero) for _ in range(M)]
            vec[e_Y % M] = list(ops.one)
            for i in range(h):
                di = delta[i]
                At = A_list_out[i]
                At_inv = ops.inv(At)
                new_vec = [list(ops.zero) for _ in range(M)]
                for r in range(M):
                    new_vec[r] = ops.add(new_vec[r], vec[r])
                for sign_dir, step_A in ((1, At), (-1, At_inv)):
                    Al = list(ops.one)
                    l = sign_dir
                    while True:
                        e_t = l * (l - 1) // 2
                        if e_t > N:
                            break
                        Al = ops.mul(Al, step_A)
                        c_s = F.neg(F.one) if (l & 1) else F.one
                        fac = ops.shift(ops.scale(Al, c_s), e_t)
                        sh_r = (di * l) % M
                        for r in range(M):
                            if any(not F.is_zero(x) for x in vec[r]):
                                new_vec[(r + sh_r) % M] = ops.add(new_vec[(r + sh_r) % M], ops.mul(vec[r], fac))
                        l += sign_dir
                vec = new_vec
            mean_v = list(ops.zero)
            for r in range(M):
                mean_v = ops.add(mean_v, vec[r])
            mean_v = ops.scale(mean_v, invM)
            rhs_v = [ops.sub(vec[r], mean_v) for r in range(M)]
            theta_tail = []
            for l in range(-isqrt(2 * N) - 2, isqrt(2 * N) + 3):
                if l in (0, 1):
                    continue
                et = l * (l - 1) // 2
                if et <= N:
                    theta_tail.append((et, l % M, F.neg(F.one) if (l & 1) else F.one))
            g_v = [[F.zero] * (N + 1) for _ in range(M)]
            for k in range(N + 1):
                c_k = [rhs_v[r][k] for r in range(M)]
                for et, sh_r, sgn in theta_tail:
                    if et <= k:
                        for r in range(M):
                            v_prev = g_v[r][k - et]
                            if not F.is_zero(v_prev):
                                idx = (r + sh_r) % M
                                c_k[idx] = F.sub(c_k[idx], F.mul(sgn, v_prev))
                b_arr = [F.zero] * M
                for r in range(1, M):
                    b_arr[r] = F.add(b_arr[r - 1], c_k[r])
                s_b = F.zero
                for r in range(M):
                    s_b = F.add(s_b, b_arr[r])
                shift_b = F.mul(s_b, invM)
                for r in range(M):
                    g_v[r][k] = F.sub(b_arr[r], shift_b)
            neg_Lam = ops.neg(eval_lambda_series(ops))
            total_out = ops.add(total_out, ops.shift(ops.mul(neg_Lam, g_v[0]), c_pow))
    else:
        vec = [list(ops.zero) for _ in range(M)]
        q_e, r_e = divmod(e_Y, M)
        vec[r_e] = ops.pow(Z_t_out, q_e)
        for i in range(h):
            di = delta[i]
            At = A_list_out[i]
            At_inv = ops.inv(At)
            new_vec = [list(ops.zero) for _ in range(M)]
            for r in range(M):
                new_vec[r] = ops.add(new_vec[r], vec[r])
            for sign_dir, step_A in ((1, At), (-1, At_inv)):
                Al = list(ops.one)
                l = sign_dir
                while True:
                    e_t = l * (l - 1) // 2
                    if e_t > N:
                        break
                    Al = ops.mul(Al, step_A)
                    c_s = F.neg(F.one) if (l & 1) else F.one
                    fac = ops.shift(ops.scale(Al, c_s), e_t)
                    q_l, r_l = divmod(di * l, M)
                    Z_ql = ops.pow(Z_t_out, q_l)
                    fac_q = ops.mul(fac, Z_ql)
                    fac_q1 = ops.mul(fac_q, Z_t_out)
                    for r in range(M):
                        if any(not F.is_zero(x) for x in vec[r]):
                            nr = r + r_l
                            if nr < M:
                                new_vec[nr] = ops.add(new_vec[nr], ops.mul(vec[r], fac_q))
                            else:
                                new_vec[nr - M] = ops.add(new_vec[nr - M], ops.mul(vec[r], fac_q1))
                    l += sign_dir
            vec = new_vec
        z0 = Z_t_out[0]
        inv_1mz0 = F.inv(F.sub(F.one, z0))
        theta_tail = []
        for l in range(-isqrt(2 * N) - 2, isqrt(2 * N) + 3):
            if l in (0, 1):
                continue
            et = l * (l - 1) // 2
            if et <= N:
                q_l, r_l = divmod(l, M)
                theta_tail.append((et, r_l, ops.pow(Z_t_out, q_l), ops.pow(Z_t_out, q_l + 1), F.neg(F.one) if (l & 1) else F.one))
        g_v = [[F.zero] * (N + 1) for _ in range(M)]
        for k in range(N + 1):
            c_k = [vec[r][k] for r in range(M)]
            for j in range(1, k + 1):
                if not F.is_zero(Z_t_out[j]) and not F.is_zero(g_v[M - 1][k - j]):
                    c_k[0] = F.add(c_k[0], F.mul(Z_t_out[j], g_v[M - 1][k - j]))
            for et, r_l, Zq, Zq1, sgn in theta_tail:
                if et > k:
                    continue
                rem = k - et
                for r in range(M):
                    nr = r + r_l
                    if nr < M:
                        z_ser = Zq
                    else:
                        nr -= M
                        z_ser = Zq1
                    s_val = F.zero
                    for j in range(rem + 1):
                        gv = g_v[r][j]
                        if not F.is_zero(gv) and not F.is_zero(z_ser[rem - j]):
                            s_val = F.add(s_val, F.mul(gv, z_ser[rem - j]))
                    if not F.is_zero(s_val):
                        c_k[nr] = F.sub(c_k[nr], F.mul(sgn, s_val))
            s_c = F.zero
            for r in range(M):
                s_c = F.add(s_c, c_k[r])
            a_last = F.mul(s_c, inv_1mz0)
            g_v[M - 1][k] = a_last
            g_v[0][k] = F.add(c_k[0], F.mul(z0, a_last))
            for r in range(1, M - 1):
                g_v[r][k] = F.add(g_v[r - 1][k], c_k[r])
        Th_Z = eval_theta_series(ops, Z_t_out)
        total_out = ops.add(total_out, ops.shift(ops.mul(Th_Z, g_v[0]), c_pow))

    Th_Z_or_d = ops.neg(eval_lambda_series(ops)) if deriv_at_Z1 else eval_theta_series(ops, Z_t_out)
    if Z_is_one and not deriv_at_Z1:
        return total_out

    for b0 in range(1, M):
        e_r = [(r * b0) // M for r in range(M)]
        s_r = [(r * b0) % M for r in range(M)]
        order_r = sorted(range(M), key=lambda r: s_r[r])
        q0, r0 = divmod(e_Y, M)
        cur_v = b0 * q0 + e_r[r0]
        base_final_exp = c_pow + b0 * (b0 + 1) // 2

        exact_shifts = []
        for i in range(h):
            di = delta[i]
            l_c = -(di * b0) // M
            m_sh = 10**9
            for l in range(l_c - 2, l_c + 4):
                tl = l * (l - 1) // 2
                for r in range(M):
                    q, nr = divmod(r + di * l, M)
                    sh = tl + b0 * q + e_r[nr] - e_r[r]
                    if sh < m_sh:
                        m_sh = sh
            exact_shifts.append(m_sh)
        tot_min = cur_v + sum(exact_shifts)
        need_L = N - (base_final_exp + tot_min)
        if need_L < 0:
            continue
        assert need_L <= N_src, f"Need precision {need_L} > N_src={N_src}"
        ow = SeriesOps(F, need_L)
        Z_w = Z_t[:need_L + 1]

        vec = [list(ow.zero) for _ in range(M)]
        vec[r0] = ow.pow(Z_w, q0)

        for i in range(h):
            di = delta[i]
            m_sh = exact_shifts[i]
            At = A_list[i][:need_L + 1]
            l_c = -(di * b0) // M
            l_list = []
            for direction in (-1, 1):
                l = l_c if direction == 1 else l_c - 1
                while True:
                    tl = l * (l - 1) // 2
                    min_here = min(tl + b0 * ((r + di * l) // M) + e_r[(r + di * l) % M] - e_r[r] for r in range(M))
                    if min_here - m_sh > need_L:
                        break
                    l_list.append(l)
                    l += direction
            new_vec = [list(ow.zero) for _ in range(M)]
            A_pow_cache, Z_pow_cache = {}, {}
            for l in l_list:
                if l not in A_pow_cache:
                    A_pow_cache[l] = ow.pow(At, l)
                sgn = F.neg(F.one) if (l & 1) else F.one
                Al_s = ow.scale(A_pow_cache[l], sgn)
                tl = l * (l - 1) // 2
                for r in range(M):
                    if not any(not F.is_zero(x) for x in vec[r]):
                        continue
                    q, nr = divmod(r + di * l, M)
                    sh = tl + b0 * q + e_r[nr] - e_r[r] - m_sh
                    if sh > need_L:
                        continue
                    if q not in Z_pow_cache:
                        Z_pow_cache[q] = ow.pow(Z_w, q)
                    term = ow.mul(ow.mul(vec[r], Al_s), Z_pow_cache[q])
                    new_vec[nr] = ow.add(new_vec[nr], ow.shift(term, sh))
            vec = new_vec

        Z_pow_th = {}
        th_trans = [[] for _ in range(M)]
        for direction in (-1, 1):
            l = direction
            while True:
                tl = l * (l - 1) // 2
                min_here = min(tl + b0 * ((r + l) // M) + e_r[(r + l) % M] - e_r[r] for r in range(M))
                if min_here > need_L:
                    break
                sgn = F.neg(F.one) if (l & 1) else F.one
                for r in range(M):
                    q, nr = divmod(r + l, M)
                    sh = tl + b0 * q + e_r[nr] - e_r[r]
                    if sh <= need_L:
                        assert sh > 0 or (sh == 0 and s_r[nr] > s_r[r])
                        if q not in Z_pow_th:
                            Z_pow_th[q] = ow.pow(Z_w, q)
                        th_trans[nr].append((r, sh, sgn, Z_pow_th[q]))
                l += direction

        g_v = [[F.zero] * (need_L + 1) for _ in range(M)]
        for k in range(need_L + 1):
            for nr in order_r:
                val = vec[nr][k]
                for r, sh, sgn, zq in th_trans[nr]:
                    if sh > k:
                        continue
                    rem = k - sh
                    s_val = F.zero
                    for j in range(rem + 1):
                        gv = g_v[r][j]
                        if not F.is_zero(gv) and not F.is_zero(zq[rem - j]):
                            s_val = F.add(s_val, F.mul(gv, zq[rem - j]))
                    if not F.is_zero(s_val):
                        val = F.sub(val, F.mul(sgn, s_val))
                g_v[nr][k] = val

        final_sh = base_final_exp + tot_min
        sgn_b = F.neg(F.one) if (b0 & 1) else F.one
        if final_sh >= 0:
            g0_pad = g_v[0][:N + 1] + [F.zero] * max(0, N - need_L)
            pref_b = ops.scale(ops.mul(ops.mul(ops.pow(Z_t_out, b0), R_pows[b0]), Th_Z_or_d), sgn_b)
            total_out = ops.add(total_out, ops.shift(ops.mul(pref_b, g0_pad), final_sh))
        else:
            # Negative shift: need full need_L = N - final_sh precision before shifting!
            ow2 = SeriesOps(F, need_L)
            Th_Z_w = ow2.neg(eval_lambda_series(ow2)) if deriv_at_Z1 else eval_theta_series(ow2, Z_w)
            pref_w = ow2.scale(ow2.mul(ow2.mul(ow2.pow(Z_w, b0), ow2.pow(R_t[:need_L + 1], b0)), Th_Z_w), sgn_b)
            prod_w = ow2.mul(pref_w, g_v[0])
            # Shift right by final_sh < 0 (check leading -final_sh coeffs are zero!)
            shifted = ow2.shift(prod_w, final_sh)[:N + 1]
            total_out = ops.add(total_out, shifted)

    return total_out


def compute_tc_Hjk_quotient_ring(F, N_out, N_src, gamma_t, U_cols_t, delta, Z1, Z2, J1, J2, I_vec, e_vec, V_vec, c_pow):
    """
    Compute t^{c_pow} * H_{jk}(V) mod t^{N_out+1} using Engine A (direct eq. 15 quotient-ring trace!).
    Requires gamma_t and U_cols_t of length N_src + 1 (N_src >= N_out + h + 2).
    """
    ops_s = SeriesOps(F, N_src)
    ops_o = SeriesOps(F, N_out)
    m = len(U_cols_t)
    h = len(delta)

    L_star = [J2[r] + e_vec[r] for r in range(m)]
    C = [[0] * m for _ in range(m)]
    for u in Z1 + Z2 + [I_vec, e_vec]:
        for r in range(m):
            for s in range(m):
                C[r][s] += u[r] * u[s]
    for r in range(m):
        for s in range(m):
            C[r][s] += 2 * V_vec[r] * V_vec[s] + L_star[r] * V_vec[s] + V_vec[r] * L_star[s]
    A_C = [2 * C[r][r] - sum(C[r][s] for s in range(m)) for r in range(m)]
    D_C = sum(A_C) + sum(C[r][s] for r in range(m) for s in range(r + 1, m))

    # Sec 7.4 exact integer U-exponent base vector
    base_U_exp = []
    for r in range(m):
        num = C[r][r] - I_vec[r] - e_vec[r] - sum(Z1[i][r] for i in range(h)) - sum(Z2[i][r] for i in range(h))
        assert num % 2 == 0
        base_U_exp.append(num // 2)

    Lam_s = eval_lambda_series(ops_s)
    gLam_s = ops_s.mul(gamma_t, Lam_s)
    pref = ops_s.pow(gLam_s, D_C - (2 * h + 1))
    for r in range(m):
        pref = ops_s.mul(pref, ops_s.pow(U_cols_t[r], base_U_exp[r]))
        pref = ops_s.mul(pref, ops_s.pow(eval_theta_series(ops_s, U_cols_t[r]), -A_C[r]))
    for r in range(m):
        for s in range(r + 1, m):
            if C[r][s] != 0:
                pref = ops_s.mul(pref, ops_s.pow(eval_theta_series(ops_s, ops_s.mul(U_cols_t[r], U_cols_t[s])), -C[r][s]))

    def U_monom(vec):
        res = list(ops_s.one)
        for r in range(m):
            if vec[r] != 0:
                res = ops_s.mul(res, ops_s.pow(U_cols_t[r], vec[r]))
        return res

    A1_t = [U_monom(u) for u in Z1]
    A2_t = [U_monom(u) for u in Z2]
    R1_t = U_monom(J1)
    R2_t = U_monom(J2)
    UI_t = U_monom(I_vec)
    Ue_t = U_monom(e_vec)
    Z_t = U_monom(V_vec)

    m1_t = list(ops_s.one)
    for At in A1_t:
        m1_t = ops_s.mul(m1_t, eval_theta_series(ops_s, At))
    m2_t = list(ops_s.one)
    for At in A2_t:
        m2_t = ops_s.mul(m2_t, eval_theta_series(ops_s, At))

    Th_UI = eval_theta_series(ops_s, UI_t)
    Th_Ue = eval_theta_series(ops_s, Ue_t)

    if Z_t == ops_s.one:
        dTh_UI = eval_theta_series(ops_o, UI_t[:N_out + 1], deriv=True)
        dTh_Ue = eval_theta_series(ops_o, Ue_t[:N_out + 1], deriv=True)
        dF1 = eval_F_sharp_quotient_ring(ops_s, N_out, delta, A1_t, R1_t, Z_t, c_pow, deriv_at_Z1=True)
        dF2 = eval_F_sharp_quotient_ring(ops_s, N_out, delta, A2_t, R2_t, Z_t, c_pow, deriv_at_Z1=True)
        Th_UI_o, Th_Ue_o = Th_UI[:N_out + 1], Th_Ue[:N_out + 1]
        m1_o, m2_o = m1_t[:N_out + 1], m2_t[:N_out + 1]
        ord_part = ops_o.shift(
            ops_o.mul(ops_o.sub(ops_o.mul(dTh_UI, Th_Ue_o), ops_o.mul(Th_UI_o, dTh_Ue)),
                      ops_o.mul(m1_o, m2_o)),
            c_pow
        )
        tr_part = ops_o.mul(ops_o.mul(Th_UI_o, Th_Ue_o),
                            ops_o.sub(ops_o.mul(dF1, m2_o), ops_o.mul(dF2, m1_o)))
        quot = ops_o.mul(ops_o.add(ord_part, tr_part), ops_o.inv(ops_o.neg(Lam_s[:N_out + 1])))
    else:
        F1 = eval_F_sharp_quotient_ring(ops_s, N_out, delta, A1_t, R1_t, Z_t, c_pow, deriv_at_Z1=False)
        F2 = eval_F_sharp_quotient_ring(ops_s, N_out, delta, A2_t, R2_t, Z_t, c_pow, deriv_at_Z1=False)
        Th_UI_o, Th_Ue_o = Th_UI[:N_out + 1], Th_Ue[:N_out + 1]
        m1_o, m2_o = m1_t[:N_out + 1], m2_t[:N_out + 1]
        Th_UIZ = eval_theta_series(ops_o, ops_o.mul(UI_t[:N_out + 1], Z_t[:N_out + 1]))
        Th_UeZ = eval_theta_series(ops_o, ops_o.mul(Ue_t[:N_out + 1], Z_t[:N_out + 1]))
        t1 = ops_o.mul(ops_o.mul(Th_UIZ, F1), ops_o.mul(m2_o, Th_Ue_o))
        t2 = ops_o.mul(ops_o.mul(Th_UI_o, F2), ops_o.mul(m1_o, Th_UeZ))
        Th_Z = eval_theta_series(ops_o, Z_t[:N_out + 1])
        quot = ops_o.mul(ops_o.sub(t1, t2), ops_o.inv(Th_Z))

    res = ops_o.mul(pref[:N_out + 1], quot)
    return res, C, D_C


def enumerate_sec7_terms(delta, M, K_max):
    """ENGINE B support enumeration: ALL eq. (16) terms with E <= K_max."""
    h = len(delta)
    assert sum(x * x for x in delta) == M * M + 1 and sum(delta) % 2 == 0 and M % 2 == 1
    rhs_top = (8 * K_max + h + 1) * M * M
    if rhs_top < 0:
        return [], []
    a_max = (M + isqrt(rhs_top)) // 2
    nonzero_terms, zero_terms = [], []
    l_vec = [0] * h

    def search_l(idx, a_prime, budget, tri_sum, dz2):
        if idx == h:
            assert dz2 % 2 == 0
            nu, b0 = divmod(a_prime, M)
            rhs_m = 1 + dz2 + 2 * nu * (M * M + 1) + M * (2 * b0 - 1)
            m_min = (rhs_m + 2 * M - 1) // (2 * M)
            assert M * M * (2 * m_min + 1) - M * dz2 - 2 * (M * M + 1) * a_prime > -M
            assert M * M * (2 * m_min - 1) - M * dz2 - 2 * (M * M + 1) * a_prime <= -M
            base_E = tri_sum + a_prime * (1 - a_prime) // 2
            sgn_base = -1 if ((sum(l_vec) + a_prime) & 1) else 1
            if a_prime == 0:
                if base_E <= K_max:
                    zero_terms.append((tuple(l_vec), m_min, base_E, sgn_base))
            elif a_prime > 0:
                for m in range(m_min, (K_max - base_E) // a_prime + 1):
                    nonzero_terms.append((a_prime, tuple(l_vec), m, base_E + a_prime * m, sgn_base))
            else:
                for m in range(-((K_max - base_E) // (-a_prime)), m_min):
                    nonzero_terms.append((a_prime, tuple(l_vec), m, base_E + a_prime * m, -sgn_base))
            return
        di = delta[idx]
        center_num = M - 2 * di * a_prime
        rad = isqrt(budget)
        for lv in range((center_num - rad + 2 * M - 1) // (2 * M), (center_num + rad) // (2 * M) + 1):
            cost = (2 * M * lv - center_num) ** 2
            if cost <= budget:
                l_vec[idx] = lv
                search_l(idx + 1, a_prime, budget - cost, tri_sum + lv * (lv - 1) // 2, dz2 + di * (2 * lv - 1))

    for a_prime in range(-a_max, a_max + 1):
        budget = (8 * K_max + h) * M * M - 4 * a_prime * a_prime + 4 * M * abs(a_prime)
        if budget >= 0:
            search_l(0, a_prime, budget, 0, 0)
    return nonzero_terms, zero_terms


def compute_tc_Hjk_sec7_short(F, N_t, gamma_t, U_cols_t, delta, Z1, Z2, J1, J2, I_vec, e_vec, V_vec, c_pow):
    """ENGINE B: Direct Section 7 eq. (16) + eq. (18) + Sec 7.4 integer U-exponents."""
    ops = SeriesOps(F, N_t)
    m, h = len(U_cols_t), len(delta)
    M = isqrt(sum(d * d for d in delta) - 1)

    L_star = [J2[r] + e_vec[r] for r in range(m)]
    C = [[0] * m for _ in range(m)]
    for u in Z1 + Z2 + [I_vec, e_vec]:
        for r in range(m):
            for s in range(m):
                C[r][s] += u[r] * u[s]
    for r in range(m):
        for s in range(m):
            C[r][s] += 2 * V_vec[r] * V_vec[s] + L_star[r] * V_vec[s] + V_vec[r] * L_star[s]
    A_C = [2 * C[r][r] - sum(C[r][s] for s in range(m)) for r in range(m)]
    D_C = sum(A_C) + sum(C[r][s] for r in range(m) for s in range(r + 1, m))
    base_U_exp = [(C[r][r] - I_vec[r] - e_vec[r] - sum(Z1[i][r] for i in range(h)) - sum(Z2[i][r] for i in range(h))) // 2
                  for r in range(m)]

    Lam_t = eval_lambda_series(ops)
    gLam_t = ops.mul(gamma_t, Lam_t)
    pref = ops.mul(ops.pow(gLam_t, D_C - (2 * h + 1)), ops.inv(Lam_t))
    for r in range(m):
        pref = ops.mul(pref, ops.pow(U_cols_t[r], base_U_exp[r]))
        pref = ops.mul(pref, ops.pow(eval_theta_series(ops, U_cols_t[r]), -A_C[r]))
    for r in range(m):
        for s in range(r + 1, m):
            if C[r][s] != 0:
                pref = ops.mul(pref, ops.pow(eval_theta_series(ops, ops.mul(U_cols_t[r], U_cols_t[s])), -C[r][s]))

    def U_monom(vec):
        res = list(ops.one)
        for r in range(m):
            if vec[r] != 0:
                res = ops.mul(res, ops.pow(U_cols_t[r], vec[r]))
        return res

    A1_t, A2_t = [U_monom(u) for u in Z1], [U_monom(u) for u in Z2]
    R1_t, R2_t = U_monom(J1), U_monom(J2)
    UI_t, Ue_t, Z_t = U_monom(I_vec), U_monom(e_vec), U_monom(V_vec)
    K_eff = N_t - c_pow
    nz_terms, z_terms = enumerate_sec7_terms(delta, M, K_eff)

    m1_t = list(ops.one)
    for At in A1_t: m1_t = ops.mul(m1_t, eval_theta_series(ops, At))
    m2_t = list(ops.one)
    for At in A2_t: m2_t = ops.mul(m2_t, eval_theta_series(ops, At))
    Th_UI, Th_Ue = eval_theta_series(ops, UI_t), eval_theta_series(ops, Ue_t)
    Th_UIZ, Th_UeZ = eval_theta_series(ops, ops.mul(UI_t, Z_t)), eval_theta_series(ops, ops.mul(Ue_t, Z_t))

    def sum_nz(A_list, R_s):
        acc = list(ops.zero)
        Rc, Zc, Ac = {}, {}, [{} for _ in range(h)]
        for ap, lv_t, m_idx, E, sgn in nz_terms:
            sh = E + c_pow
            if sh > N_t: continue
            if ap not in Rc: Rc[ap] = ops.pow(R_s, ap)
            if m_idx not in Zc: Zc[m_idx] = ops.pow(Z_t, m_idx)
            term = ops.mul(Rc[ap], Zc[m_idx])
            for i, lv in enumerate(lv_t):
                if lv:
                    if lv not in Ac[i]: Ac[i][lv] = ops.pow(A_list[i], lv)
                    term = ops.mul(term, Ac[i][lv])
            if sgn < 0: term = ops.neg(term)
            acc = ops.add(acc, ops.shift(term, sh))
        return acc

    total_body = ops.sub(
        ops.mul(ops.mul(sum_nz(A1_t, R1_t), Th_UIZ), ops.mul(m2_t, Th_Ue)),
        ops.mul(ops.mul(sum_nz(A2_t, R2_t), Th_UI), ops.mul(m1_t, Th_UeZ))
    )

    def build_z0(A_list):
        by_m = defaultdict(lambda: list(ops.zero))
        Ac = [{} for _ in range(h)]
        for lv_t, m_min, E, sgn in z_terms:
            term = list(ops.one)
            for i, lv in enumerate(lv_t):
                if lv:
                    if lv not in Ac[i]: Ac[i][lv] = ops.pow(A_list[i], lv)
                    term = ops.mul(term, Ac[i][lv])
            if sgn < 0: term = ops.neg(term)
            by_m[m_min] = ops.add(by_m[m_min], ops.shift(term, E))
        return by_m

    z0_1, z0_2 = build_z0(A1_t), build_z0(A2_t)
    ord_Ls = [L for L in range(-isqrt(2 * max(0, K_eff)) - 3, isqrt(2 * max(0, K_eff)) + 4) if L * (L - 1) // 2 <= K_eff]
    UI_p, Ue_p = {L: ops.pow(UI_t, L) for L in ord_Ls}, {L: ops.pow(Ue_t, L) for L in ord_Ls}
    H_ser = defaultdict(lambda: list(ops.zero))
    for m1v, s1 in z0_1.items():
        for m2v, s2 in z0_2.items():
            s12 = ops.mul(s1, s2)
            for L1 in ord_Ls:
                e1 = L1 * (L1 - 1) // 2
                for L0 in ord_Ls:
                    e01 = e1 + L0 * (L0 - 1) // 2
                    if e01 > K_eff: continue
                    a_s, b_s = m1v + L1, m2v + L0
                    if a_s == b_s: continue
                    term = ops.shift(ops.mul(s12, ops.mul(UI_p[L1], Ue_p[L0])), e01 + c_pow)
                    if (L1 + L0) & 1: term = ops.neg(term)
                    if a_s < b_s:
                        for H in range(a_s, b_s): H_ser[H] = ops.add(H_ser[H], term)
                    else:
                        nt = ops.neg(term)
                        for H in range(b_s, a_s): H_ser[H] = ops.add(H_ser[H], nt)
    z0_acc = list(ops.zero)
    for H, cs in H_ser.items():
        z0_acc = ops.add(z0_acc, ops.mul(cs, ops.pow(Z_t, H)))
    return ops.mul(pref, ops.add(total_body, z0_acc))


# ==============================================================================
# PART 3: RUN TEST 1A (ENGINE A vs B) & TEST 1B (LIVE E_S POLYNOMIALITY)
# ==============================================================================

def find_points(F, curve_a, count):
    a1, a2, a3, a4, a6 = curve_a
    pts, used_x = [], set()
    for x in F.all_elems():
        if x in used_x: continue
        rhs = F.add(F.add(F.pow(x, 3), F.mul(a2, F.mul(x, x))), F.add(F.mul(a4, x), a6))
        L = F.add(F.mul(a1, x), a3)
        for y in F.all_elems():
            if F.add(F.mul(y, y), F.mul(L, y)) == rhs and not F.is_zero(F.add(F.mul(y, F.of_int(2)), L)):
                pts.append((x, y))
                used_x.add(x)
                break
        if len(pts) >= count: break
    assert len(pts) >= count
    return pts


def pick_u(F, m):
    chosen = []
    for u in F.all_elems():
        if F.is_zero(u) or u == F.one or u == F.neg(F.one): continue
        if u in chosen or F.inv(u) in chosen: continue
        chosen.append(u)
        if len(chosen) == m: return chosen
    raise RuntimeError("Not enough u_j")


def run_test1():
    print("=" * 78, flush=True)
    print("[TEST 1A] EXACT EQUIVALENCE: Quotient-Ring Eq.(15) == Sec 7 Eq.(16)+(18)", flush=True)
    print("=" * 78, flush=True)

    F101 = FinField(101); E101 = (1, 2, 1, 3, 5)
    F64 = FinField(2, (1, 1, 0, 0, 0, 0, 1)); E64 = (1, 0, 0, 0, 2)
    F81 = FinField(3, (2, 0, 0, 2, 1)); E81 = (1, 3, 1, 0, 1)

    d3 = (1, 1, 2, 2); e3 = (1, 0, 0)
    Z1_m3 = [(1, 1, -1), (-1, 0, 1), (1, 1, 0), (-1, 0, 0)]; J1_m3 = (0, 1, 0)
    Z2_m3 = [(1, 1, 1), (-1, -1, 0), (1, 0, 1), (-1, 0, 0)]; J2_m3 = (0, 0, 1)
    I_m3 = (1, -1, 1)

    d7 = (2, 1, 3, 6)
    Z1_m7 = [(1, 3, -1), (1, 1, 2), (1, 0, 0), (-1, 0, 0)]; J1_m7 = (0, 1, 0)
    Z2_m7 = [(1, 1, 3), (1, -2, 1), (1, 0, 0), (-1, 0, 0)]; J2_m7 = (0, 0, 1)

    for lbl, F, E_a, del_v, Z1, Z2, J1, J2, I_v, V_v in [
        ("F_101 M=3 V=(1,0,-1)", F101, E101, d3, Z1_m3, Z2_m3, J1_m3, J2_m3, I_m3, (1, 0, -1)),
        ("F_101 M=3 V=(0,0,0)",  F101, E101, d3, Z1_m3, Z2_m3, J1_m3, J2_m3, I_m3, (0, 0, 0)),
        ("CHAR 2 F_64 M=3 V!=0", F64,  E64,  d3, Z1_m3, Z2_m3, J1_m3, J2_m3, I_m3, (1, 0, -1)),
        ("CHAR 2 F_64 M=3 V==0", F64,  E64,  d3, Z1_m3, Z2_m3, J1_m3, J2_m3, I_m3, (0, 0, 0)),
        ("CHAR 3 F_81 M=7 V!=0", F81,  E81,  d7, Z1_m7, Z2_m7, J1_m7, J2_m7, I_m3, (1, 0, -1)),
        ("CHAR 3 F_81 M=7 V==0", F81,  E81,  d7, Z1_m7, Z2_m7, J1_m7, J2_m7, I_m3, (0, 0, 0)),
    ]:
        N_cmp = 7
        N_src = N_cmp + len(del_v) + 2
        pts = find_points(F, E_a, 3)
        tate = compute_tate_E_S(F, N_src, E_a, [p[0] for p in pts], pick_u(F, 3))
        U_cols = [tate["U_t_branches"][j][0] for j in range(3)]
        c_p = 2
        sA, _, _ = compute_tc_Hjk_quotient_ring(F, N_cmp, N_src, tate["gamma_t"], U_cols, del_v, Z1, Z2, J1, J2, I_v, e3, V_v, c_p)
        sB = compute_tc_Hjk_sec7_short(F, N_cmp, tate["gamma_t"][:N_cmp + 1], [u[:N_cmp + 1] for u in U_cols],
                                       del_v, Z1, Z2, J1, J2, I_v, e3, V_v, c_p)
        assert sA == sB, f"Engine A != Engine B on {lbl}:\nA={sA}\nB={sB}"
        assert any(not F.is_zero(x) for x in sA), f"Zero series on {lbl}"
        print(f"  [EQ A==B] {lbl:<24} mod t^{N_cmp+1}: 100% IDENTICAL (nonzero!)", flush=True)

    print("\n" + "=" * 78, flush=True)
    print("[TEST 1B] LIVE END-TO-END E_S POLYNOMIALITY, M-INDEPENDENT deg_S, & S=1 CHECK", flush=True)
    print("=" * 78, flush=True)

    def run_ES_poly(label, F, curve_a, delta, Z1, Z2, J1, J2, I_vec, e_vec, V_vec,
                    e0=None, c_pow=None, use_full_Db=True, extra_margin=10, check_I0_V0_ord=False):
        m = len(e_vec)
        h = len(delta)
        M = isqrt(sum(d * d for d in delta) - 1)
        pts = find_points(F, curve_a, m)
        x_vals, y_vals = [p[0] for p in pts], [p[1] for p in pts]
        u_vals = pick_u(F, m)

        L_star = [J2[r] + e_vec[r] for r in range(m)]
        C = [[0] * m for _ in range(m)]
        for u in Z1 + Z2 + [I_vec, e_vec]:
            for r in range(m):
                for s in range(m):
                    C[r][s] += u[r] * u[s]
        for r in range(m):
            for s in range(m):
                C[r][s] += 2 * V_vec[r] * V_vec[s] + L_star[r] * V_vec[s] + V_vec[r] * L_star[s]
        A_C = [2 * C[r][r] - sum(C[r][s] for s in range(m)) for r in range(m)]
        D_C = sum(A_C) + sum(C[r][s] for r in range(m) for s in range(r + 1, m))
        max_pos_off = max([0] + [C[r][s] for r in range(m) for s in range(r + 1, m)])
        if e0 is None:
            e0 = max_pos_off
        if c_pow is None:
            c_pow = h + 2
        assert e0 >= max_pos_off

        wt_eq14 = e0 * (6 * m + m * (m - 1) if use_full_Db else m * (m - 1)) + 12 * c_pow + D_C - (2 * h + 1)
        N_test = wt_eq14 + extra_margin
        N_src = N_test + h + 3
        tate = compute_tate_E_S(F, N_src, curve_a, x_vals, u_vals)
        ops = SeriesOps(F, N_test)
        ops_s = SeriesOps(F, N_src)

        Delta_over_t_S = ops_s.mul(ops_s.shift(tate["Delta_S"], -1),
                                   ops_s.inv(ops_s.shift(tate["t_S"], -1)))[:N_test + 1]
        Delta_over_t_pow = ops.pow(Delta_over_t_S, c_pow)
        if use_full_Db:
            clear_S = tate["Db_S"][:N_test + 1]
        else:
            clear_S = list(ops.one)
            for i in range(m):
                for j in range(i + 1, m):
                    clear_S = ops.mul(clear_S, ops.sub(tate["x_S"][j][:N_test + 1], tate["x_S"][i][:N_test + 1]))
        clear_pow = ops.pow(clear_S, e0)
        t_S = tate["t_S"][:N_test + 1]

        proj_weights = []
        for j in range(m):
            Yp = tate["Y_S_branches"][j][0][:N_test + 1]
            Ym = tate["Y_S_branches"][j][1][:N_test + 1]
            inv_diff = ops.inv(ops.sub(Yp, Ym))
            yj_c = ops.const(y_vals[j])
            proj_weights.append((ops.mul(ops.sub(yj_c, Ym), inv_diff), ops.mul(ops.sub(Yp, yj_c), inv_diff)))

        G_S = list(ops.zero)
        for mask in range(1 << m):
            bits = [(mask >> j) & 1 for j in range(m)]
            U_cols = [tate["U_t_branches"][j][bits[j]] for j in range(m)]
            tc_H_t, _, _ = compute_tc_Hjk_quotient_ring(
                F, N_test, N_src, tate["gamma_t"], U_cols, delta, Z1, Z2, J1, J2, I_vec, e_vec, V_vec, c_pow
            )
            tc_H_S = ops.compose(tc_H_t, t_S)
            bw = list(ops.one)
            for j in range(m):
                bw = ops.mul(bw, proj_weights[j][bits[j]])
            G_S = ops.add(G_S, ops.mul(bw, tc_H_S))

        G_S = ops.mul(ops.mul(clear_pow, Delta_over_t_pow), G_S)
        deg_meas = ops.degree(G_S)
        tail_nz = [d for d in range(wt_eq14 + 1, N_test + 1) if not F.is_zero(G_S[d])]
        assert len(tail_nz) == 0, f"FAILED POLYNOMIALITY on {label}! Nonzero tail: {tail_nz[:8]}"
        assert deg_meas <= wt_eq14

        val_G1 = ops.eval_at_one(G_S)
        val_cl1 = F.pow(ops.eval_at_one(clear_S), e0)
        val_Del1 = F.pow(ops.eval_at_one(tate["Delta_S"][:N_test + 1]), c_pow)
        H_at_E = F.mul(val_G1, F.inv(F.mul(val_cl1, val_Del1)))

        s1_info = "N/A"
        if check_I0_V0_ord:
            C_ord = [[0] * m for _ in range(m)]
            for u in Z1 + Z2:
                for r in range(m):
                    for s in range(m):
                        C_ord[r][s] += u[r] * u[s]
            A_ord = [2 * C_ord[r][r] - sum(C_ord[r][s] for s in range(m)) for r in range(m)]
            D_ord = sum(A_ord) + sum(C_ord[r][s] for r in range(m) for s in range(r + 1, m))
            base_ord = [(C_ord[r][r] - sum(u[r] for u in Z1 + Z2)) // 2 for r in range(m)]
            Lam_t = eval_lambda_series(ops)
            gLam_t = ops.mul(tate["gamma_t"][:N_test + 1], Lam_t)
            G_ord = list(ops.zero)
            for mask in range(1 << m):
                bits = [(mask >> j) & 1 for j in range(m)]
                U_cols = [tate["U_t_branches"][j][bits[j]][:N_test + 1] for j in range(m)]
                prod_t = ops.pow(gLam_t, D_ord - 2 * h)
                for r in range(m):
                    prod_t = ops.mul(prod_t, ops.pow(U_cols[r], base_ord[r]))
                    prod_t = ops.mul(prod_t, ops.pow(eval_theta_series(ops, U_cols[r]), -A_ord[r]))
                for r in range(m):
                    for s_i in range(r + 1, m):
                        if C_ord[r][s_i] != 0:
                            prod_t = ops.mul(prod_t, ops.pow(eval_theta_series(ops, ops.mul(U_cols[r], U_cols[s_i])), -C_ord[r][s_i]))
                for u in Z1 + Z2:
                    U_u = list(ops.one)
                    for r in range(m):
                        if u[r] != 0: U_u = ops.mul(U_u, ops.pow(U_cols[r], u[r]))
                    prod_t = ops.mul(prod_t, eval_theta_series(ops, U_u))
                bw = list(ops.one)
                for j in range(m): bw = ops.mul(bw, proj_weights[j][bits[j]])
                G_ord = ops.add(G_ord, ops.mul(bw, ops.compose(prod_t, t_S)))
            G_ord = ops.mul(clear_pow, G_ord)
            assert ops.degree(G_ord) <= N_test - 5
            ord_at_E = F.mul(ops.eval_at_one(G_ord), F.inv(val_cl1))
            assert H_at_E == ord_at_E, f"S=1 mismatch! trace={H_at_E} vs ord={ord_at_E}"
            assert not F.is_zero(H_at_E), f"Trivial 0 match at S=1 on {label} — choose non-colliding points!"
            s1_info = f"EXACT NONZERO MATCH ({H_at_E})"

        print(f"  {label:<35} M={M:>2} (M^2={M*M:>3}) h={h} e0={e0:>2} c={c_pow} | "
              f"wt14={wt_eq14:>3} deg_S={deg_meas:>3} (tail ALL 0!) | S=1: {s1_info}", flush=True)
        return deg_meas, wt_eq14

    Z2_m3_I0 = [(1, 1, -1), (-2, 0, 1), (-2, 1, 0), (1, 0, 0)]
    J2_m3_I0 = (-1, 1, 0)

    # Full literal D_b^{e0} Delta^{h+2} on F_101, CHAR 2 F_64, CHAR 3 F_81!
    run_ES_poly("F_101 M=3 FULL Db^e0 Delta^(h+2)", F101, E101, d3, Z1_m3, Z2_m3, J1_m3, J2_m3, I_m3, e3, (0, 0, 0),
                c_pow=6, use_full_Db=True, extra_margin=8)
    run_ES_poly("F_101 M=3 V=(1,0,-1) FULL Db", F101, E101, d3, Z1_m3, Z2_m3, J1_m3, J2_m3, I_m3, e3, (1, 0, -1),
                c_pow=2, use_full_Db=True, extra_margin=8)
    run_ES_poly("F_101 M=3 I=0,V=0 ground-truth", F101, E101, d3, Z1_m3, Z2_m3_I0, J1_m3, J2_m3_I0, (0, 0, 0), e3, (0, 0, 0),
                c_pow=2, use_full_Db=True, extra_margin=8, check_I0_V0_ord=True)
    # Use distinct non-colliding curve points for F64 (skip first 3 points if any linear combo vanishes)
    E64_b = (1, 0, 0, 0, 5)  # y^2 + x y = x^3 + (1 + x^2) over F_64 -> smooth, rich group order!
    run_ES_poly("CHAR 2 F_64 M=3 FULL Db V!=0", F64, E64_b, d3, Z1_m3, Z2_m3, J1_m3, J2_m3, I_m3, e3, (1, 0, -1),
                c_pow=2, use_full_Db=True, extra_margin=8)
    run_ES_poly("CHAR 2 F_64 M=3 FULL Db V==0", F64, E64_b, d3, Z1_m3, Z2_m3, J1_m3, J2_m3, I_m3, e3, (0, 0, 0),
                c_pow=2, use_full_Db=True, extra_margin=8)
    run_ES_poly("CHAR 2 F_64 M=3 I=0,V=0 truth", F64, E64_b, d3, Z1_m3, Z2_m3_I0, J1_m3, J2_m3_I0, (0, 0, 0), e3, (0, 0, 0),
                c_pow=2, use_full_Db=True, extra_margin=8, check_I0_V0_ord=True)

    # CHAR 3 F_81 MUST use M coprime to 3 (e.g. M=7, d7=(2,1,3,6))!
    # Also build I=0 version for M=7: J2_7_I0 = J1 - e = (-1, 1, 0) => 7 J2_7_I0 = (-7, 7, 0):
    #   2*(-2, 3, -1) + 1*(0, 1, 2) + 3*(-1, 0, 0) + 6*(0, 0, 0)? All rows nonzero:
    #   2*(-1, 3, -1) + 1*(1, 1, 2) + 3*(-4, 0, 0) + 6*(1, 0, 0) = (-2+1-12+6, 6+1, -2+2) = (-7, 7, 0)!
    Z2_m7_I0 = [(-1, 3, -1), (1, 1, 2), (-4, 0, 0), (1, 0, 0)]
    J2_m7_I0 = (-1, 1, 0)
    run_ES_poly("CHAR 3 F_81 M=7 V=(1,0,-1)", F81, E81, d7, Z1_m7, Z2_m7, J1_m7, J2_m7, I_m3, e3, (1, 0, -1),
                c_pow=2, use_full_Db=False, extra_margin=8)
    run_ES_poly("CHAR 3 F_81 M=7 I=0,V=0 truth", F81, E81, d7, Z1_m7, Z2_m7_I0, J1_m7, J2_m7_I0, (0, 0, 0), e3, (0, 0, 0),
                c_pow=2, use_full_Db=False, extra_margin=8, check_I0_V0_ord=True)

    # GROWING-M SWEEP:
    # (a) Full rank-3 asymmetric H_{jk}(V) on F_109 for M = 7 (M^2=49), M = 11 (M^2=121)!
    # (b) Rank-2 F_j(V) on F_109 for M = 13, 17, 19, 23 (M^2 = 169 .. 529!) — proves deg_S stays O(1) << M^2!
    print("  --- Growing-M sweep on F_109 (rank-3 H_jk M=7,11 & rank-2 F_j M=13..23, M^2=49..529!) ---", flush=True)
    F109 = FinField(109); E109 = (1, 1, 2, 4, 7)

    def find_h4_s2(M, B):
        d0, a0 = divmod(M, B)
        rem = M * M - d0 * d0
        for b1 in range(1, isqrt(rem) + 1):
            b2sq = rem - b1 * b1
            b2 = isqrt(b2sq)
            if b2 >= b1 and b2 * b2 == b2sq:
                best_t = None
                for t0 in range(-3, 4):
                    if not t0: continue
                    for t2 in range(-3, 4):
                        if not t2: continue
                        for t3 in range(-3, 4):
                            if not t3: continue
                            t1 = -(d0 * t0 + b1 * t2 + b2 * t3)
                            if t1 and abs(t1) <= 4:
                                cand = (t0, t1, t2, t3)
                                if best_t is None or sum(x*x for x in cand) < sum(x*x for x in best_t):
                                    best_t = cand
                if best_t is not None:
                    return (d0, 1, b1, b2), a0, d0, best_t
        return None

    for M_val, B_val in [(7, 3), (11, 5)]:
        del_v, a0, d0, tv = find_h4_s2(M_val, B_val)
        Z1_c = [(tv[0], B_val, -1), (tv[1], a0, d0)] + [(tv[i], 0, 0) for i in range(2, len(del_v))]
        Z2_c = [(tv[0], 1, B_val), (tv[1], -d0, a0)] + [(tv[i], 0, 0) for i in range(2, len(del_v))]
        run_ES_poly(f"F_109 H_jk B={B_val} M={M_val} V=(1,0,-1)", F109, E109, del_v,
                    Z1_c, Z2_c, (0, 1, 0), (0, 0, 1), (1, -1, 1), e3, (1, 0, -1),
                    c_pow=1, use_full_Db=False, extra_margin=6)

    # Fast rank-2 F_j(V) live E_S polynomiality test for M = 13, 17, 19, 23 (M^2 = 169 .. 529!)
    def run_ES_Fj_rank2(label, F, curve_a, delta, Z_rows, J_vec, V_vec, c_pow=1, extra_margin=6):
        m = 2; h = len(delta)
        M = isqrt(sum(d * d for d in delta) - 1)
        pts = find_points(F, curve_a, 2)
        x_vals, y_vals = [p[0] for p in pts], [p[1] for p in pts]
        u_vals = pick_u(F, 2)
        C = [[0, 0], [0, 0]]
        for u in Z_rows:
            for r in range(2):
                for s in range(2): C[r][s] += u[r] * u[s]
        for r in range(2):
            for s in range(2): C[r][s] += 2 * V_vec[r] * V_vec[s] + J_vec[r] * V_vec[s] + V_vec[r] * J_vec[s]
        A_C = [2 * C[r][r] - sum(C[r]) for r in range(2)]
        D_C = sum(A_C) + C[0][1]
        e0 = max(0, C[0][1])
        wt_eq14 = e0 * 2 + 12 * c_pow + D_C - h
        N_test = wt_eq14 + extra_margin
        N_src = N_test + h + 3
        tate = compute_tate_E_S(F, N_src, curve_a, x_vals, u_vals)
        ops, ops_s = SeriesOps(F, N_test), SeriesOps(F, N_src)
        Delta_over_t_pow = ops.pow(
            ops_s.mul(ops_s.shift(tate["Delta_S"], -1), ops_s.inv(ops_s.shift(tate["t_S"], -1)))[:N_test + 1], c_pow
        )
        dx_S = ops.sub(tate["x_S"][1][:N_test + 1], tate["x_S"][0][:N_test + 1])
        dx_pow = ops.pow(dx_S, e0)
        t_S = tate["t_S"][:N_test + 1]
        proj_w = []
        for j in range(2):
            Yp, Ym = tate["Y_S_branches"][j][0][:N_test + 1], tate["Y_S_branches"][j][1][:N_test + 1]
            idiff = ops.inv(ops.sub(Yp, Ym))
            yc = ops.const(y_vals[j])
            proj_w.append((ops.mul(ops.sub(yc, Ym), idiff), ops.mul(ops.sub(Yp, yc), idiff)))
        base_U = [(C[r][r] - sum(u[r] for u in Z_rows)) // 2 for r in range(2)]
        assert all((C[r][r] - sum(u[r] for u in Z_rows)) % 2 == 0 for r in range(2))
        Lam_o = eval_lambda_series(ops)
        gLam_o = ops.mul(tate["gamma_t"][:N_test + 1], Lam_o)
        G_S = list(ops.zero)
        for mask in range(4):
            bits = [(mask >> j) & 1 for j in range(2)]
            U_c = [tate["U_t_branches"][j][bits[j]] for j in range(2)]
            def Um(v):
                res = list(ops_s.one)
                for r in range(2):
                    if v[r]: res = ops_s.mul(res, ops_s.pow(U_c[r], v[r]))
                return res
            A_l = [Um(u) for u in Z_rows]
            F_t = eval_F_sharp_quotient_ring(ops_s, N_test, delta, A_l, Um(J_vec), Um(V_vec), c_pow, deriv_at_Z1=False)
            pref = ops.pow(gLam_o, D_C - h)
            for r in range(2):
                U_ro = U_c[r][:N_test + 1]
                pref = ops.mul(pref, ops.pow(U_ro, base_U[r]))
                pref = ops.mul(pref, ops.pow(eval_theta_series(ops, U_ro), -A_C[r]))
            if C[0][1] != 0:
                pref = ops.mul(pref, ops.pow(eval_theta_series(ops, ops.mul(U_c[0][:N_test + 1], U_c[1][:N_test + 1])), -C[0][1]))
            Fj_S = ops.compose(ops.mul(pref, F_t), t_S)
            bw = ops.mul(proj_w[0][bits[0]], proj_w[1][bits[1]])
            G_S = ops.add(G_S, ops.mul(bw, Fj_S))
        G_S = ops.mul(ops.mul(dx_pow, Delta_over_t_pow), G_S)
        deg_m = ops.degree(G_S)
        tail_nz = [d for d in range(wt_eq14 + 1, N_test + 1) if not F.is_zero(G_S[d])]
        assert len(tail_nz) == 0 and deg_m <= wt_eq14
        print(f"  {label:<35} M={M:>2} (M^2={M*M:>3}) h={h} e0={e0:>2} c={c_pow} | "
              f"wt14={wt_eq14:>3} deg_S={deg_m:>3} (tail ALL 0!) | M^2/deg={M*M/max(1,deg_m):>4.1f}x", flush=True)

    # M = 13, 17, 19, 23 with B = 5 legal radix rows in rank 2 (e = (1,0), X1 = (0,1)):
    # Z_0 = (B + t0, -1), Z_1 = (a0 + t1, d0), Z_l = (t_l, 0) => sum delta_i Z_i = (M, 0) = M * (1, 0)!
    for M_val in [13, 17, 19, 23]:
        d0, a0 = divmod(M_val, 5)
        b_l = four_squares_small(M_val * M_val - d0 * d0)
        del_v = tuple([d0, 1] + b_l)
        from itertools import product as iprod
        best_t = None
        for sgns in iprod((-1, 1), repeat=len(del_v) - 1):
            t1 = -(d0 * sgns[0] + sum(b_l[i] * sgns[i + 1] for i in range(len(b_l))))
            if t1 != 0 and (best_t is None or abs(t1) < abs(best_t[1])):
                best_t = (sgns[0], t1) + sgns[1:]
        Z_r2 = [(5 + best_t[0], -1), (a0 + best_t[1], d0)] + [(best_t[i], 0) for i in range(2, len(del_v))]
        run_ES_Fj_rank2(f"F_109 F_j B=5 M={M_val} V=(0,1)", F109, E109, del_v, Z_r2, (1, 0), (0, 1), c_pow=1, extra_margin=6)

    # NEGATIVE CONTROL ON LIVE CURVE E_S: B=3, M=11 (L459) with c_pow=0 MUST fail with t^{-1} pole!
    d11 = (3, 1, 1, 1, 1, 1, 3, 3, 3, 9)
    t11 = (1, 1, -25, 1, 1, 1, 1, 1, 1, 1)  # wait: check sum(d*t): 3+1-25+1+1+1+3+3+3+9 = 0!
    assert sum(x * y for x, y in zip(d11, t11)) == 0
    Z1_11 = [(t11[0], 3, -1), (t11[1], 0, 3), (t11[2], 2, 1)] + [(t11[i], 0, 0) for i in range(3, 10)]  # wait: s=3!
    # Check 3*(3,-1) + 1*(0,3) + 1*(2,1) = (11, 1)! Need s=3: A = [[3,-1,0],[0,3,-1],[2,0,1]] on rank-3 (e, X0, X1, X2->e):
    # Actually set X0=(0,1,0), X1=(0,0,1), X2=(0,1,1):
    # 3*(3X0-X1) + 1*(3X1-X2) + 1*(2X0+X2) = 11 X0!
    Z1_11 = [(t11[0], 3, -1), (t11[1], -1, 2), (t11[2], 3, 1)] + [(t11[i], 0, 0) for i in range(3, 10)]
    assert [sum(d11[i] * Z1_11[i][r] for i in range(10)) for r in range(3)] == [0, 11, 0]
    tate11 = compute_tate_E_S(F109, 15, E109, [p[0] for p in find_points(F109, E109, 3)], pick_u(F109, 3))
    ops11 = SeriesOps(F109, 15)
    U11 = [tate11["U_t_branches"][j][0] for j in range(3)]
    def Um11(v):
        res = list(ops11.one)
        for r in range(3):
            if v[r]: res = ops11.mul(res, ops11.pow(U11[r], v[r]))
        return res
    A11 = [Um11(u) for u in Z1_11]
    R11 = Um11((0, 1, 0))
    Z11 = Um11((1, 0, -1))
    # Compute t^1 * F^sharp(Z, t) at c_pow = 1: constant term [t^0](t^1 F^sharp) = [t^{-1}] F^sharp MUST BE NONZERO!
    t1_F11 = eval_F_sharp_quotient_ring(ops11, 2, d11, A11, R11, Z11, c_pow=1, deriv_at_Z1=False)
    assert not F109.is_zero(t1_F11[0]), "Expected nonzero t^{-1} pole on live E_S for B=3, M=11!"
    print(f"  [LIVE E_S POLE CHECK] B=3, M=11 on E_S/F_109: [t^-1] F^sharp = {t1_F11[0]} != 0 (Delta^c genuinely required!)", flush=True)
    print("  [TEST 1A & 1B PASSED] All live E_S curves (odd, char 2, char 3, M=3..23) verified airtight!", flush=True)


# ==============================================================================
# PART 4: TEST 2 — 60-DIGIT COMPLEX WEIERSTRASS SIGMA AUDIT
# ==============================================================================

def run_test2_complex_sigma():
    print("\n" + "=" * 78, flush=True)
    print("[TEST 2] 60-DIGIT COMPLEX WEIERSTRASS SIGMA AUDIT OF EQ. (4),(6),(15),(16),(18)", flush=True)
    print("=" * 78, flush=True)
    mp.mp.dps = 60

    t = mp.mpc("0.015", "0.008")
    w1 = 2 * mp.pi * mp.j
    w2 = mp.log(t)

    def Theta_c(U):
        s = mp.mpc(0)
        for l in range(-35, 36):
            s += ((-1) ** l) * (t ** (l * (l - 1) // 2)) * (U ** l)
        return s

    def theta_c(U):
        return (U ** (-mp.mpf("0.5"))) * Theta_c(U)

    Lam = mp.mpc(1)
    for n in range(1, 80):
        Lam *= (1 - t ** n) ** 3

    c_quad = mp.mpc("0.137", "-0.091")

    def sigma_c(z):
        U = mp.exp(-z)
        return mp.exp(c_quad * z * z) * mp.exp(z / 2) * Theta_c(U) / Lam

    M = 7
    delta = (2, 1, 3, 6)
    h = 4
    z_R = [mp.mpc("0.31", "0.47"), mp.mpc("-0.23", "0.59"), mp.mpc("0.41", "-0.19")]
    U_R = [mp.exp(-zr) for zr in z_R]

    def pt_z(vec): return sum(v * zr for v, zr in zip(vec, z_R))
    def pt_U(vec):
        p = mp.mpc(1)
        for v, Ur in zip(vec, U_R): p *= Ur ** v
        return p

    e_vec = (1, 0, 0)
    Z1 = [(1, 3, -1), (1, 1, 2), (1, 0, 0), (-1, 0, 0)]
    Z2 = [(1, 1, 3), (1, -2, 1), (1, 0, 0), (-1, 0, 0)]
    J1, J2, I_vec = (0, 1, 0), (0, 0, 1), (1, -1, 1)

    def B_frame_sigma(C):
        m = len(C)
        A_C = [2 * C[r][r] - sum(C[r][c] for c in range(m)) for r in range(m)]
        val = mp.mpc(1)
        for r in range(m): val *= sigma_c(z_R[r]) ** A_C[r]
        for r in range(m):
            for c in range(r + 1, m): val *= sigma_c(z_R[r] + z_R[c]) ** C[r][c]
        return val

    def Q_frame_tate(C):
        m = len(C)
        A_C = [2 * C[r][r] - sum(C[r][c] for c in range(m)) for r in range(m)]
        D_C = sum(A_C) + sum(C[r][c] for r in range(m) for c in range(r + 1, m))
        val = Lam ** D_C
        for r in range(m): val *= (U_R[r] ** (mp.mpf(C[r][r]) / 2)) * (Theta_c(U_R[r]) ** (-A_C[r]))
        for r in range(m):
            for c in range(r + 1, m): val *= Theta_c(U_R[r] * U_R[c]) ** (-C[r][c])
        return val

    V_vec = (1, 1, 1)
    v_z = pt_z(V_vec)
    Z_val = mp.exp(-v_z)
    assert abs(t) < abs(Z_val) < 1

    C_F = [[0] * 3 for _ in range(3)]
    for u in Z1:
        for r in range(3):
            for c in range(3): C_F[r][c] += u[r] * u[c]
    for r in range(3):
        for c in range(3): C_F[r][c] += 2 * V_vec[r] * V_vec[c] + J1[r] * V_vec[c] + V_vec[r] * J1[c]

    z_J1 = pt_z(J1)
    z_Z1 = [pt_z(u) for u in Z1]
    base_triv = sigma_c(v_z) * sigma_c(v_z + z_J1)
    trace_sum_sigma = mp.mpc(0)
    for b0 in range(M):
        for k0 in range(M):
            y_z = (v_z - b0 * w2 - k0 * w1) / M
            My_z = M * y_z
            num_y = (sigma_c(My_z) / sigma_c(y_z)) * mp.fprod(sigma_c(zi + di * y_z) for zi, di in zip(z_Z1, delta))
            trace_sum_sigma += num_y / (sigma_c(My_z) * sigma_c(My_z + z_J1))
    F_j_sigma = (base_triv * trace_sum_sigma / M) / B_frame_sigma(C_F)

    A1_U = [pt_U(u) for u in Z1]
    R1_U = pt_U(J1)
    F_eq15_pos, F_eq15_flip = mp.mpc(0), mp.mpc(0)
    for b0 in range(M):
        for k0 in range(M):
            y_half = mp.exp((-v_z + b0 * w2) / (2 * M)) * mp.exp(2 * mp.pi * mp.j * k0 / M)
            Y_val = y_half ** 2
            ratio = (y_half ** (-(M - 1))) * Theta_c(Y_val ** M) / Theta_c(Y_val)
            prod_th = mp.fprod((Ai ** (-mp.mpf("0.5"))) * (y_half ** (-di)) * Theta_c(Ai * (Y_val ** di))
                               for Ai, di in zip(A1_U, delta))
            F_eq15_pos += (t ** (b0 * b0)) * (Z_val ** (2 * b0)) * (R1_U ** b0) * ratio * prod_th
            F_eq15_flip += (t ** (-b0 * b0)) * (Z_val ** (-2 * b0)) * (R1_U ** (-b0)) * ratio * prod_th
    F_j_eq15 = (Lam ** (-h)) * Q_frame_tate(C_F) * (F_eq15_pos / M)
    F_j_flip = (Lam ** (-h)) * Q_frame_tate(C_F) * (F_eq15_flip / M)

    err_15 = abs(F_j_sigma - F_j_eq15) / abs(F_j_sigma)
    err_flip = abs(F_j_sigma - F_j_flip) / abs(F_j_sigma)
    print(f"  Eq.(4) sigma vs Eq.(15) (+b0^2,+2b0,+b0) [M=7]: rel err = {mp.nstr(err_15, 6)}", flush=True)
    print(f"  Eq.(4) sigma vs FLIPPED (-b0^2,-2b0,-b0) [M=7]: rel err = {mp.nstr(err_flip, 6)} (MUST fail!)", flush=True)
    assert err_15 < mp.mpf("1e-50") and err_flip > mp.mpf("1e-1")

    nz_c, z_c = enumerate_sec7_terms(delta, M, 14)
    sum16 = mp.mpc(0)
    for ap, lv_t, m_idx, E, sgn in nz_c:
        term = sgn * (t ** E) * (Z_val ** (m_idx + mp.mpf("0.5"))) * (R1_U ** ap)
        for Ai, lv in zip(A1_U, lv_t): term *= Ai ** (lv - mp.mpf("0.5"))
        sum16 += term
    for lv_t, m_min, E, sgn in z_c:
        term = sgn * (t ** E) * (Z_val ** (m_min + mp.mpf("0.5"))) / (1 - Z_val)
        for Ai, lv in zip(A1_U, lv_t): term *= Ai ** (lv - mp.mpf("0.5"))
        sum16 += term
    F_j_eq16 = (Lam ** (-h)) * Q_frame_tate(C_F) * (theta_c(Z_val) / Lam) * sum16
    err_16 = abs(F_j_sigma - F_j_eq16) / abs(F_j_sigma)
    print(f"  Eq.(4) sigma vs Eq.(16) short sum (K=14) [M=7]: rel err = {mp.nstr(err_16, 6)}", flush=True)
    assert err_16 < mp.mpf("1e-22")

    def eval_H_sigma(vz_val):
        def eval_Fj_raw(Z_list, J_vec, vz):
            z_J = pt_z(J_vec)
            z_Z = [pt_z(u) for u in Z_list]
            bt = sigma_c(vz) * sigma_c(vz + z_J)
            s_acc = mp.mpc(0)
            for b0 in range(M):
                for k0 in range(M):
                    y_z = (vz - b0 * w2 - k0 * w1) / M
                    My_z = M * y_z
                    ny = (sigma_c(My_z) / sigma_c(y_z)) * mp.fprod(sigma_c(zi + di * y_z) for zi, di in zip(z_Z, delta))
                    s_acc += ny / (sigma_c(My_z) * sigma_c(My_z + z_J))
            return bt * s_acc / M
        Fj_raw = eval_Fj_raw(Z1, J1, vz_val)
        Fk_raw = eval_Fj_raw(Z2, J2, vz_val)
        mj_raw = mp.fprod(sigma_c(pt_z(u)) for u in Z1)
        mk_raw = mp.fprod(sigma_c(pt_z(u)) for u in Z2)
        num = sigma_c(pt_z(I_vec) + vz_val) * Fj_raw * mk_raw * sigma_c(pt_z(e_vec)) \
              - sigma_c(pt_z(I_vec)) * Fk_raw * mj_raw * sigma_c(pt_z(e_vec) + vz_val)
        C0 = [[0] * 3 for _ in range(3)]
        for u in Z1 + Z2 + [I_vec, e_vec]:
            for r in range(3):
                for c in range(3): C0[r][c] += u[r] * u[c]
        return (num / sigma_c(vz_val)) / B_frame_sigma(C0)

    eps = mp.mpf("1e-24")
    H0_sigma = (eval_H_sigma(eps) + eval_H_sigma(-eps)) / 2

    C0 = [[0] * 3 for _ in range(3)]
    for u in Z1 + Z2 + [I_vec, e_vec]:
        for r in range(3):
            for c in range(3): C0[r][c] += u[r] * u[c]
    A2_U, R2_U, UI_U, Ue_U = [pt_U(u) for u in Z2], pt_U(J2), pt_U(I_vec), pt_U(e_vec)
    mj_th, mk_th = mp.fprod(theta_c(u) for u in A1_U), mp.fprod(theta_c(u) for u in A2_U)

    def sum_nz_1(A_U, R_U):
        s_acc = mp.mpc(0)
        for ap, lv_t, _, E, sgn in nz_c:
            term = sgn * (t ** E) * (R_U ** ap)
            for Ai, lv in zip(A_U, lv_t): term *= Ai ** (lv - mp.mpf("0.5"))
            s_acc += term
        return s_acc

    nz_part = theta_c(UI_U) * theta_c(Ue_U) * (sum_nz_1(A1_U, R1_U) * mk_th - sum_nz_1(A2_U, R2_U) * mj_th)
    z0_s1, z0_s2 = defaultdict(lambda: mp.mpc(0)), defaultdict(lambda: mp.mpc(0))
    for lv_t, m_min, E, sgn in z_c:
        z0_s1[m_min] += sgn * (t ** E) * mp.fprod(Ai ** (lv - mp.mpf("0.5")) for Ai, lv in zip(A1_U, lv_t))
        z0_s2[m_min] += sgn * (t ** E) * mp.fprod(Ai ** (lv - mp.mpf("0.5")) for Ai, lv in zip(A2_U, lv_t))
    z0_part = mp.mpc(0)
    for m1v, s1 in z0_s1.items():
        for m2v, s2 in z0_s2.items():
            for L1 in range(-8, 9):
                for L0 in range(-8, 9):
                    eL = L1 * (L1 - 1) // 2 + L0 * (L0 - 1) // 2
                    if eL > 14: continue
                    dc = (m2v + L0) - (m1v + L1)
                    if not dc: continue
                    z0_part += dc * (-1 if (L1 + L0) & 1 else 1) * (t ** eL) * (UI_U ** (L1 - mp.mpf("0.5"))) * (Ue_U ** (L0 - mp.mpf("0.5"))) * s1 * s2

    H0_sec7 = (Lam ** (-(2 * h + 1))) * Q_frame_tate(C0) / Lam * (nz_part + z0_part)
    err_H0 = abs(H0_sigma - H0_sec7) / abs(H0_sigma)
    print(f"  Eq.(6) H_jk(V->0) sigma vs Eq.(16)+(18) at Z=1: rel err = {mp.nstr(err_H0, 6)}", flush=True)
    assert err_H0 < mp.mpf("1e-22")
    print("  [TEST 2 PASSED] 60-digit Weierstrass sigma matches Eq.(15),(16),(18) & V->0 limit!", flush=True)


# ==============================================================================
# PART 5: TEST 3 — ADVERSARIAL STRESS-TEST OF SEC 7.2 & 7.3 AT HUGE M ~ 10^36
# ==============================================================================

def run_test3_huge_M_dyadic_stress():
    print("\n" + "=" * 78, flush=True)
    print("[TEST 3] ADVERSARIAL STRESS-TEST OF SEC 7.2 UNIMODULAR EQ.(17) & DYADIC |E|<=D_*", flush=True)
    print("=" * 78, flush=True)
    rng = Random(20261216)

    cases = [
        (5, 5**2 + 2),
        (5, 5**12 + 37),
        (17, 17**10 + 123456),
        (65, 65**15 + 9876543210),
        (65, 65**20 - 4),
    ]

    total_dyadic_pts = 0
    max_blowup_without_dyadic = 0

    for B, M in cases:
        if M % 2 == 0: M += 1
        data = build_legal_radix_data(M, B)
        s, h = data["s"], data["h"]
        delta, digits, c_rows = data["delta"], data["digits"], data["c_rows"]

        max_entry = 0.0
        for col in range(s):
            x_last = (B ** col) / M
            max_entry = max(max_entry, abs(x_last))
            prefix = 0
            for k in range(s - 1):
                prefix += digits[k] * (B ** k)
                xk = ((B ** col) if col <= k else 0) / (B ** (k + 1)) - (prefix / (B ** (k + 1))) * x_last
                max_entry = max(max_entry, abs(xk))
        assert max_entry <= 1.0 + 1e-12, f"||(A^t)^-1||_max > 1: {max_entry}"

        # Also independently verify t . z = t . n' has EXACT INTEGER D_*-sized coeffs in (q, r) and 0 coeff on q_0!
        t_vec = data["t_vec"]
        w_eff = [t_vec[i] + sum(t_vec[s + idx] * c_rows[idx][i] for idx in range(h - s)) for i in range(s)]
        assert sum(w_eff[i] * data["d"][i] for i in range(s)) == 0
        # Solve A x = w_eff with x_0 = 0: x_{k+1} = B x_k - w_eff[k] (EXACT integers!)
        x_tz = [0] * s
        for k in range(s - 1):
            x_tz[k + 1] = B * x_tz[k] - w_eff[k]
        assert sum(digits[k] * x_tz[k] for k in range(s)) == w_eff[s - 1]
        assert max(abs(v) for v in x_tz) <= sum(abs(v) for v in w_eff), "t.z coeff exceeded ||w_eff||_1!"

        def fwd(l_vec, a_prime):
            p_int = l_vec[s - 1]
            q_int = [digits[j] * l_vec[s - 1] + (B * l_vec[j] if j < s - 1 else 0)
                     - (l_vec[j - 1] if j > 0 else 0) + (a_prime if j == 0 else 0)
                     for j in range(s)]
            r_int = [l_vec[s + idx] - sum(c_rows[idx][u] * l_vec[u] for u in range(s)) for idx in range(h - s)]
            return p_int, q_int, r_int

        def inv_tr(p_int, q_int, r_int):
            l_rec = [0] * h
            l_rec[s - 1] = p_int
            for j in range(s - 1, 0, -1):
                l_rec[j - 1] = digits[j] * l_rec[s - 1] + (B * l_rec[j] if j < s - 1 else 0) - q_int[j]
            a_rec = q_int[0] - B * l_rec[0] - digits[0] * l_rec[s - 1]
            for idx in range(h - s):
                l_rec[s + idx] = r_int[idx] + sum(c_rows[idx][u] * l_rec[u] for u in range(s))
            return l_rec, a_rec

        max_inv_coeff = 0
        l_e, a_e = inv_tr(1, [0] * s, [0] * (h - s))
        max_inv_coeff = max(max_inv_coeff, abs(a_e), max(abs(x) for x in l_e))
        for j in range(s):
            l_e, a_e = inv_tr(0, [1 if i == j else 0 for i in range(s)], [0] * (h - s))
            max_inv_coeff = max(max_inv_coeff, abs(a_e), max(abs(x) for x in l_e))
        assert max_inv_coeff <= 2 * B * M

        K = 40
        U = 10 * (K + h + 3)
        c_pow = h + 2
        R_short = 3 * B * s * U
        max_k = (M * U).bit_length()
        ks = sorted(set([0, 1, 2, max_k // 4, max_k // 2, (3 * max_k) // 4, max_k - 2, max_k - 1]))
        max_E_dyadic, min_E_dyadic = 0, 0

        for k_pow in ks:
            R0 = 1 << k_pow
            for sign_a in (1, -1):
                for _ in range(15):
                    # Construct a GENUINE lattice point (l_vec, a', m_idx) in the relaxed ball cap dyadic group!
                    # Pick a' in [sign_a*R0, sign_a*(2*R0-1)] (or reversed for sign_a<0), short n' via random
                    # integer offsets around -2*a'*delta_i/(2M), and exact v_a in the dyadic interval!
                    lo_a, hi_a = (R0, 2 * R0 - 1) if sign_a > 0 else (-(2 * R0 - 1), -R0)
                    a_prime = rng.randint(lo_a, hi_a)
                    nu, b0 = divmod(a_prime, M)
                    # Pick l_vec[i] so n'_i = (l_i - 1/2) + (a'/M) delta_i is short (in [-3*U, 3*U])!
                    l_vec = []
                    for i in range(h):
                        center_l = (M - 2 * a_prime * delta[i]) // (2 * M)
                        l_vec.append(center_l + rng.randint(-2 * U, 2 * U))
                    p_int, q_int, r_int = fwd(l_vec, a_prime)
                    assert inv_tr(p_int, q_int, r_int) == (l_vec, a_prime)
                    # Check short coords REALLY lie in relaxed short ball!
                    assert abs(p_int) <= R_short and max(abs(x) for x in q_int) <= R_short and max(abs(x) for x in r_int) <= R_short

                    dz2 = sum(di * (2 * lv - 1) for di, lv in zip(delta, l_vec))
                    cap_2Mvp = (2 * M * M * U * U) // R0
                    lo_vp, hi_vp = (-M + 1, cap_2Mvp) if sign_a > 0 else (-cap_2Mvp, -M)
                    offset = -M * M + M * dz2 + 2 * (M * M + 1) * a_prime
                    m_lo = (lo_vp + offset + 2 * M * M - 1) // (2 * M * M)
                    m_hi = (hi_vp + offset) // (2 * M * M)
                    if m_lo > m_hi:
                        # Adjust l_vec[s-1] by +/- 1..M? Even cleaner: pick m_idx near offset // (2*M*M)
                        # Wait: since d[s-1] = 1, shifting l_vec[s-1] by k shifts offset by 2*M*k (mod 2*M^2),
                        # so we can ALWAYS hit any residue class of 2*M*v' = M*two_va - 2*b0!
                        # Directly solve m_idx from a valid two_va in [1, cap_2Mvp//M] (for a'>0):
                        max_2va = max(1, (cap_2Mvp + 2 * b0) // M)
                        two_va = (2 * rng.randint(0, max(0, (max_2va - 1) // 2)) + 1) if sign_a > 0 else -(2 * rng.randint(0, max(0, (max_2va - 1) // 2)) + 1)
                        # Need M*(2*m_idx + 1 - 2*b0) - dz2 - 2*nu*(M^2+1) == two_va
                        # Since delta[s-1] == 1, adjust l_vec[s-1] by delta_l so (dz2 + 2*delta_l + two_va + 2*nu*(M^2+1)) == M*(odd)!
                        cur_sum = dz2 + two_va + 2 * nu * (M * M + 1)
                        # Want cur_sum + 2*dl == M (mod 2*M)
                        rem = (M - cur_sum) % (2 * M)
                        assert rem % 2 == 0
                        dl = rem // 2
                        if dl > M // 2: dl -= M
                        # Wait: dl can be up to M/2 -> keep small by instead choosing two_va congruent to -(dz2 + 2*nu*(M^2+1)) + M mod 2M!
                        target_mod = (M - dz2 - 2 * nu * (M * M + 1)) % (2 * M)
                        assert target_mod % 2 == 1
                        if sign_a > 0:
                            two_va = target_mod  # in [1, 2M-1]!
                            if M * two_va - 2 * b0 > cap_2Mvp:
                                continue
                        else:
                            two_va = target_mod - 2 * M  # in [-(2M-1), -1]!
                            if M * two_va - 2 * b0 < -cap_2Mvp:
                                continue
                        m_cand = ((two_va + dz2 + 2 * nu * (M * M + 1)) // M - 1 + 2 * b0) // 2
                        m_lo = m_hi = m_cand

                    for m_idx in (m_lo, m_hi):
                        two_M_vp = 2 * M * M * m_idx - offset
                        assert lo_vp <= two_M_vp <= hi_vp
                        E2 = sum(lv * (lv - 1) for lv in l_vec) + 2 * a_prime * m_idx + a_prime * (1 - a_prime)
                        assert E2 % 2 == 0
                        E = E2 // 2
                        np2M_sq = sum((M * (2 * lv - 1) + 2 * a_prime * di) ** 2 for lv, di in zip(l_vec, delta))
                        assert (8 * E + h) * M * M == np2M_sq + 4 * a_prime * a_prime + 4 * a_prime * two_M_vp
                        assert 8 * E >= -(h + 1) and E + c_pow >= 0
                        assert abs(2 * a_prime * two_M_vp) <= 8 * M * M * U * U
                        assert E <= (np2M_sq + 4 * a_prime * a_prime) // (8 * M * M) + 2 * U * U + 2
                        max_E_dyadic = max(max_E_dyadic, E)
                        min_E_dyadic = min(min_E_dyadic, E)
                        total_dyadic_pts += 1

                    # Without dyadic |v'|<=M U^2/R0: picking m_bad = offset//(2*M^2) + 10 at R0 ~ M*U blows up E by ~ 10*M*U!
                    m_bad = (offset // (2 * M * M)) + 10 * sign_a
                    E_bad = (sum(lv * (lv - 1) for lv in l_vec) + 2 * a_prime * m_bad + a_prime * (1 - a_prime)) // 2
                    max_blowup_without_dyadic = max(max_blowup_without_dyadic, abs(E_bad))

        # Explicitly test WITHOUT dyadic |v'|<=M U^2/R0 at a' = M*U (short ball point with |m - m_center| = 10):
        ap_hi = M * U
        lv_hi = [(M - 2 * ap_hi * delta[i]) // (2 * M) for i in range(h)]
        dz2_hi = sum(di * (2 * lv - 1) for di, lv in zip(delta, lv_hi))
        off_hi = -M * M + M * dz2_hi + 2 * (M * M + 1) * ap_hi
        m_bad_hi = (off_hi // (2 * M * M)) + 10
        E_bad_hi = (sum(lv * (lv - 1) for lv in lv_hi) + 2 * ap_hi * m_bad_hi + ap_hi * (1 - ap_hi)) // 2
        max_blowup_without_dyadic = max(max_blowup_without_dyadic, abs(E_bad_hi))

        # Binomial basis integrality check
        dim_y = h + 2
        def eval_E_y(y):
            lv, ap = inv_tr(y[0], y[1:1 + s], y[1 + s:1 + h])
            E2 = sum(x * (x - 1) for x in lv) + 2 * ap * y[1 + h] + ap * (1 - ap)
            assert E2 % 2 == 0
            return E2 // 2
        e0_val = eval_E_y([0] * dim_y)
        e1 = [eval_E_y([1 if j == i else 0 for j in range(dim_y)]) - e0_val for i in range(dim_y)]
        e2 = [eval_E_y([2 if j == i else 0 for j in range(dim_y)]) - 2 * (e1[i] + e0_val) + e0_val for i in range(dim_y)]
        e_cross = {(i, j): eval_E_y([1 if k in (i, j) else 0 for k in range(dim_y)]) - e1[i] - e1[j] - e0_val
                   for i in range(dim_y) for j in range(i + 1, dim_y)}
        for _ in range(25):
            y = [rng.randint(-50, 50) for _ in range(dim_y)]
            got = e0_val + sum(e1[i] * y[i] + e2[i] * (y[i] * (y[i] - 1) // 2) for i in range(dim_y)) \
                  + sum(c_ij * y[i] * y[j] for (i, j), c_ij in e_cross.items())
            assert got == eval_E_y(y)

        # Critical chi boundary test
        for nu in (-2, -1, 0, 1):
            for b0 in (0, 1, M // 2, M - 1):
                ap = M * nu + b0
                for two_va in (-3, -1, 1, 3):
                    assert (int(nu >= 0) - int(two_va < 0)) == (int(ap >= 0) - int(M * two_va - 2 * b0 <= -M))

        # Sec 7.3 a'=0 tail horizon |H| <= 3U + 2 check
        R_ang = 50
        for _ in range(100):
            z1 = [rng.randint(-R_ang, R_ang) + 0.5 for _ in range(h)]
            nz_n = sum(x * x for x in z1) ** 0.5
            if nz_n > R_ang:
                z1 = [int(x * R_ang / nz_n) + 0.5 for x in z1]
            ell = rng.randint(-R_ang, R_ang - 1) + 0.5
            dz2 = sum(di * int(round(2 * zi)) for di, zi in zip(delta, z1))
            rhs = M * int(round(2 * ell)) + dz2
            H1 = rhs // (2 * M) + 1
            assert 2 * M * H1 > rhs and 2 * M * (H1 - 1) <= rhs
            U_loc = max(sum(x * x for x in z1) ** 0.5, abs(ell))
            assert abs(H1) <= 3 * U_loc + 2

        max_bin_bits = max(abs(e0_val), max(abs(x) for x in e1), max(abs(x) for x in e2),
                           max(abs(x) for x in e_cross.values())).bit_length()
        print(f"  B={B:>2} s={s:>2} h={h:>2} log2(M)={M.bit_length():>3} | "
              f"||(A^t)^-1||={max_entry:.4f}<=2 | dyadic E in [{min_E_dyadic}, {max_E_dyadic:.3e}] | "
              f"bin_bits={max_bin_bits}", flush=True)

    print(f"  Total adversarial dyadic boundary points checked: {total_dyadic_pts}", flush=True)
    print(f"  Max |E| WITHOUT dyadic |v'|<=M U^2/R0 constraint: {max_blowup_without_dyadic:.3e} (blows up ~ M!)", flush=True)
    assert max_blowup_without_dyadic > 10 ** 30
    print("  [TEST 3 PASSED] Unimodular eq.(17), ||(A^t)^{-1}||<=2, dyadic |E|<=D_*, binomial basis, chi, & a'=0 horizon ALL airtight!", flush=True)


# ==============================================================================
# PART 6: TEST 4 — SHARPNESS OF NEGATIVE t-POWERS & NECESSITY OF Delta^c
# ==============================================================================

def run_test4_negative_poles_sharpness():
    print("\n" + "=" * 78, flush=True)
    print("[TEST 4] SHARPNESS OF NEGATIVE t-POWERS IN SEC 6.2 & NECESSITY OF Delta^c", flush=True)
    print("=" * 78, flush=True)
    samples = [
        (3, 5), (3, 7), (3, 11), (3, 13), (3, 25), (3, 29),
        (5, 7), (5, 11), (5, 13), (5, 27), (5, 31), (5, 127), (5, 629),
        (17, 19), (17, 291), (17, 4915),
    ]
    deepest_neg = 0
    for B, M in samples:
        data = build_legal_radix_data(M, B)
        delta, h = data["delta"], data["h"]
        best_val, best_b0 = 0.0, 0
        for b0 in range(M):
            f0 = b0 * (M - b0) / (M * M)
            s_frac = sum(((di * b0) % M) * (M - ((di * b0) % M)) / (M * M) for di in delta)
            val = 0.5 * (f0 - s_frac)
            if val < best_val:
                best_val, best_b0 = val, b0
        act_str = "-"
        if M <= 35 and h <= 16:
            nz, _ = enumerate_sec7_terms(delta, M, 0)
            min_E = min([0] + [t[3] for t in nz])
            cnt_neg = sum(1 for t in nz if t[3] < 0)
            assert 8 * min_E >= -(h + 1) and min_E >= best_val - 1e-12
            act_str = f"minE={min_E:>2} (neg_terms={cnt_neg:>2})"
            deepest_neg = min(deepest_neg, min_E)
        assert best_val >= -h / 8.0 - 1e-12
        print(f"  B={B:>2} M={M:>4} h={h:>2} | L453_min={best_val:>7.3f} (vs -h/8={-h/8.0:>6.3f}, "
              f"ratio={(-best_val)/(h/8.0):.2f}, b0={best_b0:>4}) | {act_str}", flush=True)

    for label, M, del_v in [
        ("L459 B=3, M=11", 11, (3, 1, 1, 1, 1, 1, 3, 3, 3, 9)),
        ("L945 B=5, M=27", 27, (5, 1, 1, 1, 1, 1, 5, 5, 5, 25)),
    ]:
        nz, _ = enumerate_sec7_terms(del_v, M, -1)
        assert len(nz) == 2 and all(t[3] == -1 for t in nz)
        print(f"  [EXACT POLE {label}] 2 terms at E=-1: {[(t[0], t[2], t[3], t[4]) for t in nz]}", flush=True)

    print(f"  Deepest verified integer negative t-power (M<=35): t^{deepest_neg}; c=h+2 clears with >8x safety margin!", flush=True)
    print("  [TEST 4 PASSED] Negative t-powers are genuine and Delta^{h+2} strictly clears them!", flush=True)


if __name__ == "__main__":
    run_test1()
    run_test2_complex_sigma()
    run_test3_huge_M_dyadic_stress()
    run_test4_negative_poles_sharpness()
    print("\nALL 4 INDEPENDENT ADVERSARIAL TESTS FOR ASTRA SEC 6 & 7 PASSED!", flush=True)
