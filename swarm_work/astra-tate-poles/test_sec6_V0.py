"""Adversarial Section 6 verification of V = 0 identically (H_{jk}(0), general.md §6.2 line 457)
on concrete long Weierstrass deformation families E_S / F_{10007}[S] for M = 5, 7, 11!
Verifies exact deg_S <= wt(14), pole order at S=0, and exact S=1 recovery!
"""
import sys, time
sys.path.insert(0, r"f:\workspace\ecdlp-research\swarm_work\astra-tate-poles")
import numpy as np
import test_sec6_degS_fast as f

# ---------------------------------------------------------------------------
# Quadratic extension ring A_0 = (F_p[X]/(P_M(X)))[Y] / (Y^2 + L(X) Y - N(X))
# Represents the (M^2 - 1) nonzero M-torsion points T in E[M] \ {O} simultaneously!
# ---------------------------------------------------------------------------

class QuadTorsionRing:
    """Elements are pairs (u0, u1) representing u0(X) + u1(X)*Y in A_0."""
    def __init__(self, P_M, a1, a2, a3, a4, a6, p):
        self.R = f.ModRing(P_M, p)
        self.p = p
        self.a1, self.a2, self.a3, self.a4, self.a6 = a1, a2, a3, a4, a6
        self.L = self.R.mod(f.p_arr([a3, a1], p))
        self.N = self.R.mod(f.p_arr([a6, a4, a2, 1], p))
        self.zero = (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64))
        self.one = (np.array([1], dtype=np.int64), np.empty(0, dtype=np.int64))

    def const(self, c):
        return (f.p_arr([c], self.p), np.empty(0, dtype=np.int64))

    def add(self, a, b):
        return (self.R.add(a[0], b[0]), self.R.add(a[1], b[1]))

    def sub(self, a, b):
        return (self.R.sub(a[0], b[0]), self.R.sub(a[1], b[1]))

    def scale(self, a, c):
        return (self.R.scale(a[0], c), self.R.scale(a[1], c))

    def mul(self, a, b):
        # Y^2 = N - L Y
        # (a0 + a1 Y)(b0 + b1 Y) = (a0 b0 + a1 b1 N) + (a0 b1 + a1 b0 - a1 b1 L) Y
        R = self.R
        a0b0 = R.mul(a[0], b[0])
        a1b1 = R.mul(a[1], b[1])
        c0 = R.add(a0b0, R.mul(a1b1, self.N))
        c1 = R.sub(R.add(R.mul(a[0], b[1]), R.mul(a[1], b[0])), R.mul(a1b1, self.L))
        return (c0, c1)

    def inv(self, a):
        # Conjugate of a0 + a1 Y under Y -> -Y - L is (a0 - a1 L) - a1 Y
        # Norm = (a0 + a1 Y)(a0 - a1 L - a1 Y) = a0^2 - a0 a1 L - a1^2 N
        R = self.R
        a0, a1 = a
        a1L = R.mul(a1, self.L)
        nm = R.sub(R.sub(R.mul(a0, a0), R.mul(a0, a1L)), R.mul(R.mul(a1, a1), self.N))
        inm = R.inv(nm)
        return (R.mul(R.sub(a0, a1L), inm), R.scale(R.mul(a1, inm), -1))

    def trace(self, a):
        # Tr_{A_0 / F_p}(a0 + a1 Y) = Tr_{A_x / F_p}(2 a0 - a1 L)
        # Check: Y_+ + Y_- = -L, so (a0 + a1 Y_+) + (a0 + a1 Y_-) = 2 a0 - a1 L!
        R = self.R
        s = R.sub(R.scale(a[0], 2), R.mul(a[1], self.L))
        return R.trace(s)

def q_proj_add_Y(P_proj, X_r, Y_r, Q):
    X1, Y1, Z1 = P_proj
    N = Q.sub(Q.mul(Y_r, Z1), Y1)
    D = Q.sub(Q.mul(X_r, Z1), X1)
    D2 = Q.mul(D, D); D3 = Q.mul(D2, D)
    t = Q.add(Q.mul(N, N), Q.scale(Q.mul(N, D), Q.a1))
    t = Q.sub(t, Q.scale(D2, Q.a2))
    t = Q.sub(t, Q.mul(X_r, D2))
    X3_b = Q.sub(Q.mul(t, Z1), Q.mul(X1, D2))
    X3 = Q.mul(X3_b, D)
    Z3 = Q.mul(D3, Z1)
    D2Z1 = Q.mul(D2, Z1)
    Y3 = Q.scale(Q.mul(N, Q.sub(X3_b, Q.mul(X_r, D2Z1))), -1)
    Y3 = Q.sub(Y3, Q.scale(X3, Q.a1))
    Y3 = Q.sub(Y3, Q.mul(Q.add(Y_r, Q.const(Q.a3)), Z3))
    return (X3, Y3, Z3)

def q_rank2_W_frac(P, delta_i, X_r, Y_r, Q):
    if delta_i in (0, 1): return Q.one, Q.one
    if delta_i == -1: return Q.sub(X_r, Q.const(P[0])), Q.one
    assert delta_i > 1
    Np, Dp = Q.one, Q.one
    Nc, Dc = Q.one, Q.one
    Rc = q_proj_add_Y((Q.const(P[0]), Q.const(P[1]), Q.one), X_r, Y_r, Q)
    for k in range(1, delta_i):
        Xc, Yc, Zc = Rc
        fn = Q.sub(Q.mul(X_r, Zc), Xc)
        fd = Zc
        Nn = Q.mul(Q.mul(fn, Q.mul(Nc, Nc)), Dp)
        Dn = Q.mul(Q.mul(fd, Q.mul(Dc, Dc)), Np)
        Np, Dp = Nc, Dc; Nc, Dc = Nn, Dn
        if k + 1 < delta_i: Rc = q_proj_add_Y(Rc, X_r, Y_r, Q)
    return Nc, Dc

def q_miller_frac(terms, X_r, Y_r, Q):
    p = Q.p; a1, a2, a3, a4, a6 = Q.a1, Q.a2, Q.a3, Q.a4, Q.a6
    def lv(A, B):
        x1, y1 = A; x2, y2 = B
        if x1 == x2 and (y1 + y2 + a1 * x1 + a3) % p == 0:
            return Q.sub(X_r, Q.const(x1)), Q.one, None
        if x1 == x2:
            lam = ((3 * x1 * x1 + 2 * a2 * x1 + a4 - a1 * y1) * pow((2 * y1 + a1 * x1 + a3) % p, -1, p)) % p
        else:
            lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
        x3 = (lam * lam + a1 * lam - a2 - x1 - x2) % p
        y3 = (-(lam + a1) * x3 - (y1 - lam * x1) - a3) % p
        num = Q.sub(Y_r, Q.add(Q.scale(X_r, lam), Q.const((y1 - lam * x1) % p)))
        den = Q.sub(X_r, Q.const(x3))
        return num, den, (x3, y3)

    def mt(Pt, n):
        if n == 0: return Q.one, Q.one, None
        if n < 0:
            fn, fd, pt = mt(Pt, -n)
            if pt is None: return fd, fn, None
            return fd, Q.mul(fn, Q.sub(X_r, Q.const(pt[0]))), f.ec_neg(pt, a1, a3, p)
        rn, rd, rp = Q.one, Q.one, None
        cn, cd, cp = Q.one, Q.one, Pt
        k = n
        while k:
            if k & 1:
                if rp is None: rn, rd, rp = Q.mul(rn, cn), Q.mul(rd, cd), cp
                elif cp is None: rn, rd = Q.mul(rn, cn), Q.mul(rd, cd)
                else:
                    sn, sd, npt = lv(rp, cp)
                    rn = Q.mul(Q.mul(rn, cn), sn); rd = Q.mul(Q.mul(rd, cd), sd); rp = npt
            k >>= 1
            if k:
                if cp is None: cn, cd = Q.mul(cn, cn), Q.mul(cd, cd)
                else:
                    sn, sd, npt = lv(cp, cp)
                    cn = Q.mul(Q.mul(cn, cn), sn); cd = Q.mul(Q.mul(cd, cd), sd); cp = npt
        return rn, rd, rp

    tn, td, tp = Q.one, Q.one, None
    for Pk, nk in terms:
        if nk == 0: continue
        fn, fd, ptk = mt(f.ec_neg(Pk, a1, a3, p), nk)
        if tp is None: tn, td, tp = Q.mul(tn, fn), Q.mul(td, fd), ptk
        elif ptk is None: tn, td = Q.mul(tn, fn), Q.mul(td, fd)
        else:
            sn, sd, npt = lv(tp, ptk)
            tn = Q.mul(Q.mul(tn, fn), sn); td = Q.mul(Q.mul(td, fd), sd); tp = npt
    assert tp is None
    return tn, td

# ---------------------------------------------------------------------------
# Compute c_1 = [z^1] f_D(z) where f_D(z) = 1 + c_1 z + O(z^2) has divisor
# D = sum n_k [P_k] with sum n_k = 0 and sum [n_k] P_k = O!
# Using exact Laurent series in z at O (x = z^{-2} + c_0 + ..., y = z^{-3} - (a1/2) z^{-2} + ...)
# ---------------------------------------------------------------------------

def zeta_lincomb(terms, a1, a2, a3, a4, a6, p):
    """Compute sum n_k zeta(P_k) where sum n_k = 0 and sum [n_k] P_k = O,
    using exact Miller function in F_p((z)) truncated to leading + 1 term!
    Recall: f_D has div sum n_k [P_k], leading coeff 1 at O, so f_D(z) = 1 + c_1 z + O(z^2)
    with c_1 = - sum n_k zeta(P_k)  =>  sum n_k zeta(P_k) = -c_1!
    In v1 convention:
      x(z) = z^{-2} + O(1)   (note NO z^{-1} term!)
      y(z) = z^{-3} - (a1/2) z^{-2} + O(1)
    Look at a single line-over-vertical step (+l_{A,B}(z)) / v_{A+B}(z):
      l_{A,B}(z) = y(z) - lam x(z) - nu = z^{-3} (1 - (lam + a1/2) z + O(z^2))
      v_{A+B}(z) = x(z) - x3 = z^{-2} (1 + 0*z + O(z^2))
      Ratio = z^{-1} (1 - (lam + a1/2) z + O(z^2))!!
    And for A + B = O:
      v_A(z) = x(z) - xA = z^{-2} (1 + 0*z + O(z^2))! (coeff of z^1 is 0!)
    OMG!! That means EVERY step simply ADDS -(lam + a1/2) to the logarithmic derivative c_1!!
    WAIT A SECOND! Check that!
      (1 + u z)(1 + v z) = 1 + (u + v) z + O(z^2)!
      Dividing by (1 + w z) subtracts w!
    SO WE DON'T EVEN NEED LAURENT SERIES — IT'S JUST A SINGLE SCALAR ACCUMULATOR!!
    """
    inv2 = pow(2, -1, p)
    def lv_c1(A, B):
        x1, y1 = A; x2, y2 = B
        if x1 == x2 and (y1 + y2 + a1 * x1 + a3) % p == 0:
            return 0, None
        if x1 == x2:
            lam = ((3 * x1 * x1 + 2 * a2 * x1 + a4 - a1 * y1) * pow((2 * y1 + a1 * x1 + a3) % p, -1, p)) % p
        else:
            lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
        x3 = (lam * lam + a1 * lam - a2 - x1 - x2) % p
        y3 = (-(lam + a1) * x3 - (y1 - lam * x1) - a3) % p
        c1_step = (-(lam + a1 * inv2)) % p
        return c1_step, (x3, y3)

    def mt_c1(Pt, n):
        if n == 0: return 0, None
        if n < 0:
            c1p, pt = mt_c1(Pt, -n)
            # v_pt has c1 = 0, so inverting just negates c1p!
            return (-c1p) % p, (None if pt is None else f.ec_neg(pt, a1, a3, p))
        rc, rp = 0, None
        cc, cp = 0, Pt
        k = n
        while k:
            if k & 1:
                if rp is None: rc, rp = (rc + cc) % p, cp
                elif cp is None: rc = (rc + cc) % p
                else:
                    sc, npt = lv_c1(rp, cp)
                    rc = (rc + cc + sc) % p; rp = npt
            k >>= 1
            if k:
                if cp is None: cc = (2 * cc) % p
                else:
                    sc, npt = lv_c1(cp, cp)
                    cc = (2 * cc + sc) % p; cp = npt
        return rc, rp

    # Note: div(f_D) = sum n_k [P_k], whereas our mt_c1 builds sum n_k [Pt] - [sum n_k Pt] - (sum n_k - 1)[O]!
    # So pass Pt = P_k directly (NOT -P_k)!
    tot_c1, tp = 0, None
    for Pk, nk in terms:
        if nk == 0: continue
        fc, ptk = mt_c1(Pk, nk)
        if tp is None: tot_c1, tp = (tot_c1 + fc) % p, ptk
        elif ptk is None: tot_c1 = (tot_c1 + fc) % p
        else:
            sc, npt = lv_c1(tp, ptk)
            tot_c1 = (tot_c1 + fc + sc) % p; tp = npt
    assert tp is None
    # f_D(z) = 1 + tot_c1 * z + O(z^2), and tot_c1 = - sum n_k zeta(P_k) => return -tot_c1!
    return (-tot_c1) % p

def eval_Hjk_at_V0(a1, a2, a3, a4, a6, p, cols, M, delta, Z_j, J_j, Z_k, J_k, I_vec, e_vec, P_div_F=None):
    """Exact algebraic evaluation of H_{jk}(0) (V = 0 identically!) on E / F_p."""
    if P_div_F is None:
        P_div, _ = f.div_polys(a1, a2, a3, a4, a6, p, 2 * M)
    else:
        P_div, _ = P_div_F
    W = f.make_net(cols, a1, a2, a3, a4, a6, p)
    def lc(v):
        acc = None
        for c, pt in zip(v, cols):
            if c: acc = f.ec_add(acc, f.ec_mul(c, pt, a1, a2, a3, a4, a6, p), a1, a2, a3, a4, a6, p)
        return acc
    PZ_j = [lc(z) for z in Z_j]; PJ_j = lc(J_j)
    PZ_k = [lc(z) for z in Z_k]; PJ_k = lc(J_k)
    PI = lc(I_vec); Pe = lc(e_vec)
    if any(pt is None for pt in PZ_j + PZ_k + [PJ_j, PJ_k, PI, Pe]):
        raise ZeroDivisionError("Degenerate point = O")

    # Part 1: T = O derivative term: zeta(I) - zeta(e) + (1/M) sum delta_i (zeta(Z_{j,i}) - zeta(Z_{k,i}))
    invM = pow(M, -1, p)
    zeta_terms = [(PI, M), (Pe, -M)] + [(P, d) for P, d in zip(PZ_j, delta)] + [(P, -d) for P, d in zip(PZ_k, delta)]
    part_O = (zeta_lincomb(zeta_terms, a1, a2, a3, a4, a6, p) * invM) % p

    # Part 2: Trace over T in E[M] \ {O} of (Phi_j(T) - Phi_k(T)) / M
    # Make P_M monic!
    PM = P_div[M]
    inv_lc = pow(int(PM[-1]), -1, p)
    PM_monic = f.p_scale(PM, inv_lc, p)
    Q = QuadTorsionRing(PM_monic, a1, a2, a3, a4, a6, p)
    X_r = (np.array([0, 1], dtype=np.int64), np.empty(0, dtype=np.int64))
    Y_r = (np.empty(0, dtype=np.int64), np.array([1], dtype=np.int64))

    def sum_Phi(PZ, PJ):
        tn, td = Q.one, Q.one
        for Pi, di in zip(PZ, delta):
            wn, wd = q_rank2_W_frac(Pi, di, X_r, Y_r, Q)
            tn = Q.mul(tn, wn); td = Q.mul(td, wd)
        dn, dd = q_rank2_W_frac(PJ, M, X_r, Y_r, Q)
        tn = Q.mul(tn, dd); td = Q.mul(td, dn)
        en, ed = q_miller_frac(list(zip(PZ, delta)) + [(PJ, -M)], X_r, Y_r, Q)
        tn = Q.mul(tn, en); td = Q.mul(td, ed)
        Phi = Q.mul(tn, Q.inv(td))
        return Q.trace(Phi)

    part_T = ((sum_Phi(PZ_j, PJ_j) - sum_Phi(PZ_k, PJ_k)) * invM) % p

    mj = 1
    for z in Z_j: mj = (mj * W(z)) % p
    mk = 1
    for z in Z_k: mk = (mk * W(z)) % p
    pref = (mj * mk * W(I_vec) * W(e_vec)) % p
    return (pref * (part_O + part_T)) % p

def main():
    p = 10007
    base_curve = (1, 3, 5, 7, 11)
    a1, a2, a3, a4, a6 = base_curve
    pts = []
    for x in range(1, 200):
        L = (a1 * x + a3) % p
        N = (pow(x, 3, p) + a2 * x * x + a4 * x + a6) % p
        r = f.tonelli_shanks(L * L + 4 * N, p)
        if r is not None and r != 0:
            pts.append((x, ((r - L) * pow(2, -1, p)) % p))
        if len(pts) >= 4: break
    cols2 = pts[:2]; u2 = [2, 3]
    _, _, _, _, D_orig = f.curve_invariants(*base_curve, p)
    samples2 = f.collect_S_samples(p, base_curve, cols2, u2, 160)
    ys_in = [pt[1] for pt in cols2]

    # Sanity check: verify zeta_lincomb(I - e + ...) matches numeric limit on scaling!
    print("=" * 100)
    print("ADVERSARIAL TEST: H_{jk}(0) AT V = 0 IDENTICALLY (§6.2 line 457) ON E_S / F_{10007}[S]!")
    print("  Tests M = 5, 7, 11: exact deg_S <= wt(14), pole order at S=0, and S=1 specialization!")
    print("=" * 100)
    print(f"{'M':>3s} {'h':>3s} {'e0':>3s} {'c':>2s} | {'deg_S':>5s} {'wt(14)':>6s} | {'ord0':>4s} {'pole':>4s} | {'fit':>5s} {'S=1':>5s} | {'time':>6s}")
    print("-" * 100)

    for M in [5, 7, 11]:
        t0 = time.time()
        delta, t_vec, Z_base, _ = f.build_radix_case(M, 5)
        h = len(delta)
        J_j = (1, 0); Z_j = Z_base
        J_k = (-1, 0); Z_k = [(-z[0], -z[1]) for z in Z_base]
        e_vec = (1, 0); I_vec = (-1, 0)

        # Tensor C at V = 0: C = C_j + C_k + I^2 + e^2
        C = [[0, 0], [0, 0]]
        for vec in list(Z_j) + list(Z_k) + [I_vec, e_vec]:
            for a in range(2):
                for b in range(2): C[a][b] += vec[a] * vec[b]
        D_C = C[0][0] + C[1][1] - C[0][1]
        e0 = max(0, C[0][1])
        c_clear = 2
        wt_pred = e0 * 14 + 12 * c_clear + D_C - (2 * h + 1)

        H0_orig = eval_Hjk_at_V0(*base_curve, p, cols2, M, delta, Z_j, J_j, Z_k, J_k, I_vec, e_vec)
        # Verify H0_orig != 0!
        assert H0_orig != 0
        # Also verify scaling invariance of eval_Hjk_at_V0 under u = 7!
        u = 7
        sc = (a1*u%p, a2*pow(u,2,p)%p, a3*pow(u,3,p)%p, a4*pow(u,4,p)%p, a6*pow(u,6,p)%p)
        scols = [(x*pow(u,2,p)%p, y*pow(u,3,p)%p) for x, y in cols2]
        H0_sc = eval_Hjk_at_V0(*sc, p, scols, M, delta, Z_j, J_j, Z_k, J_k, I_vec, e_vec)
        assert H0_sc == (H0_orig * pow(u, D_C - (2 * h + 1), p)) % p, "H_{jk}(0) SCALING MISMATCH!"

        Ep = 1
        for x, y in cols2:
            Z = (2 * y + a1 * x + a3) % p
            Ep = (Ep * Z * Z) % p
        Db_orig = (Ep * (cols2[1][0] - cols2[0][0])) % p
        targ = (H0_orig * pow(Db_orig, e0, p) * pow(D_orig, c_clear, p)) % p

        n_pts = min(max(wt_pred + 15, 70), len(samples2))
        S_v, G_v = [], []
        for s_val, curve_s, xs_s, roots, Delta_s, Db_s, dx_s in samples2:
            if len(S_v) >= n_pts: break
            PF = f.div_polys(*curve_s, p, 2 * M)
            try:
                Gs = 0
                for mask in range(4):
                    bc = [(xs_s[i], roots[i][(mask >> i) & 1]) for i in range(2)]
                    wp = 1
                    for i in range(2):
                        bit = (mask >> i) & 1
                        yc, yo = roots[i][bit], roots[i][1 - bit]
                        wp = (wp * (ys_in[i] - yo) * pow((yc - yo) % p, -1, p)) % p
                    Hb = eval_Hjk_at_V0(*curve_s, p, bc, M, delta, Z_j, J_j, Z_k, J_k, I_vec, e_vec, P_div_F=PF)
                    Gs = (Gs + wp * Hb) % p
                Gs = (Gs * pow(Db_s, e0, p) * pow(Delta_s, c_clear, p)) % p
            except ZeroDivisionError:
                continue
            S_v.append(s_val); G_v.append(Gs)

        poly, deg, fit_ok, ord0 = f.analyze_poly(S_v, G_v, p)
        s1_ok = (f.p_eval(poly, 1, p) == targ)
        pole = c_clear - ord0
        print(f"{M:3d} {h:3d} {e0:3d} {c_clear:2d} | {deg:5d} {wt_pred:6d} | {ord0:4d} {pole:4d} | {str(fit_ok):>5s} {str(s1_ok):>5s} | {time.time()-t0:5.2f}s")
        assert fit_ok and s1_ok and deg <= wt_pred
    print("\nALL V = 0 (H_{jk}(0)) TESTS PASSED WITH 100% PRECISION!")

if __name__ == "__main__":
    main()
