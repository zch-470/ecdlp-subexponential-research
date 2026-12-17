"""Standalone Experiment 3 & 4: TRUE POLES AT S=0 (pole=1 and pole=3!) + MINIMAL e0 & NO-E_i CLEARING!"""
import sys, time
sys.path.insert(0, r"f:\workspace\ecdlp-research\swarm_work\astra-tate-poles")
import test_sec6_degS_fast as f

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
    cols3 = pts[:3]; u3 = [2, 3, 5]
    _, _, _, _, D_orig = f.curve_invariants(*base_curve, p)

    def orig_denoms(cols):
        m = len(cols); Ep = 1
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
    samples2 = f.collect_S_samples(p, base_curve, cols2, u2, 140)
    samples3 = f.collect_S_samples(p, base_curve, cols3, u3, 180)

    print("=" * 105)
    print("EXPERIMENT 3A & 4: M = 11, B = 3 (h = 10, m = 3, general.md line 459)")
    print("  EXPECT: TRUE POLE OF ORDER 1 AT S=0 (c=0 FAILS, c=1 gives ord0=0, c=2 gives ord0=1!)")
    print("  AND MINIMAL e0 = max(0, max_{i<j} C_{ij}) = 1 (e0=0 FAILS, e0=1 PASSES even WITHOUT E_i!)")
    print("=" * 105)
    delta11 = (3, 1, 1, 1, 1, 1, 3, 3, 3, 9)
    t11 = (1, 1, -1, -1, -1, -1, 1, 1, 1, -1)
    Z11 = [(3 + t11[0], -1, 0), (t11[1], 3, -1), (2 + t11[2], 0, 1)] + [(t11[k], 0, 0) for k in range(3, 10)]
    J11 = (1, 0, 0); V11 = (0, 0, 1)
    C11 = [[0]*3 for _ in range(3)]
    for z in Z11:
        for a in range(3):
            for b in range(3): C11[a][b] += z[a]*z[b]
    for a in range(3):
        for b in range(3): C11[a][b] += 2*V11[a]*V11[b] + J11[a]*V11[b] + V11[a]*J11[b]
    C_off = [C11[0][1], C11[0][2], C11[1][2]]
    D_C11 = sum(C11[i][i] for i in range(3)) - sum(C_off)
    e0_min = max(0, max(C_off))
    print(f"  C_off = {C_off}, e0_min = {e0_min}, D_C = {D_C11}")

    t0 = time.time()
    F11_orig, _, _ = f.eval_Fj_fast(*base_curve, p, cols3, 11, delta11, Z11, J11, V11)
    S11, raw11, D11, Db11, dx11 = [], [], [], [], []
    ys3 = [pt[1] for pt in cols3]
    for s_val, curve_s, xs_s, roots, Delta_s, Db_s, dx_s in samples3:
        if len(S11) >= 120: break
        P_div_F = f.div_polys(*curve_s, p, 22)
        try:
            G_raw = 0
            for mask in range(8):
                b_cols = [(xs_s[i], roots[i][(mask >> i) & 1]) for i in range(3)]
                w_proj = 1
                for i in range(3):
                    bit = (mask >> i) & 1
                    ych, yoth = roots[i][bit], roots[i][1 - bit]
                    w_proj = (w_proj * (ys3[i] - yoth) * pow((ych - yoth) % p, -1, p)) % p
                F_b, _, _ = f.eval_Fj_fast(*curve_s, p, b_cols, 11, delta11, Z11, J11, V11, P_div_F=P_div_F)
                G_raw = (G_raw + w_proj * F_b) % p
        except (ZeroDivisionError, AssertionError):
            continue
        S11.append(s_val); raw11.append(G_raw); D11.append(Delta_s); Db11.append(Db_s); dx11.append(dx_s)
    print(f"  Evaluated {len(S11)} points in {time.time()-t0:.2f}s")

    for use_name, den_arr, den_orig, wt_base in [
        ("D_b^{e0} * Delta^c", Db11, Db3_orig, 6 * 3 + 2 * 3),
        ("prod(x_j-x_i)^{e0} * Delta^c (NO E_i!)", dx11, dx3_orig, 2 * 3),
    ]:
        for e0_test in [0, 1]:
            for c_test in [0, 1, 2]:
                G_test = [(raw11[i] * pow(den_arr[i], e0_test, p) * pow(D11[i], c_test, p)) % p for i in range(len(S11))]
                poly, deg, fit_ok, ord0 = f.analyze_poly(S11, G_test, p)
                targ = (F11_orig * pow(den_orig, e0_test, p) * pow(D_orig, c_test, p)) % p
                s1_ok = (f.p_eval(poly, 1, p) == targ)
                wt_p = e0_test * wt_base + 12 * c_test + D_C11 - 10
                print(f"  {use_name:40s} e0={e0_test} c={c_test} | deg={deg:3d} (wt={wt_p:3d}) | ord0={ord0} | fit={str(fit_ok):5s} | S=1={str(s1_ok):5s}")
                if e0_test == 1 and c_test >= 1:
                    assert fit_ok and s1_ok and deg <= wt_p and ord0 == c_test - 1
                if c_test == 0:
                    assert not fit_ok, "UNEXPECTED: c=0 should have had an uncleared pole at S=0!"

    print("\n" + "=" * 105)
    print("EXPERIMENT 3B: M = 5, delta = (1,)*26 (h = 26, m = 2)")
    print("  Theoretical t-valuation = -25*(2/5)*(3/5)/2 = -3.000 => EXPECT EXACT POLE ORDER = 3 AT S=0!!")
    print("=" * 105)
    delta26 = (1,) * 26
    Z26 = [(1, 0)] * 5 + [(2, 0)] + [(-1, 0)] * 2 + [(0, 1)] * 9 + [(0, -1)] * 9
    J26 = (1, 0); V26 = (0, 1)
    C26_00 = sum(z[0]**2 for z in Z26)
    C26_11 = sum(z[1]**2 for z in Z26) + 2
    C26_01 = 1
    D_C26 = C26_00 + C26_11 - C26_01
    t0 = time.time()
    F26_orig, _, _ = f.eval_Fj_fast(*base_curve, p, cols2, 5, delta26, Z26, J26, V26)
    S26, raw26, D26, dx26 = [], [], [], []
    ys2 = [pt[1] for pt in cols2]
    for s_val, curve_s, xs_s, roots, Delta_s, Db_s, dx_s in samples2:
        if len(S26) >= 110: break
        P_div_F = f.div_polys(*curve_s, p, 10)
        try:
            G_raw = 0
            for mask in range(4):
                b_cols = [(xs_s[i], roots[i][(mask >> i) & 1]) for i in range(2)]
                w_proj = 1
                for i in range(2):
                    bit = (mask >> i) & 1
                    ych, yoth = roots[i][bit], roots[i][1 - bit]
                    w_proj = (w_proj * (ys2[i] - yoth) * pow((ych - yoth) % p, -1, p)) % p
                F_b, _, _ = f.eval_Fj_fast(*curve_s, p, b_cols, 5, delta26, Z26, J26, V26, P_div_F=P_div_F)
                G_raw = (G_raw + w_proj * F_b) % p
        except (ZeroDivisionError, AssertionError):
            continue
        S26.append(s_val); raw26.append(G_raw); D26.append(Delta_s); dx26.append(dx_s)
    print(f"  Evaluated {len(S26)} points in {time.time()-t0:.2f}s")

    for c_test in [0, 1, 2, 3, 4, 5]:
        G_test = [(raw26[i] * dx26[i] * pow(D26[i], c_test, p)) % p for i in range(len(S26))]
        poly, deg, fit_ok, ord0 = f.analyze_poly(S26, G_test, p)
        targ = (F26_orig * dx2_orig * pow(D_orig, c_test, p)) % p
        s1_ok = (f.p_eval(poly, 1, p) == targ)
        wt_p = 2 + 12 * c_test + D_C26 - 26
        print(f"  M=5, h=26: (dx only, e0=1) c={c_test} | deg={deg:3d} (wt={wt_p:3d}) | ord0={ord0} | fit={str(fit_ok):5s} | S=1={str(s1_ok):5s}")
        if c_test < 3:
            assert not fit_ok, f"c={c_test} should FAIL (true pole order is 3!)"
        else:
            assert fit_ok and s1_ok and deg <= wt_p and ord0 == c_test - 3

    print("\n" + "=" * 105)
    print("EXPERIMENT 4: NON-CANCELLING ANTI-DIAGONAL POLE ALONG R_0 + R_1 = O (M=5, C01=3 => net pole 2!)")
    print("  Verifies e0=0,1 FAIL and e0=2,3 PASS with BOTH (x_2-x_1)^{e0} alone (NO E_i!) and D_b^{e0}!")
    print("=" * 105)
    Z_p = [(2, 2), (1, -2), (2, 0), (1, 0), (-1, 0)]
    d_p = (1, 1, 2, 2, 4)
    assert sum(d * z[0] for d, z in zip(d_p, Z_p)) == 5 and sum(d * z[1] for d, z in zip(d_p, Z_p)) == 0
    C_p00 = sum(z[0] ** 2 for z in Z_p)
    C_p11 = sum(z[1] ** 2 for z in Z_p) + 2
    C_p01 = sum(z[0] * z[1] for z in Z_p) + 1
    D_Cp = C_p00 + C_p11 - C_p01
    assert C_p01 == 3
    F_po, _, _ = f.eval_Fj_fast(*base_curve, p, cols2, 5, d_p, Z_p, (1, 0), (0, 1))
    Sp, rawp, Dp, dxp, Dbp = [], [], [], [], []
    for s_val, curve_s, xs_s, roots, Delta_s, Db_s, dx_s in samples2[:90]:
        P_div_F = f.div_polys(*curve_s, p, 10)
        try:
            G_raw = 0
            for mask in range(4):
                b_cols = [(xs_s[i], roots[i][(mask >> i) & 1]) for i in range(2)]
                w_proj = 1
                for i in range(2):
                    bit = (mask >> i) & 1
                    ych, yoth = roots[i][bit], roots[i][1 - bit]
                    w_proj = (w_proj * (ys2[i] - yoth) * pow((ych - yoth) % p, -1, p)) % p
                F_b, _, _ = f.eval_Fj_fast(*curve_s, p, b_cols, 5, d_p, Z_p, (1, 0), (0, 1), P_div_F=P_div_F)
                G_raw = (G_raw + w_proj * F_b) % p
        except (ZeroDivisionError, AssertionError):
            continue
        Sp.append(s_val); rawp.append(G_raw); Dp.append(Delta_s); dxp.append(dx_s); Dbp.append(Db_s)
    for e0_t in [0, 1, 2, 3]:
        G_dx = [(rawp[i] * pow(dxp[i], e0_t, p) * Dp[i]) % p for i in range(len(Sp))]
        poly_dx, deg_dx, fit_dx, _ = f.analyze_poly(Sp, G_dx, p)
        s1_dx = (f.p_eval(poly_dx, 1, p) == (F_po * pow(dx2_orig, e0_t, p) * D_orig) % p)
        G_db = [(rawp[i] * pow(Dbp[i], e0_t, p) * Dp[i]) % p for i in range(len(Sp))]
        poly_db, deg_db, fit_db, _ = f.analyze_poly(Sp, G_db, p)
        s1_db = (f.p_eval(poly_db, 1, p) == (F_po * pow(Db2_orig, e0_t, p) * D_orig) % p)
        wt_dx = e0_t * 2 + 12 + D_Cp - 5
        wt_db = e0_t * 14 + 12 + D_Cp - 5
        print(f"  e0={e0_t} (c=1): (x2-x1)^e0 => deg={deg_dx:2d} (wt={wt_dx:2d}) fit={str(fit_dx):5s} S=1={str(s1_dx):5s}"
              f" | D_b^e0 => deg={deg_db:2d} (wt={wt_db:2d}) fit={str(fit_db):5s} S=1={str(s1_db):5s}")
        if e0_t < 2:
            assert not fit_dx and not fit_db
        else:
            assert fit_dx and s1_dx and deg_dx <= wt_dx and fit_db and s1_db and deg_db <= wt_db

    print("\nALL TRUE-POLE & MINIMAL-e0 EXPERIMENTS PASSED WITH 100% PRECISION!")

if __name__ == "__main__":
    main()
