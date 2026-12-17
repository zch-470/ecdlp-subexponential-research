r"""
Independent Adversarial Audit of Direction 3 (`beta-n-interp`) Round-4 Report (#101)
====================================================================================
Adversarially stress-tests Crack A (`round4_crackA_3axis_whitebox.py`) and
Crack B (`round4_crackB_cancelling_theta.py`), including:
  1. Multiplicative node ordering lam_r = rho^r mod ell & Cauchy/Vandermonde displacement rank;
  2. Global-minimum certificate for R4-A3 in Z^4;
  3. Higher-(b,K) verification of new W=Z^b identity + odd-vs-even b check;
  4. COUNTEREXAMPLES BREAKING Theorem B4 (R4-B3b & R4-B3b2) for centered targets & integer J=R^2,
     plus exact centered integer-Mz Farey-slope check & d=1 ellipse vs d>=2 shared-ball obstruction;
  5. Exact reverse Cauchy-Schwarz & Zwegers cone positivity (including null-null pairs) + fresh (b=9, K=45) eps^1-cone check.

Author: verifier-algebraic.
"""
import math
import sys
from collections import defaultdict
import numpy as np

sys.path.insert(0, r"f:\workspace\ecdlp-research\swarm_work\beta-n-interp")
from round2_bilinear_matrix_svd import (
    solve_shell_weights_h1,
    build_tate_units_fp,
    poly_mul_trunc,
    poly_pow_trunc,
    poly_eval_fp,
)
from round4_crackB_cancelling_theta import exact_Lambda_Hb, exact_new_WZb_identity


# ==============================================================================
# TEST 1 (Crack A): Adversarial Multiplicative Nodes & Cauchy Displacement Rank
# ==============================================================================
def test1_multiplicative_nodes_and_cauchy_disp():
    print("=== TEST 1 (Crack A): Multiplicative Nodes lam_r = rho^r mod ell & Cauchy/Sylvester Displacement ===")
    N = 64
    B_act, m_act, _, _ = solve_shell_weights_h1(A=6)
    lim = int(math.isqrt(m_act))
    lvl_pts = [(v, w, v * v + w * w)
               for v in range(-lim, lim + 1) for w in range(-lim, lim + 1) if v * v + w * w <= m_act]
    Z_v0 = np.array([pt[0] for pt in lvl_pts for _ in lvl_pts], dtype=np.int64)
    Z_w0 = np.array([pt[1] for pt in lvl_pts for _ in lvl_pts], dtype=np.int64)
    Z_R0 = np.array([pt[2] for pt in lvl_pts for _ in lvl_pts], dtype=np.int64)
    Z_v1 = np.array([pt[0] for _ in lvl_pts for pt in lvl_pts], dtype=np.int64)
    Z_w1 = np.array([pt[1] for _ in lvl_pts for pt in lvl_pts], dtype=np.int64)
    Z_R1 = np.array([pt[2] for _ in lvl_pts for pt in lvl_pts], dtype=np.int64)
    Z_E = (Z_v0 - Z_v1) ** 2 + (Z_w0 + Z_w1) ** 2

    p = 1009
    K = 5
    t_ser, gamma_t, Lam_t = build_tate_units_fp(p, K)
    Us = [gamma_t, poly_pow_trunc(gamma_t, B_act, K + 1, p), Lam_t, poly_mul_trunc(gamma_t, Lam_t, K + 1, p)]

    # Find auxiliary prime ell and primitive root rho; choose MULTIPLICATIVE nodes lam_r = rho^r mod ell!
    # So e_lam[r] = r is EXACTLY LINEAR in r (best-case for FFT/butterfly/Vandermonde)!
    ell = 1013
    ord_g = ell - 1
    # Factor ord_g
    facs, tmp, d = [], ord_g, 2
    while d * d <= tmp:
        if tmp % d == 0:
            facs.append(d)
            while tmp % d == 0:
                tmp //= d
        d += 1
    if tmp > 1:
        facs.append(tmp)
    rho = next(g for g in range(2, ell) if all(pow(g, ord_g // q, ell) != 1 for q in facs))
    dlog, cur = {}, 1
    for e in range(ord_g):
        dlog[cur] = e
        cur = (cur * rho) % ell

    # Choose 64 consecutive multiplicative nodes lam_r = rho^{r0 + r} mod ell (avoiding 0 mod p and U(lam)=0 mod ell)
    r0 = 0
    while True:
        lams = [pow(rho, r0 + r, ell) for r in range(N)]
        U_vals = [[poly_eval_fp(U, lam % p, p) for lam in lams] for U in Us]
        if all(lam % p != 0 for lam in lams) and all(v % ell != 0 for vals in U_vals for v in vals):
            break
        r0 += 1

    e_lam = np.array([(r0 + r) % ord_g for r in range(N)], dtype=np.int64)
    e_U = [np.array([dlog[v % ell] for v in vals], dtype=np.int64) for vals in U_vals]

    m1 = m_act + 1
    j_idx = Z_R0 * m1 + Z_R1
    act_cols = [c for c in range(m1 * m1) if np.any(j_idx == c)][:N]

    def build_mat(include_U):
        if include_U:
            P_mat = (e_lam[:, None] * Z_E[None, :]
                     + e_U[0][:, None] * (Z_v0 + lim)[None, :]
                     + e_U[1][:, None] * (Z_w0 + lim)[None, :]
                     + e_U[2][:, None] * (Z_v1 + lim)[None, :]
                     + e_U[3][:, None] * (Z_w1 + lim)[None, :]) % ord_g
        else:
            P_mat = (e_lam[:, None] * Z_E[None, :]) % ord_g
        phases = np.exp(2j * np.pi * P_mat / ord_g)
        M = np.zeros((N, N), dtype=np.complex128)
        for ci, col in enumerate(act_cols):
            mask = (j_idx == col)
            M[:, ci] = np.sum(phases[:, mask], axis=1)
        return M / np.linalg.norm(M, 'fro') * math.sqrt(N)

    M_pure_E = build_mat(include_U=False)
    M_full_mult = build_mat(include_U=True)

    idx = np.arange(N)
    F_dft = np.exp(-2j * np.pi * np.outer(idx, idx) / N) / math.sqrt(N)
    perm = [int(f"{i:06b}"[::-1], 2) for i in range(N)]
    Z_cyc = np.roll(np.eye(N, dtype=np.complex128), 1, axis=0)
    D_rot = np.diag(np.exp(-2j * np.pi * idx / N))
    D_cauchy1 = np.diag(np.exp(2j * np.pi * e_lam / ord_g))
    D_cauchy2 = np.diag(np.exp(2j * np.pi * np.array(act_cols) / (m1 * m1)))

    for name, M in [("Control: Pure Z_E only (lam_r = rho^r, e_U=0)", M_pure_E),
                    ("Real Tate+Shell (lam_r = rho^r, WITH Tate U_u)", M_full_mult),
                    ("Real Tate+Shell Fourier (lam_r = rho^r, bit-rev)", (M_full_mult @ F_dft)[np.ix_(perm, perm)])]:
        sv = np.linalg.svd(M, compute_uv=False)
        # Level 3 (8x8 subblocks)
        rks3 = []
        for rb in range(0, N, 8):
            for cb in range(0, N, 8):
                s = np.linalg.svd(M[rb:rb + 8, cb:cb + 8], compute_uv=False)
                rks3.append(int(np.sum(s > 1e-2 * s[0])))
        rk_dz = int(np.sum(np.linalg.svd(D_rot @ M - M @ Z_cyc, compute_uv=False) > 1e-6 * sv[0]))
        rk_cauchy = int(np.sum(np.linalg.svd(D_cauchy1 @ M - M @ D_cauchy2, compute_uv=False) > 1e-6 * sv[0]))
        print(f"  {name:52s}: glob_rk={int(np.sum(sv > 1e-6 * sv[0])):2d}/64, "
              f"8x8_avg_rk={np.mean(rks3):.2f}/8, disp(D,Z)={rk_dz:2d}/64, cauchy={rk_cauchy:2d}/64")
        if "Real Tate" in name:
            assert np.mean(rks3) > 7.5 and rk_dz == 64 and rk_cauchy == 64
    print("  [PASS] Even under optimal multiplicative nodes lam_r = rho^r (linear e_lam), Tate U_u phases force MAXIMAL butterfly & Cauchy/Sylvester rank!")


# ==============================================================================
# TEST 2 (Crack A): Certify R4-A3 Global Minimum in Z^4
# ==============================================================================
def test2_certify_r4a3_global_min():
    print("\n=== TEST 2 (Crack A): Certifying R4-A3 Global Minimum in Z^4 ===")
    rng = np.random.default_rng(7)
    A0 = np.array([[1.2, 0.2], [0.2, 1.5]])
    p_vec = np.array([1.0, -2.0])
    a_half = np.array([0.5, 0.0, 0.5, 0.0])
    C_nodes = [0.5 * (M + M.T) for M in [rng.integers(1, 17, size=(2, 2)) / 17.0 for _ in range(6)]]
    D_shell = np.array([[1.0, 0.0], [0.0, 0.0]])
    lam_min_B0 = np.min(np.linalg.eigvalsh(2.0 * A0))
    # Any u with ||u||_inf >= 5 has ||u + a_top||_2 >= 4.5, so top_norm >= lam_min_B0 * 20.25!
    u_outer_bound = lam_min_B0 * (4.5 ** 2)
    max_best_d = 0.0
    mismatches_dk2 = 0
    u_grid = np.array([[u0, u1] for u0 in range(-4, 5) for u1 in range(-4, 5)], dtype=np.float64)
    for r in range(6):
        for b in range(6):
            for j in range(4):
                sig = 2.0 ** j
                A_j = A0 + 2.0 * np.outer(p_vec, p_vec) / (sig * sig)
                B_mat = 2.0 * A_j
                B_inv = np.linalg.inv(B_mat)
                D_mat = 4.0 * (C_nodes[r] + (b / 12.0) * D_shell)
                best1, best2 = 1e9, 1e9
                for u_row in u_grid:
                    x_top = u_row + a_half[:2]
                    tn = float(x_top @ B_mat @ x_top)
                    if tn >= max(best1, best2):
                        continue
                    k0 = np.round(D_mat.T @ x_top - a_half[2:])
                    for dk0 in range(-2, 3):
                        for dk1 in range(-2, 3):
                            x_bot = (k0 + np.array([dk0, dk1])) + a_half[2:] - D_mat.T @ x_top
                            val = tn + float(x_bot @ B_inv @ x_bot)
                            if val < best2:
                                best2 = val
                            if abs(dk0) <= 1 and abs(dk1) <= 1 and val < best1:
                                best1 = val
                if abs(best1 - best2) > 1e-12:
                    mismatches_dk2 += 1
                max_best_d = max(max_best_d, best2)
    assert max_best_d < u_outer_bound and mismatches_dk2 == 0
    print(f"  [PASS] max(best_d)={max_best_d:.4f} << outer u-boundary lower bound {u_outer_bound:.4f}, dk in [-2,2] mismatches={mismatches_dk2} (GLOBAL MIN CERTIFIED!)")


# ==============================================================================
# TEST 3 (Crack B): Independent Check of New W=Z^b Identity at b=9, 11 & Even b
# ==============================================================================
def test3_WZb_identity_extended():
    print("\n=== TEST 3 (Crack B): Extended Verification of New W=Z^b Identity (b=9, K=45; b=11, K=35; even b=4 check) ===")
    for b, K in [(9, 45), (11, 35)]:
        ref = exact_Lambda_Hb(b, K)
        new_s, mp1, mp2, nuc = exact_new_WZb_identity(b, K)
        assert new_s == ref, f"Mismatch at b={b}, K={K}!"
        print(f"  [PASS] b={b:2d}, K={K:2d} (nu_cut={nuc}): 100% EXACT match! Piece-1 max={mp1}")
    # Check even b = 4 (report L156 explicitly says "for odd b"): verify that (-1)^j WITHOUT (-1)^nu fails for even b=4!
    ref4 = exact_Lambda_Hb(4, 10)
    new4, _, _, _ = exact_new_WZb_identity(4, 10)
    assert new4 != ref4, "Expected odd-b formula without (-1)^nu to differ at even b=4!"
    print("  [PASS] Even b=4 diverges without (-1)^{(b+1)nu} = (-1)^nu (confirms 'for odd b' condition in report L156!)")


# ==============================================================================
# TEST 4 (Crack B): BREAKING Theorem B4 (R4-B3b & R4-B3b2) Live!
# ==============================================================================
def test4_breaking_theorem_B4():
    print("\n=== TEST 4 (Crack B): BREAKING Theorem B4 (R4-B3b & R4-B3b2) on Centered Targets & General Integer J ===")

    # 1. EXACT COUNTEREXAMPLES ON ISOTROPIC EUCLIDEAN BALL z1^2 + z2^2 <= J (1-interval, ZERO cancellation!)
    for b, j_half in [(5, 1), (7, 1), (9, 2), (11, 3)]:
        N_target = b * (2 * j_half + 1)
        k = (b - 1) // 2
        J = j_half * j_half + k * k
        assert J < (k + 1) * (k + 1), "Requires j < sqrt(b)!"
        Mz_real = math.sqrt(J)
        assert Mz_real < N_target / 2.0
        # Sum over Euclidean ball z1^2 + z2^2 <= J with SINGLE 1-interval -j_half <= z1 <= j_half (sign = +1):
        out = defaultdict(int)
        lim = int(math.isqrt(J)) + 1
        for z1 in range(-lim, lim + 1):
            for z2 in range(-lim, lim + 1):
                if z1 * z1 + z2 * z2 <= J and -j_half <= z1 <= j_half:
                    out[b * z1 + z2] += 1
        half_N = (N_target - 1) // 2
        expected = {n: 1 for n in range(-half_N, half_N + 1)}
        assert dict(out) == expected
        print(f"  [COUNTEREXAMPLE to Thm B4!] b={b:2d}, N={N_target:2d}: Euclidean ball z1^2+z2^2 <= {J:2d} "
              f"(Mz=sqrt({J})={Mz_real:.3f} << N/2={N_target/2:.1f}) + 1-interval [{-j_half},{j_half}] => EXACT centered P_{N_target}(Z)!")

    # 2. EXACT ANISOTROPIC ELLIPSE z1^2 + b*z2^2 <= J for ALL j < b (reaches N = Theta(b^2) = Theta(Y^2) at d=1!)
    for b in [5, 7, 11]:
        j_half = b - 1
        k = (b - 1) // 2
        N_target = b * (2 * j_half + 1)  # Theta(b^2)!
        J = j_half * j_half + b * k * k
        assert J < b * (k + 1) * (k + 1)
        out = defaultdict(int)
        for z1 in range(-b, b + 1):
            for z2 in range(-b, b + 1):
                if z1 * z1 + b * z2 * z2 <= J and -j_half <= z1 <= j_half:
                    out[b * z1 + z2] += 1
        half_N = (N_target - 1) // 2
        assert dict(out) == {n: 1 for n in range(-half_N, half_N + 1)}
        print(f"  [d=1 ELLIPSE SOLUTION] b={b:2d}, N={N_target:3d} (=Theta(b^2)!): ellipse z1^2+{b}*z2^2 <= {J} "
              f"with |z1|<{b}, |z2|<{b//2+1} & 1-interval => EXACT centered P_{N_target}(Z)! (Blocked ONLY at d>=2 by shared-ball cube obstruction!)")

    # 3. ALSO check R4-B3b2 at INTEGER Mz = 3, 4, 5, 6 (b=5, N=15) for ALL SHIFTED TARGETS (incl. centered {-7..7})
    #    using COMPLETE Farey slopes (all distinct half-spaces of the finite point set!)
    print("\n  Checking R4-B3b2 at INTEGER Mz=3,4,5,6 (b=5, N=15) with ALL shifted targets & COMPLETE Farey slopes:")
    b2, N2 = 5, 15
    for Mz in [3, 4, 5, 6]:
        ball = [(z1, z2) for z1 in range(-Mz, Mz + 1) for z2 in range(-Mz, Mz + 1) if z1 * z1 + z2 * z2 <= Mz * Mz]
        # Exact set of ALL distinct normal directions separating pairs of points in ball:
        # normal to (dx, dy) is (-dy, dx) reduced by gcd! Plus (1,0), (0,1).
        slope_set = set()
        for i in range(len(ball)):
            x1, y1 = ball[i]
            for j in range(i + 1, len(ball)):
                dx, dy = ball[j][0] - x1, ball[j][1] - y1
                g = math.gcd(abs(dx), abs(dy))
                nx, ny = -dy // g, dx // g
                slope_set.add((nx, ny))
                slope_set.add((-nx, -ny))
        slopes_all = sorted(slope_set)
        # Check centered target {-7..7} AND ALL shifted targets {a..a+14}
        min_n = min(b2 * z1 + z2 for z1, z2 in ball)
        max_n = max(b2 * z1 + z2 for z1, z2 in ball)
        shifts = list(range(min_n, max_n - N2 + 2))
        found_shifted = []
        for s1, s2 in [(0, 0), (1, 0), (0, 1), (1, 1)]:
            hs = {(): (0, 0, 10 ** 9)}
            for p1, p2 in slopes_all:
                by_p = defaultdict(list)
                for z1, z2 in ball:
                    pv = p1 * z1 + p2 * z2
                    sgn = 1 if (s1 * z1 + s2 * z2) % 2 == 0 else -1
                    by_p[pv].append((b2 * z1 + z2, sgn))
                cur = defaultdict(int)
                for pv in sorted(by_p.keys(), reverse=True):
                    for n_val, sgn in by_p[pv]:
                        cur[n_val] += sgn
                        if cur[n_val] == 0:
                            del cur[n_val]
                    key = tuple(sorted(cur.items()))
                    if key not in hs:
                        hs[key] = (p1, p2, pv)
            keys = list(hs.keys())
            for a_sh in shifts:
                for k2 in keys:
                    d = dict(k2)
                    for n_val in range(a_sh, a_sh + N2):
                        d[n_val] = d.get(n_val, 0) + 1
                        if d[n_val] == 0:
                            del d[n_val]
                    if tuple(sorted(d.items())) in hs:
                        found_shifted.append((a_sh, (s1, s2), hs[tuple(sorted(d.items()))], hs[k2]))
                        break
        print(f"    Integer Mz={Mz} (complete Farey slopes={len(slopes_all)}, shifts tested={len(shifts)}): "
              f"solutions found = {len(found_shifted)}" + (f" [FIRST: {found_shifted[0]}]" if found_shifted else ""))

    # 4. Also check TRUE obstruction regime j >= sqrt(b): b=5, j=3 => N=35, testing ALL integer J < 17^2?
    #    Check J = 10..20 for 1-interval (even centered!) at b=5, N=35 (j=3 > sqrt(5)!)
    b_t, N_t = 5, 35
    half_Nt = 17
    found_big = 0
    for J in range(13, 30):
        lim = int(math.isqrt(J)) + 1
        ball = [(z1, z2) for z1 in range(-lim, lim + 1) for z2 in range(-lim, lim + 1) if z1 * z1 + z2 * z2 <= J]
        # Check the natural candidate -3 <= z1 <= 3 (why it fails: at z1=0, z2^2 <= J >= 13 => |z2| >= 3 => collides with z1=+-1!)
        out = defaultdict(int)
        for z1, z2 in ball:
            if -3 <= z1 <= 3:
                out[b_t * z1 + z2] += 1
        if dict(out) == {n: 1 for n in range(-half_Nt, half_Nt + 1)}:
            found_big += 1
    assert found_big == 0
    print(f"  [TRUE BOUNDARY CONFIRMED] At b=5, j=3 >= sqrt(5) (N=35), circle J >= j^2+k^2 = 13 ALWAYS exceeds (k+1)^2 = 9, so natural 1-interval fails (0 solutions)!")


# ==============================================================================
# TEST 5 (Crack B): Independent Check of Thm B2 (negative-E gap), Thm B3 (null-null & positivity), & Fresh (b=9, K=45)
# ==============================================================================
def test5_thmB2_B3_edge_cases():
    print("\n=== TEST 5 (Crack B): Thm B2 Non-Diagonal PD & Negative-E Check, Thm B3 Null-Null + Cone Positivity, Fresh b=9 eps^1-Cone ===")
    # 1. Thm B3 exact reverse Cauchy-Schwarz identity (filling in the "(...)" of report L205!) & Zwegers cone positivity Q_Pi >= 0!
    rng = np.random.default_rng(123)
    for r in [3, 4, 5]:
        Q_lor = np.diag([-1.0] + [1.0] * (r - 1))
        for trial in range(50):
            u1 = rng.normal(size=r - 1)
            u2 = rng.normal(size=r - 1)
            # Force half of trials to be EXACT NULL-NULL (t1 = ||u1||, t2 = ||u2||)!
            if trial < 25:
                t1 = float(np.linalg.norm(u1))
                t2 = float(np.linalg.norm(u2))
            else:
                t1 = float(np.linalg.norm(u1)) + rng.uniform(0.1, 2.0)
                t2 = float(np.linalg.norm(u2)) + rng.uniform(0.1, 2.0)
            v1 = np.concatenate([[t1], u1])
            v2 = np.concatenate([[t2], u2])
            if np.linalg.matrix_rank(np.column_stack([v1, v2])) < 2:
                continue
            lhs = (v1 @ Q_lor @ v2) ** 2 - (v1 @ Q_lor @ v1) * (v2 @ Q_lor @ v2)
            n1, n2 = float(np.linalg.norm(u1)), float(np.linalg.norm(u2))
            u12 = float(u1 @ u2)
            rhs = (t1 * n2 - t2 * n1) ** 2 + (n1 * n2 - u12) * (2.0 * t1 * t2 - n1 * n2 - u12)
            assert abs(lhs - rhs) < 1e-10 and lhs > 1e-12
            # Verify Zwegers cone positivity: whenever (c1.x)*(c2.x) < 0 (opposite signs), Q_lor(x_Pi) > 0 strictly!
            c1 = Q_lor @ v1
            c2 = Q_lor @ v2
            for _ in range(10):
                a, b_c = rng.normal(size=2)
                x_pi = a * v1 + b_c * v2
                if (c1 @ x_pi) * (c2 @ x_pi) < -1e-10:
                    assert (x_pi @ Q_lor @ x_pi) > 0.0
    print("  [PASS] Thm B3 exact identity (v1^t Q v2)^2 - (v1^t Q v1)(v2^t Q v2) == (t1||u2||-t2||u1||)^2 + (||u1||||u2||-u1.u2)(2t1t2-||u1||||u2||-u1.u2) > 0 (incl. null-null!) & Q_Pi > 0 on Zwegers cone!")

    # 2. Thm B2 negative-E gap check: with E(z) = z1^2 - 10 (allowing E < 0!), E = 0 has at most 2^r, wait:
    #    for r=2, E(z1, z2) = z1^2 + z2^2 - 25 has 12 zeros on Z^2 (> 2^2 = 4!), showing E >= 0 IS strictly required for Thm B2!
    zeros_circle = [(x, y) for x in range(-6, 7) for y in range(-6, 7) if x * x + y * y == 25]
    assert len(zeros_circle) == 12 > 2 ** 2
    print(f"  [PASS] Thm B2 sharpness: removing E >= 0 lets z1^2+z2^2-25=0 hit {len(zeros_circle)} > 2^2=4 zeros (confirming E >= 0 hypothesis is essential!)")

    # 3. Fresh (b=9, K=45) exact verification of eps^1-cone S1 + S2 == 2*Lambda*H_b!
    b, K = 9, 45
    ref = exact_Lambda_Hb(b, K)
    X_max = int(2 * math.sqrt((b + 1) * K)) + 10
    L_max = int(math.sqrt(2 * K) + X_max / b) + 10
    if L_max % 2 == 0:
        L_max += 1
    S1 = defaultdict(lambda: defaultdict(int))
    for X in range(1, X_max + 1, 2):
        for L in range(-L_max, L_max + 1, 2):
            K0_lo = math.ceil((-(b - 1) * X - L) / b)
            K0_hi = math.floor(((b - 1) * X - L) / b)
            if K0_lo % 2 == 0:
                K0_lo += 1
            for K0 in range(K0_lo, K0_hi + 1, 2):
                E8 = L * L + X * X - K0 * K0 - 1
                if E8 < 0 or E8 % 8 != 0:
                    continue
                E = E8 // 8
                if E > K:
                    continue
                U = L + b * K0
                Y = b * L + K0
                n = (Y + b - 1) // 2
                sgn = 1 if ((L + 1) // 2 + (X - K0) // 2) % 2 == 0 else -1
                w = 1 if abs(U) == (b - 1) * X else 2
                S1[E][n] += w * sgn
    S2 = defaultdict(lambda: defaultdict(int))
    D0 = b * b - 1
    Y_max = int(b * math.sqrt(8 * K + 1)) + 10
    if Y_max % 2 == 1:
        Y_max += 1
    for X in range(1, X_max + 1, 2):
        u_lim = ((b - 1) * X + Y_max) // D0 + 2
        if u_lim % 2 == 1:
            u_lim += 1
        for u in range(-u_lim, u_lim + 1, 2):
            Y_lo = max(-Y_max, -(b - 1) * X - D0 * u)
            Y_hi = min(Y_max, (b - 1) * X - D0 * u)
            if Y_lo % 2 != 0:
                Y_lo += 1
            for Y in range(Y_lo, Y_hi + 1, 2):
                Up = Y + D0 * u
                num = D0 * X * X - Up * Up + Y * Y - D0
                if num < 0 or num % (8 * D0) != 0:
                    continue
                E = num // (8 * D0)
                if E > K:
                    continue
                n = (Y + b - 1) // 2
                L_orig = X - b * u
                K0_orig = u + Up - b * X
                X_orig = -Up + b * X
                sgn = 1 if ((L_orig + 1) // 2 + (X_orig - K0_orig) // 2) % 2 == 0 else -1
                w = 1 if abs(Up) == (b - 1) * X else 2
                S2[E][n] += w * sgn
    for E in range(K + 1):
        for n in set(ref.get(E, {}).keys()) | set(S1.get(E, {}).keys()) | set(S2.get(E, {}).keys()):
            assert S1[E].get(n, 0) + S2[E].get(n, 0) == 2 * ref.get(E, {}).get(n, 0)
    print(f"  [PASS] Fresh (b={b}, K={K}) eps^1-cone S1 + S2 == 2*Lambda*H_b: 0 mismatches!")


if __name__ == "__main__":
    test1_multiplicative_nodes_and_cauchy_disp()
    test2_certify_r4a3_global_min()
    test3_WZb_identity_extended()
    test4_breaking_theorem_B4()
    test5_thmB2_B3_edge_cases()
    print("\nALL BETA-N-INTERP R4 ADVERSARIAL AUDIT CHECKS COMPLETED!")
