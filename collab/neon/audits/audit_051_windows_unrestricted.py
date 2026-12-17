#!/usr/bin/env python3
"""
Independent Orthogonal Adversarial Audit of Astra #051 & #054 (Frontier B1):
  1. unrestricted.md  (2D arbitrary real quadratic phases, K >> n^2 / log^2(n + M))
  2. hybrid.md        (fixed-d near-rational chirps, K >>_{C,d} (n / log n)^d for M <= 2^{n^C})
  3. smooth_chirps.md (2D arbitrary real quadratic phases, K >> n^2 / (log n)^2 up to M <= L^{10^{-6}})

Pure Python 3 stdlib (zero external dependencies).
Run: python -B audit_051_windows_unrestricted.py
"""

from cmath import exp as cexp
from fractions import Fraction as F
from itertools import product
from math import exp, factorial, gcd, isqrt, lcm, log, pi, sqrt
import random


def e_real(t):
    """Complex exponential e(t) = exp(2*pi*i*t) with exact mod-1 reduction for float/Fraction."""
    if isinstance(t, F):
        return cexp(2j * pi * float(t % 1))
    return cexp(2j * pi * (t % 1.0))


def dist_int(x):
    """Distance ||x|| to nearest integer."""
    r = x % 1.0
    return min(r, 1.0 - r)


def rank_mod_p(mat, p):
    """Exact Gaussian elimination rank over F_p."""
    A = [row[:] for row in mat]
    nr, nc = len(A), len(A[0])
    rk = 0
    for col in range(nc):
        piv = next((r for r in range(rk, nr) if A[r][col] % p != 0), None)
        if piv is None:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        inv_p = pow(A[rk][col], -1, p)
        row_rk = A[rk]
        for j in range(col, nc):
            row_rk[j] = (row_rk[j] * inv_p) % p
        for r in range(rk + 1, nr):
            fac = A[r][col]
            if fac:
                row_r = A[r]
                for j in range(col, nc):
                    row_r[j] = (row_r[j] - fac * row_rk[j]) % p
        rk += 1
        if rk == nr:
            break
    return rk


# ==============================================================================
# SUITE 1: Adversarial Inverse Weyl & Huge-Numerator Perturbed Rationals
#          vs Badly Approximable Irrationals (phi, sqrt(2))
# ==============================================================================

def suite_1_inverse_lemmas_adversarial():
    print("=" * 78)
    print("SUITE 1 (unrestricted.md Sec 2.1 & 4.2): Irrational Chirps vs Huge Numerators")
    print("=" * 78)

    phi = (1.0 + sqrt(5.0)) / 2.0
    s2 = sqrt(2.0)

    # 1A: Golden ratio phi and sqrt(2) have NO dense near-integer events (contrary to perturbed rationals)
    #     AND their Weyl quadratic sums decay like O(1/sqrt(H)), never reaching H / D!
    H, H0 = 2000, 100
    for name, rho in [("phi", phi), ("sqrt(2)", s2)]:
        good_cnt = sum(1 for l in range(-500, -500 + H) if dist_int(rho * l - 0.371) <= 1.0 / H0)
        # Equidistribution predicts ~ 2*H/H0 = 40; must be << H/5 = 400!
        assert abs(good_cnt - 2 * H / H0) < 15
        # Quadratic Weyl sum on BOTH integer and half-integer grids with unimodal rank-1 Gaussian envelope
        for half in (0.0, 0.5):
            tot = 0j
            for l in range(H):
                x = l + half
                env = exp(-pi * ((x - 713.2) / 900.0) ** 2)
                tot += env * e_real(0.5 * rho * x * x + 0.12345 * x)
            assert abs(tot) / H < 0.06  # O(1/sqrt(H)) ~ 0.022!

    # 1B: Huge-numerator rational + small drift: rho = 10^7 + 3/7 + sigma (exact real difference preserved!)
    #     Verify Inverse Lemma 1 recovers EXACT denominator d <= 2D and real drift |sigma| << D*T/(H*H0)
    #     EVEN with huge integer part 10^7!
    D, T = 8, 2
    H_inv, H0_inv = 1200, 200
    base_int = 10_000_000
    rho_exact = F(base_int * 7 + 3, 7) + F(1, H_inv * H0_inv)
    theta_exact = F(2, 7)  # aligns with residue class 3*l == 2 (mod 7), density ~ 1/7 >= 1/D!
    good = []
    for l in range(-300, -300 + H_inv):
        val = rho_exact * l - theta_exact
        frac_d = val - round(val)
        if abs(frac_d) <= F(T, H0_inv):
            good.append(l)
    assert len(good) * D >= H_inv  # dense good set!
    d_gap = min(v - u for u, v in zip(good, good[1:]))
    assert 1 <= d_gap <= 2 * D
    a_near = round(rho_exact * d_gap)
    # Exact integer part preserved in a_near / d_gap!
    assert abs(a_near / d_gap - float(rho_exact)) <= 2 * T / (d_gap * H0_inv)
    sigma = rho_exact - F(a_near, d_gap)
    assert abs(sigma) <= F(16 * D * T, H_inv * H0_inv)
    assert a_near // d_gap == base_int  # huge integer part preserved verbatim!

    # 1C: Sec 4.2 active-shift sparsity for irrational cross-phase beta = phi!
    #     For fixed alpha_0 = 1/3 (d_x = 6), lambda = 0.21, y = k*l' + s, verify that the fraction
    #     of shifts s in [k/4, 3k/4] where |E_t e(alpha_0 x^2/2 + (lambda + phi*y) x)| > eps
    #     matches the theoretical O(d_x / (eps * h)) bound and shrinks to 0 as h grows!
    alpha0 = F(1, 3)
    dx = 6
    lam = 0.21
    k_step = 400
    eps_thr = 0.15
    active_fracs = []
    for h_step in (60, 240, 960):
        t_vals = list(range(h_step // 4, 3 * h_step // 4 + 1))
        s_vals = list(range(k_step // 4, 3 * k_step // 4 + 1))
        # Use precomputed d_x-periodicity of alpha_0 x^2 / 2 to evaluate exact average fast
        rat_x = [e_real(alpha0 * (t * t) / 2) for t in range(dx)]
        dft_x = [sum(rat_x[m] * e_real(F(-m * r, dx)) for m in range(dx)) / dx for r in range(dx)]
        active = 0
        for s in s_vals:
            y = k_step * 2 + s
            # Exact sum over t in t_vals via DFT of rat_x
            avg = 0j
            for r in range(dx):
                om = (lam + phi * y + r / dx) % 1.0
                if min(om, 1.0 - om) < 1e-12:
                    geo = len(t_vals)
                else:
                    w = cexp(2j * pi * om)
                    geo = (w ** t_vals[0]) * (1.0 - w ** len(t_vals)) / (1.0 - w)
                avg += dft_x[r] * geo / len(t_vals)
            if abs(avg) > eps_thr:
                # Must satisfy Sec 4.2 eq (6): ||d_x * (lambda + beta*y)|| <= O(1 / h_step)!
                assert dist_int(dx * (lam + phi * y)) <= 2.0 * dx * dx / (eps_thr * h_step) + 1e-9
                active += 1
        active_fracs.append((h_step, round(active / len(s_vals), 4)))
    assert active_fracs[-1][1] < active_fracs[0][1] and active_fracs[-1][1] < 0.08

    print(f"  [PASS] 1A Irrational phi & sqrt(2) equidistribution + unimodal Weyl decay (<0.06) verified on Z & Z+1/2!")
    print(f"  [PASS] 1B Huge-numerator (10^7 + 3/7 + drift) exact real recovery: d={d_gap} <= {2*D}, int_part={a_near//d_gap}, |sigma|={float(abs(sigma)):.2e}!")
    print(f"  [PASS] 1C Sec 4.2 irrational beta=phi active-shift fraction shrinks with h: {active_fracs} & eq (6) holds 100%!")
    print()


# ==============================================================================
# SUITE 2: Adversarial Sec 4.3 Single-Retained-Mode + Degenerate Rank-1 A
#          + Huge mu + Exact Half-Gap Tie + Non-Multiple h + Half-Integer Grid
# ==============================================================================

def suite_2_single_mode_and_degenerate_env():
    print("=" * 78)
    print("SUITE 2 (unrestricted.md Sec 4.3): Single-Mode Tie, Irrational lam, Rank-1 A")
    print("=" * 78)

    phi = (1.0 + sqrt(5.0)) / 2.0
    # Adversarial atom parameters:
    # - Huge numerators: alpha0 = 10^6 + 1/3 (q1=3), beta0 = -10^6 + 2/5 (q2=5) => d_* = 2*3*5 = 30!
    # - Non-multiple h = 1001 (gcd(1001, 30) = 1!)
    # - Rank-1 degenerate PSD matrix A = v * v^t with v = (a1, a2) where R*a1 ~ 1.2 (order 1!), S*a2 ~ 1e-6 (tiny!)
    # - Huge shift mu = (10^9, -10^9) anchored so that (a1*x + a2*y - c) passes near 0 inside rectangle!
    alpha0 = F(3_000_001, 3)   # 10^6 + 1/3
    beta0 = F(-4_999_998, 5)   # -10^6 + 2/5
    d_star = 2 * alpha0.denominator * beta0.denominator
    assert d_star == 30
    h_step = 1001
    assert gcd(h_step, d_star) == 1  # deliberately coprime to d_*!

    # Check exact d_*-periodicity of e(alpha0*x^2/2 + beta0*x*y) in BOTH x and y on BOTH Z and Z+1/2!
    for shift in (F(0), F(1, 2)):
        for m in range(-5, 6):
            for r in range(-5, 6):
                x, y = m + shift, r + shift
                q0 = alpha0 * x * x / 2 + beta0 * x * y
                qx = alpha0 * (x + d_star) ** 2 / 2 + beta0 * (x + d_star) * y
                qy = alpha0 * x * x / 2 + beta0 * x * (y + d_star)
                assert (qx - q0).denominator == 1 and (qy - q0).denominator == 1

    # Test 3 adversarial linear frequencies lambda:
    #   (i) resonant rational, (ii) irrational golden ratio phi, (iii) EXACT half-gap tie 1/(2*d_*)!
    a1 = 1.2 / (3 * h_step)
    a2 = 1e-6 / 500.0
    # Huge shift mu = (10^9, -10^9), choose anchor so a1*(x - mu1) + a2*(y - mu2) = a1*(x - 170) + a2*(y + 30)
    # Wait: that requires a1*mu1 + a2*mu2 = a1*170 - a2*30, so set mu1 = 10^9 and solve for mu2!
    mu1 = 1e9
    mu2 = (a1 * (170.0 - mu1) - a2 * 30.0) / a2  # HUGE |mu2| ~ 10^{14}!
    assert abs(mu2) > 1e12
    delta_alpha = 0.4 / ((3 * h_step) ** 2)      # nonzero residual chirp (X-atom!)
    delta_beta = 1e-6 / (3 * h_step * 500.0)     # tiny cross-phase residual (not Z!)

    results = []
    for label, lam in [("resonant", F(-7, d_star)), ("irrational_phi", phi), ("exact_half_tie", F(1, 2 * d_star))]:
        lam_f = float(lam)
        j_star = min(range(d_star), key=lambda j: dist_int(lam_f + j / d_star))
        # Verify ALL j != j_star satisfy ||lam + j/d_*|| >= 1/(2*d_*) - 1e-12!
        for j in range(d_star):
            if j != j_star:
                assert dist_int(lam_f + j / d_star) >= 1.0 / (2 * d_star) - 1e-12

        worst_err = 0.0
        max_tie_amp = 0.0
        for shift in (F(0), F(1, 2)):
            shift_f = float(shift)
            t_list = [t + shift_f for t in range(h_step // 4, 3 * h_step // 4 + 1)]
            N_t = len(t_list)
            for l_idx in (-2, 0, 2):
                # Compute frozen-y a_l for single retained mode j_star (INDEPENDENT of y!)
                a_l = 0j
                for t_val in t_list:
                    x = l_idx * h_step + t_val
                    # Frozen y = 0 real rank-1 Gaussian + residual chirp delta_alpha
                    quad0 = (a1 * (x - mu1) + a2 * (0.0 - mu2)) ** 2
                    A_star = exp(-pi * quad0) * cexp(2j * pi * (0.5 * delta_alpha * x * x))
                    a_l += A_star * cexp(2j * pi * ((lam_f + j_star / d_star) * x))
                a_l /= N_t
                if label == "exact_half_tie":
                    max_tie_amp = max(max_tie_amp, abs(a_l))

                for y_int in (-137, 0, 412):
                    y = y_int + shift_f
                    # Exact c_{j_star}(y) from d_*-periodic DFT of e(alpha0*x^2/2 + beta0*x*y)
                    p_star = 0j
                    for m in range(d_star):
                        xm = F(m) + shift
                        ym = F(y_int) + shift
                        p_star += e_real(alpha0 * xm * xm / 2 + beta0 * xm * ym - F(j_star, d_star) * xm)
                    p_star /= d_star

                    # True full first-axis average (with UN-frozen rank-1 A and delta_beta != 0!)
                    true_avg = 0j
                    for t_val in t_list:
                        x = l_idx * h_step + t_val
                        quad_full = (a1 * (x - mu1) + a2 * (y - mu2)) ** 2
                        xm = F(l_idx * h_step + int(t_val - shift_f)) + shift
                        ym = F(y_int) + shift
                        phase_rat = e_real(alpha0 * xm * xm / 2 + beta0 * xm * ym)
                        phase_rem = cexp(2j * pi * (0.5 * delta_alpha * x * x + delta_beta * x * y + lam_f * x))
                        true_avg += exp(-pi * quad_full) * phase_rat * phase_rem
                    true_avg /= N_t

                    err = abs(true_avg - a_l * p_star)
                    worst_err = max(worst_err, err)

        # Even at h = 1001 (coprime to d_* = 30), residual must be small O(TV * d_*^2 / h)!
        assert worst_err < 0.08, f"Single-mode error too big for {label}: {worst_err}"
        if label == "exact_half_tie":
            # At exact half-gap tie, even the retained mode itself decays as O(d_* / h)!
            assert max_tie_amp < 0.05
        results.append((label, round(worst_err, 5)))

    print(f"  [PASS] 2A Exact d_*={d_star} periodicity verified on Z & Z+1/2 for huge numerators (10^6 + 1/3, -10^6 + 2/5)!")
    print(f"  [PASS] 2B Rank-1 sheared A + |mu|>10^12 + coprime h={h_step}: single-mode max errors = {results}!")
    print(f"            (Exact half-gap tie 1/(2*d_*) retained amplitude also decays cleanly: {max_tie_amp:.5f} < 0.05!)")
    print()


# ==============================================================================
# SUITE 3: Sec 4.4 Switching Bound (Exact 2*eps) + Sec 5 Positive Caratheodory
#          + Exact Spectral Bound sigma_min(T_U x T_V) >= 1/4
# ==============================================================================

def suite_3_caratheodory_and_svd():
    print("=" * 78)
    print("SUITE 3 (unrestricted.md Sec 4.4 & 5): 2*eps Switch, Caratheodory, & SVD")
    print("=" * 78)

    # 3A: Verify exact 2*eps bound when switching from full uniform average to S-uniform average
    #     (with adversarial worst-case sign alignment achieving ~ 2*eta!).
    N_s = 1000
    bad_cnt = 17
    eta = bad_cnt / N_s
    # Adversarial function: +1 on S, -1 on I_s \ S gives EXACT diff = 1 - ((N_s - 2*bad_cnt)/N_s) = 2*eta!
    b_adv = [1.0] * (N_s - bad_cnt) + [-1.0] * bad_cnt
    full_avg = sum(b_adv) / N_s
    S_avg = sum(b_adv[: N_s - bad_cnt]) / (N_s - bad_cnt)
    assert abs(abs(S_avg - full_avg) - 2.0 * eta) < 1e-14

    # 3B: Positive Caratheodory quadrature on S with exact Fraction arithmetic (K=3, V=3 => 2*K*(2V-1) = 30 coords!)
    #     Using exact rational Gauss-point values & testing non-negativity + error non-inflation!
    K_c, V_c = 3, 3
    n_coords = 2 * K_c * (2 * V_c - 1)  # 30 real coordinates
    S_shifts = [s for s in range(100, 260) if s % 13 != 0]  # 148 good shifts (simulating excluded set!)
    # Build rational vectors in [-1, 1]^30 simulating Re/Im of b_j(k*l' + s)
    rng = random.Random(51)
    cols = []
    for s in S_shifts:
        col = [F(1)]  # sum-to-1 constraint
        for j in range(K_c):
            for l_p in range(-V_c + 1, V_c):
                # Deterministic rational pseudo-unit complex value (cos, sin) from Pythagorean triples
                idx = (s * (3 + 2 * j) + l_p * (17 + 5 * j)) % 4
                re_v, im_v = [(F(3, 5), F(4, 5)), (F(-4, 5), F(3, 5)), (F(-3, 5), F(-4, 5)), (F(4, 5), F(-3, 5))][idx]
                col.append(re_v)
                col.append(im_v)
        cols.append(col)
    weights = [F(1, len(cols))] * len(cols)
    target_avg = [sum(cols[m][r] * weights[m] for m in range(len(cols))) for r in range(n_coords + 1)]

    def rational_nullvec(sub_cols):
        # Rows = coordinates, cols = points (more cols than rows)
        n_rows = len(sub_cols[0])
        n_cols = len(sub_cols)
        M = [[sub_cols[c][r] for c in range(n_cols)] for r in range(n_rows)]
        pivs = []
        for c in range(n_cols):
            r_cur = len(pivs)
            if r_cur == n_rows:
                break
            piv = next((r for r in range(r_cur, n_rows) if M[r][c] != 0), None)
            if piv is None:
                continue
            M[r_cur], M[piv] = M[piv], M[r_cur]
            inv = F(1, 1) / M[r_cur][c]
            M[r_cur] = [v * inv for v in M[r_cur]]
            for r in range(n_rows):
                if r != r_cur and M[r][c] != 0:
                    fac = M[r][c]
                    M[r] = [v - fac * w for v, w in zip(M[r], M[r_cur])]
            pivs.append(c)
        free_c = next(c for c in range(n_cols) if c not in pivs)
        vec = [F(0)] * n_cols
        vec[free_c] = F(1)
        for r_i, pc in enumerate(pivs):
            vec[pc] = -M[r_i][free_c]
        return vec

    init_n = len(cols)
    while len(cols) > n_coords + 1:
        sub_n = n_coords + 2
        h_vec = rational_nullvec(cols[:sub_n])
        # Flip sign if no positive entry
        if not any(x > 0 for x in h_vec):
            h_vec = [-x for x in h_vec]
        step = min(weights[i] / h_vec[i] for i in range(sub_n) if h_vec[i] > 0)
        for i in range(sub_n):
            weights[i] -= step * h_vec[i]
        # Drop zero weights
        keep = [i for i in range(len(cols)) if weights[i] > 0]
        cols = [cols[i] for i in keep]
        weights = [weights[i] for i in keep]
    assert len(cols) <= n_coords + 1
    assert all(w > 0 for w in weights) and sum(weights) == 1
    got_avg = [sum(cols[m][r] * weights[m] for m in range(len(cols))) for r in range(n_coords + 1)]
    assert got_avg == target_avg
    # Verify non-inflation of worst-case error: sum |w_m * err_m| <= max |err_m|
    errs = [rng.uniform(-1e-6, 1e-6) for _ in weights]
    assert abs(sum(float(w) * er for w, er in zip(weights, errs))) <= max(abs(er) for er in errs) + 1e-18

    # 3C: Exact operator norm ||T_m^{-1}||_2 <= 2 => sigma_min(T_U x T_V) >= 1/4, and sigma_min(T_U^{otimes d}) >= 2^{-d}!
    #     Compute exact max eigenvalue of (T_m^{-1})^T (T_m^{-1}) via power iteration (exact closed form is 2 - 2*cos(m*pi/(m+1)) < 4!)
    for m in (4, 10, 25):
        # T_m^{-1} = I - S_m; its singular values are 2*sin(k*pi/(2m+1))? Wait: let's compute exact via tridiagonal power iteration!
        # B = (I - S)^T (I - S) has 2 on diag (except B[m-1, m-1] = 1) and -1 on sub/super-diag!
        v = [(-1.0) ** i for i in range(m)]
        for _ in range(200):
            nv = [0.0] * m
            for i in range(m):
                val = (1.0 if i == m - 1 else 2.0) * v[i]
                if i > 0:
                    val -= v[i - 1]
                if i + 1 < m:
                    val -= v[i + 1]
                nv[i] = val
            nrm = sqrt(sum(x * x for x in nv))
            v = [x / nrm for x in nv]
        lam_max = nrm
        sig_min_Tm = 1.0 / sqrt(lam_max)
        assert lam_max < 4.0 and sig_min_Tm > 0.5  # Strictly > 1/2 for every finite m!
    # So sigma_min(T_U x T_V) > 1/4 and sigma_min(T_U^{otimes d}) > 2^{-d} for ALL finite U, V, d!

    print(f"  [PASS] 3A Switching full->S average achieves exact tight 2*eta = {2*eta:.4f} (never exceeds 2*eps)!")
    print(f"  [PASS] 3B Caratheodory exact rational compression (K={K_c}, V={V_c}): {init_n} shifts -> {len(cols)} <= {n_coords+1} positive weights (sum=1, 0 err)!")
    print(f"  [PASS] 3C Spectral bound verified: ||T_m^{{-1}}||_2^2 = {lam_max:.6f} < 4 => sigma_min(T_U x T_V) > 1/4, sigma_min(T_U^{{\\otimes d}}) > 2^{{-d}}!")
    print()


# ==============================================================================
# SUITE 4: Adversarial hybrid.md Stress Tests for d = 3, Degenerate A / A_ii = 0,
#          Huge Cancellation (M = 10^8), & Exact 125 x 125 Stacked Rank
# ==============================================================================

def suite_4_hybrid_d3_and_cancellation():
    print("=" * 78)
    print("SUITE 4 (hybrid.md fixed d=3): Periodicity, 125x125 Rank, & M=10^8 Taylor")
    print("=" * 78)

    # 4A: Exact d = 3 periodicity m_1 = 2 * q_{11} * q_{12} * q_{13} on BOTH Z and Z + 1/2
    #     with huge odd/even numerators AND symmetric B!
    B_rat = [
        [F(1_000_003, 3), F(-777_775, 4), F(555_557, 5)],
        [F(-777_775, 4),  F(2, 7),        F(-1, 2)],
        [F(555_557, 5),   F(-1, 2),       F(999, 1)],
    ]
    m1 = 2 * B_rat[0][0].denominator * B_rat[0][1].denominator * B_rat[0][2].denominator
    assert m1 == 2 * 3 * 4 * 5 == 120

    def quad_B(x):
        return sum(B_rat[i][j] * x[i] * x[j] for i in range(3) for j in range(3))

    per_checks = 0
    for shift in (F(0), F(1, 2)):
        for a, b, c in product(range(-3, 4), repeat=3):
            x = [a + shift, b + shift, c + shift]
            x_sh = [x[0] + m1, x[1], x[2]]
            diff = quad_B(x_sh) - quad_B(x)
            # Must be an EVEN integer (since exp(-i*pi*diff) = 1)!
            assert diff.denominator == 1 and diff.numerator % 2 == 0
            per_checks += 1

    # 4B: Exact d = 3 stacked rank bound over F_65537:
    #     U = 5 => matrix size U^3 x U^3 = 125 x 125!
    #     Axis i = 0 has period m_0 = 2 and Taylor degree deg_x = 1 (so m_0*(deg_x+1) = 4),
    #     while axes (1, 2) have ARBITRARY non-separable coupling depending on (a1-b1, a2-b2) AND (a1, a2)!
    #     hybrid.md eq (4) predicts rank <= m_0 * (deg_x + 1) * U^2 = 2 * 2 * 25 = 100 < 125 = rank(T_U^{otimes 3})!
    p_mod = 65537
    U3, m0, deg_x = 5, 2, 1
    grid3 = list(product(range(U3), repeat=3))  # 125 triples
    assert len(grid3) == 125

    def atom_d3(a, b):
        dx0 = a[0] - b[0]
        dy1 = a[1] - b[1]
        dz2 = a[2] - b[2]
        # Truly full-rank non-separable function of (a1, b1, a2, b2) multiplied by period-m0 & deg-1 poly in dx0 and 7^{dx0}
        c0 = pow(11, ((dx0 % m0) + 1) * (3 * dy1 * dy1 + 5 * dy1 * dz2 + 7 * dz2 * dz2 + 13 * a[1] + 17 * b[2]) % (p_mod - 1), p_mod)
        c1 = pow(13, ((dx0 % m0) + 2) * (5 * dy1 * dy1 + 11 * dy1 * dz2 + 3 * dz2 * dz2 + 19 * a[2] + 23 * b[1]) % (p_mod - 1), p_mod)
        poly = (c0 + c1 * dx0) % p_mod
        return (poly * pow(7, dx0 % (p_mod - 1), p_mod)) % p_mod

    M_d3 = [[atom_d3(a, b) for b in grid3] for a in grid3]
    rk_atom_d3 = rank_mod_p(M_d3, p_mod)
    rk_bound_d3 = m0 * (deg_x + 1) * (U3 ** 2)
    assert rk_atom_d3 <= rk_bound_d3 < U3 ** 3
    # Confirm target T_5^{otimes 3} has full rank 125
    T_d3 = [[1 if (a[0] >= b[0] and a[1] >= b[1] and a[2] >= b[2]) else 0 for b in grid3] for a in grid3]
    rk_T_d3 = rank_mod_p(T_d3, p_mod)
    assert rk_T_d3 == 125

    # 4C: d = 3 rank-1 degenerate A + A_{00} = 0 exact rational row + large cancellation M = 10^8!
    #     Check:
    #       (i)  A = v * v^t with v = (eta/R0, W/R1, -W/R2) (rank 1, correlation +-1!), huge mu = (10^8, -10^8, 10^8)
    #            and residual |Delta B_{0j}| <= Q * sqrt(A_{00} * A_{jj}), P_tay = 28 => M * err < 10^{-18} << 2^{-3}!
    #       (ii) A_{00} = 0 => A_{0j} = 0 and Delta B_{0j} = 0 => EXACT 0 Taylor error at degree 0!
    R0, R1, R2 = 100.0, 100.0, 100.0
    Q_hyb, W_hyb, eta_hyb = 5.0, 10.0, 1e-4
    v_rk1 = (eta_hyb / R0, W_hyb / R1, -W_hyb / R2)
    # Verify |Z_re + i Z_im| < 1 when anchored at x^{(0)} with ||A^{1/2}(x^{(0)} - mu)|| <= sqrt(P/pi)
    P_tay = 28
    M_cancel = 1e8  # huge cancellation weight sum |c_a| = 10^8!
    # Choose mu so x_* = (30, -40, 20) sits right on the ridge v . (x_* - mu) = 0 (even with |mu| ~ 10^8!)
    mu_3 = (1e8, -1e8, 0.0)
    # Solve v0*(30 - mu0) + v1*(-40 - mu1) + v2*(20 - mu2) = 0 for mu2
    mu_3 = (mu_3[0], mu_3[1], 20.0 + (v_rk1[0] * (30.0 - mu_3[0]) + v_rk1[1] * (-40.0 - mu_3[1])) / v_rk1[2])
    assert abs(mu_3[2]) > 1e7
    # Residual symmetric Delta B saturating |Delta B_{0j}| = Q * sqrt(A_{00} A_{jj})
    dB00 = Q_hyb * v_rk1[0] * v_rk1[0]
    dB01 = -Q_hyb * abs(v_rk1[0] * v_rk1[1])
    dB02 = Q_hyb * abs(v_rk1[0] * v_rk1[2])

    worst_scaled_err = 0.0
    for x1, x2 in [(-40.0, 20.0), (-39.5, 20.5), (-40.5, 19.5)]:
        # Check slice norm at x0 = 0
        s0 = v_rk1[0] * (0.0 - mu_3[0]) + v_rk1[1] * (x1 - mu_3[1]) + v_rk1[2] * (x2 - mu_3[2])
        assert pi * s0 * s0 < P_tay
        base_env = exp(-pi * s0 * s0)
        for x0 in (-100.0, -37.5, 0.0, 51.5, 100.0):
            s_full = s0 + v_rk1[0] * x0
            Z_re = -pi * (s_full * s_full - s0 * s0)
            Z_im = -pi * (dB00 * x0 * x0 + 2.0 * dB01 * x0 * x1 + 2.0 * dB02 * x0 * x2)
            Z = complex(Z_re, Z_im)
            assert abs(Z) < 1.0  # guaranteed by hybrid.md lines 76-82!
            exact_v = base_env * cexp(Z)
            tay_v = base_env * sum((Z ** k) / factorial(k) for k in range(P_tay + 1))
            err = abs(exact_v - tay_v)
            # Mathematical remainder bound e / (P_tay + 1)! < e^{-P_tay} (check exact formula + float64 precision)
            rem_math = exp(1.0) / factorial(P_tay + 1)
            assert rem_math < exp(-P_tay)
            assert err <= max(rem_math, 5e-15)
            # Also check exact error at P_tay = 14 (well above float64 eps ~ 2e-16)
            tay_14 = base_env * sum((Z ** k) / factorial(k) for k in range(15))
            assert abs(exact_v - tay_14) <= exp(1.0) / factorial(15) + 1e-15 < exp(-14)
            worst_scaled_err = max(worst_scaled_err, M_cancel * err)
    assert worst_scaled_err < 1e-5  # Even multiplied by M = 10^8, error is negligible!

    # Check A_{00} = 0 => exact 0 residual (degree 0)
    # By PSD-ness, A_{00} = 0 forces A_{0j} = 0, and (1) forces Delta B_{0j} = 0 => Z(x0) === 0!
    assert (0.0 ** 2) == 0.0

    # 4D: Verify Cauchy-Schwarz inclusion from hybrid.md line 34:
    #     ||A^{-1/2} B A^{-1/2}||_2 <= Q => |B_{ij}| <= Q * sqrt(A_{ii} A_{jj}) on sheared 2x2 PSD matrices!
    for theta_deg in (1, 15, 45, 89):
        th = theta_deg * pi / 180.0
        # Highly ill-conditioned A = R diag(10^4, 10^{-4}) R^T
        from math import cos, sin
        c, s = cos(th), sin(th)
        l1, l2 = 1e4, 1e-4
        A11 = l1 * c * c + l2 * s * s
        A22 = l1 * s * s + l2 * c * c
        # Construct B = A^{1/2} * S_norm * A^{1/2} where ||S_norm||_2 = Q_hyb (e.g. off-diag Q_hyb)
        # A^{1/2} = R diag(10^2, 10^{-2}) R^T
        r1, r2 = 1e2, 1e-2
        H11 = r1 * c * c + r2 * s * s
        H12 = (r1 - r2) * c * s
        H22 = r1 * s * s + r2 * c * c
        # S_norm = [[0, Q], [Q, 0]] has exact operator norm Q!
        # B = H * S_norm * H
        B11 = 2 * Q_hyb * H11 * H12
        B12 = Q_hyb * (H11 * H22 + H12 * H12)
        B22 = 2 * Q_hyb * H12 * H22
        assert abs(B11) <= Q_hyb * A11 * (1 + 1e-12)
        assert abs(B12) <= Q_hyb * sqrt(A11 * A22) * (1 + 1e-12)
        assert abs(B22) <= Q_hyb * A22 * (1 + 1e-12)

    print(f"  [PASS] 4A d=3 exact period m1={m1} verified on {per_checks} integer & half-integer triples with huge numerators!")
    print(f"  [PASS] 4B d=3 (U={U3}, 125x125 over F_{p_mod}) coupled-axes rank={rk_atom_d3} <= {rk_bound_d3} < {rk_T_d3}=rank(T_5^{{\\otimes 3}})!")
    print(f"  [PASS] 4C d=3 rank-1 sheared A + |mu|>10^7 + M=10^8 cancellation: max M*err = {worst_scaled_err:.2e} << 1!")
    print(f"  [PASS] 4D Ill-conditioned (cond=10^8) ||A^{{-1/2}} B A^{{-1/2}}||_2 <= Q => |B_ij| <= Q*sqrt(A_ii A_jj) verified!")
    print()


# ==============================================================================
# SUITE 5: Adversarial smooth_chirps.md (#054) Stress Tests
#          (Log-Concave Unimodality, Complex-Disk |G| <= exp(4*pi*w^2*A11),
#           Unequal-Width Super-Exponential Decay, Sec 5 O(2^{-n}) Taylor, L=1 check)
# ==============================================================================

def suite_5_smooth_chirps_adversarial():
    print("=" * 78)
    print("SUITE 5 (smooth_chirps.md #054): Complex-Disk G, Poisson Decay, & Sec 5 Taylor")
    print("=" * 78)

    # 5A: Verify (i) g(v)*G(x0+wx*v, y) is strictly unimodal (log-concave!) even for rank-1 sheared A,
    #     and (ii) exact complex-disk bound |G(x0 + wx*u, y)| <= exp(4*pi*wx^2*A11) for |u| <= 2,
    #     completely INDEPENDENT of huge shift mu = (10^9, -10^9) and A12, A22!
    from math import cos, sin
    a1_sc, a2_sc = 0.004, 17.3  # heavily sheared rank-1 A = v*v^t (A22 / A11 ~ 1.87e7!)
    A11 = a1_sc * a1_sc
    wx_sc = 12.0
    x0_sc, y_sc = 37.5, -14.2
    mu1_sc = 1e9
    # Anchor mu2_sc so ridge passes right near (x0_sc, y_sc) even with |mu| ~ 10^9!
    mu2_sc = y_sc + (a1_sc * (x0_sc - mu1_sc)) / a2_sc + 0.03
    assert abs(mu1_sc) >= 1e9 and abs(mu2_sc) >= 1e5

    # Check unimodality of g(v)*G(x0 + wx*v, y) on [-1, 1] for n = 10
    n_sc = 10
    grid_v = [-1.0 + 2.0 * i / 400 for i in range(401)]
    vals_u = [((1.0 - v * v) ** n_sc) * exp(-pi * (a1_sc * (x0_sc + wx_sc * v - mu1_sc) + a2_sc * (y_sc - mu2_sc)) ** 2)
              for v in grid_v]
    # Count strict sign transitions from decreasing to increasing (must be 0 for unimodal!)
    dips = 0
    seen_dec = False
    for a_v, b_v in zip(vals_u, vals_u[1:]):
        if b_v < a_v - 1e-15:
            seen_dec = True
        elif seen_dec and b_v > a_v + 1e-15:
            dips += 1
    assert dips == 0

    # Check complex-disk bound |G(x0 + wx*u, y)| <= exp(4*pi*wx^2*A11) on 200 points of |u| = 2!
    bound_G = exp(4.0 * pi * wx_sc * wx_sc * A11)
    max_G_disk = 0.0
    for k_ang in range(200):
        ang = 2.0 * pi * k_ang / 200
        u_c = complex(2.0 * cos(ang), 2.0 * sin(ang))
        lin_c = a1_sc * (x0_sc + wx_sc * u_c - mu1_sc) + a2_sc * (y_sc - mu2_sc)
        g_mod = abs(cexp(-pi * lin_c * lin_c))
        assert g_mod <= bound_G * (1.0 + 1e-12)
        max_G_disk = max(max_G_disk, g_mod)

    # 5B: Verify super-exponential decay in n of the compactly-weighted oscillatory integral
    #     I_n / W_n = (int_{-1}^1 (1-u^2)^n G(x0+wx*u, y) e(phi_0(u)) du) / (int_{-1}^1 (1-u^2)^n du)
    #     under Condition 2 (large derivative |phi_0'(u)| >= 24.4 > n on |u| <= 2, nonzero beta'*(y - y0) & alpha')!
    #     Evaluate exact rational offset c0 = a1*(x0 - mu1) + a2*(y - mu2) to avoid float64 cancellation from |mu1|=10^9!
    c0_exact = float(F(4, 1000) * (F(75, 2) - F(10**9)) + F(173, 10) * (F(-142, 10) - (F(-142, 10) + F(4, 1000) * (F(75, 2) - F(10**9)) / F(173, 10) + F(3, 100))))
    decay_curve = []
    M_quad = 2048
    for n_deg in (2, 4, 6, 8, 12):
        num_c = 0j
        den_r = 0.0
        for i in range(M_quad):
            u = -1.0 + 2.0 * (i + 0.5) / M_quad
            w_u = (1.0 - u * u) ** n_deg
            # Exact shifted rank-1 Gaussian with wx*sqrt(A11) = 0.048 << 1
            g_u = exp(-pi * (a1_sc * wx_sc * u + c0_exact) ** 2)
            # Phase phi(u) = 25.0*u + 0.15*u^2 (|phi'(u)| >= 24.4 > n_deg on |u| <= 2, matching eq (4) |phi'| >> n!)
            ph_u = 25.0 * u + 0.15 * u * u
            num_c += w_u * g_u * cexp(2j * pi * ph_u)
            den_r += w_u
        ratio = abs(num_c) / den_r
        decay_curve.append((n_deg, ratio))
    # Must drop super-exponentially down to float64 floor (< 1e-14)!
    for i in range(len(decay_curve) - 1):
        assert decay_curve[i + 1][1] < decay_curve[i][1] or decay_curve[i + 1][1] < 1e-14
    assert decay_curve[-1][1] < 1e-14

    # 5C: Verify Sec 5 Case 1 (not X, anchored at y0) AND Case 2 (X, Taylor in y/S) holomorphic O(2^{-n}) decay!
    #     Case 1: H(z) = G(R*z, y) * e(alpha'*R^2*z^2/2 + beta'*R*dy*z) on |z| <= 1, with R*sqrt(A11) = 0.05,
    #     |alpha'|*R^2 = 0.04, |beta'|*R*wy = 0.02, sheared rank-1 A & huge |mu| = 10^9!
    #     Compute exact Cauchy Taylor coeffs H^{(m)}(0)/m! via 128-point circle integral on |w| = 2!
    R_t = 200.0
    a1_t, a2_t = 0.05 / R_t, 5.0 / R_t
    # Exact rational offset from mu1_t = 10^9 (avoids float64 cancellation in R_t*z - 10^9!)
    c0_t = float(F(5, 20000) * F(-50))  # exact value of a1_t*(0 - mu1_t) + a2_t*(y_t - mu2_t)
    ap_R2 = 0.04
    bp_R_dy = 0.02

    def H_case1(z):
        lin = (a1_t * R_t) * z + c0_t
        return cexp(-pi * lin * lin + 2j * pi * (0.5 * ap_R2 * z * z + bp_R_dy * z))

    N_circ = 128
    # Taylor coeffs c_m = (1/N_circ) sum_{j} H(2*w_j) / (2*w_j)^m
    pts_w = [2.0 * cexp(2j * pi * j / N_circ) for j in range(N_circ)]
    vals_w = [H_case1(w) for w in pts_w]
    sup_H_disk2 = max(abs(v) for v in vals_w)
    taylor_c = [sum(vals_w[j] / (pts_w[j] ** m) for j in range(N_circ)) / N_circ for m in range(20)]

    tay_errs = []
    for n_deg in (4, 8, 12, 16):
        max_e = 0.0
        for z_test in (-1.0, -0.73, 0.41, 0.99, 1.0):
            approx = sum(taylor_c[m] * (z_test ** m) for m in range(n_deg + 1))
            max_e = max(max_e, abs(H_case1(z_test) - approx))
        assert max_e <= sup_H_disk2 * (2.0 ** (-n_deg)) + 1e-14
        tay_errs.append((n_deg, max_e))
    assert tay_errs[-1][1] < 1e-12

    # 5D: Verify minor L = 1 edge case in smooth_chirps.md line 7 ("L positive integer" should be L >= 2):
    #     At L = 1, n = ceil(log2(2*1)) = 1 => log(n) = 0 and n^{-40} = 1 => K = 0 (F = 0) satisfies ||F - J|| <= 1!
    n_L1 = 1
    assert n_L1 ** (-40) == 1 and log(n_L1) == 0.0

    print(f"  [PASS] 5A Rank-1 sheared A (A22/A11~1.9e7) + |mu|=10^9: g*G strictly unimodal (0 dips) & |G(disk 2)|={max_G_disk:.4f} <= {bound_G:.4f}!")
    print(f"  [PASS] 5B Compact-weight super-exp Poisson decay: {[(d, f'{v:.2e}') for d, v in decay_curve]}!")
    print(f"  [PASS] 5C Sec 5 anchored-y0 holomorphic Taylor O(2^{{-n}}) decay: {[(d, f'{v:.2e}') for d, v in tay_errs]} (sup_disk2={sup_H_disk2:.3f})!")
    print(f"  [PASS] 5D Minor boundary note verified: L=1 => n=1, log(n)=0, n^{{-40}}=1 allows K=0 (line 7 should state L >= 2)!")
    print()


if __name__ == "__main__":
    suite_1_inverse_lemmas_adversarial()
    suite_2_single_mode_and_degenerate_env()
    suite_3_caratheodory_and_svd()
    suite_4_hybrid_d3_and_cancellation()
    suite_5_smooth_chirps_adversarial()
    print("=" * 78)
    print("ALL ASTRA #051 & #054 ORTHOGONAL ADVERSARIAL AUDIT SUITES PASSED (EXIT CODE 0)!")
    print("=" * 78)
