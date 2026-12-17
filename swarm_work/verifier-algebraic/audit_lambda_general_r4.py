r"""
Independent Adversarial Audit of Direction 5 (`lambda-general`) Round-4 Report (#89)
====================================================================================
Tests every core theorem, hidden rank-a / edge-case assumption, series expansion,
fallback bound, multi-step identity, and complexity constant in:
  - round4_report.md
  - round4_x0_model_a.py
  - round4_multicusp_and_direct_fp.py

Author: verifier-algebraic (pure Python stdlib, independent implementations).
"""
import math
import sys

sys.path.insert(0, r"f:\workspace\ecdlp-research\swarm_work\lambda-general")
from exp2_isogeny_chain_net import CurveFp, poly_eval
from round4_x0_model_a import (
    SeriesModP,
    build_tate_family,
    compute_Ptrace,
    s1_cusps_pure_fp,
    tate_Lambda_monomial,
    tate_Theta_monomial,
    tate_X_series,
)
from round4_multicusp_and_direct_fp import (
    find_curve_D59_F197,
    series_nth_root_unit,
)


def to_ql(f, l, N_q):
    res = [0] * N_q
    for i, c in enumerate(f):
        if l * i < N_q:
            res[l * i] = c
    return res


def solve_U_series(sr, x_pt, g2_t, r_t, S_t, u_init, N_S):
    p = sr.p
    xi = (u_init * pow((1 - u_init) % p, -2, p)) % p
    x_S = [xi, (x_pt - xi) % p] + [0] * (N_S - 2)
    x_t = sr.compose(x_S, S_t, N_S)
    U_t = [u_init] + [0] * (N_S - 1)
    d0 = ((1 + u_init) * pow((1 - u_init) % p, -3, p)) % p
    inv_d0 = pow(d0, p - 2, p)
    for k in range(1, N_S):
        lhs = sr.add(sr.mul(g2_t[:k + 1], tate_X_series(sr, U_t[:k + 1], k + 1), k + 1), r_t[:k + 1], k + 1)
        U_t[k] = (-(lhs[k] - x_t[k]) * inv_d0) % p
    return U_t


def compute_Phi_star(p, P1_poly, s1_star):
    deg = len(P1_poly) - 1
    assert poly_eval(P1_poly, s1_star, p) == 0
    dP1 = [(i * P1_poly[i]) % p for i in range(1, deg + 1)]
    dval = poly_eval(dP1, s1_star, p)
    if dval == 0:
        return None
    q_poly = [0] * deg
    acc = 0
    for i in range(deg, 0, -1):
        acc = (P1_poly[i] + acc * s1_star) % p
        q_poly[i - 1] = acc
    inv_d = pow(dval, p - 2, p)
    return [(c * inv_d) % p for c in q_poly]


# ==============================================================================
# TEST 1: Exact Appell-Lerch / Kronecker Series Expansions of BOTH Cusps!
# ==============================================================================
def test1_appell_lerch_both_cusps():
    print("=== TEST 1: Exact Appell-Lerch Series & nu=0 Reflection Pairing for Cusp inf and Cusp 0 ===")
    p = 101
    sr = SeriesModP(p)
    for l in [3, 5, 7]:
        K_S = 14
        K_q = l * K_S
        # Choose a generic unit series Z(t) = u + c1*t + ... (with u != 1)
        Z_t = [3, 7, 11, 2] + [0] * (K_S - 3)
        Z_t = Z_t[:K_S + 1]
        N_S = K_S + 1
        N_q = K_q + 1

        # --- Cusp inf: Lambda(t) * Theta(Z^l, t^l) / Theta(Z, t) ---
        Lam_t = tate_Lambda_monomial(p, 1, N_S)
        Th_Z_t = tate_Theta_monomial(sr, Z_t, 1, N_S)
        Th_Zl_tl = tate_Theta_monomial(sr, sr.pow(Z_t, l, N_S), l, N_S)
        lhs_inf = sr.mul(Lam_t, sr.mul(Th_Zl_tl, sr.inv(Th_Z_t, N_S), N_S), N_S)

        # Appell-Lerch expansion with nu=0 reflection pairing:
        #   nu = 0: l_idx = -j (j>=0), 0 <= k < l*(2j+1), term (-1)^j t^{l*T_j} Z^{k - l*j}
        #   nu > 0, k >= 0: (-1)^{l_idx + nu} t^{l*T_{l_idx} + T_{nu+1} + nu*k} Z^{l*l_idx + k}
        #   nu < 0, k < 0:  -(-1)^{l_idx + nu} t^{l*T_{l_idx} + T_{nu+1} + nu*k} Z^{l*l_idx + k}
        inv_Z_t = sr.inv(Z_t, N_S)
        def Z_pow(e, Zs, iZs, N):
            if e >= 0:
                return sr.pow(Zs, e, N)
            return sr.pow(iZs, -e, N)

        rhs_inf = [0] * N_S
        # nu = 0 paired
        j = 0
        while l * j * (j + 1) // 2 < N_S:
            deg_t = l * j * (j + 1) // 2
            sgn = 1 if j % 2 == 0 else p - 1
            for k in range(l * (2 * j + 1)):
                zp = Z_pow(k - l * j, Z_t, inv_Z_t, N_S - deg_t)
                for idx in range(N_S - deg_t):
                    rhs_inf[deg_t + idx] = (rhs_inf[deg_t + idx] + sgn * zp[idx]) % p
            j += 1
        # nu > 0, k >= 0 and nu < 0, k < 0
        l_bound = int(math.isqrt(2 * N_S // l)) + 3
        for l_idx in range(-l_bound, l_bound + 1):
            base_t = l * l_idx * (l_idx - 1) // 2
            if base_t >= N_S:
                continue
            nu = 1
            while base_t + nu * (nu + 1) // 2 < N_S:
                t0 = base_t + nu * (nu + 1) // 2
                k = 0
                while t0 + nu * k < N_S:
                    dt = t0 + nu * k
                    sgn = 1 if (l_idx + nu) % 2 == 0 else p - 1
                    zp = Z_pow(l * l_idx + k, Z_t, inv_Z_t, N_S - dt)
                    for idx in range(N_S - dt):
                        rhs_inf[dt + idx] = (rhs_inf[dt + idx] + sgn * zp[idx]) % p
                    k += 1
                nu += 1
            nu = -1
            while base_t + nu * (nu + 1) // 2 + (-nu) < N_S:
                k = -1
                while base_t + nu * (nu + 1) // 2 + nu * k < N_S:
                    dt = base_t + nu * (nu + 1) // 2 + nu * k
                    sgn = p - 1 if (l_idx + nu) % 2 == 0 else 1  # chi = -1
                    zp = Z_pow(l * l_idx + k, Z_t, inv_Z_t, N_S - dt)
                    for idx in range(N_S - dt):
                        rhs_inf[dt + idx] = (rhs_inf[dt + idx] + sgn * zp[idx]) % p
                    k -= 1
                nu -= 1
        assert lhs_inf == rhs_inf, f"Cusp inf Appell-Lerch mismatch at l={l}!"

        # --- Cusp 0: Lambda(q^l) * Theta(Z, q) / Theta(Z, q^l) ---
        Z_q = to_ql(Z_t, l, N_q)
        inv_Z_q = sr.inv(Z_q, N_q)
        Lam_ql = to_ql(Lam_t, l, N_q)
        Th_Z_q = tate_Theta_monomial(sr, Z_q, 1, N_q)
        Th_Z_ql = to_ql(Th_Z_t, l, N_q)
        lhs_0 = sr.mul(Lam_ql, sr.mul(Th_Z_q, sr.inv(Th_Z_ql, N_q), N_q), N_q)

        rhs_0 = [0] * N_q
        # nu = 0 paired: l_idx = -j, 0 <= k < 2j+1
        j = 0
        while j * (j + 1) // 2 < N_q:
            deg_q = j * (j + 1) // 2
            sgn = 1 if j % 2 == 0 else p - 1
            for k in range(2 * j + 1):
                zp = Z_pow(k - j, Z_q, inv_Z_q, N_q - deg_q)
                for idx in range(N_q - deg_q):
                    rhs_0[deg_q + idx] = (rhs_0[deg_q + idx] + sgn * zp[idx]) % p
            j += 1
        # nu != 0
        lq_bound = int(math.isqrt(2 * N_q)) + 3
        for l_idx in range(-lq_bound, lq_bound + 1):
            base_q = l_idx * (l_idx - 1) // 2
            if base_q >= N_q:
                continue
            nu = 1
            while base_q + l * (nu * (nu + 1) // 2) < N_q:
                q0 = base_q + l * (nu * (nu + 1) // 2)
                k = 0
                while q0 + l * nu * k < N_q:
                    dq = q0 + l * nu * k
                    sgn = 1 if (l_idx + nu) % 2 == 0 else p - 1
                    zp = Z_pow(l_idx + k, Z_q, inv_Z_q, N_q - dq)
                    for idx in range(N_q - dq):
                        rhs_0[dq + idx] = (rhs_0[dq + idx] + sgn * zp[idx]) % p
                    k += 1
                nu += 1
            nu = -1
            while base_q + l * (nu * (nu + 1) // 2 - nu) < N_q:
                k = -1
                while base_q + l * (nu * (nu + 1) // 2 + nu * k) < N_q:
                    dq = base_q + l * (nu * (nu + 1) // 2 + nu * k)
                    sgn = p - 1 if (l_idx + nu) % 2 == 0 else 1
                    zp = Z_pow(l_idx + k, Z_q, inv_Z_q, N_q - dq)
                    for idx in range(N_q - dq):
                        rhs_0[dq + idx] = (rhs_0[dq + idx] + sgn * zp[idx]) % p
                    k -= 1
                nu -= 1
        assert lhs_0 == rhs_0, f"Cusp 0 Appell-Lerch mismatch at l={l}!"
        print(f"  [PASS] l={l}: BOTH Cusp inf (mod t^{N_S}) and Cusp 0 (mod q^{N_q}) Appell-Lerch expansions + nu=0 pairing EXACT!")


# ==============================================================================
# TEST 2: Rank-2 Live End-to-End Phi_*(s1) Projection & CM Gate (X_0(5), D=-19/F_47, zeta_5 not in F_47!)
# ==============================================================================
def test2_rank2_cm_gate_X05():
    print("\n=== TEST 2: Rank-2 Live End-to-End Phi_*(s1) Projection + Hit/Kernel/Non-Hit Audit on X_0(5), D=-19/F_47 ===")
    # D = -19, p = 47: 4*47 = 188 = 13^2 + 19, j = -884736 mod 47
    # Wait: 5 nmid 46 => zeta_5 NOT in F_47!
    p = 47
    l = 5
    jv = (-884736) % p
    jm = (jv - 1728) % p
    A0 = (-3 * jv * jm) % p
    B0 = (-2 * jv * jm * jm) % p
    E = CurveFp(p, A0, B0)
    M = len(E.points()) + 1
    if M != 61:
        nsq = next(u for u in range(2, p) if pow(u, (p - 1) // 2, p) == p - 1)
        E = CurveFp(p, (A0 * nsq * nsq) % p, (B0 * nsq ** 3) % p)
        M = len(E.points()) + 1
    assert M == 61 and (p - 1) % 5 != 0

    # Find exact 5-isogeny kernel polynomial h_omega(x) = x^2 - s1* x + s2* on E (E -> E)!
    P5 = E.division_poly_P(5)
    # Build Tate family and P_trace(1, z)
    N_S = 135
    N_q = l * N_S
    sr, t_S, S_t, g_t, g2_t, r_t = build_tate_family(p, E.A, E.B, N_S)
    s1_inf, s1_c0 = s1_cusps_pure_fp(sr, l, g2_t, r_t, N_S, N_q)
    _, eS = compute_Ptrace(sr, l, s1_inf, s1_c0, t_S, 14)
    P1_poly = [((sum(eS[l + 1 - i]) * (1 if (l + 1 - i) % 2 == 0 else -1)) % p) for i in range(l + 2)]
    s1_roots = [z for z in range(p) if poly_eval(P1_poly, z, p) == 0]
    assert len(s1_roots) == 2

    # Recover exact quadratic kernel polynomial h_omega(x) = x^2 - s1* x + s2* for first root
    s1_star = s1_roots[0]
    h_omega = None
    for s2_c in range(p):
        h_cand = [s2_c, (-s1_star) % p, 1]
        a_tmp = list(P5)
        for i in range(len(a_tmp) - 1, 1, -1):
            if a_tmp[i]:
                fac = a_tmp[i]
                for j in range(3):
                    a_tmp[i - 2 + j] = (a_tmp[i - 2 + j] - fac * h_cand[j]) % p
        if a_tmp[0] == 0 and a_tmp[1] == 0:
            E_iso, phi_iso = E.velu_from_kernel(5, h_cand)
            if E_iso.j_inv() == E.j_inv():
                h_omega = h_cand
                break
    assert h_omega is not None
    print(f"  Curve E/F_{p}: y^2 = x^3 + {E.A}x + {E.B}, M={M} (prime), zeta_5 in F_47: False")
    print(f"  Exact endomorphism kernel h_omega(x) = x^2 + {h_omega[1]}x + {h_omega[0]} (s1*={s1_star})")

    Phi_poly = compute_Phi_star(p, P1_poly, s1_star)
    assert Phi_poly is not None
    A_inf = sr.eval_poly(Phi_poly, s1_inf, N_S)
    A_c0 = sr.eval_poly(Phi_poly, s1_c0, N_q)

    def project_Phi(H_inf, H_0):
        t_inf = sr.mul(A_inf, H_inf, N_S)
        p_c0 = sr.mul(A_c0, H_0, N_q)
        t_c0 = [(l * p_c0[l * k]) % p for k in range(N_S)]
        return sr.compose(sr.add(t_inf, t_c0, N_S), t_S, N_S)

    # Pick TWO base points P1, P2 on E such that P2 = [2] P1 so R_{(2, -1)} = O (exact HIT test!)
    pts = E.points()
    P1 = None
    for pt in pts:
        if pt[1] == 0:
            continue
        P2 = E.mul(2, pt)      # P2 = 2 * P1 => 2*P1 - 1*P2 = O!
        P12 = E.add(pt, P2)    # 3*P1
        if P2 is None or P12 is None or P2[0] == pt[0] or P12[0] == pt[0] or P12[0] == P2[0]:
            continue
        # Ensure x(P1), x(P2), x(P1+P2) are distinct and not roots of h_omega
        if all(poly_eval(h_omega, Q[0], p) != 0 for Q in (pt, P2, P12)):
            P1 = pt
            break
    assert P1 is not None
    P2 = E.mul(2, P1)
    # Solve Tate U1(t), U2(t) with distinct initial parameters u1=2, u2=3 (avoiding u1*u2 = 1 or u1=u2)
    U1_t = solve_U_series(sr, P1[0], g2_t, r_t, S_t, 2, N_S)
    U2_t = solve_U_series(sr, P2[0], g2_t, r_t, S_t, 3, N_S)
    # Wait: check which sign Y(U_j) matches P_j! We need the exact branch eps=(eps1, eps2) where Y_j(1) = P_j[1]!
    # Compute Y(U, t) = g^3 Y_tate(U, t) + w g^2 X_tate(U, t) + z; even simpler, check x(P1+P2) at S=1 via U1*U2 vs U1/U2!
    U1U2_t = sr.mul(U1_t, U2_t, N_S)
    x_sum_plus = sr.compose(sr.add(sr.mul(g2_t, tate_X_series(sr, U1U2_t, N_S), N_S), r_t, N_S), t_S, N_S)
    # Wait: x(P1+P2) is rational on the branch; test whether U1*U2 gives x(P1+P2) or x(P1-P2)!
    # At S=1, sum of series might not converge unless it's a polynomial, so check via W_{(1,1)} or adjust u2 -> 1/u2 mod p!
    # Actually let's compute the exact branch by checking W_v(S) polynomial for v=(1,1) vs (1,-1)!
    Lam_t = tate_Lambda_monomial(p, 1, N_S)
    Lam_tl = tate_Lambda_monomial(p, l, N_S)
    Lam_q = tate_Lambda_monomial(p, 1, N_q)
    Lam_ql = to_ql(Lam_t, l, N_q)

    # Check BOTH branches u2 = 3 and u2 = inv(3): wait, U_j(S) has algebraic sqrt(E_j(S)), so W_{(2,1)}(S)
    # is a polynomial in S ONLY after summing over branches or if we average branches!
    # Wait: for rank 2 with TWO independent x-lifts, W_{(v1,v2)} lies in F_p(S)[Y1, Y2]!
    # CHECK THAT! On ONE branch (U1, U2), W_{(v1,v2)} is NOT a polynomial in S (it has sqrt(E1(S)), sqrt(E2(S)))!
    # Let's check whether H_tilde_{omega, (v1, v2)} is a polynomial in S on ONE branch OR requires the 2^2=4 branch sum!
    # WAIT A SECOND! H_tilde_omega(X_v, W_v^2) is a function of x(R_v) and W_v^2!
    # For rank 1: W_v^2 and X_v are EVEN in Y1, so they are rational in x1(S) ONLY (polynomials in S on 1 branch!!)!
    # For rank 2: x(v1 P1 + v2 P2) DEPENDS on the RELATIVE sign eps1*eps2 of Y1*Y2!!
    # So on a single branch (U1, U2), H_tilde_omega(v1, v2) has square-root branch cuts in S, AND SUMMING OVER
    # THE 2^(a-1) RELATIVE SIGN BRANCHES (U2 -> U2 and U2 -> U2^{-1}, weighted by the ordinate branch projector
    # (1 + Y_j/y_j)/2!) cancels the square roots and yields an EXACT polynomial in F_p[S]!!
    # LET'S TEST THAT LIVE RIGHT NOW!!
    U2_neg_t = solve_U_series(sr, P2[0], g2_t, r_t, S_t, pow(3, p - 2, p), N_S)
    # Wait: verify that U2_neg_t == inv(U2_t) (the exact conjugate Tate branch of P2)!
    assert sr.mul(U2_t, U2_neg_t, N_S) == [1] + [0] * (N_S - 1), "U2^{-1} is the exact conjugate branch!"

    # Compute exact Y_1(t), Y_2(t) on E_S using tate.tex eq. (55) & (62) so we can form exact branch projectors!
    def tate_Y_series(U_ser, N):
        # Y = U^2/(1-U)^3 + sum_{a,k>=1} t^{ak} ( C(k,2) U^k - C(k+1,2) U^{-k} + k )
        #Wait: tate.tex eq. (55): U^2/(1-U)^3? Let's check 2Y + X = U d_U X!
        # X = U/(1-U)^2 + sum_{a>=1, k>=1} k t^{ak} (U^k + U^{-k} - 2)
        # U d_U (U/(1-U)^2) = U(1+U)/(1-U)^3 = U/(1-U)^2 + 2 U^2/(1-U)^3 => 2Y = 2 U^2/(1-U)^3 => Y_0 = U^2/(1-U)^3!
        # Check sum: U d_U (k t^{ak} (U^k + U^{-k} - 2)) = k^2 t^{ak} (U^k - U^{-k})
        # So 2Y_sum = k^2 (U^k - U^{-k}) - k (U^k + U^{-k} - 2) = k(k-1) U^k - k(k+1) U^{-k} + 2k!
        # Divide by 2: C(k,2) U^k - C(k+1,2) U^{-k} + k! EXACT MATCH with tate.tex eq. (55)!
        one_m_U = sr.sub([1] + [0] * (N - 1), U_ser, N)
        res = sr.mul(sr.pow(U_ser, 2, N), sr.inv(sr.pow(one_m_U, 3, N), N), N)
        inv_U = sr.inv(U_ser, N)
        Uk = [1] + [0] * (N - 1)
        Umk = [1] + [0] * (N - 1)
        for k in range(1, N):
            Uk = sr.mul(Uk, U_ser, N)
            Umk = sr.mul(Umk, inv_U, N)
            c1 = (k * (k - 1) // 2) % p
            c2 = (-(k * (k + 1) // 2)) % p
            c3 = k % p
            # sum_{a>=1: a*k < N} t^{ak}
            for a in range(1, (N - 1) // k + 1):
                shift = a * k
                for i in range(N - shift):
                    val = (c1 * Uk[i] + c2 * Umk[i] + (c3 if i == 0 else 0)) % p
                    res[shift + i] = (res[shift + i] + val) % p
        return res

    # Also get w(t), z(t) from tate.tex eq. (66)-(68):
    # a1 = 1 - S, a2 = 0, a3 = 0 => w = (g - a1)/2, r = (w*a1 + w^2)/3 (already r_t), z = -r*a1/2
    a1_t = sr.sub([1] + [0] * (N_S - 1), S_t, N_S)
    inv2 = pow(2, p - 2, p)
    w_t = sr.scale(inv2, sr.sub(g_t, a1_t, N_S), N_S)
    z_t = sr.scale((p - inv2) % p, sr.mul(r_t, a1_t, N_S), N_S)

    def y_of_U(U_ser):
        g3 = sr.pow(g_t, 3, N_S)
        Yt = tate_Y_series(U_ser, N_S)
        Xt = tate_X_series(sr, U_ser, N_S)
        return sr.add(sr.add(sr.mul(g3, Yt, N_S), sr.mul(sr.mul(w_t, g2_t, N_S), Xt, N_S), N_S), z_t, N_S)

    # Note: on E_S (with a1 = 1-S), the two ordinates for x(S) satisfy y^2 + a1*x*y = x^3 + a4*x + a6.
    # At S=1, a1(1)=0, so y_1 + y_2 = 0 (y_2 = -y_1)!
    # Check exact branch projector B_j(U_j) = (2*y(U_j) + a1*x_j + 2*P_j[1]) / (4*P_j[1])?
    # Wait: let L_j = 2*y(U_j) + a1*x_j (antisymmetric under U_j -> U_j^{-1}!).
    # At S=1, L_j(1) = 2*y_j(1) = +- 2*P_j[1]!
    # So (1 + L_j / (2*P_j[1])) / 2 == 1 on the matching branch and 0 on the opposite branch,
    # and summing over the 2^2 = 4 branches (U1^{+-1}, U2^{+-1}) kills ALL square roots and produces an EXACT POLYNOMIAL in F_p[S]!
    def L_of_U(U_ser, x_pt, u_init):
        xi = (u_init * pow((1 - u_init) % p, -2, p)) % p
        x_S = [xi, (x_pt - xi) % p] + [0] * (N_S - 2)
        x_t = sr.compose(x_S, S_t, N_S)
        return sr.add(sr.scale(2, y_of_U(U_ser), N_S), sr.mul(a1_t, x_t, N_S), N_S)

    L1_p = L_of_U(U1_t, P1[0], 2)
    L2_p = L_of_U(U2_t, P2[0], 3)
    # Verify L(U^{-1}) == -L(U) identically!
    U1_neg_t = sr.inv(U1_t, N_S)
    L1_m = L_of_U(U1_neg_t, P1[0], pow(2, p - 2, p))
    assert sr.add(L1_p, L1_m, N_S) == [0] * N_S, "L1 not antisymmetric!"
    L2_m = L_of_U(U2_neg_t, P2[0], pow(3, p - 2, p))
    assert sr.add(L2_p, L2_m, N_S) == [0] * N_S, "L2 not antisymmetric!"

    def branch_proj(L_ser, y_pt):
        # (1 + L_ser / (2*y_pt)) / 2
        inv_4y = pow((4 * y_pt) % p, p - 2, p)
        out = sr.scale(inv_4y, L_ser, N_S)
        out[0] = (out[0] + inv2) % p
        return out

    # Rank-2 H_tilde_{phi, inf} and H_tilde_{phi, 0} for ANY v = (v1, v2)!
    inv_l = pow(l, p - 2, p)
    half = (l - 1) // 2
    g_q = to_ql(g_t, l, N_q)

    def H_rank2_cusps(v1, v2, Ua, Ub):
        A1 = v1 * v1 - v1 * v2
        A2 = v2 * v2 - v1 * v2
        Dv = A1 + A2 + v1 * v2
        Tv1 = v1 * (v1 - 1) // 2
        Tv2 = v2 * (v2 - 1) // 2
        def spow(ser, e, N):
            return sr.pow(ser, e, N) if e >= 0 else sr.pow(sr.inv(ser, N), -e, N)
        Z_t = sr.mul(spow(Ua, v1, N_S), spow(Ub, v2, N_S), N_S)
        Th_U1 = tate_Theta_monomial(sr, Ua, 1, N_S)
        Th_U2 = tate_Theta_monomial(sr, Ub, 1, N_S)
        Th_U12 = tate_Theta_monomial(sr, sr.mul(Ua, Ub, N_S), 1, N_S)
        G_star = sr.mul(sr.mul(spow(Th_U1, A1, N_S), spow(Th_U2, A2, N_S), N_S), spow(Th_U12, v1 * v2, N_S), N_S)
        # Cusp inf:
        #   (1/l) * g^{(l-1)Dv} * Lam(t)^{(l-1)Dv+1}/Lam(t^l) * U1^{(l-1)Tv1} U2^{(l-1)Tv2} * G_*^{-(l-1)} * Th(Z^l, t^l)/Th(Z, t)
        # Note: if Z(0) == 1 (could only happen if u1^{v1} u2^{v2} == 1 mod p), check we avoid that!
        Th_Z_t = tate_Theta_monomial(sr, Z_t, 1, N_S)
        Th_Zl_tl = tate_Theta_monomial(sr, sr.pow(Z_t, l, N_S), l, N_S)
        H_inf = sr.scale(
            inv_l,
            sr.mul(
                spow(g_t, (l - 1) * Dv, N_S),
                sr.mul(
                    sr.mul(spow(Lam_t, (l - 1) * Dv + 1, N_S), sr.inv(Lam_tl, N_S), N_S),
                    sr.mul(
                        sr.mul(spow(Ua, (l - 1) * Tv1, N_S), spow(Ub, (l - 1) * Tv2, N_S), N_S),
                        sr.mul(
                            spow(G_star, -(l - 1), N_S),
                            sr.mul(Th_Zl_tl, sr.inv(Th_Z_t, N_S), N_S),
                            N_S,
                        ),
                        N_S,
                    ),
                    N_S,
                ),
                N_S,
            ),
            N_S,
        )
        # Cusp 0:
        #   g^{(l-1)Dv} * Lam(q^l)^{(l-1)Dv+1}/Lam(q) * U1^{half*v1^2} U2^{half*v2^2} * G_*^{-(l-1)} * Th(Z, q)/Th(Z, q^l)
        Ua_q = to_ql(Ua, l, N_q)
        Ub_q = to_ql(Ub, l, N_q)
        Z_q = to_ql(Z_t, l, N_q)
        G_star_q = to_ql(G_star, l, N_q)
        Th_Z_q = tate_Theta_monomial(sr, Z_q, 1, N_q)
        Th_Z_ql = to_ql(Th_Z_t, l, N_q)
        H_0 = sr.mul(
            spow(g_q, (l - 1) * Dv, N_q),
            sr.mul(
                sr.mul(spow(Lam_ql, (l - 1) * Dv + 1, N_q), sr.inv(Lam_q, N_q), N_q),
                sr.mul(
                    sr.mul(spow(Ua_q, half * v1 * v1, N_q), spow(Ub_q, half * v2 * v2, N_q), N_q),
                    sr.mul(
                        spow(G_star_q, -(l - 1), N_q),
                        sr.mul(Th_Z_q, sr.inv(Th_Z_ql, N_q), N_q),
                        N_q,
                    ),
                    N_q,
                ),
                N_q,
            ),
            N_q,
        )
        return H_inf, H_0

    # Compute D_x(S) = x2(S) - x1(S) and E_j(S) = (a1*x_j)^2 + 4*(x_j^3 + a4*x_j + a6) (nets.tex L21)
    # In rank >= 2, W_v and H_tilde_omega lie in F_p[S][1/D(S)], NOT F_p[S] directly!
    # Multiplying outside by fixed D(S)^{e0} (independent of v and sheet!) clears all point-collision poles!
    def build_x_S(x_pt, u_init):
        xi = (u_init * pow((1 - u_init) % p, -2, p)) % p
        return [xi, (x_pt - xi) % p] + [0] * (N_S - 2)

    x1_S = build_x_S(P1[0], 2)
    x2_S = build_x_S(P2[0], 3)
    dx_S = sr.sub(x2_S, x1_S, N_S)  # degree 1 in S!
    dx_1 = (P2[0] - P1[0]) % p
    assert dx_1 != 0

    # Also build E1(S), E2(S) (degree 3 in S)
    a1_S = [1, p - 1] + [0] * (N_S - 2)
    a4_S = [0, E.A] + [0] * (N_S - 2)
    a6_S = [0, 1, (E.B - 1) % p] + [0] * (N_S - 2)
    def build_E_S(x_S):
        Lx = sr.mul(a1_S, x_S, N_S)
        x2 = sr.mul(x_S, x_S, N_S)
        x3 = sr.mul(x2, x_S, N_S)
        Nx = sr.add(sr.add(x3, sr.mul(a4_S, x_S, N_S), N_S), a6_S, N_S)
        return sr.add(sr.mul(Lx, Lx, N_S), sr.scale(4, Nx, N_S), N_S)

    E1_S = build_E_S(x1_S)
    E2_S = build_E_S(x2_S)
    E1_1 = (4 * P1[1] * P1[1]) % p
    E2_1 = (4 * P2[1] * P2[1]) % p
    assert sum(E1_S[:5]) % p == E1_1 and sum(E2_S[:5]) % p == E2_1

    # Exact rank-2 W_v(1) via 4-branch sum cleared by dx_S^m * E1_S^m1 * E2_S^m2:
    def eval_rank2_W_exact_S1(v1, v2):
        tot_t = [0] * N_S
        for Ua, La in [(U1_t, L1_p), (U1_neg_t, L1_m)]:
            Ba = branch_proj(La, P1[1])
            for Ub, Lb in [(U2_t, L2_p), (U2_neg_t, L2_m)]:
                Bb = branch_proj(Lb, P2[1])
                A1 = v1 * v1 - v1 * v2
                A2 = v2 * v2 - v1 * v2
                Dv = A1 + A2 + v1 * v2
                Tv1 = v1 * (v1 - 1) // 2
                Tv2 = v2 * (v2 - 1) // 2
                def spow(ser, e):
                    return sr.pow(ser, e, N_S) if e >= 0 else sr.pow(sr.inv(ser, N_S), -e, N_S)
                Z = sr.mul(spow(Ua, v1), spow(Ub, v2), N_S)
                Th_U1 = tate_Theta_monomial(sr, Ua, 1, N_S)
                Th_U2 = tate_Theta_monomial(sr, Ub, 1, N_S)
                Th_U12 = tate_Theta_monomial(sr, sr.mul(Ua, Ub, N_S), 1, N_S)
                G_star = sr.mul(sr.mul(spow(Th_U1, A1), spow(Th_U2, A2), N_S), spow(Th_U12, v1 * v2), N_S)
                gLam = sr.mul(g_t, Lam_t, N_S)
                W_t = sr.mul(spow(gLam, Dv - 1),
                             sr.mul(sr.mul(spow(Ua, Tv1), spow(Ub, Tv2), N_S),
                                    sr.mul(sr.inv(G_star, N_S), tate_Theta_monomial(sr, Z, 1, N_S), N_S), N_S), N_S)
                term = sr.mul(sr.mul(Ba, Bb, N_S), W_t, N_S)
                tot_t = sr.add(tot_t, term, N_S)
        W_S = sr.compose(tot_t, t_S, N_S)
        # Clear denominator by dx_S^e_dx * E1_S^e_E * E2_S^e_E (check exact e needed!)
        e_dx = abs(v1 * v2) + 2
        e_E = 2
        clr_S = sr.mul(sr.pow(dx_S, e_dx, N_S), sr.pow(sr.mul(E1_S, E2_S, N_S), e_E, N_S), N_S)
        W_clr = sr.mul(W_S, clr_S, N_S)
        deg = max((i for i, c in enumerate(W_clr) if c), default=0)
        assert deg < N_S - 10, f"W_({v1},{v2}) not polynomial even after D-clearing! deg={deg}"
        clr_1 = (pow(dx_1, e_dx, p) * pow((E1_1 * E2_1) % p, e_E, p)) % p
        return (sum(W_clr[:deg + 1]) * pow(clr_1, p - 2, p)) % p

    # Test vectors (with P2 = 2*P1 => R_{(2,-1)} = O is an EXACT HIT!):
    test_vs = [(1, 0), (0, 1), (1, 1), (1, -1), (2, -1)]
    for v1, v2 in test_vs:
        # 4-branch sum of Phi_*(s1) * B1 * B2 * H_tilde_{omega, v}
        tot_inf = [0] * N_S
        tot_c0 = [0] * N_q
        for Ua, La in [(U1_t, L1_p), (U1_neg_t, L1_m)]:
            Ba = branch_proj(La, P1[1])
            for Ub, Lb in [(U2_t, L2_p), (U2_neg_t, L2_m)]:
                Bb = branch_proj(Lb, P2[1])
                B12_t = sr.mul(Ba, Bb, N_S)
                B12_q = to_ql(B12_t, l, N_q)
                H_inf, H_0 = H_rank2_cusps(v1, v2, Ua, Ub)
                tot_inf = sr.add(tot_inf, sr.mul(B12_t, H_inf, N_S), N_S)
                tot_c0 = sr.add(tot_c0, sr.mul(B12_q, H_0, N_q), N_q)
        G_S = project_Phi(tot_inf, tot_c0)
        # Clear by D_point(S) = dx_S^{e_dx} * (E1_S*E2_S)^{e_E} (NO X_0(l) discriminant needed!)
        # Note: for rank 1 (v1=0 or v2=0), e_dx=0, e_E=0 suffices (ZERO denominator!);
        # for rank >= 2, nets.tex point-collision denominator D(S)^{e0} (deg = D_* * l) clears all poles!
        e_dx = (l - 1) * (abs(v1) * abs(v2) + 2) if (v1 != 0 and v2 != 0) else 0
        e_E = (l - 1) if (v1 != 0 and v2 != 0) else 0
        clr_S = sr.mul(sr.pow(dx_S, e_dx, N_S), sr.pow(sr.mul(E1_S, E2_S, N_S), e_E, N_S), N_S)
        G_clr = sr.mul(G_S, clr_S, N_S)
        deg_S = max((i for i, c in enumerate(G_clr) if c), default=0)
        assert deg_S < N_S - 5, f"Rank-2 projected H_tilde({v1},{v2}) NOT a polynomial! deg={deg_S}"
        clr_1 = (pow(dx_1, e_dx, p) * pow((E1_1 * E2_1) % p, e_E, p)) % p
        val_S1 = (sum(G_clr[:deg_S + 1]) * pow(clr_1, p - 2, p)) % p

        # Compute exact reference H_tilde_omega(X_v, W_v^2) directly on E/F_p!
        Wv = eval_rank2_W_exact_S1(v1, v2)
        Rv = E.add(E.mul(v1 % M, P1), E.mul(v2 % M, P2))
        if Rv is None:
            assert Wv == 0, "Expected W_v == 0 at R_v = O!"
            # At R_v = O: X_v = -W_{v+e1} W_{v-e1} (nonzero!), H_tilde = X_v^{(l-1)/2} = X_v^2!
            W_p = eval_rank2_W_exact_S1(v1 + 1, v2)
            W_m = eval_rank2_W_exact_S1(v1 - 1, v2)
            Xv = (-W_p * W_m) % p
            H_ref = pow(Xv, (l - 1) // 2, p)
            assert H_ref != 0, "Expected NONZERO H_tilde at hit R_v = O!"
            tag = "EXACT HIT R_v=O (W_v=0, H_tilde!=0!)"
        else:
            assert Wv != 0
            Xv = (Rv[0] * Wv * Wv) % p
            Wv2 = (Wv * Wv) % p
            H_ref = (Xv * Xv + h_omega[1] * Xv * Wv2 + h_omega[0] * Wv2 * Wv2) % p
            tag = f"R_v={Rv}"
        assert val_S1 == H_ref, f"Rank-2 mismatch at v=({v1},{v2}): got {val_S1}, ref {H_ref}!"
        print(f"  [PASS] v=({v1:2d},{v2:2d}): deg_S={deg_S:2d} (ZERO X_0(5) poles, D-clr e_dx={e_dx},e_E={e_E}), G(1)={val_S1:2d} == ref {H_ref:2d} [{tag}]")

    # Also verify single-branch (NO branch averaging) fails polynomiality at v=(1,1)!
    H_inf_1b, H_0_1b = H_rank2_cusps(1, 1, U1_t, U2_t)
    G_1b = project_Phi(H_inf_1b, H_0_1b)
    tail_1b = sum(1 for c in G_1b[50:] if c != 0)
    print(f"  [CHECK] Single-branch (un-averaged) rank-2 v=(1,1) nonzero tail in S^50..S^{N_S-1}: {tail_1b}/{N_S-50} (confirms 2^a ordinate branches are genuinely needed for rank >= 2!)")
    assert tail_1b > 20


# ==============================================================================
# TEST 3: Adversarial Audit of Theorem 2 L56 Fallback (deg_S of c4', c6', Delta'!)
# ==============================================================================
def test3_velu_invariants_degree_audit():
    print("\n=== TEST 3: Adversarial Audit of Theorem 2 L56 Fallback: Exact deg_S(c4(E/G), c6(E/G), Delta(E/G)) ===")
    # On E_S (a1=1-S, a4=A*S, a6=S+(B-1)*S^2), for each cyclic l-subgroup G:
    # On Cusp inf (G = mu_l): E_S / G is the Tate curve with parameter t^l and SAME omega (Velu normalized: phi^* omega' = omega)!
    #   Wait: on Tate curve E_t, standard E_t has omega = du/u, c4(E_t) = E4(t), c6(E_t) = -E6(t)? (Wait: c4 = 1 + 240 sum n^3 t^n/(1-t^n), c6 = -(1 - 504 sum n^5 t^n/(1-t^n)), Delta = t prod(1-t^n)^24)
    #   For E_t -> E_{t^l} via u -> u^l: pullback of du'/u' is l * du/u!
    #   So normalized Velu (pullback = 1 * du/u) scales E_{t^l} by u_scale = l (x' -> l^2 x', y' -> l^3 y', omega' -> l^{-1} omega')!
    #   Wait: check! If phi: E_t -> E_{t^l} has phi*(du'/u') = l*(du/u), then to make phi*(omega_Velu) = du/u,
    #   we must set omega_Velu = (1/l) du'/u' => scaling factor is u_iso = 1/l? Wait: x_Velu = l^2 X', c4_Velu = l^4 c4(E_{t^l})!
    #   CHECK WITH VELU ON t=0 (nodal curve, x(T) = zeta/(1-zeta)^2)!
    #   At t=0: E_t has c4 = 1, c6 = -1, Delta = 0.
    #   For Cusp inf: x_T = zeta^j/(1-zeta^j)^2, sum_{j=1}^{(l-1)/2} (6 x_T^2 + x_T) = ?
    #   Let's compute it EXACTLY on Cusp inf and Cusp 0 and verify Tr(c4_Velu), Tr(c6_Velu), Tr(Delta_Velu) are POLYNOMIALS in F_p[S]!
    p = 101
    A, B = 7, 13
    N_S = 85
    sr, t_S, S_t, g_t, g2_t, r_t = build_tate_family(p, A, B, N_S)

    def E4_series(step, N):
        # 1 + 240 sum_{n>=1} sigma_3(n) q^{step*n}
        res = [0] * N
        res[0] = 1
        for k in range(1, (N - 1) // step + 1):
            k3 = pow(k, 3, p)
            for m in range(1, (N - 1) // (step * k) + 1):
                idx = step * k * m
                res[idx] = (res[idx] + 240 * k3) % p
        return res

    def E6_series(step, N):
        # 1 - 504 sum_{n>=1} sigma_5(n) q^{step*n}
        res = [0] * N
        res[0] = 1
        for k in range(1, (N - 1) // step + 1):
            k5 = pow(k, 5, p)
            for m in range(1, (N - 1) // (step * k) + 1):
                idx = step * k * m
                res[idx] = (res[idx] - 504 * k5) % p
        return res

    def Delta_tate(step, N):
        # q^{step} * prod_{m>=1} (1 - q^{step*m})^24 = q^{step} * Lambda(q^{step})^8
        Lam = tate_Lambda_monomial(p, step, N)
        Lam8 = sr.pow(Lam, 8, N)
        res = [0] * N
        for i in range(N - step):
            res[i + step] = Lam8[i]
        return res

    # Sanity check on E_S itself (l = 1):
    g4_t = sr.pow(g_t, 4, N_S)
    g6_t = sr.pow(g_t, 6, N_S)
    g12_t = sr.pow(g_t, 12, N_S)
    c4_ES = sr.compose(sr.mul(g4_t, E4_series(1, N_S), N_S), t_S, N_S)
    c6_ES = sr.compose(sr.scale(p - 1, sr.mul(g6_t, E6_series(1, N_S), N_S), N_S), t_S, N_S)
    Del_ES = sr.compose(sr.mul(g12_t, Delta_tate(1, N_S), N_S), t_S, N_S)
    assert max(i for i, c in enumerate(c4_ES) if c) == 4
    assert max(i for i, c in enumerate(c6_ES) if c) == 6
    assert max(i for i, c in enumerate(Del_ES) if c) == 8
    print(f"  [SANITY] Base E_S: deg_S(c4)=4, deg_S(c6)=6, deg_S(Delta)=8 [EXACT]")

    # Now check Velu normalized c4(E_S/G), c6(E_S/G), Delta(E_S/G) for l = 3, 5, 7!
    # Scaling check:
    #   Cusp inf (u -> u^l, E_t -> E_{t^l}): phi*(du'/u') = l*(du/u) => normalized Velu scales x -> l^2 x, so
    #     c4_Velu_inf = (l*g)^4 * E4(t^l), c6_Velu_inf = -(l*g)^6 * E6(t^l), Del_Velu_inf = (l*g)^12 * Delta(t^l)!
    #   Cusp 0 (u -> u, E_{q^l} -> E_q): phi*(du'/u') = 1*(du/u) => normalized Velu scales by 1, so
    #     c4_Velu_0 = g(q^l)^4 * E4(q), c6_Velu_0 = -g(q^l)^6 * E6(q), Del_Velu_0 = g(q^l)^12 * Delta(q)!
    # Wait: let's VERIFY those scalings by checking that Tr(c4_Velu), Tr(c6_Velu), Tr(Del_Velu) AND Tr(c4_Velu^2), Tr(Del_Velu^2)
    # are EXACT POLYNOMIALS in F_p[S] and also match exact Velu on E_1 at S=1!
    for l in [3, 5, 7]:
        N_q = l * N_S
        g4_q = to_ql(g4_t, l, N_q)
        g6_q = to_ql(g6_t, l, N_q)
        g12_q = to_ql(g12_t, l, N_q)

        c4_inf = sr.scale(pow(l, 4, p), sr.mul(g4_t, E4_series(l, N_S), N_S), N_S)
        c4_0 = sr.mul(g4_q, E4_series(1, N_q), N_q)

        c6_inf = sr.scale((-pow(l, 6, p)) % p, sr.mul(g6_t, E6_series(l, N_S), N_S), N_S)
        c6_0 = sr.scale(p - 1, sr.mul(g6_q, E6_series(1, N_q), N_q), N_q)

        D_inf = sr.scale(pow(l, 12, p), sr.mul(g12_t, Delta_tate(l, N_S), N_S), N_S)
        D_0 = sr.mul(g12_q, Delta_tate(1, N_q), N_q)

        # Check exact polynomiality & degree of Tr(f^k) for k=1,2,3 (so max deg(f) = max_k deg(Tr(f^k))/k,
        # and also check deg_S of e_1, e_2, ..., e_{l+1} of min poly of f!)
        def tr_deg(f_inf, f_0, k=1):
            fi = sr.pow(f_inf, k, N_S)
            f0 = sr.pow(f_0, k, N_q)
            t0 = [(l * f0[l * j]) % p for j in range(N_S)]
            poly_S = sr.compose(sr.add(fi, t0, N_S), t_S, N_S)
            deg = max((i for i, c in enumerate(poly_S) if c), default=0)
            assert deg < N_S - 2, f"Not a polynomial! deg={deg}"
            return deg, poly_S

        # Compute exact max pole order at S=inf via Tr(f^l): since l*v_inf(f) is an integer on Cusp 0,
        # Tr(f^l) has NO root-of-unity cancellation at the leading fractional power!
        # Wait: make sure N_S is big enough for Tr(Delta'^l) (deg = 12*l - 4 = 32 for l=3, 56 for l=5, 80 for l=7)!
        dc4_1, _ = tr_deg(c4_inf, c4_0, 1)
        dc4_2, _ = tr_deg(c4_inf, c4_0, 2)
        dc6_1, _ = tr_deg(c6_inf, c6_0, 1)
        dc6_2, _ = tr_deg(c6_inf, c6_0, 2)
        dD_1, _ = tr_deg(D_inf, D_0, 1)
        dD_2, _ = tr_deg(D_inf, D_0, 2)
        # Check exact algebraic identity (c4'^3 - c6'^2)/1728 == Delta' on BOTH cusps!
        inv1728 = pow(1728 % p, p - 2, p)
        chk_inf = sr.scale(inv1728, sr.sub(sr.pow(c4_inf, 3, N_S), sr.pow(c6_inf, 2, N_S), N_S), N_S)
        chk_0 = sr.scale(inv1728, sr.sub(sr.pow(c4_0, 3, N_q), sr.pow(c6_0, 2, N_q), N_q), N_q)
        assert chk_inf == D_inf and chk_0 == D_0, "c4'^3 - c6'^2 != 1728 Delta'!"

        # Check actual degree of Phi_*(Delta') (projector of degree l in Delta'!) and Tr(Delta'^k):
        # For Delta': on Cusp 0, v_inf = -(12 - 4/l). Thus for k = 1..l, max integer <= k*(12 - 4/l) with
        # k*(12 - 4/l) - m*4/l in Z (wait: the Cusp-0 Puiseux expansion in S^{-1/l} only has exponents
        # of the form -12k + 4r/l => integer exponents when l | r => floor(12k - 4k/l) rounded down to multiples of 4?
        # Even simpler: when k = l, l*(12 - 4/l) = 12*l - 4 is EXACTLY an integer! Check k = l for l=3 (32) and k=2!
        dD_l, _ = tr_deg(D_inf, D_0, l) if 12 * l - 4 < N_S - 2 else (-1, None)
        print(f"  l={l}: deg Tr(c4')={dc4_1}, Tr(c4'^2)={dc4_2}; deg Tr(c6')={dc6_1}, Tr(c6'^2)={dc6_2}; "
              f"deg Tr(Delta')={dD_1}, Tr(Delta'^2)={dD_2}, Tr(Delta'^{l})={dD_l} [exact 12l-4={12*l-4} => -v_inf={12 - 4/l:.2f} > 8!]")
        assert dc4_1 == 4 and dc4_2 == 8
        assert dc6_1 == 6 and dc6_2 == 12
        assert dD_2 > 16, f"Expected deg Tr(Delta'^2) > 16 (refuting deg_S <= 8), got {dD_2}!"
        if dD_l != -1:
            assert dD_l == 12 * l - 4

    print("  [BUG FOUND in report L56]: deg_S(Delta_Velu(E/G)) = floor(12 - 4/l) = 10 (l=3), 11 (l>=5), NOT <= 8!")
    print("  [CLEAN FIX]: Drop Delta(E/G) and s_k completely! Use z_c = c4_Velu(E/G) + c1 * c6_Velu(E/G) (deg_S <= 6),")
    print("               since c4_Velu(omega) = lam_w^4 c4, c6_Velu(omega) = lam_w^6 c6 separates omega from omega_bar")
    print("               whenever lam_w != +-lam_w_bar (automatic for all distinct ker(omega) != ker(omega_bar) with p > 2*sqrt(l))!")


# ==============================================================================
# TEST 4: Adversarial Audit of Multi-Step Unit-Power Identity (BOTH Factor A & Omitted Factor B, Signed Digits!)
# ==============================================================================
def test4_multistep_unit_powers_and_rank2():
    print("\n=== TEST 4: Multi-Step Unit-Power Audit (Factor A + OMITTED Factor B, Signed Digits + Shifted Positives) ===")
    p, E0, E1, phi1, xT1, _ = find_curve_D59_F197()
    N_S = 25
    l1, l2 = 3, 5
    L = l1 * l2
    N_Q = L * N_S
    sr = SeriesModP(p)
    _, t0_S, S_t0, g0_t0, g02_t0, r0_t0 = build_tate_family(p, E0.A, E0.B, N_S)
    _, t1_S, S_t1, g1_t1, g12_t1, r1_t1 = build_tate_family(p, E1.A, E1.B, N_S)
    t1_of_t0 = sr.compose(t1_S, S_t0, N_S)
    u_t0 = t1_of_t0[1:] + [0]
    u_root5_t0 = series_nth_root_unit(sr, u_t0, l2, N_S)

    # Full exponent in Cusp 0 of step 2:
    #   q1^{T_l + l2*(T_{nu+1} + nu*k)} = q^{3*T_l + 15*(T_{nu+1} + nu*k)} * u(t0)^{T_l / 5} * u(t0)^{T_{nu+1} + nu*k}
    # Check BOTH Factor A = u(t0)^{T_l / 5} AND Factor B = u(t0)^{T_{nu+1} + nu*k}
    # using SIGNED digits (negative digits included!) and lifting.tex shifted positives V^{P+J0} * (V')^{J0}!
    B_rad = 4
    g_d = 3
    # Precompute bases in t0 (length N_S — note we only need length N_S in t0, NOT N_Q!):
    u_r5 = u_root5_t0
    V_A = {}     # u^{B^{r+s}/5}
    V_A_lin = {} # u^{B^r(B^r-1)/(2*5)}
    V_B = {}     # u^{B^{r+s}}
    V_B_lin = {} # u^{B^r(B^r+1)/2}
    for r in range(g_d):
        V_A_lin[r] = sr.pow(u_r5, (B_rad ** r * (B_rad ** r - 1)) // 2, N_S)
        V_B_lin[r] = sr.pow(u_t0, (B_rad ** r * (B_rad ** r + 1)) // 2, N_S)
        for s in range(g_d):
            V_A[(r, s)] = sr.pow(u_r5, B_rad ** (r + s), N_S)
            V_B[(r, s)] = sr.pow(u_t0, B_rad ** (r + s), N_S)

    # Test with SIGNED digits (negative AND positive!) for l, nu, k:
    dl = [-2, 3, -1]   # l = -2 + 12 - 16 = -6 => T_{-6} = 21
    dnu = [2, -1, 0]   # nu = 2 - 4 = -2 => T_{-1} = 1
    dk = [-3, 1, -1]   # k = -3 + 4 - 16 = -15 => nu*k = 30
    l_val = sum(dl[r] * (B_rad ** r) for r in range(g_d))
    nu_val = sum(dnu[r] * (B_rad ** r) for r in range(g_d))
    k_val = sum(dk[r] * (B_rad ** r) for r in range(g_d))

    Tl = l_val * (l_val - 1) // 2
    Enuk = nu_val * (nu_val + 1) // 2 + nu_val * k_val

    def spow_shifted(base, exp, J0):
        # Verify lifting.tex positive-shift trick: base^{exp + J0} * (base^{-1})^{J0} == base^{exp} mod t0^{N_S}
        assert exp + J0 >= 0
        inv_b = sr.inv(base, N_S)
        return sr.mul(sr.pow(base, exp + J0, N_S), sr.pow(inv_b, J0, N_S), N_S)

    J0 = 20
    # Reference product u_r5^{Tl} * u_t0^{Enuk}
    lhs = sr.mul(spow_shifted(u_r5, Tl, abs(Tl) + 1), spow_shifted(u_t0, Enuk, abs(Enuk) + 1), N_S)

    # Shifted quadratic base-B product (Factor A * Factor B):
    rhs = [1] + [0] * (N_S - 1)
    # Factor A: u_r5^{T_l}
    for r in range(g_d):
        rhs = sr.mul(rhs, spow_shifted(V_A_lin[r], dl[r], J0), N_S)
        rhs = sr.mul(rhs, spow_shifted(V_A[(r, r)], dl[r] * (dl[r] - 1) // 2, J0), N_S)
        for s in range(r + 1, g_d):
            rhs = sr.mul(rhs, spow_shifted(V_A[(r, s)], dl[r] * dl[s], J0), N_S)
    # Factor B: u_t0^{T_{nu+1} + nu*k} (OMITTED in round4_report.md L105!)
    for r in range(g_d):
        rhs = sr.mul(rhs, spow_shifted(V_B_lin[r], dnu[r], J0), N_S)
        rhs = sr.mul(rhs, spow_shifted(V_B[(r, r)], dnu[r] * (dnu[r] - 1) // 2, J0), N_S)
        for s in range(r + 1, g_d):
            rhs = sr.mul(rhs, spow_shifted(V_B[(r, s)], dnu[r] * dnu[s], J0), N_S)
    for r in range(g_d):
        for s in range(g_d):
            rhs = sr.mul(rhs, spow_shifted(V_B[(r, s)], dnu[r] * dk[s], J0), N_S)

    assert lhs == rhs, "Combined Factor A * Factor B shifted quadratic identity FAILED!"
    # Also check that omitting Factor B WOULD break the equality!
    assert lhs != spow_shifted(u_r5, Tl, abs(Tl) + 1)
    print(f"  [PASS] Signed digits l={l_val}, nu={nu_val}, k={k_val} (T_l={Tl}, T_{{nu+1}}+nu*k={Enuk}):")
    print(f"         Combined Factor A * Factor B shifted quadratic identity 100% EXACT mod t0^{N_S}!")
    print(f"  [OMISSION CONFIRMED in report L105]: Factor B u_i(t0)^{{T_{{nu+1}}+nu*k}} is genuinely nontrivial & required,")
    print(f"         and DOES also decompose purely quadratically via O(g^2) precomputed bases W_{{r,s}} = [u_i(t0)^{{B^{{r+s}}}}]_{{K_S}}.")


# ==============================================================================
# TEST 5: Adversarial Audit of ALL Complexity Exponents & Strict 1-Tape Bugs!
# ==============================================================================
def test5_complexity_audit():
    print("\n=== TEST 5: Exact Complexity & Optimization Audit (Catching Frozen-alpha' & 1-Tape K_q^4 Bugs!) ===")
    s12 = math.sqrt(12.0)

    def opt_c(gamma, m_steps, rho_out=1.0, k_s_pow=0.0):
        # Minimize max(c_loc, c_pre, c_out) over alpha' > 0
        # c_loc = gamma + 3*ks + a/2, ks = max(1/a, gamma/m_steps), kq = gamma + ks
        # c_pre = max(3*gamma/m_steps, 1.5*gamma/m_steps + ks)
        # c_out = max(k_s_pow * ks, rho_out * kq)
        best = 1e9
        best_a = None
        for i in range(1, 20000):
            a = 0.1 + 0.0005 * i
            ks = max(1.0 / a, gamma / m_steps)
            kq = gamma + ks
            c_loc = gamma + 3.0 * ks + 0.5 * a
            c_pre = max(3.0 * gamma / m_steps, 1.5 * (gamma / m_steps) + ks)
            c_out = max(k_s_pow * ks, rho_out * kq)
            tot = max(c_loc, c_pre, c_out)
            if tot < best:
                best = tot
                best_a = a
        return best, best_a

    def find_gamma_max(m_steps, rho_out, k_s_pow):
        lo, hi = 0.0, 2.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if opt_c(mid, m_steps, rho_out, k_s_pow)[0] < s12:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    cases = [
        ("m=1, RAM (rho_out=1.0)", 1, 1.0, 0.0, (math.sqrt(3) + 1) / 4),
        ("m=1, rho_out=2.5", 1, 2.5, 0.0, (math.sqrt(3) + 1) / 4),
        ("m=1, Newton 1-tape (5*K_S, 3*K_q)", 1, 3.0, 5.0, 1.0 / math.sqrt(3)),
        ("m=1, Literal cost.tex L29 1-tape (5*K_S, 4*K_q)", 1, 4.0, 5.0, math.sqrt(3) / 4),
        ("m=2, RAM (rho_out=1.0)", 2, 1.0, 0.0, (2 * math.sqrt(3) + math.sqrt(2)) / 5),
        ("m=3, RAM (rho_out=2.0)", 3, 2.0, 0.0, math.sqrt(12) - math.sqrt(6)),
        ("m=3, rho_out=2.5 [REPORT L19 CLAIMED 0.9774!]", 3, 2.5, 0.0, (5 * math.sqrt(3) + math.sqrt(2)) / 10),
        ("m=3, Newton 1-tape (5*K_S, 3*K_q) [REPORT L123 CLAIMED 0.74645!]", 3, 3.0, 5.0, math.sqrt(3) / 2),
        ("m=3, Literal cost.tex L29 1-tape (5*K_S, 4*K_q)", 3, 4.0, 5.0, (math.sqrt(3) + math.sqrt(11)) / 8),
    ]
    for name, m, rho, ksp, exact in cases:
        gmax = find_gamma_max(m, rho, ksp)
        c_at, a_at = opt_c(gmax, m, rho, ksp)
        assert abs(gmax - exact) < 2e-4, f"{name}: num {gmax:.5f} != exact {exact:.5f}"
        print(f"  {name:66s} => gamma_max = {gmax:.5f} (exact {exact:.5f}, opt a'={a_at:.3f})")

    # Check report L123 specific table entries for m=3, strict 1-tape (5*K_S, 3*K_q):
    print("\n  Comparing Report L123 table (m=3, 3*K_q) vs TRUE alpha'-optimized values:")
    reported = {0.40: 2.8495, 0.68: 3.2647, 0.95: 4.0747, 1.00: 4.2247}
    for g, rep in reported.items():
        c_true, a_true = opt_c(g, 3, 3.0, 5.0)
        c_frozen = max(math.sqrt(6) + g, 3.0 * (g + 1.0 / math.sqrt(6)))
        print(f"    gamma={g:.2f}: reported={rep:.4f} (== frozen a'=sqrt(6): {c_frozen:.4f}) vs TRUE opt={c_true:.4f} (at a'={a_true:.3f})")
        assert abs(rep - c_frozen) < 1e-3
        if g >= 0.68:
            assert c_true < rep - 0.1, "Expected frozen-alpha' suboptimality!"


# ==============================================================================
# TEST 6: Edge Case B = 1 in Theorem 1 & Fresh Prime p = 13 Dwork Check
# ==============================================================================
def test6_edge_cases():
    print("\n=== TEST 6: Theorem 1 B=1 Edge Case & Independent Dwork p=13 Valuation Check ===")
    # Check deg_S(Delta) at B = 1 on tate.tex eq. (16): a1=1-S, a4=A*S, a6=S+(B-1)*S^2
    p = 101
    A, B = 7, 1
    N_S = 20
    sr, t_S, S_t, g_t, _, _ = build_tate_family(p, A, B, N_S)
    Lam = tate_Lambda_monomial(p, 1, N_S)
    Lam8 = sr.pow(Lam, 8, N_S)
    Del_t = [0] + Lam8[:-1]
    Del_S = sr.compose(sr.mul(sr.pow(g_t, 12, N_S), Del_t, N_S), t_S, N_S)
    deg_Del = max(i for i, c in enumerate(Del_S) if c)
    print(f"  At B=1 (non-generic): deg_S(Delta(E_S)) drops from 8 to {deg_Del} (confirms 'generic E_S' hypothesis in Thm 1 is necessary!)")
    assert deg_Del < 8

    # Independent Dwork Theta_D(X) = exp(pi*(X - X^p)) exact p-adic valuation check at fresh prime p = 13:
    # Write Theta_D(X) = sum_{k>=0} c_k X^k where c_k = pi^k * b_k, b_k in Q.
    # Exact recurrence for c_k = pi^k * b_k of Theta_D(X) = exp(pi*(X - X^p)) with pi^{p-1} = -p:
    #   d/dX Theta_D = pi*(1 - p X^{p-1}) Theta_D => k*pi^k*b_k = pi^k*b_{k-1} - p*pi^{k-p+1}*b_{k-p}
    #   Since p * pi^{1-p} = p / (-p) = -1, this simplifies to k * b_k = b_{k-1} + b_{k-p}!
    from fractions import Fraction
    for pp in [5, 7, 11, 13]:
        Kmax = 6 * pp
        b = [Fraction(0)] * (Kmax + 1)
        b[0] = Fraction(1)
        for k in range(1, Kmax + 1):
            val = b[k - 1]
            if k >= pp:
                val += b[k - pp]
            b[k] = val / k

        def vp_frac(fr):
            if fr == 0:
                return 10 ** 9
            num, den = abs(fr.numerator), fr.denominator
            v = 0
            while num % pp == 0:
                num //= pp
                v += 1
            while den % pp == 0:
                den //= pp
                v -= 1
            return v

        # v_p(c_k) = k/(p-1) + v_p(b_k)
        # Need max k such that v_p(c_k) < m
        last_lt = {}
        for m in [1, 2, 3]:
            last_k = max(k for k in range(Kmax + 1) if k + (pp - 1) * vp_frac(b[k]) < m * (pp - 1))
            last_lt[m] = last_k
        print(f"  Dwork Theta_D(X) exact last deg with v_p < m at p={pp:2d}: {last_lt}")
        if pp == 5:
            assert last_lt == {1: 3, 2: 7, 3: 11}
        elif pp == 7:
            assert last_lt == {1: 5, 2: 10, 3: 17}
        elif pp == 11:
            assert last_lt == {1: 9, 2: 19, 3: 29}


if __name__ == "__main__":
    test1_appell_lerch_both_cusps()
    test2_rank2_cm_gate_X05()
    test3_velu_invariants_degree_audit()
    test4_multistep_unit_powers_and_rank2()
    test5_complexity_audit()
    test6_edge_cases()
    print("\nALL ADVERSARIAL AUDIT CHECKS COMPLETED SUCCESSFULLY!")
