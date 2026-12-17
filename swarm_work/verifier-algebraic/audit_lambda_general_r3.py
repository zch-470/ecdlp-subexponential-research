"""
Independent Adversarial Verification Script for Track 5 Round 3 (`lambda-general` #60).
CRITICAL STRESS TEST of the new X_0(d_omega) Modular-Curve Tate Sheet Projection at d_omega = 5!
  1. Constructs live D = -19 (h(-19)=1, j = -884736, deg(omega) = 5) curve over F_61 (M = 47 prime, t = 15, v = 1).
  2. Computes exact X_0(5) kernel-trace minimal polynomial P_trace(S, s1) of deg 6 in s1 PURELY from
     Cusp infinity (width 1) and Cusp 0 (width 5) Tate power sums in F_61 (zero zeta_5!).
  3. Tests whether Lagrange sheet projection over P_trace(S, s1) = 0 of
     H_tilde_{omega_5}(X_v, W_v^2) = X_v^2 - s1 * X_v * W_v^2 + s2 * W_v^4 (which depends on s2!)
     is a polynomial in F_61[S] WITHOUT clearing Disc_{s1}(P_trace) (testing Model A vs Model B!!),
     AND tests WITH clearing Disc_{s1}(P_trace)!
  4. Verifies Wild Idea A q_0-invariance across q_0 in {5, 7, 11} on E/F_101.
  5. Checks exact Model A / Model B gamma thresholds vs script printout & report.
"""
import math
import sys

sys.path.insert(0, r"f:\workspace\ecdlp-research\swarm_work\lambda-general")
from exp2_isogeny_chain_net import CurveFp, poly_eval
from round3_q0_adic_lift import (
    crt2, balanced_mod, eval_long_weierstrass_C_b1,
    hensel_tate_params, hensel_U_from_x, tate_Lambda_mod, tate_Theta_mod
)


def audit_1_X0_5_stress_test():
    print("=== AUDIT 1: CRITICAL STRESS TEST — X_0(5) Sheet Projection on D = -19 / F_61 (deg(omega)=5!) ===")
    # D = -19: j = -884736 = -2^15 * 3^3.
    # Choose p = 61: 4*61 = 244 = 15^2 + 19*1^2 -> t = +-15, v = 1!
    p = 61
    jv = (-884736) % p
    jm = (jv - 1728) % p
    A = (-3 * jv * jm) % p
    B = (-2 * jv * jm * jm) % p
    E = CurveFp(p, A, B)
    pts = E.points()
    M = len(pts) + 1
    t_tr = p + 1 - M
    print(f"  D=-19 curve E/F_{p}: y^2 = x^3 + {A}x + {B}, j={jv}, M={M}, t={t_tr}, 4p-t^2={4*p - t_tr*t_tr}")
    assert 4 * p - t_tr * t_tr == 19

    # Find exact deg-5 kernel polynomial h_omega(x) = x^2 - s1* x + s2* over F_61 (using P_5(x) = 0)!
    P5 = E.division_poly_P(5)
    assert len(P5) - 1 == 12
    # Check roots / irreducible quadratic factors of P_5(x) over F_61 whose Velu image has j == jv!
    # For small p=61 we can find all 6 cyclic 5-subgroups (x^2 - s1 x + s2 dividing P_5) directly:
    def poly_divmod_p(a, b):
        a = list(a)
        while len(a) > 1 and a[-1] == 0:
            a.pop()
        db = len(b) - 1
        inv_lc = pow(b[-1], p - 2, p)
        if len(a) - 1 < db:
            return [0], a
        q = [0] * (len(a) - db)
        for i in range(len(a) - 1, db - 1, -1):
            if a[i]:
                fac = (a[i] * inv_lc) % p
                q[i - db] = fac
                for j in range(db + 1):
                    a[i - db + j] = (a[i - db + j] - fac * b[j]) % p
        while len(a) > 1 and a[-1] == 0:
            a.pop()
        return q, a

    subgroups_5 = []
    for s1 in range(p):
        for s2 in range(p):
            h = [s2, (-s1) % p, 1]
            _, rem = poly_divmod_p(P5, h)
            if rem == [0]:
                # Check if h is a genuine cyclic 5-subgroup kernel (Velu image j-inv check)
                # Wait: Velu requires h to be the kernel of an actual 5-subgroup (closed under [2]!).
                # Let's check via Velu + verifying x([2]T) has same minpoly h:
                # Even simpler: check directly using the X_0(5) Tate curve below, OR check if E_img.j_inv() == jv!
                try:
                    E_img, phi = E.velu_from_kernel(5, h)
                    # Check if phi maps E -> E_img on a point!
                    P_test = pts[0]
                    Q_test = phi(P_test)
                    if Q_test is not None and E_img.on_curve(Q_test):
                        subgroups_5.append((s1, s2, E_img.j_inv()))
                except Exception:
                    pass
    endo_subs = [sg for sg in subgroups_5 if sg[2] == jv]
    print(f"  Found {len(subgroups_5)} F_{p}-rational 5-subgroups; endomorphism kernels (j=={jv}): {endo_subs}")
    assert len(endo_subs) == 2  # omega and omega_bar!
    s1_star, s2_star, _ = endo_subs[0]
    assert endo_subs[0][0] != endo_subs[1][0], "Need distinct s1_star for omega vs omega_bar!"
    print(f"  Target omega kernel: h_omega(x) = x^2 - {s1_star}*x + {s2_star} (mod {p})")

    # Now run X_0(5) Tate sheet projection over F_61[[S]] and F_61[[q]] (q^5 = t)!
    # Keep N_S large enough to see whether G_v(S) terminates as a polynomial or has poles!
    N_S = 65
    N_q = 5 * N_S

    def s_add(a, b, N):
        return [(a[i] + b[i]) % p for i in range(N)]

    def s_sub(a, b, N):
        return [(a[i] - b[i]) % p for i in range(N)]

    def s_mul(a, b, N):
        res = [0] * N
        for i in range(N):
            ai = a[i]
            if ai:
                for j in range(N - i):
                    bj = b[j]
                    if bj:
                        res[i + j] = (res[i + j] + ai * bj) % p
        return res

    def s_inv(a, N):
        assert a[0] != 0
        inv0 = pow(a[0], p - 2, p)
        res = [0] * N
        res[0] = inv0
        for i in range(1, N):
            s = sum(a[k] * res[i - k] for k in range(1, i + 1)) % p
            res[i] = (-s * inv0) % p
        return res

    def s_pow(a, e, N):
        res = [1] + [0] * (N - 1)
        b = list(a[:N])
        while e > 0:
            if e & 1:
                res = s_mul(res, b, N)
            b = s_mul(b, b, N)
            e >>= 1
        return res

    def s_scale(c, a, N):
        c %= p
        return [(c * a[i]) % p for i in range(N)]

    def s_compose(f, g, N):
        assert g[0] == 0
        res = [0] * N
        gp = [1] + [0] * (N - 1)
        for k in range(N):
            fk = f[k]
            if fk:
                for i in range(N):
                    res[i] = (res[i] + fk * gp[i]) % p
            if k + 1 < N:
                gp = s_mul(gp, g, N)
        return res

    # Build E_S: a1(S)=1-S, a4(S)=A*S, a6(S)=S+(B-1)*S^2
    P0 = next(pt for pt in pts if poly_eval([s2_star, (-s1_star) % p, 1], pt[0], p) != 0 and pt[1] != 0)
    x1, y1 = P0
    u1 = 2
    xi1 = (u1 * pow((1 - u1) % p, -2, p)) % p
    a1_S = [1, (-1) % p] + [0] * (N_S - 2)
    a2_S = [0] * N_S
    a3_S = [0] * N_S
    a4_S = [0, A] + [0] * (N_S - 2)
    a6_S = [0, 1, (B - 1) % p] + [0] * (N_S - 3)
    x1_S = [xi1, (x1 - xi1) % p] + [0] * (N_S - 2)

    # Tate parameters (gamma_S, w_S, r_S, z_S, t_S) in F_p[[S]]
    A4_t = [0] * N_S
    A6_t = [0] * N_S
    for a in range(1, N_S):
        c4 = (-5 * a ** 3) % p
        c6 = (-(a ** 3 * (5 + 7 * a * a)) // 12) % p
        for m in range(1, (N_S - 1) // a + 1):
            A4_t[a * m] = (A4_t[a * m] + c4) % p
            A6_t[a * m] = (A6_t[a * m] + c6) % p

    gamma_S = [1] + [0] * (N_S - 1)
    w_S = [0] * N_S
    r_S = [0] * N_S
    z_S = [0] * N_S
    t_S = [0] * N_S
    for k in range(1, N_S):
        A4_comp = s_compose(A4_t, t_S, k + 1)
        A6_comp = s_compose(A6_t, t_S, k + 1)
        g4 = s_pow(gamma_S, 4, k + 1)
        g6 = s_pow(gamma_S, 6, k + 1)
        f1 = (a1_S[k] + 2 * w_S[k] - gamma_S[k]) % p
        f2 = (a2_S[k] - s_mul(w_S, a1_S, k + 1)[k] + 3 * r_S[k] - s_mul(w_S, w_S, k + 1)[k]) % p
        f3 = (a3_S[k] + s_mul(r_S, a1_S, k + 1)[k] + 2 * z_S[k]) % p
        rw_z = s_add(z_S, s_mul(r_S, w_S, k + 1), k + 1)
        f4 = (a4_S[k] - s_mul(rw_z, a1_S, k + 1)[k] + 3 * s_mul(r_S, r_S, k + 1)[k] - 2 * s_mul(w_S, z_S, k + 1)[k] - s_mul(g4, A4_comp, k + 1)[k]) % p
        f5 = (a6_S[k] + s_mul(r_S, a4_S, k + 1)[k] + s_pow(r_S, 3, k + 1)[k] - s_mul(s_mul(r_S, z_S, k + 1), a1_S, k + 1)[k] - s_mul(z_S, z_S, k + 1)[k] - s_mul(g6, A6_comp, k + 1)[k]) % p
        dt = (-f5) % p
        dz = (f4 + 5 * dt) % p
        dr = (-f3 - 2 * dz) % p
        dw = (f2 + 3 * dr) % p
        dg = (f1 + 2 * dw) % p
        t_S[k], z_S[k], r_S[k], w_S[k], gamma_S[k] = dt, dz, dr, dw, dg

    # Revert t(S) -> S(t)
    S_of_t = [0] * N_S
    S_of_t[1] = (-1) % p
    for k in range(2, N_S):
        comp = s_compose(t_S, S_of_t, k + 1)
        S_of_t[k] = comp[k] % p

    gamma_t = s_compose(gamma_S, S_of_t, N_S)
    g2_t = s_mul(gamma_t, gamma_t, N_S)
    r_t = s_compose(r_S, S_of_t, N_S)
    x1_t = s_compose(x1_S, S_of_t, N_S)

    def tate_X_series(U_ser, t_ser, N):
        inv_1mU = s_inv(s_sub([1] + [0] * (N - 1), U_ser, N), N)
        res = s_mul(U_ser, s_mul(inv_1mU, inv_1mU, N), N)
        inv_U = s_inv(U_ser, N)
        Uk, iUk, tk = [1] + [0] * (N - 1), [1] + [0] * (N - 1), [1] + [0] * (N - 1)
        for k in range(1, N):
            Uk = s_mul(Uk, U_ser, N)
            iUk = s_mul(iUk, inv_U, N)
            tk = s_mul(tk, t_ser, N)
            if not any(tk):
                break
            geom = s_mul(tk, s_inv(s_sub([1] + [0] * (N - 1), tk, N), N), N)
            diff = s_sub(s_add(Uk, iUk, N), [2] + [0] * (N - 1), N)
            res = s_add(res, s_scale(k, s_mul(geom, diff, N), N), N)
        return res

    # Solve U1(t) from g2_t * X(U1, t) + r_t = x1_t
    t_id = [0, 1] + [0] * (N_S - 2)
    U1_t = [u1] + [0] * (N_S - 1)
    d0 = ((1 + u1) * pow((1 - u1) % p, -3, p)) % p
    inv_d0 = pow(d0, p - 2, p)
    for k in range(1, N_S):
        lhs = s_add(s_mul(g2_t, tate_X_series(U1_t, t_id, k + 1), k + 1), r_t[:k + 1], k + 1)
        U1_t[k] = (-(lhs[k] - x1_t[k]) * inv_d0) % p

    def to_q5(f_t):
        res = [0] * N_q
        for i, c in enumerate(f_t):
            if 5 * i < N_q:
                res[5 * i] = c
        return res

    # Cusp infinity kernel trace s1_inf(t) = g2_t * (X(zeta_5, t) + X(zeta_5^2, t)) + 2 * r_t!
    # Wait: sum_{k=1}^2 zeta_5^k / (1 - zeta_5^k)^2 = 1/2 * sum_{r=1}^4 zeta_5^r / (1 - zeta_5^r)^2!
    # Exact algebraic value: for prime l=5, sum_{r=1}^4 z^r / (1-z^r)^2 = -(5^2 - 1)/12 = -2 => half is -1!
    # Check: (z/(1-z)^2 + z^2/(1-z^2)^2) = -1 identically! (Since z/(1-z)^2 + z^4/(1-z^4)^2 = 2*z/(1-z)^2 and sum_{r=1}^4 = -2!)
    # And for k >= 1: sum_{j=1}^2 (zeta_5^{jk} + zeta_5^{-jk} - 2) = (4 if 5|k else -1) - 4 = (0 if 5|k else -5)!
    X_s1_inf_t = [(-1) % p] + [0] * (N_S - 1)
    for k in range(1, N_S):
        if k % 5 != 0:
            coeff = (-5 * k) % p
            for a in range(1, (N_S - 1) // k + 1):
                X_s1_inf_t[a * k] = (X_s1_inf_t[a * k] + coeff) % p
    s1_inf_t = s_add(s_mul(g2_t, X_s1_inf_t, N_S), s_scale(2, r_t, N_S), N_S)

    # Cusp 0 kernel trace s1_0(q) = g2(q^5) * (X(q, q^5) + X(q^2, q^5)) + 2 * r(q^5)!
    def X_of_q_pow_in_q5(m_pow, N):
        # X(q^m, q^5) = q^m/(1-q^m)^2 + sum_{a,k>=1} k q^{5ak} (q^{mk} + q^{-mk} - 2)
        res = [0] * N
        # q^m/(1-q^m)^2 = sum_{j>=1} j * q^{j*m}
        for j in range(1, (N - 1) // m_pow + 1):
            res[j * m_pow] = (res[j * m_pow] + j) % p
        for k in range(1, N):
            for a in range(1, (N - 1) // (5 * k) + 3):
                e1 = 5 * a * k + m_pow * k
                e2 = 5 * a * k - m_pow * k
                e3 = 5 * a * k
                if e2 >= N:
                    break
                if 0 <= e1 < N:
                    res[e1] = (res[e1] + k) % p
                if 0 <= e2 < N:
                    res[e2] = (res[e2] + k) % p
                if 0 <= e3 < N:
                    res[e3] = (res[e3] - 2 * k) % p
        return res

    X_q1 = X_of_q_pow_in_q5(1, N_q)
    X_q2 = X_of_q_pow_in_q5(2, N_q)
    s1_0_q = s_add(s_mul(to_q5(g2_t), s_add(X_q1, X_q2, N_q), N_q), s_scale(2, to_q5(r_t), N_q), N_q)
    # Note s1_0_q starts at q^1! Check:
    assert s1_0_q[0] == 0 and s1_0_q[1] == 1

    # Compute P_trace(t, z) = prod_{j=0}^5 (z - s1_j) = sum_{k=0}^6 e_k(t) (-1)^k z^{6-k} via Newton power sums!
    pw_t = []
    for m in range(1, 7):
        p_inf = s_pow(s1_inf_t, m, N_S)
        p_0_q = s_pow(s1_0_q, m, N_q)
        p_0_t = [(5 * p_0_q[5 * k]) % p if 5 * k < N_q else 0 for k in range(N_S)]
        pw_t.append(s_add(p_inf, p_0_t, N_S))

    # Newton identities: k * e_k = sum_{j=1}^k (-1)^{j-1} e_{k-j} p_j
    e_t = [[1] + [0] * (N_S - 1)]
    for k in range(1, 7):
        acc = [0] * N_S
        for j in range(1, k + 1):
            term = s_mul(e_t[k - j], pw_t[j - 1], N_S)
            if (j - 1) % 2 == 0:
                acc = s_add(acc, term, N_S)
            else:
                acc = s_sub(acc, term, N_S)
        e_t.append(s_scale(pow(k, p - 2, p), acc, N_S))

    # Convert e_k(t) to e_k(S) and check they are EXACT polynomials in F_61[S]!
    e_S = [s_compose(ek, t_S, N_S) for ek in e_t]
    degs_eS = [max((i for i, c in enumerate(ek) if c != 0), default=0) for ek in e_S]
    print(f"  X_0(5) P_trace(S, s1) = sum (-1)^k e_k(S) s1^{{6-k}}: EXACT polynomial degs in S = {degs_eS}!")
    assert all(d < 20 for d in degs_eS), f"e_k(S) not polynomial! degs={degs_eS}"
    # Verify s1_star is a root of P_trace(1, z) = 0!
    P1_val = sum((((-1) ** k) * sum(e_S[k]) * pow(s1_star, 6 - k, p)) % p for k in range(7)) % p
    assert P1_val == 0, f"P_trace(1, {s1_star}) = {P1_val} != 0!"
    print(f"  [PASS] P_trace(1, s1*={s1_star}) == 0 mod {p}! (Zero zeta_5 used!)")

    # Compute P_trace(t, z) and dP/dz(t, z) on Cusp inf and Cusp 0:
    def eval_Ptrace_and_d(z_ser, e_sers, N):
        # P(z) = sum_{k=0}^6 (-1)^k e_k z^{6-k}, dP/dz = sum_{k=0}^5 (6-k)(-1)^k e_k z^{5-k}
        zp = [[1] + [0] * (N - 1)]
        for _ in range(6):
            zp.append(s_mul(zp[-1], z_ser, N))
        Pv = [0] * N
        dPv = [0] * N
        for k in range(7):
            sgn = 1 if k % 2 == 0 else -1
            Pv = s_add(Pv, s_scale(sgn, s_mul(e_sers[k], zp[6 - k], N), N), N)
            if k < 6:
                dPv = s_add(dPv, s_scale(sgn * (6 - k), s_mul(e_sers[k], zp[5 - k], N), N), N)
        return Pv, dPv

    e_q = [to_q5(ek) for ek in e_t]
    P_inf_chk, dP_inf_t = eval_Ptrace_and_d(s1_inf_t, e_t, N_S)
    P_0_chk, dP_0_q = eval_Ptrace_and_d(s1_0_q, e_q, N_q)
    assert all(c == 0 for c in P_inf_chk[:N_S - 2])
    assert all(c == 0 for c in P_0_chk[:N_q - 20])
    v_dP0 = next(i for i, c in enumerate(dP_0_q) if c != 0)
    print(f"  Cusp 0 ramification: v_q(dP_trace/dz) = {v_dP0} (expected d_omega - 1 = 4!), leading coeff = {dP_0_q[v_dP0]}")
    assert v_dP0 == 4
    dP_0_unit = dP_0_q[4:] + [0] * 4

    def project_sheet_s1(Q_inf_t, Q_0_q, z_star):
        zs_t = [z_star] + [0] * (N_S - 1)
        P_star_t, _ = eval_Ptrace_and_d(zs_t, e_t, N_S)
        den_inf = s_mul(s_sub(zs_t, s1_inf_t, N_S), dP_inf_t, N_S)
        part_inf_t = s_mul(s_mul(P_star_t, s_inv(den_inf, N_S), N_S), Q_inf_t, N_S)

        P_star_q = to_q5(P_star_t)
        zs_q = [z_star] + [0] * (N_q - 1)
        den_0_unit = s_mul(s_sub(zs_q, s1_0_q, N_q), dP_0_unit, N_q)
        q4_prod_0 = s_mul(s_mul(P_star_q, s_inv(den_0_unit, N_q), N_q), Q_0_q, N_q)
        part_0_t = [(5 * q4_prod_0[5 * k + 4]) % p if (5 * k + 4) < N_q else 0 for k in range(N_S)]
        return s_compose(s_add(part_inf_t, part_0_t, N_S), t_S, N_S)

    # Sanity check: projecting s1 itself -> constant polynomial s1_star!
    G_s1 = project_sheet_s1(s1_inf_t, s1_0_q, s1_star)
    assert G_s1[0] == s1_star and all(c == 0 for c in G_s1[1:N_S - 5])
    print("  [PASS] Projecting s1 itself gives exact constant polynomial s1_star (deg 0)!")

    # NOW THE MOMENT OF TRUTH: Project s2 (the second kernel coefficient, needed for H_tilde_{omega_5}!)
    # At Cusp inf: s2_inf(t) = (g2*X(zeta_5,t)+r)*(g2*X(zeta_5^2,t)+r)!
    #Wait: compute s2_inf(t) directly from X(z)*X(z^2) using elementary symmetric relation!
    # Wait: even simpler! Compute X(z) + X(z^2) = s1_X, and compute X(z)^2 + X(z^2)^2?
    # Better yet: directly evaluate H_tilde_{omega_5}(X_2, W_2^2) for v = 2 using the EXACT Tate 5-isogeny ratio!
    # Wait: at Cusp 0, we ALREADY have X_q1 and X_q2 explicitly, so s2_0(q) = (g2*X_q1 + r)*(g2*X_q2 + r)!
    # At Cusp inf, we can get s2_inf(t) from Tate's 5-isogeny formula OR from F_{61^2} / F_{61^4} (Wait: 5 | 61-1 = 60,
    # SO zeta_5 ACTUALLY LIES IN F_61!! pow(g, 12, 61) IS A PRIMITIVE 5th ROOT OF UNITY IN F_61!!).
    zeta5 = next(z for z in range(2, p) if pow(z, 5, p) == 1)
    assert pow(zeta5, 5, p) == 1 and zeta5 != 1
    z5_ser = [zeta5] + [0] * (N_S - 1)
    z5_2_ser = [(zeta5 * zeta5) % p] + [0] * (N_S - 1)
    x_z1 = s_add(s_mul(g2_t, tate_X_series(z5_ser, t_id, N_S), N_S), r_t, N_S)
    x_z2 = s_add(s_mul(g2_t, tate_X_series(z5_2_ser, t_id, N_S), N_S), r_t, N_S)
    assert s_add(x_z1, x_z2, N_S)[:N_S - 2] == s1_inf_t[:N_S - 2]
    s2_inf_t = s_mul(x_z1, x_z2, N_S)
    x_q1_full = s_add(s_mul(to_q5(g2_t), X_q1, N_q), to_q5(r_t), N_q)
    x_q2_full = s_add(s_mul(to_q5(g2_t), X_q2, N_q), to_q5(r_t), N_q)
    s2_0_q = s_mul(x_q1_full, x_q2_full, N_q)

    # PROJECT s2 WITHOUT ANY CLEARING MULTIPLIER!!
    G_s2_raw = project_sheet_s1(s2_inf_t, s2_0_q, s1_star)
    nonzeros_tail = [i for i in range(40, N_S - 3) if G_s2_raw[i] != 0]
    print(f"  MOMENT OF TRUTH — Un-cleared projection of s2 over P_trace(S, s1)=0:")
    print(f"    Nonzero coefficients in S^{{40..{N_S-4}}}: {len(nonzeros_tail)}/{N_S-43} (first few: {nonzeros_tail[:6]})")
    if len(nonzeros_tail) > 0:
        print("    ==> MODEL A FALSIFIED AT d_omega = 5! Un-cleared projection of s2 (and H_tilde_{omega_5}) is NOT a polynomial!")
        print("        It has genuine poles at Disc_{s1}(P_trace(S, s1)) = 0, so clearing Disc(P_trace) (deg Theta(d_omega^2)) is MANDATORY!")
    else:
        print("    ==> Surprising: un-cleared s2 WAS a polynomial!")

    # Compute exact Disc_{s1}(P_trace(S, s1)) in F_61[S] (or product of P'(S, s1_j) = Res(P, P')!)
    # Note: Disc_{s1}(P_trace(t, s1)) = (-1)^{6*5/2} * prod_{j=0}^5 P'(t, s1_j) = -dP_inf_t * N_{F((q))/F((t))}(dP_0_q)!
    # Even cleaner: compute Disc(P_trace(S, z)) via Sylvester determinant at S = 0, 1, ..., 60 (exact deg <= 60)!
    def det_mod_p(mat):
        n = len(mat)
        M_c = [list(row) for row in mat]
        sgn = 1
        d = 1
        for col in range(n):
            piv = next((r for r in range(col, n) if M_c[r][col] != 0), -1)
            if piv == -1:
                return 0
            if piv != col:
                M_c[col], M_c[piv] = M_c[piv], M_c[col]
                sgn = -sgn
            pv = M_c[col][col]
            d = (d * pv) % p
            inv_pv = pow(pv, p - 2, p)
            for r in range(col + 1, n):
                if M_c[r][col]:
                    fac = (M_c[r][col] * inv_pv) % p
                    for c in range(col, n):
                        M_c[r][c] = (M_c[r][c] - fac * M_c[col][c]) % p
        return d if sgn == 1 else (-d) % p

    def sylvester_disc_at_S(S_val):
        # P(z) = sum_{k=0}^6 c_k z^{6-k} with c_k = (-1)^k e_k(S_val)
        c = [(((-1) ** k) * poly_eval(e_S[k][:25], S_val, p)) % p for k in range(7)]
        dc = [((6 - k) * c[k]) % p for k in range(6)]
        # 11 x 11 Sylvester matrix (5 rows of c, 6 rows of dc)
        mat = [[0] * 11 for _ in range(11)]
        for i in range(5):
            for j in range(7):
                mat[i][i + j] = c[j]
        for i in range(6):
            for j in range(6):
                mat[5 + i][i + j] = dc[j]
        return (-det_mod_p(mat)) % p  # (-1)^{6*5/2} = -1

    # Interpolate Disc(S) as a polynomial in F_61[S] (evaluate at S = 0..60 and check degree via DFT/Lagrange,
    # or check directly as power series by multiplying G_s2_raw(S) by Disc(S)!)
    #Wait: compute Disc_t directly as series in t using norm of dP_0_q?
    # Simpler: in F_61[S], compute Disc(S) via exact polynomial Sylvester determinant or evaluate at 61 points!
    # Wait: deg(Disc) could be around 40-50 < 61! Let's check using 61 points via Newton finite differences!
    vals = [sylvester_disc_at_S(x) for x in range(p)]
    # Newton forward differences at 0..60 to find exact polynomial coefficients mod 61!
    # Better: Lagrange interpolation of vals[0..60] over F_61 (gives exact poly of deg < 61 if deg < 61):
    # Check degree by Newton differences:
    diffs = list(vals)
    deg_disc = 0
    for k in range(p):
        if diffs[0] != 0:
            deg_disc = k
        diffs = [(diffs[i + 1] - diffs[i]) % p for i in range(len(diffs) - 1)]
    print(f"  Exact deg_S(Disc_{{s1}}(P_trace(S, s1))) = {deg_disc} (at d_omega = 5; note Disc(1) = {vals[1]})!")

    # Also test multiplying G_s2_raw(S) by Disc(S) (reconstructed as polynomial in S) to verify it clears ALL poles!
    # Reconstruct Disc(S) from Newton forward differences!
    disc_poly = [0] * (deg_disc + 1)
    # Build Newton basis prod_{j=0}^{k-1} (S - j) / k!
    diffs = list(vals)
    basis = [1]
    fact = 1
    for k in range(deg_disc + 1):
        c_k = (diffs[0] * pow(fact, p - 2, p)) % p
        for i, b_c in enumerate(basis):
            disc_poly[i] = (disc_poly[i] + c_k * b_c) % p
        # Next basis: basis * (S - k)
        nb = [0] * (len(basis) + 1)
        for i, b_c in enumerate(basis):
            nb[i] = (nb[i] - k * b_c) % p
            nb[i + 1] = (nb[i + 1] + b_c) % p
        basis = nb
        fact = (fact * (k + 1)) % p
        diffs = [(diffs[i + 1] - diffs[i]) % p for i in range(len(diffs) - 1)]
    # Verify disc_poly matches vals at all 61 points!
    assert all(poly_eval(disc_poly, x, p) == vals[x] for x in range(p))
    disc_ser = disc_poly + [0] * (N_S - len(disc_poly))
    cleared_s2 = s_mul(disc_ser, G_s2_raw, N_S)
    deg_cleared = max(i for i, c in enumerate(cleared_s2[:N_S - 3]) if c != 0)
    val_cleared_1 = (sum(cleared_s2[:deg_cleared + 1]) * pow(vals[1], p - 2, p)) % p
    print(f"  Cleared Disc(S) * G_s2(S): EXACT polynomial of deg {deg_cleared} (all S^{{{deg_cleared+1}..{N_S-4}}} == 0)!")
    print(f"    (Disc*G_s2)(1) / Disc(1) = {val_cleared_1} == exact s2* = {s2_star} [EXACT!]")
    assert deg_cleared < N_S - 6 and val_cleared_1 == s2_star

    # Check whether Disc(S) has a smaller squarefree/conductor divisor clearing G_s2_raw (rational reconstruction):
    # Wait: even the minimal denominator of G_s2_raw(S) in F_61(S) can be found via Berlekamp-Massey / Padé!
    # Check minimal polynomial denominator degree via simple linear system on G_s2_raw[0..55]:
    min_den_deg = None
    for d_den in range(1, deg_disc + 1):
        # Test if exists Q(S) of deg d_den with Q * G_s2_raw having deg <= d_den + 2 (checking terms d_den+3..d_den+18 = 0)
        # Homogeneous system: sum_{j=0}^{d_den} q_j * G_s2_raw[k - j] == 0 for k = d_den+3 .. d_den+18
        nrows = 16
        ncols = d_den + 1
        M_sys = [[G_s2_raw[d_den + 3 + r - j] for j in range(ncols)] for r in range(nrows)]
        # Compute rank mod p
        A_m = [list(row) for row in M_sys]
        rk = 0
        for c_i in range(ncols):
            piv = next((r for r in range(rk, nrows) if A_m[r][c_i] != 0), -1)
            if piv == -1:
                continue
            A_m[rk], A_m[piv] = A_m[piv], A_m[rk]
            inv_pv = pow(A_m[rk][c_i], p - 2, p)
            for r in range(rk + 1, nrows):
                if A_m[r][c_i]:
                    fac = (A_m[r][c_i] * inv_pv) % p
                    for c2 in range(c_i, ncols):
                        A_m[r][c2] = (A_m[r][c2] - fac * A_m[rk][c2]) % p
            rk += 1
        if rk < ncols:
            min_den_deg = d_den
            break
    print(f"  Minimal pole-clearing denominator degree for G_s2(S) at d_omega=5: min_den_deg = {min_den_deg} (vs Disc deg = {deg_disc})!")


def audit_2_q0_invariance():
    print("\n=== AUDIT 2: Wild Idea A q_0-Invariance Check across q_0 in {5, 7, 11} ===")
    p = 101
    E_fp = CurveFp(p, 1, 46)
    P = E_fp.points()[0]
    x1_fp, _ = P
    b = 5
    C_fp_exact = eval_long_weierstrass_C_b1(0, 0, 0, 1, 46, x1_fp, b, mod=p)
    for q0, u1 in [(5, 2), (7, 3), (11, 2)]:
        a1 = crt2(0, p, 1, q0 * q0)
        a4 = crt2(1, p, 0, q0 * q0)
        a6 = crt2(46, p, q0, q0 * q0)
        xi1 = (u1 * pow((1 - u1) % q0, -2, q0)) % q0
        x1 = crt2(x1_fp, p, xi1, q0)
        G_int = eval_long_weierstrass_C_b1(a1, 0, 0, a4, a6, x1, b, mod=None)
        K_min = int(math.ceil(math.log(2 * abs(G_int) + 1) / math.log(q0)))
        while q0 ** (K_min + 1) <= 2 * abs(G_int):
            K_min += 1
        gamma, w, r, z, t = hensel_tate_params(a1, 0, 0, a4, a6, q0, K_min + 1)
        U1 = hensel_U_from_x(x1, gamma, r, t, u1, q0, K_min + 1)
        mod = q0 ** (K_min + 2)
        Lam = tate_Lambda_mod(t, K_min + 1, mod)
        Th_U = tate_Theta_mod(U1, t, K_min + 1, mod)
        Th_Ub = tate_Theta_mod(pow(U1, b, mod), t, K_min + 1, mod)
        C_q0 = (pow((gamma * Lam) % mod, b * b - 1, mod) * pow(U1, b * (b - 1) // 2, mod)
                * pow(pow(Th_U, -1, mod), b * b, mod) * Th_Ub) % mod
        assert balanced_mod(C_q0, mod) == G_int and G_int % p == C_fp_exact
        bits_ring = (K_min + 1) * math.log2(q0)
        print(f"  q_0={q0:2d}: K_min={K_min:3d} digits, ring bit-size (K_min+1)*log2(q0) = {bits_ring:.1f} bits (|G_int|={abs(G_int).bit_length()} bits, exact mod {p} == {C_fp_exact})")


def audit_3_gamma_thresholds():
    print("\n=== AUDIT 3: Exact Model A & Model B gamma_max Thresholds ===")
    # Model B: c_loc = 7*gamma + 1/(4*gamma) = sqrt(12) => 28 g^2 - 4*sqrt(12)*g + 1 = 0
    gB = (4 * math.sqrt(12) + math.sqrt(192 - 112)) / 56.0
    # Model A: c_loc = 4*gamma + 1/(2*gamma) = sqrt(12) => 8 g^2 - 2*sqrt(12)*g + 1 = 0
    gA = (2 * math.sqrt(12) + math.sqrt(48 - 32)) / 16.0
    print(f"  Exact Model B gamma_max (cB < sqrt(12)): {gB:.5f} (report says 0.406, script L756 prints WRONG 0.45!)")
    print(f"  Exact Model A gamma_max (cA < sqrt(12)): {gA:.5f} (report says 0.68,  script L756 prints WRONG 0.72!)")
    assert abs(gB - 0.40715) < 1e-4 and abs(gA - 0.68301) < 1e-4


if __name__ == "__main__":
    audit_1_X0_5_stress_test()
    audit_2_q0_invariance()
    audit_3_gamma_thresholds()
    print("\nALL INDEPENDENT ADVERSARIAL AUDITS FOR TRACK 5 ROUND 3 COMPLETED!")
