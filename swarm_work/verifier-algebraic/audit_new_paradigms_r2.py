"""
Independent Adversarial Verification Script for Track 6 Round 2 (`new-paradigms` #41).
Tests edge cases NOT covered by the author's scripts:
  1. Large-r subfield-j root-free phi_r in char 3 (chi = -1 AND m' = 3), char 2 (chi = -1 AND m' = 3 on F_{4^3}),
     and char p > 3 untwisted with non-square b0/a0 (m' = 3, chi = -1).
  2. Full end-to-end deterministic ECDLP pipeline via phi_r cyclotomic splitting + generalized CRT
     on a NON-CYCLIC / shared-prime curve (l | gcd(N_{k1}, N_{k2}), l nmid 2m'p), PLUS deterministic
     order finding via smallest x with [x]P_k = -P_k (zero factoring!).
  3. Semaev (1998) deterministic p-torsion ECDLP via df_P/f_P over an EXTENSION FIELD F_{43^3}
     where E_0/F_43 is NOT anomalous (t1=6, #E_0=38) yet p=43 | N_3 = 2107 = 43 * 49!
  4. Direct 2D cubic oracle O_3 verification on `mode='half' x mode='half'` (untested in author's script).
  5. Explicit Artin-Schreier pole-disjointness verification on non-subfield F_{2^6} curve E_S.
"""
import cmath
import math
import sys

sys.path.insert(0, r"f:\workspace\ecdlp-research")
sys.path.insert(0, r"f:\workspace\ecdlp-research\swarm_work\new-paradigms")
from verify_analysis import Fq, EllipticCurve
from round2_extension_fields import j_invariant, curve_points, poly_gcd, poly_add, poly_mul
from round2_cubic_phases_and_non_tate import eval_2d_cubic_lattice_gaussian


def audit_1_twisted_frob_all_chars_and_chi():
    print("=== AUDIT 1: Root-free phi_r edge cases (char 2 chi=-1 & m'=3, char 3 chi=-1 & m'=3, p>3 untwisted chi=-1) ===")

    # 1a. Char 2, q = 2^6 = 4^3 (r=4, m'=3) with chi = -1 (Tr_{F_64/F_2}(a2) = 1)!
    F64 = Fq(2, [1, 1, 0, 0, 0, 0, 1])  # w^6 + w + 1 = 0
    w2 = F64.elem([0, 1, 0, 0, 0, 0])
    # F_4^* generator: w2^21 (order 3, x^4 = x)
    g4 = F64.pow(w2, 21)
    assert F64.pow(g4, 4) == g4 and g4 != F64.one
    # Find a2 in F_64 \ F_4 with Tr_{F_64/F_2}(a2) = 1!
    def tr2(K, a):
        acc = K.zero
        cur = a
        for _ in range(K.m):
            acc = K.add(acc, cur)
            cur = K.mul(cur, cur)
        return acc
    a2_odd = next(F64.pow(w2, k) for k in range(1, 63) if tr2(F64, F64.pow(w2, k)) == F64.one and F64.pow(F64.pow(w2, k), 4) != F64.pow(w2, k))
    E_c2 = EllipticCurve(F64, F64.one, a2_odd, F64.zero, F64.zero, g4)
    assert F64.pow(j_invariant(E_c2), 4) == j_invariant(E_c2)
    # r = 4 = 2^2 -> m_0 = 2 -> tau = a2 + a2^2
    tau4 = F64.add(a2_odd, F64.pow(a2_odd, 2))
    phi4 = lambda P: None if P is None else (F64.pow(P[0], 4), F64.add(F64.pow(P[1], 4), F64.mul(tau4, F64.pow(P[0], 4))))
    pts = curve_points(E_c2)
    M = len(pts) + 1
    k_lin, k_quad = 1, 1
    for P in pts:
        P1 = phi4(P)
        P2 = phi4(P1)
        P3 = phi4(P2)
        assert E_c2.on_curve(P1) and P3 == E_c2.neg(P), "phi_4^3 != -1!"
        if P1 == E_c2.neg(P):  # ker(phi_4 + 1)
            k_lin += 1
        if E_c2.add(E_c2.add(P2, E_c2.neg(P1)), P) is None:  # ker(phi_4^2 - phi_4 + 1)
            k_quad += 1
    assert k_lin * k_quad == M and k_lin > 1 and k_quad > 1 and k_quad < M
    print(f"  [PASS] char 2 (q=4^3, chi=-1): #E={M}, ker(phi_4+1)={k_lin}, ker(phi_4^2-phi_4+1)={k_quad} (exact product!)")

    # 1b. Char 2, q = 8^2 (r=8, m'=2) with chi = -1 (Tr=1 -> phi_8^2 = -1, no split)
    g8 = F64.pow(w2, 9)
    a2_tr1 = next(F64.pow(w2, k) for k in range(1, 63) if tr2(F64, F64.pow(w2, k)) == F64.one and F64.pow(F64.pow(w2, k), 8) != F64.pow(w2, k))
    E_c2_ns = EllipticCurve(F64, F64.one, a2_tr1, F64.zero, F64.zero, g8)
    tau8 = F64.add(F64.add(a2_tr1, F64.pow(a2_tr1, 2)), F64.pow(a2_tr1, 4))
    phi8 = lambda P: None if P is None else (F64.pow(P[0], 8), F64.add(F64.pow(P[1], 8), F64.mul(tau8, F64.pow(P[0], 8))))
    pts_ns = curve_points(E_c2_ns)
    for P in pts_ns:
        assert E_c2_ns.on_curve(phi8(P)) and phi8(phi8(P)) == E_c2_ns.neg(P)
    print(f"  [PASS] char 2 (q=8^2, chi=-1): #E={len(pts_ns)+1}, phi_8^2 == [-1] on all {len(pts_ns)} points!")

    # 1c. Char 3, q = 3^3 = 27 (r=3, m'=3) with chi = -1 (non-square v = a2 in F_27)
    F27 = Fq(3, [1, 2, 0, 1])  # w^3 + 2w + 1 = 0 (irreducible over F_3)
    w3 = F27.elem([0, 1, 0])
    # Pick non-square v3 in F_27 \ F_3 (v3^13 = -1)
    v3 = next(F27.pow(w3, k) for k in range(1, 26) if F27.pow(F27.pow(w3, k), 13) == F27.neg(F27.one) and F27.pow(F27.pow(w3, k), 3) != F27.pow(w3, k))
    E_c3 = EllipticCurve(F27, F27.zero, v3, F27.zero, F27.zero, F27.pow(v3, 3))  # j = -1 in F_3^*
    assert F27.pow(j_invariant(E_c3), 3) == j_invariant(E_c3)
    cx3 = F27.pow(v3, 26 - 2)  # v^{1-3} = v^{-2}
    cy3 = F27.pow(v3, (3 * (1 - 3) // 2) % 26)  # v^{-3}
    phi3 = lambda P: None if P is None else (F27.mul(cx3, F27.pow(P[0], 3)), F27.mul(cy3, F27.pow(P[1], 3)))
    pts3 = curve_points(E_c3)
    M3 = len(pts3) + 1
    k1, k2 = 1, 1
    for P in pts3:
        P1 = phi3(P)
        P2 = phi3(P1)
        P3 = phi3(P2)
        assert E_c3.on_curve(P1) and P3 == E_c3.neg(P)
        if P1 == E_c3.neg(P):
            k1 += 1
        if E_c3.add(E_c3.add(P2, E_c3.neg(P1)), P) is None:
            k2 += 1
    assert k1 * k2 == M3 and k1 > 1 and k2 > 1
    print(f"  [PASS] char 3 (q=3^3, chi=-1): #E={M3}, ker(phi_3+1)={k1}, ker(phi_3^2-phi_3+1)={k2} (exact product!)")

    # 1d. Char p=5 > 3, UNTWISTED curve over F_5 with non-square b0/a0 = 2 in F_5, m' = 3 -> chi = -1!
    F125 = Fq(5, [3, 3, 0, 1])
    E_untw = EllipticCurve(F125, F125.zero, F125.zero, F125.zero, F125.scalar(1), F125.scalar(2))
    v_det = F125.scalar(2)  # b/a = 2 (non-square in F_5, so 2^62 = -1 -> chi = -1!)
    assert F125.pow(v_det, 62) == F125.neg(F125.one)
    cx5 = F125.pow(v_det, 124 - 4)  # 2^{-4} = 1 in F_5!
    cy5 = F125.pow(v_det, (3 * (1 - 5) // 2) % 124)  # 2^{-6} = -1 in F_5!
    phi5 = lambda P: None if P is None else (F125.mul(cx5, F125.pow(P[0], 5)), F125.mul(cy5, F125.pow(P[1], 5)))
    pts5 = curve_points(E_untw)
    M5 = len(pts5) + 1
    k1, k2 = 1, 1
    for P in pts5:
        P1 = phi5(P)
        P2 = phi5(P1)
        P3 = phi5(P2)
        assert E_untw.on_curve(P1) and P3 == E_untw.neg(P)
        if P1 == E_untw.neg(P):
            k1 += 1
        if E_untw.add(E_untw.add(P2, E_untw.neg(P1)), P) is None:
            k2 += 1
    assert k1 * k2 == M5
    print(f"  [PASS] char 5 untwisted E/F_5 (b0/a0=2 non-sq, m'=3 -> chi=-1): #E={M5}, ker(phi+1)={k1}, ker(phi^2-phi+1)={k2}!")


def audit_2_end_to_end_ecdlp_noncyclic_shared_prime():
    print("\n=== AUDIT 2: End-to-End Deterministic phi_r Splitting + Generalized CRT on Non-Cyclic Shared-Prime Curve ===")
    # Take r = 19, m' = 2, chi = +1, t1 = 5: 4*19 - 25 = 51 (j != 0, 1728!).
    # N_1 = 19 + 1 - 5 = 15 = 3*5, N_2 = 19 + 1 + 5 = 25 = 5^2 => gcd(N_1, N_2) = 5 (shared odd prime 5 nmid 2*2*19)!
    # Over F_{19^2} = F_19[w]/(w^2 + 1) (19 = 3 mod 4 -> -1 is non-square mod 19!):
    F361 = Fq(19, [1, 0, 1])
    F19 = Fq(19, [0, 1])
    a0, b0 = None, None
    for aa in range(1, 19):
        for bb in range(1, 19):
            if (4 * aa**3 + 27 * bb**2) % 19 == 0:
                continue
            E0 = EllipticCurve(F19, F19.zero, F19.zero, F19.zero, F19.scalar(aa), F19.scalar(bb))
            if len(curve_points(E0)) + 1 == 15:
                a0, b0 = aa, bb
                break
        if a0 is not None:
            break
    assert a0 is not None
    # Twist by a square v = (1+w)^2 in F_{361} \ F_19 so E is NOT defined over F_19, yet j(E) in F_19 and chi = +1!
    v_sq = F361.mul(F361.elem([1, 1]), F361.elem([1, 1]))
    assert F361.pow(v_sq, 19) != v_sq
    a_c = F361.mul(F361.scalar(a0), F361.pow(v_sq, 2))
    b_c = F361.mul(F361.scalar(b0), F361.pow(v_sq, 3))
    E = EllipticCurve(F361, F361.zero, F361.zero, F361.zero, a_c, b_c)
    v_det = F361.div(b_c, a_c)
    cx = F361.pow(v_det, 360 - 18)
    cy = F361.pow(v_det, (3 * (1 - 19) // 2) % 360)
    chi = 1 if F361.pow(v_det, 180) == F361.one else -1
    assert chi == 1
    phi19 = lambda P: None if P is None else (F361.mul(cx, F361.pow(P[0], 19)), F361.mul(cy, F361.pow(P[1], 19)))

    pts = curve_points(E)
    M = len(pts) + 1
    assert M == 15 * 25 == 375  # 3 * 5^3 (NON-CYCLIC: Z/15 x Z/25!)
    # Notice gcd(375, 2*2*19) = 1 -> M' = M = 375, N_1 = 15, N_2 = 25, shared odd prime 5!
    # Pick a point P of maximal order lcm(15, 25) = 75!
    P = next(pt for pt in pts if E.mul(15, pt) is not None and E.mul(25, pt) is not None)
    true_x = 58
    Q = E.mul(true_x, P)

    # Project onto ker(phi19 - 1) via G_1 = phi19 + 1, and onto ker(phi19 + 1) via G_2 = phi19 - 1:
    P1, Q1 = E.add(phi19(P), P), E.add(phi19(Q), Q)
    P2, Q2 = E.add(phi19(P), E.neg(P)), E.add(phi19(Q), E.neg(Q))
    assert phi19(P1) == P1 and phi19(P2) == E.neg(P2)

    # Simulate v1 minimal-solution oracle on each subgroup (NO factoring of N_k!):
    def v1_min_dlog(base, target, N_ann):
        if target is None:
            return 0
        for x in range(N_ann):
            if E.mul(x, base) == target:
                return x
        raise AssertionError("No solution!")

    # Deterministic order finding via v1(P_k, -P_k) + 1:
    ord1 = 1 if P1 is None else v1_min_dlog(P1, E.neg(P1), 15) + 1
    ord2 = 1 if P2 is None else v1_min_dlog(P2, E.neg(P2), 25) + 1
    x1 = v1_min_dlog(P1, Q1, 15)
    x2 = v1_min_dlog(P2, Q2, 25)
    assert ord1 == 15 and ord2 == 25
    # Generalized CRT (handles shared prime 5 cleanly!):
    g = math.gcd(ord1, ord2)
    assert g == 5 and (x2 - x1) % g == 0
    lcm_ord = (ord1 // g) * ord2
    inv_m1 = pow(ord1 // g, -1, ord2 // g)
    x_rec = (x1 + ord1 * (((x2 - x1) // g * inv_m1) % (ord2 // g))) % lcm_ord
    assert lcm_ord == 75 and x_rec == true_x and E.mul(x_rec, P) == Q
    print(f"  [PASS] Non-cyclic E/F_{{19^2}} (#E=375=3*5^3, N1=15, N2=25, shared odd prime 5 nmid 2m'p):")
    print(f"         v1 minimal-dlog order recovery: ord(P1)={ord1}, ord(P2)={ord2}; x1={x1}, x2={x2} -> gen-CRT x={x_rec} == {true_x}!")


def audit_3_semaev_extension_field_p_torsion():
    print("\n=== AUDIT 3: Semaev (1998) Deterministic p-Torsion ECDLP over Extension Field F_{43^3} ===")
    # Pick E_0 / F_43 with trace t1 = 6 (#E_0(F_43) = 38, NOT anomalous over F_43!),
    # so over F_{43^3}, N_3 = 43^2 - 43 + 1 + 6*44 + 36 = 2107 = 43 * 49 (divisible by p=43!).
    p = 43
    F43 = Fq(p, [0, 1])
    a0, b0 = None, None
    for aa in range(1, p):
        for bb in range(1, p):
            if (4 * aa**3 + 27 * bb**2) % p == 0:
                continue
            E0 = EllipticCurve(F43, F43.zero, F43.zero, F43.zero, F43.scalar(aa), F43.scalar(bb))
            if len(curve_points(E0)) + 1 == 38:
                a0, b0 = aa, bb
                break
        if a0 is not None:
            break
    assert a0 is not None
    # Irreducible cubic over F_43: x^3 - 3 (since 3^14 mod 43 != 1)
    assert pow(3, 14, 43) != 1
    F43_3 = Fq(p, [(-3) % p, 0, 0, 1])
    E3 = EllipticCurve(F43_3, F43_3.zero, F43_3.zero, F43_3.zero, F43_3.scalar(a0), F43_3.scalar(b0))
    # Find a point of exact order p = 43 in E3(F_{43^3})!
    # Group order M = 38 * 2107 = 38 * 49 * 43 = 1862 * 43; multiply random points by 1862 to hit E3[43]!
    P = None
    for c0 in range(p):
        for c1 in range(1, p):
            x = F43_3.elem([c0, c1, 1])
            rhs = F43_3.add(F43_3.add(F43_3.pow(x, 3), F43_3.mul(E3.a4, x)), E3.a6)
            # Check quadratic residue in F_{43^3} (q = 79507 = 3 mod 4 -> sqrt = rhs^{(q+1)/4}!)
            y = F43_3.pow(rhs, (p**3 + 1) // 4)
            if F43_3.mul(y, y) == rhs:
                cand = E3.mul(1862, (x, y))
                if cand is not None:
                    assert E3.mul(p, cand) is None
                    P = cand
                    break
        if P is not None:
            break
    assert P is not None

    # Semaev (1998) algorithm: compute the logarithmic derivative c(R) = (df_R / f_R) / omega_E at an auxiliary point S
    # (or directly track the invariant differential factor in Miller's loop for f_{p, R}(S) evaluated at S + eps*t!).
    # Using dual numbers F_{43^3}[eps]/(eps^2) at an auxiliary point S = (xS, yS) with dx/omega = 2*yS, dy/omega = 3*xS^2 + a4!
    # Wait: along the invariant derivation D = (2y) d/dx + (3x^2 + a4) d/dy, D(f_R) / f_R is CONSTANT on E (independent of S)
    # and equals a group homomorphism E[p] -> (F_q, +)!!
    def dual_add(u, v): return (F43_3.add(u[0], v[0]), F43_3.add(u[1], v[1]))
    def dual_sub(u, v): return (F43_3.sub(u[0], v[0]), F43_3.sub(u[1], v[1]))
    def dual_mul(u, v): return (F43_3.mul(u[0], v[0]), F43_3.add(F43_3.mul(u[0], v[1]), F43_3.mul(u[1], v[0])))
    def dual_div(u, v):
        inv0 = F43_3.inv(v[0])
        num1 = F43_3.sub(F43_3.mul(u[1], v[0]), F43_3.mul(u[0], v[1]))
        return (F43_3.mul(u[0], inv0), F43_3.mul(num1, F43_3.mul(inv0, inv0)))

    # Pick auxiliary S in E3(F_{43^3}) NOT in <P> (e.g. a point from E0(F_43) of order dividing 38!)
    S = next((F43_3.scalar(pt[0][0]), F43_3.scalar(pt[1][0])) for pt in curve_points(E0) if pt[1] != F43.zero)
    dxS = F43_3.mul(F43_3.scalar(2), S[1])
    dyS = F43_3.add(F43_3.mul(F43_3.scalar(3), F43_3.mul(S[0], S[0])), E3.a4)
    xS_d = (S[0], dxS)
    yS_d = (S[1], dyS)

    def semaev_log(R):
        """Compute D(f_{p, R})/f_{p, R} at S via Miller's algorithm in O(log p) ops (deterministic!)."""
        # Line function l_{T1, T2}(S_d) and vertical v_{T3}(S_d)
        def eval_line_vert(T1, T2):
            if T1 is None or T2 is None:
                return (F43_3.one, F43_3.zero), (F43_3.one, F43_3.zero)
            if T1[0] == T2[0] and F43_3.add(T1[1], T2[1]) == F43_3.zero:
                # Vertical line x - x1
                return dual_sub(xS_d, (T1[0], F43_3.zero)), (F43_3.one, F43_3.zero)
            if T1 == T2:
                lam = F43_3.div(F43_3.add(F43_3.mul(F43_3.scalar(3), F43_3.mul(T1[0], T1[0])), E3.a4),
                                F43_3.mul(F43_3.scalar(2), T1[1]))
            else:
                lam = F43_3.div(F43_3.sub(T2[1], T1[1]), F43_3.sub(T2[0], T1[0]))
            x3 = F43_3.sub(F43_3.sub(F43_3.mul(lam, lam), T1[0]), T2[0])
            # l(S) = (yS - y1) - lam*(xS - x1), v(S) = xS - x3
            l_val = dual_sub(dual_sub(yS_d, (T1[1], F43_3.zero)),
                             dual_mul((lam, F43_3.zero), dual_sub(xS_d, (T1[0], F43_3.zero))))
            v_val = dual_sub(xS_d, (x3, F43_3.zero))
            return l_val, v_val

        T_cur = R
        f_d = (F43_3.one, F43_3.zero)
        bits = bin(p)[3:]  # bits after leading '1'
        for b_ch in bits:
            l_d, v_d = eval_line_vert(T_cur, T_cur)
            f_d = dual_mul(dual_mul(f_d, f_d), dual_div(l_d, v_d))
            T_cur = E3.add(T_cur, T_cur)
            if b_ch == '1':
                l_d, v_d = eval_line_vert(T_cur, R)
                if E3.add(T_cur, R) is None:
                    f_d = dual_mul(f_d, l_d)
                else:
                    f_d = dual_mul(f_d, dual_div(l_d, v_d))
                T_cur = E3.add(T_cur, R)
        assert T_cur is None
        return F43_3.div(f_d[1], f_d[0])

    cP = semaev_log(P)
    assert cP != F43_3.zero
    for secret in [1, 7, 19, 42]:
        Q = E3.mul(secret, P)
        cQ = semaev_log(Q)
        ratio = F43_3.div(cQ, cP)
        assert ratio == F43_3.scalar(secret), f"Semaev mismatch at secret={secret}: got {ratio}"
    print(f"  [PASS] Semaev (1998) df_P/f_P over F_{{43^3}} (non-anomalous E_0/F_43, t1=6, 43 | N_3=2107) recovered x in [1,7,19,42] deterministically!")


def audit_4_cubic_oracle_half_mode():
    print("\n=== AUDIT 4: Direct 2D Cubic Oracle O_3 on mode='half' x mode='half' ===")
    a0, b0 = 1, 15
    e1, sig1 = -0.5, 4.0
    e2, sig2 = -0.5, 7.5
    eps_chk = 0.5
    D_f, J_f = 6.5, 14
    f_half = []
    for j in range(-J_f, J_f):
        r = 2 * j + 1
        base = math.exp(-math.pi * r * r / (4.0 * D_f * D_f)) / (math.pi * 1j * r)
        f_half.append((r / (2.0 * D_f), base))
        f_half.append((r / (4.0 * D_f), -base))
    # Note: 56 frequencies each -> 3136 calls would take ~2s; test a 1D-shift x 1D-half (28*56 = 1568 calls) and half x half with J_f=11 (44^2=1936? Use J_f=10, D_f=5.5 -> 40^2=1600? Wait: fast!)
    D_f, J_f = 5.5, 11
    f_half = []
    for j in range(-J_f, J_f):
        r = 2 * j + 1
        base = math.exp(-math.pi * r * r / (4.0 * D_f * D_f)) / (math.pi * 1j * r)
        f_half.append((r / (2.0 * D_f), base))
        f_half.append((r / (4.0 * D_f), -base))
    # Group identical frequencies? No, call directly with small b0=7 for instant check (<0.2s)!
    b0 = 7
    e2, sig2 = -0.5, 3.5
    oracle_sum = 0j
    for freq1, w1 in f_half:
        for freq2, w2 in f_half:
            oracle_sum += w1 * w2 * eval_2d_cubic_lattice_gaussian(e1, sig1, e2, sig2, eps_chk, a0, b0, freq1, freq2)

    def Phi(x):
        return 0.5 * (1.0 + math.erf(math.sqrt(math.pi) * x))

    spatial_sum = 0j
    for x in range(-40, 45):
        u1 = (x - e1) / sig1
        v1 = math.exp(-math.pi * eps_chk * u1 * u1) * (Phi(u1) - Phi(0.5 * u1))
        if abs(v1) < 1e-16:
            continue
        for t in range(-40, 45):
            u2 = (t - e2) / sig2
            v2 = math.exp(-math.pi * eps_chk * u2 * u2) * (Phi(u2) - Phi(0.5 * u2))
            if abs(v2) < 1e-16:
                continue
            spatial_sum += v1 * v2 * cmath.exp(2j * math.pi * t * ((x * x - a0) % b0) / b0)

    err = abs(oracle_sum - spatial_sum)
    assert err < 1e-5, f"half x half O_3 mismatch: {err}"
    print(f"  [PASS] Direct 2D cubic oracle O_3 on mode='half' x mode='half' ({len(f_half)**2} calls) matches spatial sum to err = {err:.2e}!")


def audit_5_char2_artin_schreier_independence():
    print("\n=== AUDIT 5: Explicit Artin-Schreier Branch Independence on Non-Subfield F_{2^6} ===")
    F64 = Fq(2, [1, 1, 0, 0, 0, 0, 1])
    w64 = F64.elem([0, 1, 0, 0, 0, 0])
    E64 = EllipticCurve(F64, F64.one, w64, F64.zero, F64.zero, F64.add(F64.one, w64))
    pts = curve_points(E64)
    # Pick P with x(P) NOT in any proper subfield (generates F_{2^6})
    P = next(pt for pt in pts if pt[0] != F64.zero and F64.pow(pt[0], 8) != pt[0] and F64.pow(pt[0], 4) != pt[0])
    # Tate deformation E_S in char 2: a1(S) = 1, a2(S) = a2*S, a3(S) = 0, a4(S) = 0, a6(S) = S + (a6+1)*S^2
    # Choose xi1 = w64^3 (in F_64), x1(S) = xi1 + (x1 + xi1)*S -> L_S(S) = x1(S) (degree 1 in S, root S_0 = xi1 / (x1 + xi1))!
    # Choose xi1 in F_2? Better: u1 = w64 -> xi1 = u1 / (1 + u1)^2; check all 6 conjugates of L_S(S) are pairwise coprime!
    u1 = w64
    xi1 = F64.div(u1, F64.pow(F64.add(F64.one, u1), 2))
    xS = [xi1, F64.add(P[0], xi1)]
    L_conjs = [[F64.pow(c, 2 ** k) for c in xS] for k in range(6)]
    # Check pairwise coprime AND N_S^{(k)}(root_k) != 0 (genuine order-2 poles of N_S^{(k)}/(L_S^{(k)})^2!)
    a2S = [F64.zero, E64.a2]
    a6S = [F64.zero, F64.one, F64.add(E64.a6, F64.one)]
    xS2 = poly_mul(F64, xS, xS)
    xS3 = poly_mul(F64, xS2, xS)
    NS = poly_add(F64, poly_add(F64, xS3, poly_mul(F64, a2S, xS2)), a6S)
    N_conjs = [[F64.pow(c, 2 ** k) for c in NS] for k in range(6)]
    roots = []
    for k in range(6):
        assert len(L_conjs[k]) == 2 and L_conjs[k][1] != F64.zero
        rk = F64.div(L_conjs[k][0], L_conjs[k][1])
        roots.append(rk)
        # Evaluate N_conjs[k] at rk
        val = F64.zero
        for c in reversed(N_conjs[k]):
            val = F64.add(F64.mul(val, rk), c)
        assert val != F64.zero, f"Pole cancelled at k={k}!"
    assert len(set(roots)) == 6, "Conjugate Artin-Schreier poles collided!"
    # By Artin-Schreier theory (disjoint order-2 poles with nonzero leading Laurent coeff => no nontrivial
    # F_2-linear combination lies in wp(F_q(S))), these generate a degree 2^6 = 64 extension!
    print(f"  [PASS] F_{{2^6}} non-subfield E_S: all 6 conjugate Artin-Schreier poles are distinct & non-cancelling => exact 2^6 branches/pt!")


if __name__ == "__main__":
    audit_1_twisted_frob_all_chars_and_chi()
    audit_2_end_to_end_ecdlp_noncyclic_shared_prime()
    audit_3_semaev_extension_field_p_torsion()
    audit_4_cubic_oracle_half_mode()
    audit_5_char2_artin_schreier_independence()
    print("\nALL INDEPENDENT ADVERSARIAL AUDITS FOR TRACK 6 ROUND 2 PASSED!")
