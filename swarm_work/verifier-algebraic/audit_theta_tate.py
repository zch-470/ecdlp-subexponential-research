#!/usr/bin/env python3
"""
Independent adversarial audit of Direction 2 (theta-tate, #23).
Tests:
1. Directly tests report_direction2.md line 58 (S_{eps^2} = 2*Lambda*H_b) which was NOT tested
   by verify_theta_and_hecke.py! Checks exact boundary behavior of chi_{eps^2}.
2. Checks boundary points |Y| = (b-1)|X| in Sigma_{L1} + Sigma_{L2} = 2*Lambda*H_b.
3. Tests the stronger linear-combination CM obstruction: does there exist a single odd-multiplicity
   prime p not dividing 6(b^2-1) in h_mu(tau) that is simultaneously INERT in EVERY imaginary
   quadratic field Q(sqrt(-d)) with d | 6(b^2-1) (ruling out ALL linear combinations of PD binary thetas)?
4. Verifies end-to-end Tate uniformization for C_{3, e_1}(S) in CHARACTERISTIC 2 and CHARACTERISTIC 3!
"""

import math
import sys
from collections import defaultdict

sys.path.insert(0, r"f:\workspace\ecdlp-research\swarm_work\theta-tate")
from verify_theta_and_hecke import H_b_tate_eq126, T, SGN
from test_real_vs_imag import factor_odd_part, kronecker_sym


def audit_1_test_line58_Seps2():
    print("=" * 78)
    print("AUDIT 1: Direct test of report_direction2.md line 58 (S_{eps^2} == 2*Lambda*H_b)")
    print("=" * 78)
    for b, max_t in [(3, 20), (5, 25), (7, 30)]:
        H_ref, _ = H_b_tate_eq126(b, max_t)
        H_ref2 = {tt: {z: 2 * c for z, c in zd.items()} for tt, zd in H_ref.items()}

        # Evaluate line 58 verbatim:
        #   chi = I[(b^2-1)*X + b*Y_var > 0] - I[(b^2-1)*X - b*Y_var <= 0]
        # where L = 2l-1, K0 = 2k+1, X = 2k+2nu+1, Y_var = L + b*K0, E = T_l + T_{nu+1} + nu*k
        # On |b*Y_var| <= (b^2-1)*|X|:
        #   8E + 1 = ((2r)^2 + (b^2-1)X^2 - Y_var^2)/(b^2-1) >= (1 - (b^2-1)/b^2) X^2 = X^2 / b^2
        #   => |X| <= b * sqrt(8*max_t + 1) + 5
        #   |Y_var| <= ((b^2-1)/b) * |X|
        #   |L| <= sqrt(8*max_t + 1) + ... wait: (2r)^2 <= (b^2-1)*(8*max_t+1) => |2r| <= b*sqrt(8*max_t+1)
        #   L = (b*(2r) - Y_var) / (b^2 - 1), K0 = (b*Y_var - 2r) / (b^2 - 1)
        max_X = int(b * math.sqrt(8 * max_t + 1)) + 5
        max_L = int(2 * math.sqrt(8 * max_t + 1)) + 5
        S_eps2 = defaultdict(lambda: defaultdict(int))
        boundary_pos_hits = 0
        boundary_neg_hits = 0
        for X in range(-max_X, max_X + 1):
            if X % 2 == 0:
                continue
            limY = ((b * b - 1) * abs(X)) // b
            for L in range(-max_L, max_L + 1):
                if L % 2 == 0:
                    continue
                k0_lo = math.ceil((-limY - L) / b) - 1
                k0_hi = math.floor((limY - L) / b) + 1
                for K0 in range(k0_lo, k0_hi + 1):
                    if K0 % 2 == 0:
                        continue
                    Y = L + b * K0
                    a1 = (b * b - 1) * X + b * Y
                    a2 = (b * b - 1) * X - b * Y
                    chi = (1 if a1 > 0 else 0) - (1 if a2 <= 0 else 0)
                    if a1 == 0 or a2 == 0:
                        if X > 0:
                            boundary_pos_hits += 1
                        else:
                            boundary_neg_hits += 1
                    if chi == 0:
                        continue
                    l = (L + 1) // 2
                    k = (K0 - 1) // 2
                    nu = (X - K0) // 2
                    E = T(l) + T(nu + 1) + nu * k
                    if E <= max_t:
                        S_eps2[E][b * l + k] += SGN(l + nu) * chi

        clean = {tt: {z: c for z, c in zd.items() if c != 0}
                 for tt, zd in S_eps2.items() if any(c != 0 for c in zd.values())}
        ok = (clean == H_ref2)
        print(f"  b={b}, K={max_t}: S_eps2 == 2*Lambda*H_b? {ok} "
              f"(boundary hits X>0: {boundary_pos_hits}, X<0: {boundary_neg_hits})")
        if not ok:
            # Show first mismatch!
            for tt in range(max_t + 1):
                d1 = clean.get(tt, {})
                d2 = H_ref2.get(tt, {})
                if d1 != d2:
                    print(f"    MISMATCH at t^{tt}: S_eps2={d1} vs 2*H_ref={d2}")
                    break
    print()


def audit_2_strong_linear_combination_non_cm():
    print("=" * 78)
    print("AUDIT 2: Stronger non-CM test (ruling out ANY linear combination of PD binary thetas)")
    print("=" * 78)
    # Any weight-1 CM binary theta series of level dividing N | 24*(b^2-1) has discriminant -d
    # with squarefree d | 6*(b^2-1). If h_mu(tau) has a nonzero coeff at D with an odd-multiplicity
    # prime p (not dividing 6*(b^2-1)) such that (-d / p) = -1 for EVERY squarefree d | 6*(b^2-1),
    # then h_mu CANNOT be ANY linear combination of weight-1 positive-definite binary theta series!
    for b, max_t in [(5, 35), (9, 40), (11, 25), (17, 25)]:
        m = (b * b - 1) // 2
        two_m = 2 * m
        half_bm1 = (b - 1) // 2
        H, _ = H_b_tate_eq126(b, max_t)
        by_mu = {}
        for e, zd in H.items():
            for w, c in zd.items():
                r = w - half_bm1
                D = 4 * m * e + (b * b - 1) // 4 - r * r
                mu = r % two_m
                by_mu.setdefault(mu, {})[D] = c

        # Find all primes dividing 6*(b^2 - 1), and all squarefree divisors d | 6*(b^2-1)
        N_rad = 6 * (b * b - 1)
        rad_primes = sorted(factor_odd_part(N_rad) | {p for p in range(2, N_rad + 1) if N_rad % p == 0 and all(p % q != 0 for q in range(2, math.isqrt(p) + 1))})
        sqfree_divs = [1]
        for pr in rad_primes:
            sqfree_divs += [d * pr for d in sqfree_divs]

        witnesses = []
        for mu in range(m + 1):
            d_dict = by_mu.get(mu, {})
            if not d_dict:
                continue
            D_max = 4 * m * max_t + (b * b - 1) // 4 - mu * mu
            for D in sorted(d_dict):
                if D > D_max:
                    continue
                for p in factor_odd_part(D):
                    if N_rad % p == 0:
                        continue
                    if all(kronecker_sym(-d, p) == -1 for d in sqfree_divs):
                        witnesses.append((mu, D, d_dict[D], p))
                        break
                if witnesses and witnesses[-1][0] == mu:
                    break
        print(f"  b={b:2d} (rad primes={rad_primes}, #sqfree d={len(sqfree_divs)}): "
              f"found {len(witnesses)} mu-classes with a SINGLE prime inert in ALL {len(sqfree_divs)} imag fields!")
        for w in witnesses[:3]:
            print(f"    witness: mu={w[0]}, D={w[1]} (coeff={w[2]:+d}), prime p={w[3]} inert in ALL Q(sqrt(-d)), d|{math.prod(rad_primes)}!")
    print()


def audit_3_char2_char3_tate_uniformization():
    print("=" * 78)
    print("AUDIT 3: End-to-end Tate uniformization check in char 2 (F_8) and char 3 (F_9)")
    print("=" * 78)
    sys.path.insert(0, r"f:\workspace\ecdlp-research")
    from verify_analysis import Fq

    for label, p, fmod, a_coeffs, P_in, u1_coeffs in [
        # Char 2 ordinary curve over F_8: y^2 + xy = x^3 + g*x^2 + 1 (g = t0, t0^3+t0+1=0)
        ("Char 2 F_8", 2, [1, 1, 0, 1],
         ([1], [0, 1], [0], [0], [1]),  # a1=1, a2=g, a3=0, a4=0, a6=1
         ([1], [0, 1]),                  # check (1, g): g^2 + g = 1 + g + 1 = g -> wait check!
         [0, 1]),                        # u1 = g (!= 0, 1)
        # Char 3 ordinary curve over F_9: y^2 = x^3 + x^2 + g*x + 1 (t0^2 + 1 = 0)
        ("Char 3 F_9", 3, [1, 0, 1],
         ([0], [1], [0], [0, 1], [1]),
         None,
         [0, 1]),
    ]:
        K = Fq(p, fmod)
        a1_1, a2_1, a3_1, a4_1, a6_1 = [K.elem(c) for c in a_coeffs]
        # Find a valid affine point P with x != xi1 and 2y + a1*x + a3 != 0
        u1 = K.elem(u1_coeffs)
        one_m_u1 = K.sub(K.one, u1)
        xi1 = K.div(u1, K.mul(one_m_u1, one_m_u1))
        elems = []
        if p == 2:
            elems = [K.elem([(m >> i) & 1 for i in range(K.m)]) for m in range(K.q)]
        else:
            elems = [K.elem([a, b]) for a in range(3) for b in range(3)]
        P = None
        for x in elems:
            if x == xi1:
                continue
            rhs = K.add(K.add(K.pow(x, 3), K.mul(a2_1, K.mul(x, x))), K.add(K.mul(a4_1, x), a6_1))
            for y in elems:
                lhs = K.add(K.mul(y, y), K.mul(K.add(K.mul(a1_1, x), a3_1), y))
                Z = K.add(K.mul(K.scalar(2), y), K.add(K.mul(a1_1, x), a3_1))
                if lhs == rhs and Z != K.zero:
                    P = (x, y)
                    break
            if P:
                break
        assert P is not None
        x1_val = P[0]

        # Series helpers over F_q
        trunc = 10
        def s_add(A, B): return [K.add(A[i] if i < len(A) else K.zero, B[i] if i < len(B) else K.zero) for i in range(max(len(A), len(B)))]
        def s_sub(A, B): return [K.sub(A[i] if i < len(A) else K.zero, B[i] if i < len(B) else K.zero) for i in range(max(len(A), len(B)))]
        def s_sc(A, c): return [K.mul(x, c) for x in A]
        def s_mul(A, B, tr=trunc):
            res = [K.zero] * tr
            for i in range(min(len(A), tr)):
                if A[i] != K.zero:
                    for j in range(min(len(B), tr - i)):
                        if B[j] != K.zero:
                            res[i + j] = K.add(res[i + j], K.mul(A[i], B[j]))
            return res
        def s_inv(A, tr=trunc):
            inv0 = K.inv(A[0])
            res = [K.zero] * tr
            res[0] = inv0
            for k in range(1, tr):
                s = K.zero
                for i in range(1, min(k + 1, len(A))):
                    s = K.add(s, K.mul(A[i], res[k - i]))
                res[k] = K.neg(K.mul(s, inv0))
            return res
        def s_pow(A, e, tr=trunc):
            res = [K.one] + [K.zero] * (tr - 1)
            base = A[:tr]
            while e > 0:
                if e & 1: res = s_mul(res, base, tr)
                base = s_mul(base, base, tr)
                e >>= 1
            return res
        def s_comp(f, g, tr=trunc):
            res = [K.zero] * tr
            gp = [K.one] + [K.zero] * (tr - 1)
            for i in range(min(len(f), tr)):
                if f[i] != K.zero:
                    res = s_add(res, s_sc(gp, f[i]))[:tr]
                if i + 1 < tr:
                    gp = s_mul(gp, g, tr)
            return res

        a1S = [K.one, K.sub(a1_1, K.one)] + [K.zero] * (trunc - 2)
        a2S = [K.zero, a2_1] + [K.zero] * (trunc - 2)
        a3S = [K.zero, a3_1] + [K.zero] * (trunc - 2)
        a4S = [K.zero, a4_1] + [K.zero] * (trunc - 2)
        a6S = [K.zero, K.one, K.sub(a6_1, K.one)] + [K.zero] * (trunc - 3)
        x1S = [xi1, K.sub(x1_val, xi1)] + [K.zero] * (trunc - 2)

        A4_t = [K.zero] * trunc
        A6_t = [K.zero] * trunc
        for a in range(1, trunc):
            v4 = K.scalar((-5 * a**3) % p)
            v6 = K.scalar((-(5 * a**3 + 7 * a**5) // 12) % p)
            for m in range(a, trunc, a):
                A4_t[m] = K.add(A4_t[m], v4)
                A6_t[m] = K.add(A6_t[m], v6)

        gamma = [K.one] + [K.zero] * (trunc - 1)
        w, r, z, t = [K.zero]*trunc, [K.zero]*trunc, [K.zero]*trunc, [K.zero]*trunc
        for j in range(1, trunc):
            m = j + 1
            A4_S = s_comp(A4_t[:m], t[:m], m)
            A6_S = s_comp(A6_t[:m], t[:m], m)
            g4, g6 = s_pow(gamma[:m], 4, m), s_pow(gamma[:m], 6, m)
            r1 = s_sub(s_add(a1S[:m], s_sc(w[:m], K.scalar(2))), gamma[:m])[j]
            r2 = s_sub(s_add(s_sub(a2S[:m], s_mul(w[:m], a1S[:m], m)), s_sc(r[:m], K.scalar(3))), s_mul(w[:m], w[:m], m))[j]
            r3 = s_add(s_add(a3S[:m], s_mul(r[:m], a1S[:m], m)), s_sc(z[:m], K.scalar(2)))[j]
            rw = s_mul(r[:m], w[:m], m)
            r4 = s_sub(s_sub(s_add(s_sub(s_add(s_sub(a4S[:m], s_mul(w[:m], a3S[:m], m)),
                                               s_sc(s_mul(r[:m], a2S[:m], m), K.scalar(2))),
                                         s_mul(s_add(z[:m], rw), a1S[:m], m)),
                                   s_sc(s_mul(r[:m], r[:m], m), K.scalar(3))),
                             s_sc(s_mul(w[:m], z[:m], m), K.scalar(2))),
                       s_mul(g4, A4_S, m))[j]
            r2s = s_mul(r[:m], r[:m], m)
            r3s = s_mul(r2s, r[:m], m)
            r5 = s_sub(s_sub(s_sub(s_sub(s_add(s_add(s_add(a6S[:m], s_mul(r[:m], a4S[:m], m)),
                                                     s_mul(r2s, a2S[:m], m)), r3s),
                                         s_mul(z[:m], a3S[:m], m)),
                                   s_mul(s_mul(r[:m], z[:m], m), a1S[:m], m)),
                             s_mul(z[:m], z[:m], m)),
                       s_mul(g6, A6_S, m))[j]
            t[j] = K.neg(r5)
            z[j] = K.add(r4, K.mul(K.scalar(5), t[j]))
            r[j] = K.sub(K.neg(r3), K.mul(K.scalar(2), z[j]))
            w[j] = K.add(r2, K.mul(K.scalar(3), r[j]))
            gamma[j] = K.add(r1, K.mul(K.scalar(2), w[j]))

        # Solve for U(S)
        def X_tate_K(U_s, t_s, m):
            oU = s_sub([K.one] + [K.zero]*(m-1), U_s)
            res = s_mul(U_s, s_inv(s_mul(oU, oU, m), m), m)
            U_inv = s_inv(U_s, m)
            tp = [[K.one] + [K.zero]*(m-1)]
            for _ in range(1, m): tp.append(s_mul(tp[-1], t_s, m))
            Up, Uip = [K.one] + [K.zero]*(m-1), [K.one] + [K.zero]*(m-1)
            for k in range(1, m):
                Up = s_mul(Up, U_s, m)
                Uip = s_mul(Uip, U_inv, m)
                term = s_sub(s_add(Up, Uip), [K.scalar(2)] + [K.zero]*(m-1))
                tsum = [K.zero]*m
                for ak in range(k, m, k): tsum = s_add(tsum, tp[ak])[:m]
                res = s_add(res, s_sc(s_mul(tsum, term, m), K.scalar(k)))[:m]
            return res

        dX0 = K.div(K.add(K.one, u1), K.pow(K.sub(K.one, u1), 3))
        inv_dX0 = K.inv(dX0)
        U = [u1] + [K.zero]*(trunc-1)
        g2 = s_mul(gamma, gamma, trunc)
        for j in range(1, trunc):
            m = j + 1
            rhs = s_add(s_mul(g2[:m], X_tate_K(U[:m], t[:m], m), m), r[:m])[:m]
            U[j] = K.neg(K.mul(K.sub(rhs[j], x1S[j]), inv_dX0))

        # Check C_{3, e_1}(S) == P_3(x_1(S)) mod S^trunc!
        b2S = s_add(s_mul(a1S, a1S), s_sc(a2S, K.scalar(4)))[:trunc]
        b4S = s_add(s_sc(a4S, K.scalar(2)), s_mul(a1S, a3S))[:trunc]
        b6S = s_add(s_mul(a3S, a3S), s_sc(a6S, K.scalar(4)))[:trunc]
        b8S = s_sub(s_add(s_add(s_mul(s_mul(a1S, a1S), a6S), s_sc(s_mul(a2S, a6S), K.scalar(4))),
                          s_mul(a2S, s_mul(a3S, a3S))),
                    s_add(s_mul(s_mul(a1S, a3S), a4S), s_mul(a4S, a4S)))[:trunc]
        x2S, x3S, x4S = s_pow(x1S, 2), s_pow(x1S, 3), s_pow(x1S, 4)
        P3_alg = s_add(s_add(s_sc(x4S, K.scalar(3)), s_mul(b2S, x3S)),
                       s_add(s_add(s_sc(s_mul(b4S, x2S), K.scalar(3)), s_sc(s_mul(b6S, x1S), K.scalar(3))), b8S))[:trunc]

        # Tate formula for C_{3, e_1}
        tp = [[K.one] + [K.zero]*(trunc-1)]
        for _ in range(1, trunc): tp.append(s_mul(tp[-1], t, trunc))
        lamS = [K.zero]*trunc
        j0 = 0
        while j0*(j0+1)//2 < trunc:
            lamS = s_add(lamS, s_sc(tp[j0*(j0+1)//2], K.scalar(SGN(j0)*(2*j0+1))))[:trunc]
            j0 += 1
        def eval_th(Zs):
            Zinv = s_inv(Zs)
            res = [K.zero]*trunc
            Zp, Zn = [K.one]+[K.zero]*(trunc-1), [K.one]+[K.zero]*(trunc-1)
            l = 0
            while True:
                e1 = T(l)
                if e1 < trunc: res = s_add(res, s_sc(s_mul(tp[e1], Zp), K.scalar(SGN(l))))[:trunc]
                if l > 0:
                    e2 = T(-l)
                    if e2 < trunc: res = s_add(res, s_sc(s_mul(tp[e2], Zn), K.scalar(SGN(-l))))[:trunc]
                    if e1 >= trunc and e2 >= trunc: break
                l += 1
                Zp, Zn = s_mul(Zp, Zs), s_mul(Zn, Zinv)
            return res
        thU = eval_th(U)
        thU3 = eval_th(s_pow(U, 3))
        glam = s_mul(gamma, lamS)
        C3_tate = s_mul(s_mul(s_pow(glam, 8), s_pow(U, 3)), s_mul(s_pow(s_inv(thU), 9), thU3))
        assert C3_tate == P3_alg, f"{label} mismatch!"
        print(f"  [PASS] {label}: Tate C_{{3, e_1}}(S) == algebraic P_3(x_1(S)) mod S^{trunc} IDENTICALLY!")
    print()


if __name__ == "__main__":
    audit_1_test_line58_Seps2()
    audit_2_strong_linear_combination_non_cm()
    audit_3_char2_char3_tate_uniformization()
    print("ALL THETA-TATE ADVERSARIAL AUDIT CHECKS COMPLETED!")
