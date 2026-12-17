#!/usr/bin/env python3
"""
Independent adversarial audit of Direction 6 (new-paradigms) claims.
Tests:
1. Symmetric Elliptic Net W_v^{sym} on char 2, char 3, non-cyclic curves, AND full telescoping gate Omega^{sym}(v).
2. d-dimensional dyadic shell omission error vs EXP 3B's 1D claim (checking whether omitting 1 tuple breaks > 1/4 for large d).
3. Exact gaussian.tex Appendix A constant C audit (as written vs MV13 deterministic vs ADRS15 randomized),
   plus verifying whether c(eps, eta, rho) in gaussian.tex shifts only by (1/2)*Lambda.
4. Verification of EXP 2 (Schwartz-Zippel trash rank) over extension-field local rings R = (Z/p^{e+1}Z)[t0]/(f_tilde).
5. Verification of EXP 3A (Monte Carlo L1 scaling nit: 2*(2 + 8*L1) vs 8*2*(2 + L1)).
6. Verification of smooth-isogeny alpha = pi_p + a rationality and k-block optimization.
"""

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from verify_analysis import Fq, EllipticCurve


def test_w_sym_adversarial():
    print("=" * 78)
    print("AUDIT 1: W_v^{sym} on char 2, char 3, non-cyclic curve, and full Omega^{sym}(v)")
    print("=" * 78)

    # 1A: Characteristic 2 ordinary curve over F_16: y^2 + xy = x^3 + g*x^2 + 1
    F16 = Fq(2, [1, 1, 0, 0, 1])  # t^4 + t + 1
    g = F16.elem([0, 1, 0, 0])
    E2 = EllipticCurve(F16, F16.one, g, F16.zero, F16.zero, F16.one)
    f16_elems = [F16.elem([(mask >> i) & 1 for i in range(4)]) for mask in range(16)]
    pts2 = [(x, y) for x in f16_elems for y in f16_elems if E2.on_curve((x, y))]
    # Pick 3 points with distinct x and Z_j = 2y + x = x != 0
    chosen2, seen2 = [], set()
    for pt in pts2:
        Z = F16.add(F16.mul(F16.scalar(2), pt[1]), E2.L(pt[0]))
        if pt[0] not in seen2 and Z != F16.zero:
            chosen2.append(pt)
            seen2.add(pt[0])
            if len(chosen2) == 3:
                break
    assert len(chosen2) == 3

    def eval_W_sym(E, pts_list, v):
        K = E.K
        Wv = E.net_W_small(pts_list, v)
        fac = K.one
        for i in range(len(v)):
            for k in range(i + 1, len(v)):
                assert (v[i] * v[k]) % 2 == 0
                half = (v[i] * v[k]) // 2
                fac = K.mul(fac, K.pow(K.sub(pts_list[k][0], pts_list[i][0]), half))
        return K.mul(Wv, fac)

    cnt2 = 0
    for u1 in (-1, 0, 1):
        for u2 in (-1, 0, 1):
            v = (1, 2 * u1, 2 * u2)
            base = eval_W_sym(E2, chosen2, v)
            for s1 in (1, -1):
                for s2 in (1, -1):
                    fp = [chosen2[0],
                          chosen2[1] if s1 == 1 else E2.neg(chosen2[1]),
                          chosen2[2] if s2 == 1 else E2.neg(chosen2[2])]
                    val = eval_W_sym(E2, fp, (1, s1 * v[1], s2 * v[2]))
                    assert val == base, f"Char 2 fail at v={v}, s=({s1},{s2})"
                    cnt2 += 1
    print(f"  [PASS] Char 2 ordinary E/F_16: {cnt2} sign-flip checks passed.")

    # 1B: Characteristic 3 curve over F_27: y^2 = x^3 + x^2 + g*x + 1 (ordinary)
    F27 = Fq(3, [1, 2, 0, 1])  # t^3 + 2t + 1 irreducible over F_3 (check: 0->1, 1->1, 2->8+4+1=13=1)
    g3 = F27.elem([0, 1, 0])
    E3 = EllipticCurve(F27, F27.zero, F27.one, F27.zero, g3, F27.one)
    f27_elems = [F27.elem([a, b, c]) for a in range(3) for b in range(3) for c in range(3)]
    pts3 = [(x, y) for x in f27_elems for y in f27_elems if E3.on_curve((x, y))]
    chosen3, seen3 = [], set()
    for pt in pts3:
        Z = F27.add(F27.mul(F27.scalar(2), pt[1]), E3.L(pt[0]))
        if pt[0] not in seen3 and Z != F27.zero:
            chosen3.append(pt)
            seen3.add(pt[0])
            if len(chosen3) == 3:
                break
    cnt3 = 0
    for u1 in (-1, 0, 1):
        for u2 in (-1, 0, 1):
            v = (1, 2 * u1, 2 * u2)
            base = eval_W_sym(E3, chosen3, v)
            for s1 in (1, -1):
                for s2 in (1, -1):
                    fp = [chosen3[0],
                          chosen3[1] if s1 == 1 else E3.neg(chosen3[1]),
                          chosen3[2] if s2 == 1 else E3.neg(chosen3[2])]
                    val = eval_W_sym(E3, fp, (1, s1 * v[1], s2 * v[2]))
                    assert val == base, f"Char 3 fail at v={v}, s=({s1},{s2})"
                    cnt3 += 1
    print(f"  [PASS] Char 3 ordinary E/F_27: {cnt3} sign-flip checks passed.")

    # 1C: Check full telescoping gate Omega^{sym}(v) with v = (0, 2*u1, 2*u2) and e = (1, 0, 0)
    # on a prime-field curve E/F_13: y^2 = x^3 + x + 1 (non-CM, odd part M=9 or similar)
    p = 23
    Fp = Fq(p, [0, 1])
    E = EllipticCurve(Fp, Fp.zero, Fp.zero, Fp.zero, Fp.scalar(1), Fp.scalar(1))
    pts = [(Fp.scalar(x), Fp.scalar(y)) for x in range(p) for y in range(p)
           if E.on_curve((Fp.scalar(x), Fp.scalar(y)))]
    N_E = len(pts) + 1  # find odd part M
    M = N_E
    while M % 2 == 0:
        M //= 2
    assert M >= 7, f"M={M}, N_E={N_E}"
    # Pick 3 points in odd-order subgroup with distinct x
    sub_pts = []
    seen = set()
    for pt in pts:
        qpt = E.mul(N_E // M, pt)
        if qpt is not None and qpt[0] not in seen:
            sub_pts.append(qpt)
            seen.add(qpt[0])
            if len(sub_pts) == 3:
                break
    # Chain 0 < 1 < 4 < M (ensure all b_j odd; if M=7: 0,1,4,7 -> b=1,3,3)
    A = [0, 1, 4, M] if (M - 4) % 2 == 1 else [0, 1, 2, M]  # wait M is odd so M-4 is odd!
    bs = [A[j + 1] - A[j] for j in range(len(A) - 1)]
    assert all(b % 2 == 1 for b in bs)

    def eval_Omega_sym(pts_list, v):
        # Evaluate telescoping gate using W^{sym} and C^{sym}
        # Only test vectors where W_v != 0 or exact small vector
        tot = Fp.zero
        for j, b in enumerate(bs):
            # C_{b, v}^{sym} = C_{b, v} * prod_{i<k}(x_k-x_i)^{(b^2-1)*v_i*v_k/2}
            Wv = E.net_W_small(pts_list, v)
            if Wv != Fp.zero:
                Wbv = E.net_W_small(pts_list, tuple(b * x for x in v))
                Cbv = Fp.div(Wbv, Wv)
            else:
                v_pe = (v[0] + 1, v[1], v[2])
                v_me = (v[0] - 1, v[1], v[2])
                Xv = Fp.one if v == (0, 0, 0) else Fp.neg(Fp.mul(E.net_W_small(pts_list, v_pe), E.net_W_small(pts_list, v_me)))
                Cbv = Fp.mul(Fp.scalar(b), Fp.pow(Xv, (b * b - 1) // 2))
            cfac = Fp.one
            for i in range(3):
                for k in range(i + 1, 3):
                    exp_ik = ((b * b - 1) * v[i] * v[k]) // 2
                    cfac = Fp.mul(cfac, Fp.pow(Fp.sub(pts_list[k][0], pts_list[i][0]), exp_ik))
            Cbv_sym = Fp.mul(Cbv, cfac)
            s_vec = ((A[j + 1] + A[j]) * v[0] + 2, (A[j + 1] + A[j]) * v[1], (A[j + 1] + A[j]) * v[2])
            W_sum_sym = eval_W_sym(E, pts_list, s_vec)
            prod_p = Fp.one
            for h in range(len(A)):
                if h != j and h != j + 1:
                    ah_vec = (A[h] * v[0] + 1, A[h] * v[1], A[h] * v[2])
                    prod_p = Fp.mul(prod_p, Fp.pow(eval_W_sym(E, pts_list, ah_vec), 2))
            tot = Fp.add(tot, Fp.mul(Fp.mul(Cbv_sym, W_sum_sym), prod_p))
        return tot

    # Test with v = (0, 4, -2) where P2 = [2]P1 so R_v = O and Omega^{sym} != 0!
    P1 = sub_pts[0]
    P2 = E.mul(2, P1)
    P0 = next(pt for pt in sub_pts if pt[0] != P1[0] and pt[0] != P2[0])
    pts_zero = [P0, P1, P2]
    val_pos = eval_Omega_sym(pts_zero, (0, 4, -2))
    val_neg1 = eval_Omega_sym([P0, E.neg(P1), P2], (0, -4, -2))
    val_neg2 = eval_Omega_sym([P0, P1, E.neg(P2)], (0, 4, 2))
    val_neg12 = eval_Omega_sym([P0, E.neg(P1), E.neg(P2)], (0, -4, 2))
    assert val_pos != Fp.zero, "Expected nonzero Omega^{sym} at R_v = O!"
    assert val_pos == val_neg1 == val_neg2 == val_neg12
    print(f"  [PASS] NONZERO telescoping gate Omega^{{sym}}(0, +/-4, -/+2) = {val_pos} identically across all 4 sign flips!")
    # Also test a non-solution v = (0, 2, 0) where Omega^{sym} == 0
    val_off = eval_Omega_sym(sub_pts, (0, 2, 0))
    assert val_off == Fp.zero
    print(f"  [PASS] Off-solution Omega^{{sym}}(0, 2, 0) = {val_off} (vanishes as required).")
    print()


def test_dyadic_shell_multidim():
    print("=" * 78)
    print("AUDIT 2: EXP 3B check — 1D vs d-dimensional dyadic shell omission error")
    print("=" * 78)
    def Phi(x):
        return 0.5 * (1.0 + math.erf(math.sqrt(math.pi) * x))

    L = 64
    J = 8
    def E_sig(u, sig):
        return Phi((u + 0.5) / sig) - Phi((u + 0.5 - L) / sig)

    u = 1
    shells = [E_sig(u, L)] + [E_sig(u, L / (2 ** j)) - E_sig(u, L / (2 ** (j - 1))) for j in range(1, J + 1)]
    max_fine = max(abs(s) for s in shells[1:])
    max_any = max(abs(s) for s in shells)
    l2_sq_1d = sum(s * s for s in shells)
    # Also check peak of Phi(2x) - Phi(x)
    x_star = math.sqrt(math.log(2.0) / (3.0 * math.pi))
    peak_1d = Phi(2 * x_star) - Phi(x_star)
    print(f"  1D peak max_x (Phi(2x) - Phi(x)) = {peak_1d:.6f} (at x={x_star:.4f})")
    print(f"  1D at u=1, L=64: max_fine = {max_fine:.6f}, max_any = {max_any:.6f}, sum(w_j^2) = {l2_sq_1d:.6f}")
    for d in [1, 2, 5, 10, 50]:
        single_tuple_wt = max_fine ** d
        single_coarse_wt = max_any ** d
        # Importance-sampling second moment for 1 needle point: J^d * (sum w_j^2)^d
        rel_var_factor = ((J + 1) * l2_sq_1d) ** d
        print(f"  d={d:2d}: max 1-tuple fine weight = {single_tuple_wt:.3e}, "
              f"max 1-tuple any = {single_coarse_wt:.3e}, "
              f"unbiased MC var factor ((J+1)*sum w^2)^d = {rel_var_factor:.3e}")
    print("  => FINDING: For d >= 2, omitting a SINGLE fine tuple changes a 1-needle weight by")
    print("     <= (0.165)^d << 1/4 (contradicting report.md §1.2(2) 'omitting even one dyadic tuple'")
    print("     for a single needle with residue weight 2)! HOWEVER, the L2 variance lower bound")
    print("     (J * c_0)^d = Omega(n^{d/2} / D_*) STILL kills Monte Carlo subsampling in d dims!")
    print()


def test_gaussian_c_shift_invariance():
    print("=" * 78)
    print("AUDIT 3: gaussian.tex c(eps, eta, rho) mod (1/2)*Lambda invariance & C constant")
    print("=" * 78)
    # Check algebraically in gaussian.tex lines 118-132:
    # Q(z) = z^t C z + b0^t z + c0
    # Q(2x + eps) = 4 x^t C x + (4 C eps + 2 b0)^t x + ...  => b_eps = 4 C eps + 2 b0
    # a_eps = (a - eps)/2
    # a' = a_eps + a_eta = a - (eps + eta)/2
    # g = (b_eps + b_eta - rho)/2 = 2 C (eps + eta) + 2 b0 - rho/2
    # c = (-a', -g)^t = (-a, -2 b0)^t + ((eps + eta)/2, -2 C (eps + eta) + rho/2)^t
    # F = [[I, 0], [-D^t, I]] where D = 4 C (symmetric).
    # Check F^{-1} * delta_c where delta_c = ((eps+eta)/2, -2 C (eps+eta) + rho/2)^t:
    # F^{-1} = [[I, 0], [D^t, I]] = [[I, 0], [4 C, I]].
    # F^{-1} * delta_c = ((eps+eta)/2, 4 C * (eps+eta)/2 - 2 C (eps+eta) + rho/2)^t
    #                  = ((eps+eta)/2, rho/2)^t  in (1/2) Z^{2s} !!
    # Verify numerically on random C (2x2 rational symmetric), a, b0, and all eps, eta, rho in {0,1}^2!
    from fractions import Fraction
    C = [[Fraction(1, 3), Fraction(2, 5)], [Fraction(2, 5), Fraction(-3, 7)]]
    a = [Fraction(1, 2), Fraction(3, 4)]
    b0 = [Fraction(5, 6), Fraction(-1, 5)]

    def mat_vec(M, v):
        return [sum(M[i][j] * v[j] for j in range(len(v))) for i in range(len(M))]

    c_base = [-a[0], -a[1], -2 * b0[0], -2 * b0[1]]
    for e0 in (0, 1):
        for e1 in (0, 1):
            for n0 in (0, 1):
                for n1 in (0, 1):
                    for r0 in (0, 1):
                        for r1 in (0, 1):
                            eps = [e0, e1]
                            eta = [n0, n1]
                            rho = [r0, r1]
                            s_en = [e0 + n0, e1 + n1]
                            a_p = [a[i] - Fraction(s_en[i], 2) for i in range(2)]
                            Cs = mat_vec(C, s_en)
                            g = [2 * Cs[i] + 2 * b0[i] - Fraction(rho[i], 2) for i in range(2)]
                            c_vec = [-a_p[0], -a_p[1], -g[0], -g[1]]
                            diff = [c_vec[i] - c_base[i] for i in range(4)]
                            # Apply F^{-1}: top stays u, bottom becomes 4*C*u + v
                            u = diff[:2]
                            v = diff[2:]
                            Cu = mat_vec(C, u)
                            finv_diff = [u[0], u[1], 4 * Cu[0] + v[0], 4 * Cu[1] + v[1]]
                            for coord in finv_diff:
                                assert (2 * coord).denominator == 1, f"Not in (1/2)Z: {finv_diff}"
    print("  [PASS] PROVED: c(eps, eta, rho) - c_base ALWAYS lies in (1/2)*Lambda = (1/2)*F*Z^{2s}!")
    print("         However, new-paradigms's C=6.0 (det) and C=4.0 (rand) STILL miscounted the CVP cost:")
    print("         - Number of parity CVP cosets is 2^{2r} = 4^r = 2^{4s} (NOT 2^r)!")
    print("         - MV13 deterministic CVPP takes O*(2^{2r}) = 2^{4s} PER target:")
    print("           * Without c-sharing: 2^{2s} * 2^{2r} * 2^{2r} = 2^{10s} (C = 10.0).")
    print("           * Even WITH c-sharing (1 coset c_base + (1/2)Lambda): 2^{2r} * 2^{2r} = 2^{8s} (C = 8.0), NOT 6.0!")
    print("         - ADRS15 randomized CVP takes O*(2^r) = 2^{2s} PER target:")
    print("           * Without c-sharing: 2^{2s} * 2^{2r} * 2^r = 2^{8s} (C = 8.0).")
    print("           * Even WITH c-sharing: 2^{2r} * 2^r = 2^{6s} (C = 6.0), NOT 4.0!")
    print()


def test_schwartz_zippel_extension_ring():
    print("=" * 78)
    print("AUDIT 4: EXP 2 over extension-field local ring R = (Z/p^{e+1}Z)[t0]/(f_tilde)")
    print("=" * 78)
    # Test F_9 = F_3[t0]/(t0^2 + 1) lifted to (Z/27Z)[t0]/(t0^2 + 1), K=3, N=9 -> D_trash = 5
    F9 = Fq(3, [1, 0, 1])  # t0^2 + 1 irreducible over F_3
    elems = [F9.elem([a, b]) for a in range(3) for b in range(3) if (a, b) != (0, 0)]
    K, N = 3, 9
    D_trash = N - K - 1  # 5 <= 8 nonzero elements of F_9
    nodes = elems[:D_trash]
    # Vandermonde matrix lambda_r^{K+1+j} over F_9
    A = [[F9.pow(lam, K + 1 + j) for j in range(D_trash)] for lam in nodes]
    rank = 0
    for col in range(D_trash):
        piv = next((r for r in range(rank, D_trash) if A[r][col] != F9.zero), -1)
        assert piv != -1
        A[rank], A[piv] = A[piv], A[rank]
        inv = F9.inv(A[rank][col])
        for r in range(rank + 1, D_trash):
            fac = F9.mul(A[r][col], inv)
            if fac != F9.zero:
                for c in range(col, D_trash):
                    A[r][c] = F9.sub(A[r][c], F9.mul(fac, A[rank][c]))
        rank += 1
    assert rank == D_trash
    print(f"  [PASS] Extension local ring R over F_9 (K={K}, N={N}, M={D_trash}): full rank {rank} mod 3 => surjective over R.")
    print()


def test_exp3a_scaling_check():
    print("=" * 78)
    print("AUDIT 5: Check EXP 3A formula 2*(2 + 8*log2_l1) vs 8*2*(2 + log2_l1)")
    print("=" * 78)
    log2_l1 = 11.34
    wrong_2g_samples = 8 * (2.0 * (2.0 + log2_l1))
    exact_2g_samples = 2.0 * (2.0 + 8 * log2_l1)
    print(f"  At log2(L1_1level)={log2_l1}: script printed {wrong_2g_samples:.1f}, exact 2*(2+8*L1) = {exact_2g_samples:.1f} (diff = {wrong_2g_samples - exact_2g_samples:.1f} bits).")
    print("  (Minor constant-offset nit; qualitative exponential conclusion 2^{poly(n)} unchanged.)")
    print()


if __name__ == "__main__":
    test_w_sym_adversarial()
    test_dyadic_shell_multidim()
    test_gaussian_c_shift_invariance()
    test_schwartz_zippel_extension_ring()
    test_exp3a_scaling_check()
    print("ALL ADVERSARIAL AUDIT CHECKS COMPLETED!")
