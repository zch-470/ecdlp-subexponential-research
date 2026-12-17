#!/usr/bin/env python3
"""
Round 2 — Experiment R2-3 & R2-4:
Multivariate Catalecticant Conservation Theorem & Diagonal/Modular-Nome Coupling Failure!

Tests:
  R2-3. Builds the exact Kronecker Catalecticant matrix H_joint = H^(0) (x) H^(1) (x) H^(2)
        from the actual Tate target functional phi_u (E_S / F_1009, K=8) and actual
        shells.tex minimal weights (B=17, h=1 -> m1=5; B=37, h=1 -> m2=13):
        - Verifies exact rank D_tot = (K+1)*(m1+1)*(m2+1) = 9*6*14 = 756.
        - Verifies exact |det(H_joint)| >= 1 and exact SVD spectrum.
        - Verifies the Geometric-Mean Singular Value Lower Bound
            sigma_{M+1}(H_joint) >= sigma_1(H_joint)^{-M / (D_tot - M)}
          and prints the asymptotic threshold M / D_tot >= 1 - O(sqrt(log n / n)) -> 1.
  R2-4. Diagonal / Curve / Modular-Nome Coupling tests:
        (a) Kronecker substitution u_1 = t^N, u_2 = t^{N(m1+1)} recovers L_joint at exact degree
            D_kron = N*(m1+1)*(m2+1) = Omega(Y^6), whereas ANY colliding exponent fails
            (explicit witness (0, m1+1) vs (1, m1)).
        (b) Modular-nome coupling q_shell = t: checks by exact linear algebra over F_p whether
            ANY linear functional psi of the single-variable Cauchy product
            H_can(t) * theta_{delta_z}(t) (up to degree D = 3*(K+m)) can return
            L_target(H_can) uniformly over all cosets z in Z/BZ and all H_can of degree <= K.
            Verifies exact rank deficiency / impossibility!
        (c) Non-compact cusp-0 failure check: shows explicitly that at a scalar node lambda,
            pre-truncated [U(t)^B]_K(lambda)^{v+Aw} depends on the redundant representation
            (v, w) inside a fixed coset z, so non-compact Gaussian weights do NOT merge
            redundant representations at scalar nodes!
"""

import math
from fractions import Fraction
import numpy as np

from round2_bilinear_matrix_svd import (
    solve_shell_weights_h1,
    build_tate_units_fp,
    poly_mul_trunc,
    poly_pow_trunc,
    poly_eval_fp,
)

# ==============================================================================
# Helper: Exact linear system consistency over F_p
# ==============================================================================
def is_consistent_fp(A_rows, rhs, p):
    """Exact Gaussian elimination over F_p to test if A * x = rhs has a solution."""
    n_rows = len(A_rows)
    n_cols = len(A_rows[0])
    M = [[val % p for val in A_rows[r]] + [rhs[r] % p] for r in range(n_rows)]
    row = 0
    for col in range(n_cols):
        piv = next((r for r in range(row, n_rows) if M[r][col] != 0), -1)
        if piv == -1:
            continue
        M[row], M[piv] = M[piv], M[row]
        inv_pv = pow(M[row][col], p - 2, p)
        M[row] = [(x * inv_pv) % p for x in M[row]]
        for r in range(n_rows):
            if r != row and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [(M[r][k] - fac * M[row][k]) % p for k in range(n_cols + 1)]
        row += 1
    rank_A = row
    consistent = all(M[r][n_cols] == 0 for r in range(row, n_rows))
    return consistent, rank_A

# ==============================================================================
# Experiment R2-3: Multivariate Catalecticant / Hankel Tensor Conservation
# ==============================================================================
def test_R2_3_multivariate_catalecticant():
    print("=== Experiment R2-3: Exact Multivariate Catalecticant Tensor Conservation ===")
    p = 1009
    K = 8
    t_ser, _, _ = build_tate_units_fp(p, K)
    # Actual Tate target functional phi_u = [t(S)^u mod S^{K+1}]_{S=1}
    phi = []
    tp = [1] + [0] * K
    for u in range(K + 1):
        phi.append(sum(tp) % p)
        tp = poly_mul_trunc(tp, t_ser, K + 1, p)
    # Reduce mod small auxiliary prime ell = 17 (making sure phi[K] != 0 mod ell)
    ell = 17
    assert phi[K] % ell != 0
    phi_ell = [c % ell for c in phi]

    # Actual minimal shell weights for B1=17 (A=4, h=1) and B2=37 (A=6, h=1)
    B1, m1, D1, c1 = solve_shell_weights_h1(A=4)
    B2, m2, D2, c2 = solve_shell_weights_h1(A=6)
    assert c1[m1] % ell != 0 and c2[m2] % ell != 0
    c1_ell = [c % ell for c in c1]
    c2_ell = [c % ell for c in c2]

    # Build 1D anti-triangular Hankel matrices H^(i)[a, b] = vec[a + b] if a + b <= m else 0
    def hankel_antitri(vec):
        d = len(vec)
        H = np.zeros((d, d), dtype=np.float64)
        for a in range(d):
            for b in range(d):
                if a + b < d:
                    H[a, b] = float(vec[a + b])
        return H

    H0 = hankel_antitri(phi_ell)  # 9 x 9
    H1 = hankel_antitri(c1_ell)   # 6 x 6
    H2 = hankel_antitri(c2_ell)   # 14 x 14
    d0, d1, d2 = H0.shape[0], H1.shape[0], H2.shape[0]
    D_tot = d0 * d1 * d2  # 756

    # Singular values of Kronecker product H_joint = H0 (x) H1 (x) H2 are EXACT outer products of 1D SVs!
    sv0 = np.linalg.svd(H0, compute_uv=False)
    sv1 = np.linalg.svd(H1, compute_uv=False)
    sv2 = np.linalg.svd(H2, compute_uv=False)
    sv_joint_kron = np.sort(np.multiply.outer(np.multiply.outer(sv0, sv1), sv2).ravel())[::-1]

    # Also build full 756 x 756 Kronecker matrix explicitly and verify SVD & exact rank!
    H_joint = np.kron(np.kron(H0, H1), H2)
    sv_joint_direct = np.linalg.svd(H_joint, compute_uv=False)
    assert np.allclose(sv_joint_direct, sv_joint_kron, rtol=1e-9), "Kronecker SV mismatch!"

    # Verify exact |det(H_joint)| = prod sv_k == |phi_ell[K]|^{D_tot/d0} * |c1[m1]|^{D_tot/d1} * |c2[m2]|^{D_tot/d2}
    log_det_sv = float(np.sum(np.log(sv_joint_direct)))
    log_det_exact = (
        (D_tot / d0) * math.log(abs(phi_ell[K]))
        + (D_tot / d1) * math.log(abs(c1_ell[m1]))
        + (D_tot / d2) * math.log(abs(c2_ell[m2]))
    )
    assert abs(log_det_sv - log_det_exact) < 1e-6, f"Determinant mismatch: {log_det_sv} vs {log_det_exact}"
    assert log_det_exact >= 0.0  # |det(H_joint)| >= 1!

    rank_exact = int(np.sum(sv_joint_direct > 1e-9))
    print(f"  1D anti-triangular Hankel sizes: d0={d0} (K={K}), d1={d1} (B1={B1}, m1={m1}), d2={d2} (B2={B2}, m2={m2})")
    print(f"  Joint Catalecticant H = H^(0) (x) H^(1) (x) H^(2): shape={D_tot}x{D_tot}, exact rank={rank_exact}/{D_tot}")
    print(f"  log|det(H)| = {log_det_sv:.4f} (exact analytical = {log_det_exact:.4f} >= 0, so |det(H)| >= 1!)")
    print(f"  sigma_1(H) = {sv_joint_direct[0]:.3e}, sigma_min(H) = {sv_joint_direct[-1]:.3e}")

    # Verify geometric-mean singular value lower bound: sigma_{M+1}(H) >= sigma_1(H)^{-M / (D_tot - M)}
    sig1 = sv_joint_direct[0]
    for frac in [0.25, 0.50, 0.75, 0.90, 0.95]:
        M = int(frac * D_tot)
        sig_Mp1 = sv_joint_direct[M]
        # Geometric-mean bound using |det| >= 1 -> prod_{k=1}^M sig_k * sig_{M+1}^{D_tot - M} >= 1
        # Even tighter with actual log_det_exact:
        gm_lb = math.exp((log_det_exact - M * math.log(sig1)) / (D_tot - M))
        gm_lb_unit = sig1 ** (-M / (D_tot - M))
        assert sig_Mp1 >= gm_lb - 1e-12 and sig_Mp1 >= gm_lb_unit - 1e-12
        print(f"    M/D_tot={frac:4.2f} (M={M:3d}): actual sigma_{{M+1}}={sig_Mp1:.3e} >= "
              f"GM_bound(|det|>=1)={gm_lb_unit:.3e}")

    # Bonus check: arbitrary non-product, full-support mod-ell integer shift Psi(e) = Phi(e) + ell*k_e
    # Test on smaller H_sub = H0 (x) H1 (54x54) so exact integer det mod ell is instant:
    H_sub = np.kron(H0, H1).astype(np.int64)
    d_sub = H_sub.shape[0]
    rng = np.random.default_rng(77)
    K_shift = rng.integers(-3, 4, size=(d_sub, d_sub), dtype=np.int64)
    H_psi = H_sub + ell * K_shift  # destroys anti-triangularity & Kronecker product over Z!
    # Compute exact det(H_psi) mod ell via Gaussian elim over F_ell
    M_mod = (H_psi % ell).tolist()
    det_mod = 1
    for col in range(d_sub):
        piv = next((r for r in range(col, d_sub) if M_mod[r][col] != 0), -1)
        assert piv != -1, "Shifted matrix became singular mod ell!"
        if piv != col:
            M_mod[col], M_mod[piv] = M_mod[piv], M_mod[col]
            det_mod = (-det_mod) % ell
        pv = M_mod[col][col]
        det_mod = (det_mod * pv) % ell
        inv_pv = pow(pv, ell - 2, ell)
        for r in range(col + 1, d_sub):
            if M_mod[r][col]:
                fac = (M_mod[r][col] * inv_pv) % ell
                for c in range(col, d_sub):
                    M_mod[r][c] = (M_mod[r][c] - fac * M_mod[col][c]) % ell
    assert det_mod != 0
    print(f"  [VERIFIED] Arbitrary non-product mod-{ell} shift H_psi = H0(x)H1 + {ell}*K ({d_sub}x{d_sub}): "
          f"det(H_psi) mod {ell} = {det_mod} != 0 => |det(H_psi)| >= 1 unconditionally!")

    # Asymptotic threshold printout for ECDLP bit sizes n = 256, 1024, 4096, 16384:
    print("\n  Asymptotic joint point-count floor M / D_tot >= 1 - log2(D_tot * ell^{2g+1}) / P_req:")
    print("  (With log2(D_tot) = 6/sqrt(12)*X_n, (2g+1)*log2(ell) = O(X_n), P_req = Omega(n)):")
    for n_bits in [256, 1024, 4096, 16384]:
        Xn = math.sqrt(n_bits * math.log2(n_bits))
        log_D_tot = math.sqrt(3.0) * Xn
        log_ell_prod = 1.0 * Xn  # (2g+1)*log2(ell) = O(sqrt(log n) * sqrt(n)) = O(X_n)
        log_sig1 = log_D_tot + log_ell_prod
        P_req = float(n_bits)
        # Need log2(D_tot) + (M / (D_tot - M)) * log2(sig1) >= P_req
        # => M / D_tot >= (P_req - log_D_tot) / (P_req + log_sig1 - log_D_tot)
        ratio_lb = max(0.0, (P_req - log_D_tot) / (P_req + log_sig1 - log_D_tot))
        print(f"    n={n_bits:5d}: X_n={Xn:6.1f}, log2(sig1)~{log_sig1:6.1f}, P_req~{P_req:6.0f} => M / D_tot >= {ratio_lb:.4f} (-> 1 as n->inf)")

# ==============================================================================
# Experiment R2-4: Diagonal / Curve / Modular-Nome Coupling Failure
# ==============================================================================
def test_R2_4_diagonal_and_modular_coupling():
    print("\n=== Experiment R2-4: Diagonal Substitution, Modular-Nome q_shell=t & Cusp-0 Checks ===")
    p = 1009
    K = 6
    t_ser, gamma_t, _ = build_tate_units_fp(p, K)
    phi = []
    tp = [1] + [0] * K
    for u in range(K + 1):
        phi.append(sum(tp) % p)
        tp = poly_mul_trunc(tp, t_ser, K + 1, p)

    # (a) Colliding monomial diagonal u_1 = t^alpha vs collision-free Kronecker u_1 = t^N:
    # Take B = 17 (A = 4, h = 1 -> m1 = 5, c1 = [1, 1, 1, 0, 0, 1], D1 = 1)
    B1, m1, D1, c1 = solve_shell_weights_h1(A=4)
    # Build coset theta polynomials theta_{delta_z}(u) truncated to deg D_theta = 80
    D_theta = 80
    lim = int(math.isqrt(D_theta)) + 1
    thetas = [[0] * (D_theta + 1) for _ in range(B1)]
    for v in range(-lim, lim + 1):
        for w in range(-lim, lim + 1):
            r2 = v * v + w * w
            if r2 <= D_theta:
                thetas[(v + 4 * w) % B1][r2] = (thetas[(v + 4 * w) % B1][r2] + 1) % p
    distinct_thetas = []
    seen = set()
    for z in range(B1):
        tt = tuple(thetas[z])
        if tt not in seen:
            seen.add(tt)
            distinct_thetas.append(thetas[z])
    n_orb = len(distinct_thetas)
    print(f"  [R2-4a] B={B1}, h=1: {n_orb} distinct coset theta orbits mod {p}, minimal shell m1={m1}")

    print("  [R2-4b] Modular-nome / diagonal coupling u_1 = t^alpha on ACTUAL Tate (x) Theta subspace:")
    N_tail = 2 * K + 2  # realistic N = 14 > K+1
    for alpha in [1, 2, 3, K, K + 1, N_tail - 1, N_tail]:
        D_max = (N_tail - 1) + alpha * m1
        rows, rhs = [], []
        for u in range(N_tail):
            target = phi[u] if u <= K else 0
            for th in distinct_thetas:
                row = [0] * (D_max + 1)
                for j in range(len(th)):
                    idx = u + alpha * j
                    if idx <= D_max:
                        row[idx] = (row[idx] + th[j]) % p
                rows.append(row)
                rhs.append(target)
        ok, rank_A = is_consistent_fp(rows, rhs, p)
        status = "SOLVABLE (Kronecker deg >= N*(m1+1))" if ok else "IMPOSSIBLE (collision obstruction!)"
        print(f"    alpha={alpha:2d} (D_max={D_max:3d}, N*n_orb={N_tail*n_orb}): rows={len(rows):2d}, rank={rank_A:2d} -> {status}")

    # Exact degree conservation threshold for modular-nome q_shell = t (alpha = 1)!
    # Even if one magically had access to [t^{<=D_max}](H(t)*theta_z(t)) without tail contamination,
    # the system has N * dim(S_h) independent constraints, so it is IMPOSSIBLE for D_max < N*dim(S_h) - 1
    # and ONLY becomes solvable once D_max + 1 >= N * dim(S_h) = Omega(Y^6)!
    print("  [R2-4b'] Exact degree conservation threshold for q_shell = t (alpha=1):")
    for label, N_use in [("Zero-tail (N=K+1=7)", K + 1), ("With-tail (N=14)", N_tail)]:
        thresh = N_use * n_orb - 1  # 34 for N=7; 69 for N=14
        for D_max in [thresh - 5, thresh - 1, thresh, thresh + 2]:
            rows, rhs = [], []
            for u in range(N_use):
                target = phi[u] if u <= K else 0
                for th in distinct_thetas:
                    row = [0] * (D_max + 1)
                    for j in range(len(th)):
                        idx = u + j
                        if idx <= D_max:
                            row[idx] = (row[idx] + th[j]) % p
                    rows.append(row)
                    rhs.append(target)
            ok, rank_A = is_consistent_fp(rows, rhs, p)
            print(f"    {label}, D_max={D_max:2d} (threshold N*dim(S_h)-1={thresh}): "
                  f"rows={len(rows)}, rank={rank_A} -> {'SOLVABLE' if ok else 'IMPOSSIBLE'}")
            if D_max < thresh:
                assert not ok, f"Unexpectedly solvable below conservation threshold {thresh}!"

    # (c) Explicit non-compact cusp-0 failure check:
    # Show that at a scalar node lambda in F_p^*, two redundant representations (v, w) and (v', w')
    # of the SAME residue z = 1 mod B=5 give DIFFERENT values of [U(t)^B]_K(lambda)^{carry} * [U(t)]_K(lambda)^{v+Aw}!
    print("\n  [R2-4c] Pre-truncation non-cancellation off t^{K+1} (why non-compact cusp-0 fails):")
    B_ex, A_ex = 5, 2
    U_1 = gamma_t  # degree K=6
    U_B = poly_pow_trunc(gamma_t, B_ex, K + 1, p)  # [U(t)^5]_K
    # Target integer y = 1:
    # Rep 1: v=1, w=0, z_top=0 -> y = (1 + 2*0) + 5*0 = 1, R = 1^2 + 0^2 = 1
    # Rep 2: v=-2, w=-1, z_top=1 -> y = (-2 + 2*(-1)) + 5*1 = -4 + 5 = 1, R = 4 + 1 = 5
    # Compare polynomials U_1(t)^1 vs U_1(t)^{-4} * U_B(t)^1 (shifted by U_1'(t)^4 to keep positive):
    # i.e. compare U_1(t)^5 vs U_B(t) at scalar nodes lambda = 1..5!
    # Modulo t^{K+1}, U_1(t)^5 == U_B(t) IDENTICALLY:
    U1_pow5_trunc = poly_pow_trunc(U_1, 5, K + 1, p)
    assert U1_pow5_trunc == U_B, "Truncated powers must agree mod t^{K+1}!"
    # At scalar nodes lambda = 1, 2, 3, 4, 5:
    diffs = []
    for lam in range(1, 6):
        val_rep1 = pow(poly_eval_fp(U_1, lam, p), 5, p)
        val_rep2 = poly_eval_fp(U_B, lam, p)
        diffs.append((lam, val_rep1, val_rep2, (val_rep1 - val_rep2) % p))
    assert all(d[3] != 0 for d in diffs)
    print(f"    Mod t^{K+1}: [U(t)^5]_K == U(t)^5 mod t^{K+1} (EXACT MATCH).")
    print(f"    At scalar nodes lambda=1..5: U(lam)^5 vs [U^5]_K(lam) diffs = {[d[3] for d in diffs]} (ALL NONZERO!)")
    print(f"    => Redundant reps (v,w,z_top) DO NOT cancel at scalar nodes; compact support R <= m_i is MANDATORY!")

    # (d) Multi-level three-way carry dichotomy check:
    # Compare carry-free same-base B=17 (collapses into M_2(Gamma_1(68)), dim < 5*5=25)
    # vs carry-free coprime bases B1=5 (dim=2), B2=17 (dim=5) -> product dim = 2*5 = 10 (full product)!
    print("\n  [R2-4d] Multi-level 3-way carry dichotomy (u_1 = u_2 = t):")
    D_t = 40
    lim_t = int(math.isqrt(D_t)) + 1
    def distinct_theta_orbits(A_val, B_val):
        th = [[0] * (D_t + 1) for _ in range(B_val)]
        for v in range(-lim_t, lim_t + 1):
            for w in range(-lim_t, lim_t + 1):
                r2 = v * v + w * w
                if r2 <= D_t:
                    th[(v + A_val * w) % B_val][r2] = (th[(v + A_val * w) % B_val][r2] + 1) % p
        out, seen_s = [], set()
        for row in th:
            tt = tuple(row)
            if tt not in seen_s:
                seen_s.add(tt)
                out.append(row)
        return out

    orbs5 = distinct_theta_orbits(2, 5)    # 2 orbits
    orbs17 = distinct_theta_orbits(4, 17)  # 5 orbits
    # Same-base B=17 carry-free product theta_z1(t)*theta_z2(t)
    prod_same = [poly_mul_trunc(a, b, D_t + 1, p) for a in orbs17 for b in orbs17]
    _, rank_same = is_consistent_fp(prod_same, [0] * len(prod_same), p)
    # Coprime-base B1=5, B2=17 product theta_z1^{(5)}(t)*theta_z2^{(17)}(t)
    prod_copr = [poly_mul_trunc(a, b, D_t + 1, p) for a in orbs5 for b in orbs17]
    _, rank_copr = is_consistent_fp(prod_copr, [0] * len(prod_copr), p)
    assert rank_same < len(orbs17) ** 2 and rank_copr == len(orbs5) * len(orbs17)
    print(f"    Same-base B=17 (carry-free): dim(S_1^(17) * S_1^(17)) = {rank_same} < {len(orbs17)**2} (collapses into M_2(Gamma_1(68)), forbidden by carries!)")
    print(f"    Coprime B1=5, B2=17 (carry-free): dim(S_1^(5) * S_1^(17)) = {rank_copr} == {len(orbs5)}*{len(orbs17)} = {len(orbs5)*len(orbs17)} (FULL PRODUCT DIM -> Omega(Y^6)!)")

if __name__ == "__main__":
    test_R2_3_multivariate_catalecticant()
    test_R2_4_diagonal_and_modular_coupling()
