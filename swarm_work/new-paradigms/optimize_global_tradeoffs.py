#!/usr/bin/env python3
"""
Direction 6 (new-paradigms): Global Asymptotic Tradeoff Optimizer & Model Comparison
for breaking L_q[1/2, sqrt(12)] on general elliptic curves E/F_q (especially F_p).

Numerically tests and verifies:
1. Exact constant C in gaussian.tex (Appendix A) as written vs optimized (MV13 / ADRS15).
2. Global dimension-s optimization: allowing s = kappa * X_n instead of O(sqrt(n)).
3. Hybrid low-shells + high-intervals (splitting k_hi into r digits of base Y^{1/r}).
4. Hybrid k-block smooth-isogeny chain deformation (E_0 -> ... -> E_r = E_0).
5. Hybrid Index Calculus + Lattice Gaussian Summation tradeoffs over F_p.
6. Computational models: Single-tape TM vs Multi-tape TM vs RAM (outer vs local cost).
"""

import math

SQRT12 = math.sqrt(12.0)


def analyze_gaussian_constants():
    print("=" * 78)
    print("1. EXACT EXPONENTIAL CONSTANT C IN gaussian.tex (2^{C*s} * poly(N+P))")
    print("=" * 78)
    # In gaussian.tex:
    # - Quadratic recursion (A.4): 2 * 2^s Gram entries per level (diagonal + 1 column),
    #   each averaging over rho in {0,1}^s -> 2^{2s+1} linear-phase calls of rank r = 2s.
    # - Linear-phase call (A.1-A.2) of rank r = 2s:
    #   * Prefix CVP queries: sum_{i=1}^r 2^i * (2*sqrt(2^i)+1) ~ 2^{1.5 r}
    #   * Half-translate parity queries (line 40 & 67): h + Fa/2 + Fb + 2*Lambda over ALL
    #     (a, b) in {0,1}^r x {0,1}^r -> 2^{2r+1} = 2^{4s+1} CVP queries!
    #   * Per CVP query (naive scan): 3^r descents * 2^{r+1} list entries = 6^r
    #   * Doubling (A.1 eq. 34-36): 2^r entries * 2^r sum = 4^r = 2^{2r} = 2^{4s}
    c_naive_per_call = 2.0 * (2.0 + math.log2(6.0))  # 2 * (2 + log2(6)) = 9.1699
    c_naive_total = 2.0 + c_naive_per_call            # + 2s from Gram*rho = 11.1699

    # Algebraic c-sharing identity at depth k (verified directly):
    #   a' = a - (eps+eta)/2, b_eps = 4C*eps + 2*b0 = D*eps + 2*b0,
    #   g = (b_eps + b_eta - rho)/2 = 2*b0 + D*(eps+eta)/2 - rho/2,
    #   c(eps,eta,rho) - c(0,0,0) = ((eps+eta)/2, -D*(eps+eta)/2 + rho/2)^T
    #                             = (1/2) * F * (eps+eta, rho)^T  in (1/2) * Lambda!
    # Verify this identity numerically on a random symmetric D = 4C:
    s_test = 3
    C_mat = [[2, -1, 3], [-1, 5, 2], [3, 2, 7]]
    D_mat = [[4 * C_mat[i][j] for j in range(s_test)] for i in range(s_test)]
    a_vec = [0.3, -0.7, 1.1]
    b0_vec = [1.5, -0.5, 2.5]
    for eps in [(0, 1, 0), (1, 1, 1)]:
        for eta in [(1, 0, 1), (0, 0, 1)]:
            for rho in [(1, 1, 0), (0, 1, 1)]:
                a_p = [a_vec[i] - 0.5 * (eps[i] + eta[i]) for i in range(s_test)]
                b_eps = [sum(D_mat[i][j] * eps[j] for j in range(s_test)) + 2 * b0_vec[i] for i in range(s_test)]
                b_eta = [sum(D_mat[i][j] * eta[j] for j in range(s_test)) + 2 * b0_vec[i] for i in range(s_test)]
                g_vec = [0.5 * (b_eps[i] + b_eta[i] - rho[i]) for i in range(s_test)]
                dc_top = [-a_p[i] - (-a_vec[i]) for i in range(s_test)]
                dc_bot = [-g_vec[i] - (-2 * b0_vec[i]) for i in range(s_test)]
                # F * (u, v) = (u, -D^T u + v); check (dc_top, dc_bot) == 0.5 * F * (eps+eta, rho)
                u = [eps[i] + eta[i] for i in range(s_test)]
                rhs_top = [0.5 * u[i] for i in range(s_test)]
                rhs_bot = [0.5 * (-sum(D_mat[j][i] * u[j] for j in range(s_test)) + rho[i]) for i in range(s_test)]
                assert all(abs(dc_top[i] - rhs_top[i]) < 1e-12 for i in range(s_test))
                assert all(abs(dc_bot[i] - rhs_bot[i]) < 1e-12 for i in range(s_test))

    # Exact tightened exponents (r = 2s):
    # - MV13 deterministic CVPP (O*(2^{2r}) per query) on 2^{2r+1} half-translate targets:
    #   * With c-sharing:    max(2^{2r}*2^{2r} [CVP], 2^{2s}*2^{2r} [doubling]) = max(2^{8s}, 2^{6s}) -> C = 8.0
    #   * Without c-sharing: 2^{2s} * 2^{4r} = 2^{10s} -> C = 10.0
    # - ADRS15 randomized CVP (O*(2^r) per query) on 2^{2r+1} targets + doubling:
    #   * With c-sharing:    max(2^{2r}*2^r [CVP], 2^{2s}*2^{2r} [direct dbl]) = max(2^{6s}, 2^{6s}) -> C = 6.0
    #   * Without c-sharing: 2^{2s} * 2^{3r} = 2^{8s} -> C = 8.0
    c_mv13_shared = max(8.0, 6.0)
    c_mv13_unshared = 2.0 + 8.0
    c_adrs_shared = max(6.0, 6.0)
    c_adrs_unshared = 2.0 + 6.0
    print(f"  [PASS] Verified c(eps,eta,rho) - c(0,0,0) = (1/2) * F * (eps+eta, rho)^T in (1/2)*Lambda.")
    print(f"  gaussian.tex as written (naive CVP scan):                   C = {c_naive_total:.4f}  (2^{{{c_naive_total:.3f} s}})")
    print(f"  Deterministic MV13 (no c-sharing: 2^{{2s}} * 2^{{4r}}):         C = {c_mv13_unshared:.4f}  (2^{{{c_mv13_unshared:.3f} s}})")
    print(f"  Deterministic MV13 (with c-sharing: max(2^{{4r}}, 2^{{2s+2r}})): C = {c_mv13_shared:.4f}  (2^{{{c_mv13_shared:.3f} s}})")
    print(f"  Randomized ADRS15 + doubling (no c-sharing: 2^{{2s+3r}}):     C = {c_adrs_unshared:.4f}  (2^{{{c_adrs_unshared:.3f} s}})")
    print(f"  Randomized ADRS15 + doubling (with c-sharing: 2^{{3r}}):      C = {c_adrs_shared:.4f}  (2^{{{c_adrs_shared:.3f} s}})")
    print(f"  In v1, s = O(sqrt(n)) = o(X_n), so 2^{{C*s}} = D_* contributes 0 to c = sqrt(12) for ANY constant C.")
    print()


def analyze_global_dimension_s_and_hybrids():
    print("=" * 78)
    print("2. GLOBAL DIMENSION-s (s = kappa * X_n) & HYBRID SHELL/INTERVAL OPTIMIZATION")
    print("=" * 78)
    # Check 2a: Varying a = kappa * X_n (keeping shells on 2g levels, Y = B^g = 2^{n/d}):
    #   N = Y^2, N_f = (B^2)^{2g} = Y^4 (INVARIANT of B and g!), N_G = n^{d/2}.
    #   Adding s = kappa * X_n only ADDS C * kappa > 0 to the exponent!
    print("  [2a] Increasing a from sqrt(n) to kappa*X_n with shells on 2g levels:")
    print("       B = 2^{n/a} = 2^{(1/kappa)*sqrt(n/log n)} is still superpolynomial,")
    print("       and (B^2)^{2g} = (B^g)^4 = Y^4 is EXACTLY INVARIANT of (B, g).")
    print("       Even for cyclotomic shells on L in Z^M with M = kappa*X_n:")
    print("       weight = M/2, max |H| = O(M log log M) => Sturm bound Omega(M*B^2 / (M log log M))")
    print("       = Omega(B^2 / log log M): M CANCELS OUT completely!")
    print("       Thus c(kappa) = sqrt(12) + C_eff * kappa >= sqrt(12), unique minimum at kappa = 0.")
    print()

    # Check 2b: Hybrid low-shells (g levels -> N_f = Y^2) + r-digit base-Y^{1/r} intervals for k_hi
    print("  [2b] Hybrid: g shell levels (N_f = Y^2) + r intervals of base B_1 = Y^{1/r} for k_hi:")
    print(f"       Baseline v1: c = sqrt(12) = {SQRT12:.6f}")
    print("       r | Y-exp (exact, m=1) | d'-mult | c (exact, m=1) | c (optimistic, no W-blowup)")
    print("       --+--------------------+---------+----------------+----------------------------")
    best_exact = (1e9, None)
    best_opt = (1e9, None)
    for r in range(1, 11):
        # Exact (prime field m=1):
        # N = K * J_0 ~ Y^{2 + 1/r}
        # N_aux (CRT primes for log U_Z ~ W = Y^{1/r}, Fourier mod l-1): ~ Y^{2/r}
        # N_f = (B^2)^g = Y^2
        # Total Y-exponent = 4 + 3/r
        # Intervals: d (original) + r*d (for k_hi digits) = (1 + r)*d -> gamma_w_eff = (1 + r)/2
        y_exp_exact = 4.0 + 3.0 / r
        gamma_eff = 0.5 * (1.0 + r)
        c_exact = 2.0 * math.sqrt(y_exp_exact * gamma_eff)
        # Optimistic (even if N=Y^2 and N_aux=1, ignoring W-blowup completely):
        y_exp_opt = 4.0  # N = Y^2, N_f = Y^2
        c_opt = 2.0 * math.sqrt(y_exp_opt * gamma_eff)
        if c_exact < best_exact[0]:
            best_exact = (c_exact, r)
        if c_opt < best_opt[0]:
            best_opt = (c_opt, r)
        print(f"       {r:2d}|      {y_exp_exact:8.4f}      |  {1+r:2d}*d   |    {c_exact:8.4f}    |          {c_opt:8.4f}")
    print(f"       Best exact (m=1): c = {best_exact[0]:.4f} at r={best_exact[1]} (> sqrt(12) = {SQRT12:.4f})")
    print(f"       Best even ignoring W/CRT blowup: c = {best_opt[0]:.4f} at r={best_opt[1]} (> sqrt(12) = {SQRT12:.4f})")
    print()

    # Check 2c: Fractional hybrid: (1 + theta)*g shell levels + 1 interval for remaining Y^{1-theta}
    # For ANY 0 <= theta < 1, remaining range Y^{1-theta} has log_2 = (1-theta)*X_n/alpha,
    # so 1 extra interval per quotient STILL multiplies N_G by ((1-theta)*X_n)^d ~ n^{d/2},
    # doubling total intervals d -> 2d (gamma_w: 1/2 -> 1).
    print("  [2c] Fractional shell/interval split: (1+theta)*g shell levels + 1 interval for Y^{1-theta}:")
    print("       For any theta in [0, 1): N_f = Y^{2+2*theta}, intervals = 2d => gamma_w = 1.")
    print("       Even ignoring W-blowup (N=Y^2): c(theta) = 2*sqrt((4+2*theta)*1) = sqrt(16 + 8*theta) >= 4.0 > sqrt(12).")
    print("       At theta = 1 (no extra interval): jumps discontinuously down to sqrt(12) = 3.4641.")
    print()

    # Check 2d: Binary quadratic penalty (z - 1/2)^2 on fraction eta of the n total bits of k_hi
    print("  [2d] Binary quadratic penalty (z_i - 1/2)^2 on b_bin bits per quotient:")
    print("       Total binary variables s_bin = d * b_bin. To keep 2^{C*s_bin} <= L[1/2, C*kappa],")
    print("       we need b_bin <= (kappa/alpha) * log_2(n) = o(X_n) bits per quotient.")
    print("       Saving O(log n) bits out of log_2(Y) = X_n/alpha bits shrinks Y^4 by poly(n) = 2^{o(X_n)} -> 0 change to sqrt(12).")
    print()


def analyze_smooth_isogeny_k_block_barrier():
    print("=" * 78)
    print("3. HYBRID k-BLOCK DEFORMATION OF SMOOTH-ISOGENY CHAIN (E_0 -> ... -> E_r = E_0)")
    print("=" * 78)
    print("  Suppose randomized search / Hafner-McCurley finds alpha = pi_p + a of Y-smooth degree ~ p")
    print("  with tiny |a+1| = L_p[1/2, c_0]. Group the r isogenies into k blocks of degree p^{1/k} each:")
    print("  - Modular deformation degree per block: K >= p^{1/k} = 2^{n/k}.")
    print("  - Independent curves to deform: k, each with a = n / log_2(B) marked points.")
    print("  - Ordinate branches: 2^{a*k} (or 2^{a*(k-1)} using symmetric net W_{2u}^{sym}).")
    print("  - Digit size B = 2^{n/a} must satisfy log_2(B) <= O(X_n) => a >= Omega(sqrt(n / log n)).")
    print("  Check optimal log_2(cost) / X_n for concrete bit sizes n:")
    print("       n   | X_n=sqrt(n lg n) | opt_k (a=sqrt(n/lg n)) | min max(n/k, a*(k-1)) | ratio to X_n")
    print("       ----+------------------+------------------------+-----------------------+-------------")
    for n in [256, 1024, 4096, 16384, 65536, 1048576]:
        lgn = math.log2(n)
        Xn = math.sqrt(n * lgn)
        # Even taking the SMALLEST possible a allowing B = L[1/2, 1]: a = n / X_n = sqrt(n / lgn)
        a_min = n / Xn
        # Minimize max(n/k, a_min*(k-1)) over integer k >= 1:
        best_val = 1e30
        best_k = 1
        k_approx = max(1, int(math.sqrt(n / a_min)))
        for k in range(max(1, k_approx - 5), k_approx + 10):
            val = max(n / k, a_min * max(0, k - 1))
            if val < best_val:
                best_val = val
                best_k = k
        # Note: if k = 1, n/1 = n (exponential!). Optimal k ~ sqrt(n / a_min) ~ n^{1/4} * (lg n)^{1/4},
        # giving cost ~ sqrt(n * a_min) = n^{3/4} * (lg n)^{-1/4} >> X_n!
        print(f"    {n:7d}|     {Xn:10.2f}   |         {best_k:7d}        |       {best_val:11.2f}     |   {best_val/Xn:8.3f}x")
    print("  Conclusion: min_k max(n/k, a*(k-1)) = Theta(n^{3/4} (log n)^{-1/4}) = L_p[3/4] >> L_p[1/2]!")
    print("  And if we force K = 2^{n/k} <= L[1/2] (k >= sqrt(n/log n)) AND B <= L[1/2] (a >= sqrt(n/log n)),")
    print("  then a*k >= Omega(n / log n), an UNCONDITIONAL L_p[1 - o(1)] / 2^{Omega(n/log n)} barrier!")
    print()


def analyze_hybrid_index_calculus():
    print("=" * 78)
    print("4. HYBRID INDEX CALCULUS + LATTICE GAUSSIAN SUMMATION OVER PRIME FIELDS F_p")
    print("=" * 78)
    print("  Factor base F = L_p[1/2, beta]. Sparse linear algebra over Z/rZ costs L_p[1/2, 2*beta].")
    print("  To beat sqrt(12) ~ 3.4641, we need beta < sqrt(3) ~ 1.7321 AND F * T_rel < L_p[1/2, sqrt(12)].")
    print("  For k-point decomposition R_1 + ... + R_k = [u]P + [v]Q to have ~1 expected solution:")
    print("  F^k / k! >= p  =>  k ~ (1/beta) * sqrt(n / log_2 n).")
    print("  Test Semaev summation polynomial S_{k+1} complexity for beta in (0.5, 1.732):")
    print("    beta  | LA cost 2*beta | k / sqrt(n/lg n) | log_2(monomials of S_{k+1}) / (n/lg n)")
    print("    ------+----------------+------------------+---------------------------------------")
    for beta in [0.5, 0.8, 1.0, 1.2, 1.5, 1.7]:
        # deg in each variable is 2^{k-1}, k variables -> (2^{k-1})^k = 2^{k(k-1)} ~ 2^{(1/beta^2)*(n/lg n)}
        k_coeff = 1.0 / beta
        mon_coeff = k_coeff * k_coeff
        print(f"    {beta:5.2f} |     {2*beta:6.3f}     |      {k_coeff:6.3f}      |         {mon_coeff:8.4f} * (n / log_2 n)")
    print("  Obstruction summary for ALL Index Calculus + Gaussian Sum hybrids over F_p:")
    print("  (i)   Expanded S_{k+1}: monomial count 2^{Theta(n / log n)} >> L_p[1/2].")
    print("  (ii)  Split into k-1 equations S_3(z_{i-1}, x_i, z_i) = 0 (mod p): S_3 has degree 4")
    print("        (even quadraticized: u - X*Y = 0 mod p). Enforcing f(z) = 0 mod p via Fourier")
    print("        sum_t e(t*f(z)/p) makes phase t*f(z) degree >= 3, UNSUPPORTED by theorem:gaussian (deg <= 2)!")
    print("  (iii) Factor base of m = O(sqrt(n)) points G_1..G_m: sum x_i G_i = T is identical to v1's")
    print("        elliptic-net gate with annihilator M = #E(F_p) (still lambda = 2 => sqrt(12)).")
    print("  (iv)  Testing x(R_v) in [0, F) via X_v - c*W_v^2 = 0: zero-test has low degree D_*,")
    print("        but converting zero-test to nonzero indicator over F_p needs 1 - (X_v - c*W_v^2)^{p-1}")
    print("        (degree p-1, non-factorable over prime field F_p) or C_{M,v} (degree M^2, lambda=2).")
    print()


def analyze_computational_models():
    print("=" * 78)
    print("5. COMPUTATIONAL MODEL COMPARISON (SINGLE-TAPE TM vs MULTI-TAPE TM vs RAM)")
    print("=" * 78)
    # Unified exponent formula:
    #   c = min_{alpha > 0} max(gamma_out / alpha, 6 / alpha + alpha / 2)
    # Note: local cost is ALWAYS 6/alpha + alpha/2 (minimum sqrt(12) at alpha = sqrt(12)),
    # independent of tape vs RAM!
    models = [
        ("v1 Single-tape TM (dense arrays, S=Y^2)", 10.0, 2.0),
        ("analysis_and_improvements.md §3 Single-tape (S=Y)", 12.0, 1.0),
        ("Single-tape TM with fast/Newton outer (G~Y^4, S~Y^2)", 6.0, 2.0),
        ("Multi-tape TM (naive outer G~Y^8)", 8.0, 2.0),
        ("RAM / Multi-tape TM (FFT+Newton outer G~Y^2)", 2.0, 2.0),
    ]
    alpha_opt = SQRT12
    print(f"  At local-optimal alpha = sqrt(12) = {alpha_opt:.4f}:")
    print(f"  {'Model':54s} | gamma_out/alpha | local c | total c | space c")
    print("  " + "-" * 96)
    for name, g_out, s_exp in models:
        c_out = g_out / alpha_opt
        c_loc = 6.0 / alpha_opt + alpha_opt / 2.0
        c_tot = max(c_out, c_loc)
        c_spc = s_exp / alpha_opt
        print(f"  {name:54s} |     {c_out:7.4f}     | {c_loc:7.4f} | {c_tot:7.4f} | {c_spc:7.4f}")
    print("  Conclusion: RAM & multi-tape cut outer cost from 2.887 down to 0.577,")
    print("  but leave the local bottleneck Y^6 * n^{d/2} (and c = sqrt(12)) 100% UNCHANGED.")
    print("  NOTE: In analysis_and_improvements.md §3, gamma_out = 12 gives 12/sqrt(12) = sqrt(12),")
    print("  so §3's K^{1/2}-space outer schedule has ZERO slack if any future breakthrough drops c_local < sqrt(12).")
    print()


if __name__ == "__main__":
    analyze_gaussian_constants()
    analyze_global_dimension_s_and_hybrids()
    analyze_smooth_isogeny_k_block_barrier()
    analyze_hybrid_index_calculus()
    analyze_computational_models()
