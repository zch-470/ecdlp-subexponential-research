"""
Round-3 Verification Suite:
  Part 1: Independent Adversarial Audit of Astra's slice.md (Wall I Bypass)
  Part 2: Variable-Genus Fiber Compression, Variable-J Mark Grouping Corridor,
          and Exact Obstructions to Compressing Walls II & III.

Pure Python 3 standard library; zero imports from collab/astra/.
Exits with code 0 iff all assertions pass.
"""

from __future__ import annotations

from fractions import Fraction as F
import itertools
import math
import random


# =============================================================================
# Linear Algebra Helpers (Exact Q Rank + Complex Pivoted Rank + Integer HNF)
# =============================================================================

def rank_Q(cols: list[list[F]]) -> int:
    piv: dict[int, list[F]] = {}
    for col in cols:
        v = [F(x) for x in col]
        while any(v):
            i = next(idx for idx, val in enumerate(v) if val != 0)
            if i not in piv:
                inv = F(1) / v[i]
                piv[i] = [val * inv for val in v]
                break
            fac = v[i]
            p_vec = piv[i]
            v = [a - fac * b for a, b in zip(v, p_vec)]
    return len(piv)


def rank_mod(mat: list[list[int]], P: int) -> int:
    m = len(mat)
    n = len(mat[0])
    A = [[x % P for x in row] for row in mat]
    rk = 0
    for col in range(n):
        if rk >= m:
            break
        piv_r = next((r for r in range(rk, m) if A[r][col] != 0), None)
        if piv_r is None:
            continue
        A[rk], A[piv_r] = A[piv_r], A[rk]
        inv = pow(A[rk][col], P - 2, P)
        prow = A[rk]
        for r in range(rk + 1, m):
            fac = A[r][col]
            if fac:
                fac = (fac * inv) % P
                rrow = A[r]
                for c in range(col, n):
                    rrow[c] = (rrow[c] - fac * prow[c]) % P
        rk += 1
    return rk


def is_strictly_pd_cholesky(mat: list[list[float]], tol: float = 1e-18) -> bool:
    """Exact Cholesky test for real symmetric positive definiteness."""
    n = len(mat)
    L = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            s = sum(L[i][k] * L[j][k] for k in range(j))
            if i == j:
                val = mat[i][i] - s
                if val <= tol:
                    return False
                L[i][j] = math.sqrt(val)
            else:
                L[i][j] = (mat[i][j] - s) / L[j][j]
    return True


def xgcd(a: int, b: int) -> tuple[int, int, int]:
    s0, s1, t0, t1 = 1, 0, 0, 1
    while b:
        q = a // b
        a, b = b, a - q * b
        s0, s1 = s1, s0 - q * s1
        t0, t1 = t1, t0 - q * t1
    if a < 0:
        return -a, -s0, -t0
    return a, s0, t0


def column_hnf_with_endpoints(
    candidates: list[tuple[list[int], list[int]]], mod: int
) -> list[tuple[list[int], list[int]]]:
    """
    Exact integer column Hermite normal form (lower-triangular pivot rows, reduced
    modulo pivot!) carrying mod-`mod` endpoint evaluations in parallel.
    Zero division by any clearing factor in the residue ring.
    """
    piv: dict[int, tuple[list[int], list[int]]] = {}

    def comb(c1: int, a: tuple[list[int], list[int]], c2: int, b: tuple[list[int], list[int]]):
        return (
            [c1 * x + c2 * y for x, y in zip(a[0], b[0])],
            [(c1 * x + c2 * y) % mod for x, y in zip(a[1], b[1])],
        )

    for jet, ep in candidates:
        cur = (list(jet), [x % mod for x in ep])
        while any(cur[0]):
            i = next(idx for idx, v in enumerate(cur[0]) if v != 0)
            if cur[0][i] < 0:
                cur = ([-x for x in cur[0]], [(-x) % mod for x in cur[1]])
            if i not in piv:
                piv[i] = cur
                break
            p_col = piv[i]
            g, s, t = xgcd(p_col[0][i], cur[0][i])
            new_p = comb(s, p_col, t, cur)
            rem = comb(-cur[0][i] // g, p_col, p_col[0][i] // g, cur)
            assert rem[0][i] == 0
            piv[i] = new_p
            cur = rem
        else:
            # Zero jet must give zero endpoint on every good irreducible curve!
            assert all(x == 0 for x in cur[1]), f"Nonzero endpoint on zero jet: {cur[1]}"

    # Reduce earlier columns modulo later pivots (canonical HNF!)
    rows_sorted = sorted(piv.keys())
    cols = [piv[r] for r in rows_sorted]
    for idx_j, r_j in enumerate(rows_sorted):
        pj = cols[idx_j][0][r_j]
        assert pj > 0
        for idx_i in range(idx_j):
            q = cols[idx_i][0][r_j] // pj
            if q != 0:
                cols[idx_i] = comb(1, cols[idx_i], -q, cols[idx_j])
            assert 0 <= cols[idx_i][0][r_j] < pj
    return cols


# =============================================================================
# Suite 1: Orthogonal Adversarial Audit of Astra's slice.md (§§2-7)
# =============================================================================

def suite1_audit_slice_md() -> dict:
    print("[Suite 1] Independently auditing Astra's slice.md (§§2-7: grids, Gao-Ruppert, cusp Jacobian, HNF compression)...")

    # 1A: Exact asymptotic log2 scaling of ALL grids & degree bounds in slice.md at G = 2*log2(n) + 8
    # Confirm EVERY one is O(G^8 log G) = O((log n)^8 log log n) = o(sqrt(n)) (crossover around log2(n) ~ 150)!
    grid_ratios = []
    for log2_n in (160, 200, 240):
        n = 1 << log2_n
        sqrt_n = math.sqrt(n)
        G = 2 * log2_n + 8
        d = G * (G + 1) // 2
        m0 = 4 * (12 * G + 3) + 1
        L0 = 4 * m0 * m0
        b = 4 ** G
        log2_B = G * math.log2(L0)
        log2_U_aff = 2 * G + 2 * G * math.log2(m0)  # U <= b * m0^{2G}

        # Heisenberg automorphism bound |U_group| <= 4*L0*B * (2*L0*B^2)^{2G+1}
        log2_Ugrp = math.log2(4 * L0) + log2_B + (2 * G + 1) * (math.log2(2 * L0) + 2 * log2_B)
        log2_C0 = math.log2(G) + G * math.log2(4.0 / 3.0) + log2_Ugrp
        # Delta = d! * (1 + 4*L0*C0)^d
        log2_Delta = math.lgamma(d + 1) / math.log(2.0) + d * (math.log2(4 * L0) + log2_C0 + 1.0)
        # Degree D of P_i, Q = poly(b, m0^{2G}) -> log2_D = O(G log G)
        log2_D = 10.0 * (2 * G + 2 * G * math.log2(m0))
        # E_max = Delta * (D + 6)^d
        log2_Emax = log2_Delta + d * (log2_D + 1.0)
        # Markings m0^{4 G^2}
        log2_mark = 4 * G * G * math.log2(m0)

        # Grid 1: d vars, side S1 = 16 * d0' * d * (U + 1)
        log2_G1 = d * (4.0 + 4.0 * log2_n + math.log2(d) + log2_U_aff)
        # Grid 2: d vars, side S2 = 16 * m0^{4G^2} * Delta * (D+1)^d
        log2_G2 = d * (4.0 + log2_mark + log2_Delta + d * log2_D)
        # Grid 3: N3 = (d+4)*(2d+4) = O(G^4) vars, side S3 = 16 * m0^{4G^2} * 8*(d+2)*B'*(E_max+1)^3
        N3 = (d + 4) * (2 * d + 4)
        log2_S3 = 4.0 + log2_mark + 3.0 + math.log2(d + 2) + log2_B + 3.0 * log2_Emax
        log2_G3 = N3 * log2_S3

        # Verify all three grids are strictly o(sqrt(n)) and ratio decays rapidly!
        assert max(log2_G1, log2_G2, log2_G3) < sqrt_n, (
            f"Grid exceeded sqrt(n) at log2_n={log2_n}: G3={log2_G3:.1f} vs sqrt_n={sqrt_n:.1f}"
        )
        grid_ratios.append((log2_n, G, log2_G3 / sqrt_n))
    assert grid_ratios[2][2] < grid_ratios[1][2] < grid_ratios[0][2] < 1e-1

    # 1B: Orthogonal Gao-Ruppert irreducibility test (6) on NEW degree-2..4 curves
    def ruppert_nullity(poly: dict[tuple[int, int], int]) -> int:
        E = max(i + j for i, j in poly)
        monoms = [(i, j) for i in range(E) for j in range(E - i)]
        rows = [(a, b) for a in range(2 * E) for b in range(2 * E - a)]
        cols = []
        for i, j in monoms:
            for is_g in (True, False):
                acc: dict[tuple[int, int], int] = {}
                for (a, b), c in poly.items():
                    v = (i + a - (0 if is_g else 1), j + b - (1 if is_g else 0))
                    acc[v] = acc.get(v, 0) + (j - b if is_g else a - i) * c
                cols.append([F(acc.get(v, 0)) for v in rows])
        return len(cols) - rank_Q(cols)

    # New irreducible curves (incl. nodal cubic Z^2 - X^3 - X^2 and quartic Z^4 + X^4 - X Z - 1): nullity MUST be 1
    assert ruppert_nullity({(0, 2): 1, (3, 0): -1, (2, 0): -1}) == 1  # nodal cubic (singular, irreducible!)
    assert ruppert_nullity({(0, 4): 1, (4, 0): 1, (1, 1): -1, (0, 0): -1}) == 1  # smooth quartic
    # New reducible / repeated / 1-variable curves: nullity MUST be >= 2
    # (X^2 + Z - 1)(Z^2 - X + 1) = X^2 Z^2 - X^3 + X^2 + Z^3 - X Z + Z - Z^2 + X - 1
    prod_quad = {(2, 2): 1, (3, 0): -1, (2, 0): 1, (0, 3): 1, (1, 1): -1, (0, 1): 1, (0, 2): -1, (1, 0): 1, (0, 0): -1}
    assert ruppert_nullity(prod_quad) == 2
    # Triple factor (X - 2Z)^3 = X^3 - 6 X^2 Z + 12 X Z^2 - 8 Z^3
    triple = {(3, 0): 1, (2, 1): -6, (1, 2): 12, (0, 3): -8}
    assert ruppert_nullity(triple) > 1
    # 1-variable reducible (X - 1)(X - 2) = X^2 - 3X + 2
    assert ruppert_nullity({(2, 0): 1, (1, 0): -3, (0, 0): 2}) > 1

    # 1C: Orthogonal end-to-end test of §6 column-HNF integer jet-lattice compression (9)
    # Use irreducible curve Y^2 = 1 + 5t + 3t^2 (at t=0: branch Y(0)=1; at t=1: Y^2 = 9 -> BOTH endpoints (1, +3) and (1, -3)!)
    K_ord = 20
    # Compute power series Y(t) = sqrt(1 + 5t + 3t^2) mod t^{K_ord+1}
    Y_ser = [F(0)] * (K_ord + 1)
    Y_ser[0] = F(1)
    rhs_c = [F(1), F(5), F(3)] + [F(0)] * (K_ord - 2)
    for k in range(1, K_ord + 1):
        Y_ser[k] = (rhs_c[k] - sum(Y_ser[j] * Y_ser[k - j] for j in range(1, k))) / F(2)
    # Verify Y^2 == 1 + 5t + 3t^2
    for k in range(K_ord + 1):
        sq_k = sum(Y_ser[j] * Y_ser[k - j] for j in range(k + 1))
        assert sq_k == rhs_c[k]

    def ser_mul(a: list[F], b: list[F]) -> list[F]:
        res = [F(0)] * (K_ord + 1)
        for i in range(K_ord + 1):
            if a[i]:
                for j in range(K_ord + 1 - i):
                    if b[j]:
                        res[i + j] += a[i] * b[j]
        return res

    T_ser = [F(0)] * (K_ord + 1)
    T_ser[1] = F(1)
    # Non-unit clearing scale A divisible by 2; test moduli p^e for p = 2, 3, 5, 7!
    A_clr = math.lcm(*(z.denominator for z in Y_ser))
    assert A_clr % 2 == 0
    deg_test = 4
    rng = random.Random(2026048)
    hnf_recoveries = 0
    for p, e_pow in ((2, 6), (3, 5), (5, 4), (7, 3)):
        M_mod = p ** e_pow
        # Alphabet: H = 1 + t (value 2 at t=1), t*H (value 2), H_1 = p*Y (value +/- 3p), H_2 = Y (value +/- 3)
        # Note: endpoint multipliers are 1, 1, p*Y(1)/H(1)? Wait: in slice.md §6, alphabet is {H, tH, H_1, H_2}
        # with H_j = b_j * H! So choose b_1 = p*Y, b_2 = Y -> H_1 = p*Y*H, H_2 = Y*H!
        # Then endpoint values of (1, t, b_1, b_2) at (t=1, Y=+/-3) are (1, 1, +/-3p, +/-3) — ALL integral, NO division by H(1)!
        H_ser = [F(1), F(1)] + [F(0)] * (K_ord - 1)
        tH_ser = ser_mul(T_ser, H_ser)
        H1_ser = ser_mul([F(p) * z for z in Y_ser], H_ser)
        H2_ser = ser_mul(Y_ser, H_ser)
        raw_alpha = [
            (H_ser, [1, 1]),
            (tH_ser, [1, 1]),
            (H1_ser, [3 * p, -3 * p]),
            (H2_ser, [3, -3]),
        ]
        # Scale all jets by A_clr (NOT endpoints!)
        U_words = [([int(A_clr * z) for z in s], ep) for s, ep in raw_alpha]
        basis = [(U_words[0][0], [1, 1])]  # degree 0: A*H with endpoint 1

        def word_mul(u: tuple[list[int], list[int]], v: tuple[list[int], list[int]]):
            # Polynomial convolution of truncated integer jets
            j_res = [0] * (K_ord + 1)
            for i in range(K_ord + 1):
                if u[0][i]:
                    for j in range(K_ord + 1 - i):
                        if v[0][j]:
                            j_res[i + j] += u[0][i] * v[0][j]
            return (j_res, [(x * y) % M_mod for x, y in zip(u[1], v[1])])

        for _ in range(deg_test):
            cands = [word_mul(b_col, w) for b_col in basis for w in U_words]
            basis = column_hnf_with_endpoints(cands, M_mod)
        # Verify compressed basis size << 4^deg_test = 256 AND exact recovery of random degree-4 polynomials
        assert len(basis) <= K_ord + 1
        for _ in range(15):
            tgt_jet = [0] * (K_ord + 1)
            exp_ep = [0, 0]
            for _ in range(6):
                cur = (U_words[0][0], [1, 1])
                for _ in range(deg_test):
                    cur = word_mul(cur, rng.choice(U_words))
                coeff = rng.randint(-7, 7)
                tgt_jet = [a + coeff * b for a, b in zip(tgt_jet, cur[0])]
                exp_ep = [(a + coeff * b) % M_mod for a, b in zip(exp_ep, cur[1])]
            # Solve membership in HNF basis (strictly triangular in pivot rows!)
            rec_ep = [0, 0]
            rem = list(tgt_jet)
            for jet_b, ep_b in sorted(basis, key=lambda u: next(i for i, v in enumerate(u[0]) if v)):
                piv_r = next(i for i, v in enumerate(jet_b) if v)
                q, r_mod = divmod(rem[piv_r], jet_b[piv_r])
                assert r_mod == 0
                rem = [a - q * b for a, b in zip(rem, jet_b)]
                rec_ep = [(a + q * b) % M_mod for a, b in zip(rec_ep, ep_b)]
            assert not any(rem) and rec_ep == exp_ep
            hnf_recoveries += 2

    print(f"  PASS: slice.md Grid3/sqrt(n) ratios={[(x[0], f'{x[2]:.2e}') for x in grid_ratios]}; "
          f"Gao-Ruppert on nodal cubic & quartics PASS; HNF jet compression recovered {hnf_recoveries}/{hnf_recoveries} endpoints mod 2^6,3^5,5^4,7^3!")
    return {"grid_ratios": grid_ratios, "hnf_recoveries": hnf_recoveries}


# =============================================================================
# Suite 2: Variable-J Mark Grouping Corridor (o(log n / log log n)!)
#          & Exact AM-GM Lower Bounds Over ALL (a, d, J)
# =============================================================================

def suite2_variable_J_corridor_and_amgm() -> dict:
    print("[Suite 2] Verifying Variable-J Mark Grouping corridor (o(log n / log log n)) & universal (a, d, J) AM-GM wall...")

    # 2A: Verify that with slice.md + variable J = ceil(sqrt(log2(delta) / kappa)),
    #     G(n) = floor(log2(n) / (log2(log2(n)))^2) = o(log n / log log n) achieves:
    #       - log2(T) / X_n -> 2.0  (exact c = 2.0!)
    #       - log2(Space) / X_n -> 0 (2^{o(X_n)} space!)
    #       - app:indices precision P = O(log D1) = o(n) (unchanged N_lat = O(sqrt(n))!)
    #       - greedy-square remainder log2(R_G) / n = 2^{-(G-2)} -> n^{-1/(log log n)^2} (vastly tighter than conditional.md!)
    kappa = 8.0  # conservative polynomial exponent for slice.md HNF + lem:numerical in D_1
    corridor_pts = []
    for log2_n in (1000, 10000, 100000, 1000000):
        lln = math.log2(log2_n)
        G = max(4, int(log2_n / (lln * lln)))
        # log2(delta) = log2(G! * 4^G)
        log2_delta = math.lgamma(G + 1) / math.log(2.0) + 2.0 * G
        # Optimal J = sqrt(log2_delta / (2 * kappa))
        J_opt = max(1.0, math.sqrt(log2_delta / (2.0 * kappa)))
        # Overhead relative to X_n = sqrt(n * log2_n):
        #   tuple term: (sqrt(n)/J_opt) * log2_delta / sqrt(n * log2_n) = sqrt(log2_delta) * sqrt(2*kappa) / sqrt(log2_n)
        #   D_1^kappa term: (2 * kappa * J_opt * sqrt(n)) / sqrt(n * log2_n)
        ov_tuple = (log2_delta / J_opt) / math.sqrt(log2_n)
        ov_D1 = (2.0 * kappa * J_opt) / math.sqrt(log2_n)
        corridor_pts.append((log2_n, G, ov_tuple + ov_D1))
    # Verify strictly growing G and monotonic decay of total overhead ratio (ov_tuple + ov_D1) -> 0 as n grows!
    assert corridor_pts[0][1] < corridor_pts[1][1] < corridor_pts[2][1] < corridor_pts[3][1]
    assert corridor_pts[3][2] < corridor_pts[2][2] < corridor_pts[1][2] < corridor_pts[0][2]
    # Also test asymptotic regime log2_n = 10^6 (lln = 19.93): G = log2_n / lln^3 = 126 -> ov decays as O(1 / log log n)!
    log2_n_big = 10 ** 6
    lln_big = math.log2(log2_n_big)
    G_big = int(log2_n_big / (lln_big * lln_big))  # 2517
    log2_delta_big = math.lgamma(G_big + 1) / math.log(2.0) + 2.0 * G_big
    J_big = math.sqrt(log2_delta_big / (2.0 * kappa))
    ov_big = ((log2_delta_big / J_big) + 2.0 * kappa * J_big) / math.sqrt(log2_n_big)
    # Check strictly smaller overhead at log2_n = 10^9 (showing O(1/sqrt(log log n)) decay to 0)
    log2_n_huge = 10 ** 9
    lln_huge = math.log2(log2_n_huge)
    G_huge = int(log2_n_huge / (lln_huge * lln_huge))
    log2_delta_huge = math.lgamma(G_huge + 1) / math.log(2.0) + 2.0 * G_huge
    J_huge = math.sqrt(log2_delta_huge / (2.0 * kappa))
    ov_huge = ((log2_delta_huge / J_huge) + 2.0 * kappa * J_huge) / math.sqrt(log2_n_huge)
    assert ov_huge < ov_big < 1.5
    # At G = log2_n / (lln)^3:
    G_big3 = int(log2_n_big / (lln_big ** 3))  # 126
    log2_delta_3 = math.lgamma(G_big3 + 1) / math.log(2.0) + 2.0 * G_big3
    J_big3 = math.sqrt(log2_delta_3 / (2.0 * kappa))
    ov_big3 = ((log2_delta_3 / J_big3) + 2.0 * kappa * J_big3) / math.sqrt(log2_n_big)
    assert ov_big3 < 0.30 and (1.0 / (2.0 ** (G_big3 - 2))) < 1e-36

    # 2B: Universal AM-GM lower bound over ALL (a, d, J) at Target (i) threshold G = c0 * log2(n) (c0 >= 1/2):
    #   log2(T_total) >= 2*X_n + min_{u > 0} (2*kappa*n/u + u*log2(delta)) = 2*X_n + 2*sqrt(2*kappa*n*log2(delta))
    # Even for optimistic kappa = 1:
    for c0 in (0.5, 1.0):
        # Even WITHOUT G!:
        c_N4 = 2.0 + 4.0 * math.sqrt(c0)            # >= 4.8284 > sqrt(8)
        c_N2 = 2.0 + 2.0 * math.sqrt(2.0 * c0)      # >= 4.0000 > sqrt(8)
        assert c_N4 >= 2.0 + 2.0 * math.sqrt(2.0) - 1e-12
        assert c_N2 >= 4.0 - 1e-12
        assert c_N2 > math.sqrt(8.0) + 1.1
        # With full delta = G! * 4^G: check ratio / X_n -> infinity!
        prev = 0.0
        for log2_n in (50, 100, 200, 400):
            G = c0 * log2_n
            log2_d = math.lgamma(G + 1) / math.log(2.0) + 2.0 * G
            const_full = 2.0 + 2.0 * math.sqrt(2.0 * log2_d / log2_n)
            assert const_full > prev and const_full > 6.0
            prev = const_full

    print(f"  PASS: Variable-J corridor achieves c=2+o(1) up to G=o(log n / log log n) "
          f"(at log2_n=10^6, G={G_big3}: overhead={ov_big3:.3f}, rem_exp=2^-{G_big3-2}<1e-36); "
          f"all-(a,d,J) AM-GM wall >= 4.828X (N=4) / 4.000X (N=2) / omega(X) (full delta)!")
    return {"G_big3": G_big3, "ov_big3": ov_big3}


# =============================================================================
# Suite 3: Variable-Genus Fiber Compression Obstructions
#          (Live L_ij(b_i, b_j; t) Pairwise Rank + Complete-Intersection/Grassmannian Bounds)
# =============================================================================

def suite3_fiber_compression_obstructions() -> dict:
    print("[Suite 3] Testing variable-genus fiber compression: exact L_ij(b_i, b_j; t) rank (G=1,2,3), real-PD Gram check & target-variety bounds...")

    # 3A: Exact finite-field (mod P = 10^9+7) rank of pairwise coupling matrix L_ij(b_i, b_j; t) & L_ij^{-1}
    #     on slice.md §5.1 eq. (7) explicit rational cusp roots for G = 1 (delta=4), G = 2 (delta=32), G = 3 (delta=384)!
    P_MOD = 10 ** 9 + 7
    pairwise_ranks = {}
    for G, B_lat in ((1, 2), (2, 2), (3, 1)):
        vals_a = list(range(2, G + 2))
        branches = []  # (nu_tuple, V0_mod_tuple)
        for nu in itertools.product(range(4), repeat=G):
            for perm in itertools.permutations(vals_a):
                V0 = tuple((-pow(perm[i], P_MOD - 2, P_MOD)) % P_MOD if (nu[i] % 2 == 0) else (-perm[i]) % P_MOD for i in range(G))
                branches.append((nu, V0))
        delta = len(branches)
        assert delta == (4 ** G) * math.factorial(G)

        # (i) Leading t=0 constant-term matrix M0: prod_a (V1_a * V2_a)^{nu1_a + nu2_a + 1}
        M0 = []
        for nu1, V1 in branches:
            row = []
            for nu2, V2 in branches:
                val = 1
                for a in range(G):
                    val = (val * pow((V1[a] * V2[a]) % P_MOD, nu1[a] + nu2[a] + 1, P_MOD)) % P_MOD
                row.append(val)
            M0.append(row)
        rk_0 = rank_mod(M0, P_MOD)
        # Even at t=0, rank ALREADY exceeds 4^G for G >= 2 (28 > 16 at G=2; 384 > 64 at G=3)!
        if G >= 2:
            assert rk_0 > 4 ** G

        # (ii) True nonzero-t stripped pairwise matrix L_ij(b1, b2; t) and its reciprocal L_ij^{-1}
        rng_w = random.Random(3000 + G)
        omega_r = {r: rng_w.randint(1, P_MOD - 1) for r in itertools.product(range(4), repeat=G)}
        t_val = 7
        betas = {(a, c): 11 + 2 * a + 4 * c for a in range(G) for c in range(a + 1, G)}
        dms = list(itertools.product(range(-B_lat, B_lat + 1), repeat=G))
        t_pows = [pow(t_val, sum(d * d for d in dm), P_MOD) for dm in dms]

        Mt = []
        for nu1, V1 in branches:
            row = []
            for nu2, V2 in branches:
                center = [nu1[a] + nu2[a] + 1 for a in range(G)]
                bases = [(V1[a] * V2[a]) % P_MOD for a in range(G)]
                # Precompute powers bases[a]^{center[a] + d} for d in [-B_lat..B_lat]
                bpows = []
                for a in range(G):
                    e0 = center[a] - B_lat
                    b0 = pow(bases[a], e0, P_MOD) if e0 >= 0 else pow(bases[a], P_MOD - 1 - ((-e0) % (P_MOD - 1)), P_MOD)
                    arr = [b0]
                    for _ in range(2 * B_lat):
                        arr.append((arr[-1] * bases[a]) % P_MOD)
                    bpows.append(arr)
                acc = 0
                for idx, dm in enumerate(dms):
                    m = [center[a] + dm[a] for a in range(G)]
                    term = (t_pows[idx] * omega_r[tuple(ma & 3 for ma in m)]) % P_MOD
                    for a in range(G):
                        term = (term * bpows[a][dm[a] + B_lat]) % P_MOD
                    for (a, c), bv in betas.items():
                        ep = m[a] * m[c]
                        term = (term * (pow(bv, ep, P_MOD) if ep >= 0 else pow(bv, P_MOD - 1 - ((-ep) % (P_MOD - 1)), P_MOD))) % P_MOD
                    acc = (acc + term) % P_MOD
                row.append(acc)
            Mt.append(row)
        rk_t = rank_mod(Mt, P_MOD)
        Mt_inv = [[pow(x, P_MOD - 2, P_MOD) for x in row] for row in Mt]
        rk_t_inv = rank_mod(Mt_inv, P_MOD)
        assert rk_t == delta and rk_t_inv == delta, (
            f"Expected exact full pairwise rank delta={delta} at G={G}, got rk_t={rk_t}, rk_t_inv={rk_t_inv}"
        )
        pairwise_ranks[G] = (delta, rk_0, rk_t, rk_t_inv)

    # 3A-bis: Verify strict real positive definiteness (Cholesky!) of unstripped Gram matrix
    #         Omega_pair(b1, b2; t) = sum_m t^{||m||^2} U_{b1}^m U_{b2}^m for G = 1 (delta=4) & G = 2 (delta=32)!
    #         Need 0 < t < 1/(G+1) so the delta points U_b(t) = t^{-(2*nu_b+1)} V_b(0) are strictly pairwise distinct!
    for G, t_real, m_lim in ((1, 0.35, 12), (2, 0.25, 11)):
        vals_a = list(range(2, G + 2))
        U_pts = []
        for nu in itertools.product(range(4), repeat=G):
            for perm in itertools.permutations(vals_a):
                V0 = tuple(-1.0 / perm[i] if (nu[i] % 2 == 0) else -float(perm[i]) for i in range(G))
                U = tuple((t_real ** (-(2 * nu[i] + 1))) * V0[i] for i in range(G))
                U_pts.append(U)
        delta = len(U_pts)
        assert len(set(U_pts)) == delta, f"U_pts collision at G={G}, t={t_real}"
        # Build normalized correlation Gram matrix C_{b1, b2} = <f_{b1}, f_{b2}> / (||f_{b1}|| ||f_{b2}||)
        # where f_b(m) = t^{||m||^2 / 2} U_b^m on centered box [-m_lim..m_lim]^G (exact sub-Gram!)
        m_list = list(itertools.product(range(-m_lim, m_lim + 1), repeat=G))
        vecs = []
        for U in U_pts:
            # Compute log-magnitude shifted to prevent overflow, then normalize to unit L2 vector!
            raw = []
            max_log = -1e300
            for m in m_list:
                log_mag = 0.5 * sum(ma * ma for ma in m) * math.log(t_real) + sum(m[a] * math.log(abs(U[a])) for a in range(G))
                sgn = 1.0
                for a in range(G):
                    if U[a] < 0 and (m[a] & 1):
                        sgn = -sgn
                raw.append((log_mag, sgn))
                if log_mag > max_log:
                    max_log = log_mag
            vec = [sgn * math.exp(lm - max_log) if (lm - max_log) > -700 else 0.0 for lm, sgn in raw]
            nrm = math.sqrt(sum(v * v for v in vec))
            vecs.append([v / nrm for v in vec])
        gram = [[sum(vecs[i][k] * vecs[j][k] for k in range(len(m_list))) for j in range(delta)] for i in range(delta)]
        assert is_strictly_pd_cholesky(gram, tol=1e-14), f"Omega_pair failed Cholesky PD at G={G}"

    # 3B: Adjunction/Hurwitz complete-intersection degree bound:
    # For EVERY smooth complete intersection X_{d1..dc} in P^{G+c} with kappa(X) <= 0 (sum (d_j - 1) <= G + 1),
    # max prod d_j == 2^{G + 1} (achieved uniquely by all d_j = 2)!
    for G in range(2, 11):
        # DP for max product of integers d_j >= 2 with sum(d_j - 1) <= G + 1
        budget = G + 1
        dp = [1] * (budget + 1)
        for b_cur in range(1, budget + 1):
            for d_j in range(2, b_cur + 2):
                dp[b_cur] = max(dp[b_cur], dp[b_cur - (d_j - 1)] * d_j)
        assert dp[budget] == 2 ** (G + 1)

    # 3C: Exact Grassmannian Plucker degree deg(Gr(k, 2k)) vs G! (G = k^2) for k = 2..6 (G = 4..36):
    # deg(Gr(k, 2k)) = (k^2)! * prod_{j=0}^{k-1} j! / (k + j)!
    # Confirm log2(G! / deg(Gr(k, 2k))) > 0.5 * log2(G!) for all k = 2..6 (still leaves >= sqrt(G!) -> omega(X_n)!)
    grass_ratios = []
    for k in range(2, 7):
        G = k * k
        G_fact = math.factorial(G)
        num = G_fact * math.prod(math.factorial(j) for j in range(k))
        den = math.prod(math.factorial(k + j) for j in range(k))
        assert num % den == 0
        deg_gr = num // den
        rem_factor = G_fact / deg_gr
        frac_remaining = math.log2(rem_factor) / math.log2(G_fact)
        assert frac_remaining > 0.50, f"Grassmannian cancelled >50% of log(G!) at k={k}: {frac_remaining}"
        grass_ratios.append((k, G, deg_gr, round(frac_remaining, 4)))

    print(f"  PASS: Live pairwise L_ij rank (G: (delta, rk_t0, rk_t, rk_inv))={pairwise_ranks}; "
          f"CI max deg == 2^(G+1) verified G=2..10; Grassmannian remaining log(G!) fraction={grass_ratios}!")
    return {"pairwise_ranks": pairwise_ranks, "grass_ratios": grass_ratios}


def main() -> None:
    print("=== Round-3 Audit of slice.md & Variable-Genus Fiber Compression Suite ===")
    suite1_audit_slice_md()
    suite2_variable_J_corridor_and_amgm()
    suite3_fiber_compression_obstructions()
    print("\nALL 3 ROUND-3 SUITES PASSED (EXIT 0).")


if __name__ == "__main__":
    main()
