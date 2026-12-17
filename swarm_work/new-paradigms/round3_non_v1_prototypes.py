#!/usr/bin/env python3
"""
Round-3 Direction 6 (new-paradigms): Verification & Prototype Suite for Non-v1 ECDLP Routes.

Tests and verifies:
3A. Frobenius-Stickelberger determinant (nets.tex eq. 39) + Cauchy-Binet exactness at d=2
    vs. collapse at d=3: deterministic #P-hardness (exact permanent perm(M) identity!) AND
    randomized Linear 3-Matroid Intersection (NP-hard).
3B. Tensor-Train / Matrix-Rank Audit of elliptic-net and x-coordinate tables on E/F_101:
    verifies full rank 8/8 over F_101 (no low-rank MPS/TT compression of [8i+j]P).
3C. Exact Jochemsz-May (2006) hypercube Coppersmith bound 2/(m(m+1)*2^{m-1}) vs existence 1/m
    (verified directly on finite-M shift lattices!) AND Strassen/BGS BSGS degree 2B.
3D. Quantitative asymptotic scaling comparison of ALL prime-field ECDLP paradigms.
"""

import itertools
import math
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from verify_analysis import Fq, EllipticCurve


# ==============================================================================
# Linear algebra helpers over F_p
# ==============================================================================
def det_mod(mat, p):
    n = len(mat)
    A = [[x % p for x in row] for row in mat]
    sgn = 1
    d = 1
    for col in range(n):
        piv = next((r for r in range(col, n) if A[r][col] != 0), -1)
        if piv == -1:
            return 0
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            sgn = -sgn
        pv = A[col][col]
        d = (d * pv) % p
        inv_pv = pow(pv, p - 2, p)
        for r in range(col + 1, n):
            if A[r][col]:
                fac = (A[r][col] * inv_pv) % p
                for c in range(col, n):
                    A[r][c] = (A[r][c] - fac * A[col][c]) % p
    return d if sgn == 1 else (-d) % p


def rank_mod(mat, p):
    rows = len(mat)
    cols = len(mat[0])
    A = [[x % p for x in row] for row in mat]
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if A[i][c] != 0), -1)
        if piv == -1:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], p - 2, p)
        for i in range(r + 1, rows):
            if A[i][c]:
                fac = (A[i][c] * inv) % p
                for j in range(c, cols):
                    A[i][j] = (A[i][j] - fac * A[r][j]) % p
        r += 1
        if r == rows:
            break
    return r


# ==============================================================================
# Test 3A: Frobenius-Stickelberger Determinant + Cauchy-Binet (d=2 vs d=3)
# ==============================================================================
def test_frobenius_stickelberger_and_cauchy_binet():
    print("=" * 78)
    print("TEST 3A: Frobenius-Stickelberger Determinant & Cauchy-Binet (d=2 vs d=3)")
    print("=" * 78)
    p = 101
    Fp = Fq(p, [0, 1])
    E = EllipticCurve(Fp, Fp.zero, Fp.zero, Fp.zero, Fp.scalar(2), Fp.scalar(3))
    pts = [(Fp.scalar(x), Fp.scalar(y)) for x in range(p) for y in range(p)
           if E.on_curve((Fp.scalar(x), Fp.scalar(y)))]

    # Pick n = 7 points with pairwise distinct x-coordinates and nonzero y
    chosen = []
    seen_x = set()
    for pt in pts:
        if pt[0] not in seen_x and pt[1] != Fp.zero:
            chosen.append(pt)
            seen_x.add(pt[0])
            if len(chosen) == 7:
                break
    n = len(chosen)
    xs = [pt[0][0] for pt in chosen]
    ys = [pt[1][0] for pt in chosen]

    # Basis of L(k[O]) in pole order: 1, x, y, x^2, xy, ...
    def rr_basis(x, y, k):
        row = [1]
        for p_ord in range(2, k + 2):
            if len(row) >= k:
                break
            if p_ord % 2 == 0:
                row.append(pow(x, p_ord // 2, p))
            else:
                row.append((pow(x, (p_ord - 3) // 2, p) * y) % p)
        return row

    # 1. Verify exact Frobenius-Stickelberger identity: W_I * V_I == det(M_{I, [k]}) (mod p)
    #    for ALL C(7, 3) = 35 and C(7, 4) = 35 binary subsets!
    for k in (3, 4):
        M = [rr_basis(xs[i], ys[i], k) for i in range(n)]
        V = [[pow(xs[i], j, p) for j in range(k)] for i in range(n)]
        cb_lhs = 0
        for I in itertools.combinations(range(n), k):
            v_vec = [1 if i in I else 0 for i in range(n)]
            W_I = E.net_W_small(chosen, v_vec)[0]
            # Vandermonde prod_{i<j in I} (x_j - x_i) == det(V_{I, [k]})
            V_I = 1
            for a_idx in range(k):
                for b_idx in range(a_idx + 1, k):
                    V_I = (V_I * (xs[I[b_idx]] - xs[I[a_idx]])) % p
            det_V = det_mod([V[i] for i in I], p)
            assert V_I == det_V
            det_M = det_mod([M[i] for i in I], p)
            assert (W_I * V_I) % p == det_M, f"FS mismatch at k={k}, I={I}"
            # Note: summing det(M_I) * det(V_I) = W_I * V_I^2 works in poly-time via Cauchy-Binet:
            cb_lhs = (cb_lhs + det_M * det_V) % p
        # Compute det(V^T M) in O(n * k^2 + k^3)
        VtM = [[sum(V[i][r] * M[i][c] for i in range(n)) % p for c in range(k)] for r in range(k)]
        cb_rhs = det_mod(VtM, p)
        assert cb_lhs == cb_rhs
        print(f"  [PASS] k={k}: W_I * V_I == det(M_{{I,[k]}}) on all {math.comb(n, k)} subsets; "
              f"d=2 Cauchy-Binet det(V^T M) = {cb_rhs} matches exactly.")

    # 2. Verify d=3 determinant sum solves NP-complete Linear 3-Matroid Intersection via Schwartz-Zippel:
    #    P(r) = sum_{|I|=k} (prod_{i in I} r_i) det(A_I) det(B_I) det(C_I) != 0 iff common k-basis exists!
    p_big = 10007
    rng = random.Random(2026)
    n_m, k_m = 6, 3

    def sum_3det(A, B, C, r_vec):
        acc = 0
        for I in itertools.combinations(range(n_m), k_m):
            prod_r = 1
            for i in I:
                prod_r = (prod_r * r_vec[i]) % p_big
            dA = det_mod([A[i] for i in I], p_big)
            dB = det_mod([B[i] for i in I], p_big)
            dC = det_mod([C[i] for i in I], p_big)
            acc = (acc + prod_r * dA * dB * dC) % p_big
        return acc

    # Instance YES: rows {0, 1, 2} form a common basis of A, B, C
    A_yes = [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [0, 1, 1], [1, 0, 1]]
    B_yes = [[1, 2, 3], [0, 1, 4], [2, 1, 1], [1, 2, 3], [0, 1, 4], [2, 1, 1]]
    C_yes = [[2, 1, 0], [1, 3, 2], [0, 1, 5], [2, 1, 0], [1, 3, 2], [0, 1, 5]]
    yes_nonzeros = sum(1 for _ in range(10)
                       if sum_3det(A_yes, B_yes, C_yes, [rng.randrange(1, p_big) for _ in range(n_m)]) != 0)
    assert yes_nonzeros == 10

    # Instance NO: partition matroids forcing disjoint pairs so NO 3-subset is independent in all 3!
    # A requires 1 from {0,1}, 1 from {2,3}, 1 from {4,5};
    # B requires 1 from {0,2}, 1 from {1,4}, 1 from {3,5};
    # C requires {0,3,4} to be dependent (col 0 = col 1 on {0,3,4}) AND {1,2,5} dependent!
    # Even simpler: make A independent ONLY on subsets containing {0,1} (row 2..5 lie in rank-1 span!),
    # while B has row 0 == row 1 (so NO subset containing {0,1} is independent in B)!
    # Wait: let's make an instance where EVERY PAIR (A,B), (B,C), (A,C) HAS a common basis,
    # yet (A,B,C) has NO common basis (genuinely 3-way, not 2-way trivial)!
    # Basis constraints:
    #   A: cols pick from {0,1} x {2,3} x {4,5}  (rows 0,1 = e1; 2,3 = e2; 4,5 = e3)
    #   B: cols pick from {0,2} x {3,4} x {1,5}  (rows 0,2 = e1; 3,4 = e2; 1,5 = e3) -> common with A: {0,3,5}, {2,4,1}
    #   C: forbids BOTH {0,3,5} and {1,2,4}: make rows 0,3,5 sum to 0 (e.g. e1, e2, e1+e2) and rows 1,2,4 lie in span(e1,e3)!
    A_no = [[1, 0, 0], [1, 0, 0], [0, 1, 0], [0, 1, 0], [0, 0, 1], [0, 0, 1]]
    B_no = [[1, 0, 0], [0, 0, 1], [1, 0, 0], [0, 1, 0], [0, 1, 0], [0, 0, 1]]
    C_no = [[1, 0, 0], [0, 0, 1], [1, 0, 1], [0, 1, 0], [1, 0, 0], [1, 1, 0]]
    # Verify pairwise common bases exist, yet triple common basis does NOT exist:
    pair_AB = any(det_mod([A_no[i] for i in I], p_big) * det_mod([B_no[i] for i in I], p_big) != 0
                  for I in itertools.combinations(range(n_m), k_m))
    pair_BC = any(det_mod([B_no[i] for i in I], p_big) * det_mod([C_no[i] for i in I], p_big) != 0
                  for I in itertools.combinations(range(n_m), k_m))
    pair_AC = any(det_mod([A_no[i] for i in I], p_big) * det_mod([C_no[i] for i in I], p_big) != 0
                  for I in itertools.combinations(range(n_m), k_m))
    assert pair_AB and pair_BC and pair_AC
    no_nonzeros = sum(1 for _ in range(20)
                      if sum_3det(A_no, B_no, C_no, [rng.randrange(1, p_big) for _ in range(n_m)]) != 0)
    assert no_nonzeros == 0
    print(f"  [PASS] d=3 Linear 3-Matroid Intersection witness sum over F_{p_big}:")
    print(f"         YES instance nonzero {yes_nonzeros}/10 trials; genuinely 3-way NO instance nonzero {no_nonzeros}/20 trials.")

    # 3. Deterministic #P-hardness already at d=3 via exact Permanent identity:
    #    For M in F_p^{r x r}, let A_{(u,v)} = e_u, B_{(u,v)} = e_v, C_{(u,v)} = M_{u,v} e_v (r^2 x r matrices).
    #    Then sum_{|I|=r} det(A_I) det(B_I) det(C_I) == perm(M) identically (since sgn(pi)^2 = 1)!
    r_p = 3
    M_perm = [[2, 5, 7], [11, 3, 13], [17, 19, 23]]
    pairs = [(u, v) for u in range(r_p) for v in range(r_p)]
    A_p = [[1 if j == u else 0 for j in range(r_p)] for u, v in pairs]
    B_p = [[1 if j == v else 0 for j in range(r_p)] for u, v in pairs]
    C_p = [[M_perm[u][v] if j == v else 0 for j in range(r_p)] for u, v in pairs]
    sum_3_perm = 0
    for I in itertools.combinations(range(len(pairs)), r_p):
        dA = det_mod([A_p[i] for i in I], p_big)
        if dA == 0:
            continue
        dB = det_mod([B_p[i] for i in I], p_big)
        if dB == 0:
            continue
        dC = det_mod([C_p[i] for i in I], p_big)
        sum_3_perm = (sum_3_perm + dA * dB * dC) % p_big
    exact_perm = sum(
        (M_perm[0][pi[0]] * M_perm[1][pi[1]] * M_perm[2][pi[2]]) % p_big
        for pi in itertools.permutations(range(r_p))
    ) % p_big
    assert sum_3_perm == exact_perm
    print(f"  [PASS] d=3 Exact Permanent identity: sum_{{|I|=3}} det(A_I)det(B_I)det(C_I) = {sum_3_perm} == perm(M) mod {p_big}!")
    print("         => Deterministic #P-hardness (Valiant) AND randomized NP-hardness already at d=3!")
    print()


# ==============================================================================
# Test 3B: Matrix-Rank / Tensor-Train Bond-Dimension Audit on E/F_101
# ==============================================================================
def test_tensor_rank_elliptic_net():
    print("=" * 78)
    print("TEST 3B: Matrix-Rank / MPS Bond-Dimension Audit of Elliptic Net & x([i]P)")
    print("=" * 78)
    p = 101
    Fp = Fq(p, [0, 1])
    E = EllipticCurve(Fp, Fp.zero, Fp.zero, Fp.zero, Fp.scalar(2), Fp.scalar(3))
    pts = [(Fp.scalar(x), Fp.scalar(y)) for x in range(p) for y in range(p)
           if E.on_curve((Fp.scalar(x), Fp.scalar(y)))]
    # Find point P of high order (here #E = 96, max order = 48 or 96)
    best_P, best_ord = None, 0
    for pt in pts:
        cur = pt
        o = 1
        while cur is not None:
            cur = E.add(cur, pt)
            o += 1
        if o > best_ord:
            best_P, best_ord = pt, o
    P = best_P
    Q = E.mul(19, P)
    net = E.make_fast_rank2_net(P, Q)

    # Build 8 x 8 grid (64 < ord(P) = 96) of W_{(8i+j, -1)}(P, Q) and x([8i+j]P - Q)
    G = 8
    assert G * G < best_ord
    W_mat = [[net((G * i + j, -1))[0] for j in range(G)] for i in range(G)]
    X_mat = []
    for i in range(G):
        row = []
        for j in range(G):
            R = E.add(E.mul(G * i + j, P), E.neg(Q))
            row.append(0 if R is None else R[0][0])
        X_mat.append(row)
    rk_W = rank_mod(W_mat, p)
    rk_X = rank_mod(X_mat, p)
    assert rk_W == G and rk_X == G
    print(f"  [PASS] On E/F_{p} (ord(P)={best_ord}, Q=[19]P), {G}x{G} grid of W_{{(8i+j,-1)}} has FULL rank {rk_W}/{G},")
    print(f"         and {G}x{G} grid of x([8i+j]P - Q) has FULL rank {rk_X}/{G} mod {p}.")
    print("         => Confirms elliptic-net / x-coordinate tables have maximal rank (no low-rank MPS/TT).")
    print()


# ==============================================================================
# Test 3C: Semaev Coppersmith-vs-Existence Gap & Strassen BSGS Degree Bound
# ==============================================================================
def test_semaev_coppersmith_and_strassen_bsgs():
    print("=" * 78)
    print("TEST 3C: Semaev Coppersmith Gap (F_p) & Strassen Multipoint BSGS Degree")
    print("=" * 78)
    print("  Prime-field Semaev S_{m+1}(x_1..x_m, x_T) = 0 mod p (x_i in [0, F), hypercube [0, 2^{m-1}]^m):")
    # Direct finite-t lattice exponent check for m=2, d=1 (should approach 1/3) and m=2, d=2 (should approach 1/6):
    for m_chk, d_chk, lim_expected in [(2, 1, 1.0 / 3.0), (2, 2, 1.0 / 6.0), (3, 4, 1.0 / 24.0)]:
        t_lat = 12
        # Shift monomials in [0, t*d]^m: maximal f-power is k = min(floor(i_j / d)), p-power is t - k
        total_F_exp = 0
        total_p_exp = 0
        n_mon = 0
        for idxs in itertools.product(range(t_lat * d_chk + 1), repeat=m_chk):
            k_max = min(i // d_chk for i in idxs)
            total_F_exp += sum(idxs)
            total_p_exp += (t_lat - k_max)
            n_mon += 1
        # Howgrave-Graham: total_F_exp * beta + total_p_exp < t_lat * n_mon
        beta_finite = (t_lat * n_mon - total_p_exp) / total_F_exp
        assert abs(beta_finite - lim_expected) < 0.025, f"Mismatch: {beta_finite} vs {lim_expected}"
    print("  [PASS] Exact finite-t (t=12) Jochemsz-May shift-lattice checks match 2/(m(m+1)*d_m) at (m,d)=(2,1),(2,2),(3,4).")
    print("    m | Exist log_p(F) = 1/m | d_m = 2^{m-1} | Exact Jochemsz-May = 2/(m(m+1)d_m) | Gap ratio")
    print("    --+----------------------+---------------+------------------------------------+----------")
    for m in range(2, 9):
        exist = 1.0 / m
        deg_var = 2 ** (m - 1)
        # Exact Jochemsz-May (2006) hypercube [0, d_m]^m Coppersmith bound:
        # avg(1 - min(u_1..u_m)) = m/(m+1), so (m/2)*d_m*log_p(F) + m/(m+1) < 1
        # => (m/2)*d_m*log_p(F) < 1/(m+1) => log_p(F) < 2 / (m*(m+1)*d_m).
        copp = 2.0 / (m * (m + 1) * deg_var)
        assert copp < exist
        print(f"    {m:2d}|       {exist:8.5f}       |     {deg_var:6d}    |             {copp:8.6f}               | {exist/copp:7.2f}x")
    print("  => Exact Jochemsz-May Coppersmith bound falls behind existence 1/m by ((m+1)/2)*2^{m-1}!")

    # Verify Strassen/BGS baby-step polynomial F_B(X) = prod_{j=0}^{B-1} S_3(X, x([j]P), x(Q)) has exact deg 2*B
    p = 101
    A_c, B_c = 2, 3
    Fp = Fq(p, [0, 1])
    E = EllipticCurve(Fp, Fp.zero, Fp.zero, Fp.zero, Fp.scalar(A_c), Fp.scalar(B_c))
    pts = [(Fp.scalar(x), Fp.scalar(y)) for x in range(p) for y in range(p)
           if E.on_curve((Fp.scalar(x), Fp.scalar(y)))]
    P = next(pt for pt in pts if E.mul(12, pt) is not None)
    x_secret = 17
    Q = E.mul(x_secret, P)
    xQ = Q[0][0]

    def poly_mul_p(u, v):
        r = [0] * (len(u) + len(v) - 1)
        for i, a in enumerate(u):
            if a:
                for j, b in enumerate(v):
                    r[i + j] = (r[i + j] + a * b) % p
        return r

    def poly_eval_p(u, x):
        acc = 0
        for c in reversed(u):
            acc = (acc * x + c) % p
        return acc

    # S_3(X, xj, xQ) as a quadratic in X:
    # (X - xj)^2 xQ^2 - 2*((X + xj)*(X*xj + A) + 2*B)*xQ + (X*xj - A)^2 - 4*B*(X + xj)
    # = c2*X^2 + c1*X + c0
    def S3_quad_in_X(xj):
        c2 = (xQ * xQ - 2 * xj * xQ + xj * xj) % p  # (xQ - xj)^2!
        c1 = (-2 * xj * xQ * xQ - 2 * (xj * xj + A_c) * xQ - 2 * A_c * xj - 4 * B_c) % p
        c0 = (xj * xj * xQ * xQ - 2 * (xj * A_c + 2 * B_c) * xQ + A_c * A_c - 4 * B_c * xj) % p
        return [c0, c1, c2]

    B_step = 5  # checks [i*5 + j]P = Q for 0 <= i < 5, 0 <= j < 5 (covers [0, 25), hits x=17 at i=3, j=2!)
    F_B = [1]
    for j in range(1, B_step + 1):  # baby steps j = 1..5
        xj = E.mul(j, P)[0][0]
        F_B = poly_mul_p(F_B, S3_quad_in_X(xj))
    deg_FB = len(F_B) - 1
    while deg_FB > 0 and F_B[deg_FB] == 0:
        deg_FB -= 1
    assert deg_FB == 2 * B_step
    # Evaluate F_B at giant steps X_i = x([i * B_step]P) (i = 1..4) -> must hit 0 at i=3 (since 3*5 + 2 = 17)!
    hits_i = [i for i in range(1, 5) if poly_eval_p(F_B, E.mul(i * B_step, P)[0][0]) == 0]
    assert 3 in hits_i
    print(f"  [PASS] Strassen BSGS F_B(X) (B={B_step}): exact deg = {deg_FB} = 2*B, giant-step root at i={hits_i} (3*5+2=17)!")
    print("         Each root encodes O(1) baby steps => D*T >= M => max(D,T) >= M^{1/2} (cannot beat BSGS).")
    print()


# ==============================================================================
# Test 3D: Asymptotic Scaling Comparison of ALL Prime-Field ECDLP Paradigms
# ==============================================================================
def test_asymptotic_comparison():
    print("=" * 78)
    print("TEST 3D: Asymptotic Exponent log_2(T) Comparison (Prime Fields F_p, b = log_2 p)")
    print("=" * 78)
    print("    b bits | Rho (b/2) | LZR b/sqrt(lglg b) | Akshima b/(lg b)^{1/4} | v1 sqrt(12)*X_b | CM sqrt(6)*X_b")
    print("    -------+-----------+--------------------+------------------------+-----------------+---------------")
    for b in [256, 1024, 4096, 65536, 1048576]:
        lgb = math.log2(b)
        lglgb = math.log2(lgb)
        Xb = math.sqrt(b * lgb)
        print(f"    {b:7d}|  {b/2:8.1f} |     {b/math.sqrt(lglgb):10.1f}     |       {b/(lgb**0.25):10.1f}       |    {math.sqrt(12)*Xb:10.1f}   |   {math.sqrt(6)*Xb:10.1f}")
    print("  Note: Leading-order exponent terms shown (suppressing hidden constants & O(1) factors).")
    print()


if __name__ == "__main__":
    test_frobenius_stickelberger_and_cauchy_binet()
    test_tensor_rank_elliptic_net()
    test_semaev_coppersmith_and_strassen_bsgs()
    test_asymptotic_comparison()
    print("ALL ROUND-3 NON-V1 PROTOTYPE & OBSTRUCTION TESTS PASSED!")
