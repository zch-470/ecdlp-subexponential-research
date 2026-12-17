#!/usr/bin/env python3
"""
Round-4 Experiment 2: Higher-rank lattices (D4 with order-12 F4 symmetry, E8 with order-30
Coxeter symmetry, Barnes-Wall / D4+D4), B = 2^k & 3^k prime powers, and shifted/anisotropic
lattices (mod 998244353).

Key questions tested:
  2A. D4 (rank 4, level 2B, order-12 automorphism for B=1 mod 12) + B = 2^k, 3^k prime powers!
  2B. E8 (rank 8, unimodular -> exact level B, theta_{E8} = E4 pure Eisenstein at level 1!):
      - Generic u in E8 with Q(u) = B (B = 5..41, plus 25, 27, 32)
      - Order-30 Coxeter eigenvector u in E8 (B = 31, 61)
      Check whether E8 suppresses cusp forms or still hits Theta(h B^2)!
  2C. Shifted & anisotropic coset lattices (half-integer shift s0=(1/2,1/2); anisotropic
      v^2 + d*w^2 with A^2 + d == 0 mod B for d = 2, 3, 5, 7).
"""

from math import isqrt
import numpy as np

MOD = 998244353
SPLIT = 32768
SPLIT2_MOD = (SPLIT * SPLIT) % MOD


def poly_mul_mod(a, b, max_len):
    a0 = a & 32767
    a1 = a >> 15
    b0 = b & 32767
    b1 = b >> 15
    c0 = np.convolve(a0, b0)[:max_len] % MOD
    c2 = np.convolve(a1, b1)[:max_len] % MOD
    c1 = (np.convolve(a0 + a1, b0 + b1)[:max_len] - c0 - c2) % MOD
    return (c0 + SPLIT * c1 + SPLIT2_MOD * c2) % MOD


def fast_analyze_minH(rows_1d, h, max_H):
    """
    Fast vectorized analysis of dim(S_h) and min_H = max{ord_inf(F) : F in S_h, F(0)!=0}.
    Uses row-echelon elimination tracking cusp-0 = 1.
    """
    L = max_H + 1
    cur_polys = [np.zeros(L, dtype=np.int64)]
    cur_polys[0][0] = 1

    for stage in range(h):
        # Generate candidate rows
        cand = []
        for poly in cur_polys:
            for r in rows_1d:
                cand.append(poly_mul_mod(poly, r, L))
        M = len(cand)
        mat = np.zeros((M, L + 1), dtype=np.int64)
        for i, c in enumerate(cand):
            mat[i, :L] = c
            mat[i, L] = 1

        # Vectorized Gaussian elimination mod MOD!
        piv_cols = []
        piv_idx = []  # row index in mat
        r_ptr = 0
        for col in range(L + 1):
            if r_ptr >= M:
                break
            # Find first nonzero in mat[r_ptr:, col]
            sub = mat[r_ptr:, col]
            nz_rel = np.nonzero(sub)[0]
            if len(nz_rel) == 0:
                continue
            p_row = r_ptr + int(nz_rel[0])
            if p_row != r_ptr:
                mat[[r_ptr, p_row]] = mat[[p_row, r_ptr]]
                cand[r_ptr], cand[p_row] = cand[p_row], cand[r_ptr]
            inv = pow(int(mat[r_ptr, col]), MOD - 2, MOD)
            mat[r_ptr, col:] = (mat[r_ptr, col:] * inv) % MOD
            # Eliminate below in ONE vectorized step!
            below = mat[r_ptr + 1:, col]
            nz_b = np.nonzero(below)[0]
            if len(nz_b) > 0:
                idx = r_ptr + 1 + nz_b
                factors = mat[idx, col:col + 1]
                mat[idx, col:] = (mat[idx, col:] - factors * mat[r_ptr:r_ptr + 1, col:]) % MOD
            piv_cols.append(col)
            piv_idx.append(r_ptr)
            r_ptr += 1

        if piv_cols and piv_cols[-1] == L:
            return -1, None, -1, []
        cur_polys = [cand[i] for i in piv_idx]
        if stage == h - 1:
            dim_Sh = len(piv_cols)
            # In upper-triangular form: row r has pivot piv_cols[r] and cusp-0 entry mat[r, L]!
            # Exact min_H = max{piv_cols[r] : mat[r, L] != 0}!
            nz_cusp = [piv_cols[r] for r in range(dim_Sh) if mat[r, L] != 0]
            min_H = max(nz_cusp)
            high_pivs = [pc for pc in piv_cols if pc > min_H]
            return dim_Sh, min_H, len(high_pivs), high_pivs
    return 0, None, 0, []


# ==============================================================================
# Fast convolution-based 1D coset theta enumerator for D4 and E8!
# ==============================================================================
def enum_D4_theta(B, u_vec, max_H):
    """
    D4 = {x in Z^4 : sum x_i == 0 (mod 2)}, Q(x) = (1/2) sum x_i^2 <= max_H.
    Coset residue z = (u . x) mod B.
    Note: for x in D4, sum x_i^2 <= 2*max_H is even, so Q(x) in [0..max_H].
    Uses 4-step DP over (z mod B, parity in {0,1}, norm2 in [0..2*max_H]).
    """
    max_n2 = 2 * max_H
    lim = isqrt(max_n2) + 1
    # State: array of shape (B, 2, max_n2 + 1)
    dp = np.zeros((B, 2, max_n2 + 1), dtype=np.int64)
    dp[0, 0, 0] = 1
    for ui in u_vec:
        nxt = np.zeros_like(dp)
        for x in range(-lim, lim + 1):
            x2 = x * x
            if x2 > max_n2:
                continue
            shift = (ui * x) % B
            par = x & 1
            # Roll along axis 0 by shift, flip axis 1 if par==1, shift axis 2 by x2
            src = np.roll(dp, shift, axis=0)
            if par:
                src = src[:, ::-1, :]
            nxt[:, :, x2:] = (nxt[:, :, x2:] + src[:, :, :max_n2 + 1 - x2]) % MOD
        dp = nxt
    # Extract parity == 0 and even norms 2*j!
    P = dp[:, 0, 0::2].copy() % MOD
    uniq = {}
    for z in range(B):
        key = P[z].tobytes()
        if key not in uniq:
            uniq[key] = P[z].copy()
    return list(uniq.values()), P


def enum_E8_theta(B, u_vec, max_H):
    """
    E8 = D8 U (D8 + (1/2,...,1/2)), Q(x) = (1/2) sum x_i^2 <= max_H.
    u_vec in Z^8 with sum(u_vec) even (so u_vec in D8 subset E8), Q(u_vec) == 0 (mod B).
    Coset residue z = <u_vec, x> mod B.
    - Type 0 (x in D8): z = sum u_i x_i mod B, sum x_i == 0 mod 2, sum x_i^2 = 2j <= 2*max_H.
    - Type 1 (x = (2y+1)/2, y in Z^8, sum(2y_i+1) == 0 mod 4):
      Wait: sum x_i = sum y_i + 4, so sum x_i even <=> sum y_i even <=> sum(2y_i+1) == 0 mod 4!
      And <u, x> = (1/2) sum u_i (2y_i + 1) = sum u_i y_i + (sum u_i)/2 (an integer since sum u_i is even!).
      And Q(x) = (1/8) sum (2y_i + 1)^2 <= max_H <=> sum (2y_i + 1)^2 = 8j <= 8*max_H!
    """
    # Type 0: D8
    max_n2 = 2 * max_H
    lim0 = isqrt(max_n2) + 1
    dp0 = np.zeros((B, 2, max_n2 + 1), dtype=np.int64)
    dp0[0, 0, 0] = 1
    for ui in u_vec:
        nxt = np.zeros_like(dp0)
        for x in range(-lim0, lim0 + 1):
            x2 = x * x
            if x2 > max_n2:
                continue
            shift = (ui * x) % B
            par = x & 1
            src = np.roll(dp0, shift, axis=0)
            if par:
                src = src[:, ::-1, :]
            nxt[:, :, x2:] = (nxt[:, :, x2:] + src[:, :, :max_n2 + 1 - x2]) % MOD
        dp0 = nxt
    P0 = dp0[:, 0, 0::2] % MOD

    # Type 1: D8 + (1/2)^8
    # Parameterize odd integers m_i = 2*y_i + 1; sum m_i == 0 (mod 4); sum m_i^2 <= 8*max_H!
    # Note m_i^2 == 1 (mod 8) always, so sum m_i^2 == 8 (mod 8), i.e., (m_i^2 - 1)/8 = y_i(y_i+1)/2 = T_{y_i+1} >= 0!
    # WHOA!! Q(x) = (1/8) sum (8*T_{y_i+1} + 1) = 1 + sum_{i=1}^8 y_i*(y_i+1)/2!!
    # So we ONLY need norm index s = sum y_i*(y_i+1)/2 <= max_H - 1 (NO factor of 8 blowup!!)!
    P1 = np.zeros((B, max_H + 1), dtype=np.int64)
    if max_H >= 1:
        max_s = max_H - 1
        # y*(y+1)/2 <= max_s => |y| <= sqrt(2*max_s) + 1
        lim1 = isqrt(2 * max_s) + 2
        dp1 = np.zeros((B, 2, max_s + 1), dtype=np.int64)
        # initial residue shift from (sum u_vec)//2 mod B!
        init_z = (sum(u_vec) // 2) % B
        dp1[init_z, 0, 0] = 1
        for ui in u_vec:
            nxt = np.zeros_like(dp1)
            for y in range(-lim1, lim1 + 1):
                ty = (y * (y + 1)) // 2
                if ty > max_s:
                    continue
                shift = (ui * y) % B
                par = y & 1
                src = np.roll(dp1, shift, axis=0)
                if par:
                    src = src[:, ::-1, :]
                nxt[:, :, ty:] = (nxt[:, :, ty:] + src[:, :, :max_s + 1 - ty]) % MOD
            dp1 = nxt
        P1[:, 1:] = dp1[:, 0, :] % MOD

    P = (P0 + P1) % MOD
    # Sanity check: sum_z P[z][j] must equal 240 * sigma_3(j) for j >= 1 (and 1 for j=0)!
    total = np.sum(P, axis=0) % MOD
    assert int(total[0]) == 1, f"E8 j=0 sum={total[0]}"
    if max_H >= 1:
        assert int(total[1]) == 240, f"E8 j=1 sum={total[1]}"
    if max_H >= 2:
        assert int(total[2]) == 240 * (1 + 8) == 2160, f"E8 j=2 sum={total[2]}"
    if max_H >= 3:
        assert int(total[3]) == 240 * (1 + 27) == 6720, f"E8 j=3 sum={total[3]}"

    uniq = {}
    for z in range(B):
        key = P[z].tobytes()
        if key not in uniq:
            uniq[key] = P[z].copy()
    return list(uniq.values()), P


def find_D4_u(B, order12=False):
    """Find u in D4 with Q(u) = (1/2)||u||^2 == 0 (mod B) (and gcd(u)=1).
    If order12=True (for B=1 mod 12), find eigenvector of the order-12 F4 automorphism!
    """
    if order12:
        # Order-12 orthogonal matrix in Aut(D4) = W(F4):
        # Product of reflection in (1,1,1,1)/2 (Wait: 1/2(1,1,1,1) is in D4*!) and signed perm!
        # Explicit integer matrix 2*W in GL_4(Z) with char poly x^4 - x^2 + 1:
        # In D4, let H_mat = (1/2)[[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]] (preserves D4!),
        # compose with perm/sign! Let's search tiny signed permutations * H_mat for char poly x^4 - x^2 + 1!
        H2 = np.array([[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]], dtype=int)
        # Check M = (1/2) * diag(1,1,1,-1) * cycle * H2:
        # Actually easier: find a 4x4 matrix W = (1/2) A preserving D4 with W^2 - W^4? Wait: W^6 = -I!
        from itertools import permutations, product as iprod
        W2 = None
        for perm in permutations(range(4)):
            for signs in iprod([1, -1], repeat=4):
                Pmat = np.zeros((4, 4), dtype=int)
                for i in range(4):
                    Pmat[i, perm[i]] = signs[i]
                cand2 = Pmat @ H2  # 2*W
                # W^2 has 4*W^2 = cand2 @ cand2; check (2W)^4 - 4*(2W)^2 + 16*I == 0!
                c2 = cand2 @ cand2
                c4 = c2 @ c2
                if np.array_equal(c4 - 4 * c2 + 16 * np.eye(4, dtype=int), np.zeros((4, 4), dtype=int)):
                    # Check it preserves D4 (for all basis vectors of D4: (2,0,0,0), (1,1,0,0), (1,0,1,0), (1,0,0,1))
                    basis = np.array([[2, 0, 0, 0], [1, 1, 0, 0], [1, 0, 1, 0], [1, 0, 0, 1]], dtype=int).T
                    img2 = cand2 @ basis
                    if np.all(img2 % 2 == 0) and np.all((np.sum(img2 // 2, axis=0)) % 2 == 0):
                        W2 = cand2
                        break
            if W2 is not None:
                break
        assert W2 is not None
        # Find primitive 12th root of unity lam mod B (lam^4 - lam^2 + 1 == 0 mod B)
        lam = next(x for x in range(1, B) if (pow(x, 4, B) - x * x + 1) % B == 0)
        # Solve (W2^T - 2*lam*I) u == 0 (mod B)
        A_mod = (W2.T - 2 * lam * np.eye(4, dtype=int)) % B
        # Nullspace mod B (prime B)
        M_mat = A_mod.copy()
        r = 0
        pivs = []
        for c in range(4):
            piv = next((i for i in range(r, 4) if M_mat[i, c] % B != 0), -1)
            if piv == -1:
                continue
            M_mat[[r, piv]] = M_mat[[piv, r]]
            inv = pow(int(M_mat[r, c]), B - 2, B)
            M_mat[r] = (M_mat[r] * inv) % B
            for i in range(4):
                if i != r and M_mat[i, c] != 0:
                    M_mat[i] = (M_mat[i] - M_mat[i, c] * M_mat[r]) % B
            pivs.append(c)
            r += 1
        free_c = next(c for c in range(4) if c not in pivs)
        u = [0] * 4
        u[free_c] = 1
        for idx, pc in enumerate(pivs):
            u[pc] = (-int(M_mat[idx, free_c])) % B
        # Adjust entries by +-B to ensure sum(u) is even (so u in D4)!
        if sum(u) % 2 != 0:
            u[0] += B  # B is odd!
        assert sum(x * x for x in u) % (2 * B) == 0
        return u

    # Generic u in D4 with ||u||^2 = 2*B (always exists!)
    target = 2 * B
    lim = isqrt(target)
    for a in range(lim, -1, -1):
        for b in range(min(a, isqrt(target - a * a)), -1, -1):
            rem = target - a * a - b * b
            for c in range(min(b, isqrt(rem)), -1, -1):
                d2 = rem - c * c
                d = isqrt(d2)
                if d * d == d2 and (a + b + c + d) % 2 == 0:
                    from math import gcd
                    g = gcd(gcd(a, b), gcd(c, d))
                    if g == 1 or gcd(g, B) == 1:
                        return [a, b, c, d]
    raise RuntimeError(f"No D4 vector found for B={B}")


def find_E8_u(B, coxeter30=False):
    """Find primitive u in D8 subset E8 with (1/2)||u||^2 == 0 (mod B)."""
    if coxeter30:
        # Build exact Coxeter element w = s_1 s_2 ... s_8 of E8 in 2x-scaled integer matrix?
        # Even cleaner: rational matrix (multiplied by 2^k? Actually s_1 has entries in {-1/2, 1/2} and
        # s_2..s_8 are integer reflections -> w = s_1 * (s_2..s_8) has entries in (1/2)Z ONLY!!).
        roots2 = [
            np.array([1, -1, -1, -1, -1, -1, -1, 1], dtype=int),  # 2*alpha_1, norm^2 = 8
            np.array([2, 2, 0, 0, 0, 0, 0, 0], dtype=int),
            np.array([-2, 2, 0, 0, 0, 0, 0, 0], dtype=int),
            np.array([0, -2, 2, 0, 0, 0, 0, 0], dtype=int),
            np.array([0, 0, -2, 2, 0, 0, 0, 0], dtype=int),
            np.array([0, 0, 0, -2, 2, 0, 0, 0], dtype=int),
            np.array([0, 0, 0, 0, -2, 2, 0, 0], dtype=int),
            np.array([0, 0, 0, 0, 0, -2, 2, 0], dtype=int),
        ]
        # Work directly mod B (since B is odd, 2 and 8 are invertible mod B!)
        inv8 = pow(8, B - 2, B)
        W_mod = np.eye(8, dtype=int)
        for r2 in roots2:
            # s_r(v) = v - (2 <r,v>/<r,r>) r = v - (r2 . v / 4) r2? Wait: r = r2/2, <r,r>=2,
            # so 2<r,v>/<r,r> * r = <r2/2, v> * (r2/2) = (1/4) (r2 r2^T) v!
            inv4 = pow(4, B - 2, B)
            S_r = (np.eye(8, dtype=int) - inv4 * np.outer(r2, r2)) % B
            W_mod = (W_mod @ S_r) % B
        # Verify W_mod^30 == I and W_mod^15 == -I (mod B)
        def mat_pow(M, e, mod):
            res = np.eye(M.shape[0], dtype=int)
            base = M % mod
            while e > 0:
                if e & 1:
                    res = (res @ base) % mod
                base = (base @ base) % mod
                e >>= 1
            return res
        assert np.array_equal(mat_pow(W_mod, 30, B), np.eye(8, dtype=int) % B)
        assert np.array_equal(mat_pow(W_mod, 15, B), (-np.eye(8, dtype=int)) % B)
        # Find primitive 30th root of unity lam mod B (Phi_30(lam) == 0 mod B)
        lam = next(x for x in range(1, B)
                   if (pow(x, 8, B) + pow(x, 7, B) - pow(x, 5, B) - pow(x, 4, B)
                       - pow(x, 3, B) + x + 1) % B == 0)
        # Nullspace of (W_mod^T - lam*I) mod B
        M_mat = (W_mod.T - lam * np.eye(8, dtype=int)) % B
        r = 0
        pivs = []
        for c in range(8):
            piv = next((i for i in range(r, 8) if M_mat[i, c] % B != 0), -1)
            if piv == -1:
                continue
            M_mat[[r, piv]] = M_mat[[piv, r]]
            inv = pow(int(M_mat[r, c]), B - 2, B)
            M_mat[r] = (M_mat[r] * inv) % B
            for i in range(8):
                if i != r and M_mat[i, c] != 0:
                    M_mat[i] = (M_mat[i] - M_mat[i, c] * M_mat[r]) % B
            pivs.append(c)
            r += 1
        assert len(pivs) == 7, f"Expected 1D eigenspace, got dim {8-len(pivs)}"
        free_c = next(c for c in range(8) if c not in pivs)
        u = [0] * 8
        u[free_c] = 1
        for idx, pc in enumerate(pivs):
            u[pc] = (-int(M_mat[idx, free_c])) % B
        if sum(u) % 2 != 0:
            u[0] += B
        assert sum(x * x for x in u) % (2 * B) == 0
        return u

    # Generic u in D8 subset E8 with ||u||^2 = 2*B (use 4-square + zeros, or 6 coords!)
    u4 = find_D4_u(B, order12=False)
    return u4 + [0, 0, 0, 0]


def test_D4():
    print("=== 2A: D4 Lattice (rank 4, weight 2h, level 2B) ===", flush=True)
    print("  --- D4 with order-12 F4 symmetry (B = 1 mod 12) ---", flush=True)
    Bs, Hs = [], []
    for B in [13, 37, 61, 73]:
        u = find_D4_u(B, order12=True)
        # Note: for B=13, 1D orbits = 1 + 12/12 = 2! For B=37: 1+36/12 = 4! For B=61: 6! For B=73: 7!
        for h in [1, 2, 3]:
            if B >= 61 and h == 3:
                continue
            max_H = max(40, int(0.35 * h * B * B) + 30)
            if B == 73 and h == 2:
                max_H = 700
            rows_1d, _ = enum_D4_theta(B, u, max_H)
            dim, mh, nhigh, _ = fast_analyze_minH(rows_1d, h, max_H)
            print(f"    D4(ord12) B={B:2d}, h={h} (1D_orb={len(rows_1d):2d}): dim={dim:4d}, min_H={mh}, gap={dim-1-mh if mh is not None else None}, min_H/(h*B^2)={mh/(h*B*B) if mh else 0:.5f}", flush=True)
            if h == 2 and B >= 37 and mh is not None:
                Bs.append(B)
                Hs.append(mh)

    print("  --- D4 on B = 3^k, 5^2, 7^2 (generic u with Q(u)=B) ---", flush=True)
    for B, label in [(9, "3^2"), (27, "3^3"), (25, "5^2"), (49, "7^2")]:
        u = find_D4_u(B, order12=False)
        for h in [1, 2]:
            max_H = max(50, int(0.8 * B * B) + 40)
            if B >= 25 and h == 2:
                max_H = min(max_H, 500)
            rows_1d, _ = enum_D4_theta(B, u, max_H)
            dim, mh, nhigh, _ = fast_analyze_minH(rows_1d, h, max_H)
            print(f"    D4(gen) B={B:2d} ({label:3s}, u={u}), h={h} (1D_orb={len(rows_1d):2d}): dim={dim:4d}, min_H={mh}, gap={dim-1-mh if mh is not None else None}", flush=True)


def test_E8():
    print("\n=== 2B: E8 Unimodular Lattice (rank 8, weight 4h, EXACT level B!) ===", flush=True)
    print("  (At level 1, theta_E8 = E4 is PURE Eisenstein! Checking level B > 1...)", flush=True)
    print("  --- E8 with order-30 Coxeter eigenvector (B = 31, 61) ---", flush=True)
    for B in [31, 61]:
        u = find_E8_u(B, coxeter30=True)
        # For B=31: 1 + 30/30 = 2 orbits! (Wait: ONLY 2 ORBITS!!)
        # For B=61: 1 + 60/30 = 3 orbits!
        for h in [1, 2, 3, 4]:
            if B == 61 and h >= 4:
                continue
            max_H = max(40, int(0.15 * h * B * B) + 40)
            if B == 61:
                max_H = 320
            rows_1d, _ = enum_E8_theta(B, u, max_H)
            dim, mh, nhigh, _ = fast_analyze_minH(rows_1d, h, max_H)
            print(f"    E8(Cox30) B={B:2d}, h={h} (1D_orb={len(rows_1d):2d}): dim={dim:4d}, min_H={mh}, gap={dim-1-mh if mh is not None else None}, min_H/(h*B^2)={mh/(h*B*B) if mh else 0:.5f}", flush=True)

    print("  --- E8 on prime powers B = 2^k, 3^k, 5^2 (exact level B!) ---", flush=True)
    e8_pp = [
        (8, "2^3", [3, 1, 1, 1, 1, 1, 1, 1]),      # sum=10==2 mod 4 (primitive in E8), ||u||^2 = 16
        (16, "2^4", [5, 1, 1, 1, 1, 1, 1, -1]),    # sum=10==2 mod 4 (primitive in E8), ||u||^2 = 32
        (32, "2^5", [7, 3, 1, 1, 1, 1, 1, -1]),    # sum=14==2 mod 4 (primitive in E8), ||u||^2 = 64
        (9, "3^2", [3, 2, 1, 1, 1, 1, 1, 0]),      # mixed parity (primitive in E8), ||u||^2 = 18
        (27, "3^3", [6, 3, 2, 1, 1, 1, 1, 1]),     # mixed parity (primitive in E8), ||u||^2 = 54
        (25, "5^2", [6, 3, 1, 1, 1, 1, 1, 0]),     # mixed parity (primitive in E8), ||u||^2 = 50
    ]
    for B, label, u_pp in e8_pp:
        assert sum(u_pp) % 2 == 0 and sum(x * x for x in u_pp) == 2 * B
        max_H = min(400, int(0.6 * B * B) + 40)
        rows_1d, _ = enum_E8_theta(B, u_pp, max_H)
        dim1, mh1, _, _ = fast_analyze_minH(rows_1d, 1, max_H)
        dim2, mh2, _, _ = fast_analyze_minH(rows_1d, 2, max_H) if B <= 27 else (-1, None, -1, [])
        print(f"    E8({label:3s}, B={B:2d}, 1D_orb={len(rows_1d):2d}): h=1:(dim={dim1:3d}, H={mh1}) | h=2:(dim={dim2:4d}, H={mh2}, H/B^2={mh2/(B*B) if mh2 else 0:.4f})", flush=True)

    print("  --- E8 with generic u (Q(u) = B) across primes B = 7..37 ---", flush=True)
    Bs_e8, Hs_e8 = [], []
    for B in [7, 11, 13, 17, 19, 23, 29, 31, 37]:
        # Choose a genuinely 8-coord vector u (not 4 zeros!) with Q(u) = B
        # Wait: if u has 4 zeros, E8 = D4+D4-like symmetry makes many orbits identical; test BOTH u4+[0]*4 AND full 8-coord u!
        # Find full 8-coord u with sum(u) even and sum(u_i^2) = 2B (or 2kB with k small)
        u = find_E8_u(B, coxeter30=False)
        # Also test a full 8-coord vector with no zeros if 2B >= 8:
        # e.g., replace 0,0,0,0 by 1,1,1,1 (adds 4 to ||u||^2, so find u4 for B-2!)
        if B >= 5:
            u4_shift = find_D4_u(B - 2, order12=False)
            u_full = u4_shift + [1, 1, 1, 1]
            assert sum(u_full) % 2 == 0 and sum(x * x for x in u_full) == 2 * B
        else:
            u_full = u
        max_H = max(40, int(0.45 * B * B) + 30)
        if B >= 29:
            max_H = min(max_H, 450)
        rows_1d, _ = enum_E8_theta(B, u_full, max_H)
        # Check h=1 (already weight 4!) and h=2 (weight 8!)
        dim1, mh1, _, _ = fast_analyze_minH(rows_1d, 1, max_H)
        if B <= 23:
            dim2, mh2, _, _ = fast_analyze_minH(rows_1d, 2, max_H)
        else:
            dim2, mh2 = -1, None
        print(f"    E8(full u, B={B:2d}, 1D_orb={len(rows_1d):2d}): h=1:(dim={dim1:3d}, H={mh1}) | h=2:(dim={dim2:4d}, H={mh2}, H/B^2={mh2/(B*B) if mh2 else 0:.4f})", flush=True)
        if B >= 11 and mh2 is not None:
            Bs_e8.append(B)
            Hs_e8.append(mh2)
    if len(Bs_e8) >= 3:
        x = np.log(np.array(Bs_e8, dtype=float))
        y = np.log(np.array(Hs_e8, dtype=float))
        beta, intercept = np.polyfit(x, y, 1)
        print(f"  >>> E8 h=2 fit (B={Bs_e8}): min_H ~ {np.exp(intercept):.5f} * B^{beta:.4f}", flush=True)


def test_shifted_and_anisotropic():
    print("\n=== 2C: Shifted & Anisotropic Coset Lattices ===", flush=True)
    # 1. Half-integer shifted Gaussian: (2v-1)^2 + (2w-1)^2 = 4*j + 2 (so divide by 4: v^2 - v + w^2 - w + 1/2!)
    #    Let q_shift(v, w) = v*(v-1) + w*(w-1) (always even; divide by 2: T_v + T_w in Z>=0!)
    #    WAIT: T_v + T_w = (v(v-1) + w(w-1))/2 takes values in Z>=0!
    #    Check level & min_H of shifted coset (L_B + delta_z + (-1/2, -1/2))!
    print("  --- Half-integer shifted Gaussian T_v + T_w (level 8B) ---", flush=True)
    for B, A in [(13, 5), (17, 4), (29, 12)]:
        max_H = int(0.45 * B * B) + 40
        lim = isqrt(2 * max_H) + 2
        P = np.zeros((B, max_H + 1), dtype=np.int64)
        for v in range(-lim, lim + 1):
            tv = (v * (v - 1)) // 2
            if tv > max_H:
                continue
            for w in range(-lim, lim + 1):
                j = tv + (w * (w - 1)) // 2
                if j <= max_H:
                    P[(v + A * w) % B, j] += 1
        P %= MOD
        uniq = list({P[z].tobytes(): P[z].copy() for z in range(B)}.values())
        for h in [2, 3]:
            if B == 29 and h == 3:
                continue
            dim, mh, _, _ = fast_analyze_minH(uniq, h, max_H)
            print(f"    Shifted-Gauss B={B:2d}, h={h} (1D_orb={len(uniq):2d}): dim={dim:4d}, min_H={mh}", flush=True)

    # 2. Anisotropic binary forms q(v, w) = v^2 + d*w^2 with A^2 + d == 0 (mod B) (still level 4dB!)
    print("  --- Anisotropic v^2 + d*w^2 with A^2 + d == 0 (mod B) ---", flush=True)
    for d in [2, 3, 5]:
        # Pick primes B where -d is a square mod B
        found = 0
        for B in range(11, 45):
            if any(B % p == 0 for p in range(2, isqrt(B) + 1)):
                continue
            A = next((a for a in range(1, B) if (a * a + d) % B == 0), None)
            if A is None:
                continue
            max_H = int(0.8 * B * B) + 40
            if max_H > 600:
                max_H = 600
            lim_v = isqrt(max_H) + 1
            lim_w = isqrt(max_H // d) + 1
            P = np.zeros((B, max_H + 1), dtype=np.int64)
            for v in range(-lim_v, lim_v + 1):
                v2 = v * v
                for w in range(-lim_w, lim_w + 1):
                    j = v2 + d * w * w
                    if j <= max_H:
                        P[(v + A * w) % B, j] += 1
            P %= MOD
            uniq = list({P[z].tobytes(): P[z].copy() for z in range(B)}.values())
            dim, mh, _, _ = fast_analyze_minH(uniq, 2, max_H)
            print(f"    v^2+{d}w^2 B={B:2d} (A={A:2d}, 1D_orb={len(uniq):2d}), h=2: dim={dim:4d}, min_H={mh}, H/B^2={mh/(B*B) if mh else 0:.4f}", flush=True)
            found += 1
            if found >= 4:
                break


if __name__ == "__main__":
    test_D4()
    test_E8()
    test_shifted_and_anisotropic()
