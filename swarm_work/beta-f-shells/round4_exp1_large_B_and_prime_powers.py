#!/usr/bin/env python3
"""
Round-4 Experiment 1: Fast modular linear-algebra sweeps (mod 998244353)
measuring exact dim(S_h), min_H, gap = dim(S_h) - 1 - min_H, and empirical scaling
exponent beta_emp in min_H ~ c * B^{beta_emp} across:
  1A. Prime B = 1 (mod 4) up to B = 101 (Gaussian L_B, h = 2, 3)
  1B. Composite & prime-power B = 5^2=25, 5*13=65, 5*17=85, 5^3=125, 13^2=169 (Gaussian)
      and Eisenstein B = 7^2=49, 7*13=91, 7*19=133; plus B = 2^k, 3^k (via D4 / 4-squares!)
  1C. Deep dissection of the B = 25 = 5^2 (gap = 6) phenomenon: echelon pivot structure
      of S_h vs S_h^(0) and decomposition by v_5(z)!
"""

from math import isqrt, log
import numpy as np

MOD = 998244353
SPLIT = 32768
SPLIT2_MOD = (SPLIT * SPLIT) % MOD  # 75497471


def poly_mul_mod(a, b, max_len):
    """Exact polynomial multiplication mod 998244353 using 15-bit split in int64."""
    a0 = a & 32767
    a1 = a >> 15
    b0 = b & 32767
    b1 = b >> 15
    c0 = np.convolve(a0, b0)[:max_len] % MOD
    c2 = np.convolve(a1, b1)[:max_len] % MOD
    c1 = (np.convolve(a0 + a1, b0 + b1)[:max_len] - c0 - c2) % MOD
    return (c0 + SPLIT * c1 + SPLIT2_MOD * c2) % MOD


def find_A_gauss(B):
    """Find A with A^2 + 1 == 0 (mod B), if it exists."""
    for A in range(1, B):
        if (A * A + 1) % B == 0:
            return A
    return None


def find_A_eis(B):
    """Find A with A^2 - A + 1 == 0 (mod B), if it exists."""
    for A in range(1, B):
        if (A * A - A + 1) % B == 0:
            return A
    return None


def enum_1d_gauss(B, A, max_H):
    lim = isqrt(max_H) + 1
    P = np.zeros((B, max_H + 1), dtype=np.int64)
    vs = np.arange(-lim, lim + 1, dtype=np.int64)
    v2 = vs * vs
    for w in range(-lim, lim + 1):
        w2 = w * w
        if w2 > max_H:
            continue
        rem = max_H - w2
        mask = v2 <= rem
        v_ok = vs[mask]
        j_ok = v2[mask] + w2
        z_ok = (v_ok + A * w) % B
        np.add.at(P, (z_ok, j_ok), 1)
    P %= MOD
    # Deduplicate rows
    uniq = {}
    for z in range(B):
        key = P[z].tobytes()
        if key not in uniq:
            uniq[key] = P[z].copy()
    return list(uniq.values()), P


def enum_1d_eis(B, A, max_H):
    lim = isqrt((4 * max_H) // 3) + 2
    P = np.zeros((B, max_H + 1), dtype=np.int64)
    vs = np.arange(-lim, lim + 1, dtype=np.int64)
    for w in range(-lim, lim + 1):
        # v^2 + v*w + w^2 <= max_H
        j = vs * vs + vs * w + w * w
        mask = j <= max_H
        if not np.any(mask):
            continue
        v_ok = vs[mask]
        j_ok = j[mask]
        z_ok = (v_ok + A * w) % B
        np.add.at(P, (z_ok, j_ok), 1)
    P %= MOD
    uniq = {}
    for z in range(B):
        key = P[z].tobytes()
        if key not in uniq:
            uniq[key] = P[z].copy()
    return list(uniq.values()), P


def analyze_span_and_minH(rows_1d, h, max_H):
    """
    Fast vectorized basis of S_h (truncated to max_H) via incremental convolution +
    vectorized Gaussian elimination mod 998244353 tracking cusp-0 value = 1.
    Returns (dim_Sh, min_H, n_high_pivots, pivs_above_minH).
    """
    L = max_H + 1
    cur_polys = [np.zeros(L, dtype=np.int64)]
    cur_polys[0][0] = 1

    for stage in range(h):
        cand = []
        for poly in cur_polys:
            for r in rows_1d:
                cand.append(poly_mul_mod(poly, r, L))
        M = len(cand)
        mat = np.zeros((M, L + 1), dtype=np.int64)
        for i, c in enumerate(cand):
            mat[i, :L] = c
            mat[i, L] = 1

        piv_cols = []
        piv_idx = []
        r_ptr = 0
        for col in range(L + 1):
            if r_ptr >= M:
                break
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
            nz_cusp_pivs = [piv_cols[r] for r in range(dim_Sh) if mat[r, L] != 0]
            min_H = max(nz_cusp_pivs)
            high_pivs = [pc for pc in piv_cols if pc > min_H]
            return dim_Sh, min_H, len(high_pivs), high_pivs
    return 0, None, 0, []


def fit_exponent(Bs, Hs):
    """OLS fit log(H) = a + beta * log(B)."""
    x = np.log(np.array(Bs, dtype=float))
    y = np.log(np.array(Hs, dtype=float))
    beta, intercept = np.polyfit(x, y, 1)
    return beta, np.exp(intercept)


def test_prime_B_sweep():
    print("=== 1A: Large Prime B Sweep (Gaussian L_B, mod 998244353) ===")
    primes_1mod4 = [5, 13, 17, 29, 37, 41, 53, 61, 73, 89, 97, 101]

    # h = 2 up to B = 101
    print("\n--- h = 2 (B up to 101) ---")
    Bs2, Hs2 = [], []
    for B in primes_1mod4:
        A = find_A_gauss(B)
        # Estimate max_H: ~ B^2 / 4 + 20 (for B=101, ~ 1500; let's check orbits = (B+3)/4 -> C(m+1,2) ~ B^2/32 ~ 350!)
        m = (B + 3) // 4
        max_H = max(60, int(0.6 * B * B / 4) + 40)
        if B >= 73:
            max_H = int(0.35 * B * B)
        rows_1d, _ = enum_1d_gauss(B, A, max_H)
        dim, mh, nhigh, hp = analyze_span_and_minH(rows_1d, 2, max_H)
        if mh is None:
            max_H = int(0.6 * B * B)
            rows_1d, _ = enum_1d_gauss(B, A, max_H)
            dim, mh, nhigh, hp = analyze_span_and_minH(rows_1d, 2, max_H)
        ratio = mh / (B * B)
        gap = dim - 1 - mh
        print(f"  B={B:3d} (A={A:2d}, 1D_orb={len(rows_1d):2d}): dim={dim:4d}, min_H={mh:4d}, gap={gap:3d}, high_pivs={nhigh:2d}, min_H/B^2={ratio:.5f}")
        if B >= 17:
            Bs2.append(B)
            Hs2.append(mh)
    beta2, c2 = fit_exponent(Bs2, Hs2)
    print(f"  >>> Fit (B>=17, h=2): min_H ~ {c2:.5f} * B^{beta2:.4f}")

    # h = 3 up to B = 73 (at B=73, dim ~ 3 * 73^2 / 16 ~ 1000, max_H ~ 1100!)
    print("\n--- h = 3 (B up to 73) ---")
    Bs3, Hs3 = [], []
    for B in [5, 13, 17, 29, 37, 41, 53, 61, 73]:
        A = find_A_gauss(B)
        max_H = max(60, int(0.25 * B * B) + 40)
        rows_1d, _ = enum_1d_gauss(B, A, max_H)
        dim, mh, nhigh, hp = analyze_span_and_minH(rows_1d, 3, max_H)
        if mh is None:
            max_H = int(0.45 * B * B) + 40
            rows_1d, _ = enum_1d_gauss(B, A, max_H)
            dim, mh, nhigh, hp = analyze_span_and_minH(rows_1d, 3, max_H)
        ratio = mh / (3 * B * B)
        gap = dim - 1 - mh
        print(f"  B={B:3d} (A={A:2d}): dim={dim:4d}, min_H={mh:4d}, gap={gap:3d}, high_pivs={nhigh:2d}, min_H/(h*B^2)={ratio:.5f}")
        if B >= 17:
            Bs3.append(B)
            Hs3.append(mh)
    beta3, c3 = fit_exponent(Bs3, Hs3)
    print(f"  >>> Fit (B>=17, h=3): min_H ~ {c3:.5f} * B^{beta3:.4f}")


def test_composite_and_prime_powers():
    print("\n=== 1B: Composite & Prime-Power B (Gaussian & Eisenstein) ===")
    print("\n--- Gaussian B = p^k and p1*p2 (h = 2, 3) ---")
    # Note: A^2 + 1 == 0 mod B exists iff every prime factor of B is 1 mod 4 (or 2^1)
    gauss_comp = [
        (25, "5^2"),
        (65, "5*13"),
        (85, "5*17"),
        (125, "5^3"),
        (169, "13^2"),
    ]
    for B, label in gauss_comp:
        A = find_A_gauss(B)
        assert A is not None
        hs = [2, 3] if B <= 85 else [2]
        for h in hs:
            max_H = int(0.35 * B * B) + 60 if h == 2 else int(0.45 * B * B) + 60
            if B == 125:
                max_H = 1200
            if B == 169:
                max_H = 2200
            rows_1d, _ = enum_1d_gauss(B, A, max_H)
            dim, mh, nhigh, hp = analyze_span_and_minH(rows_1d, h, max_H)
            if mh is None:
                print(f"  B={B:3d} ({label:5s}), h={h}: max_H={max_H} insufficient (dim>{dim})")
                continue
            gap = dim - 1 - mh
            print(f"  B={B:3d} ({label:5s}, A={A:2d}, 1D_orb={len(rows_1d):2d}), h={h}: dim={dim:4d}, min_H={mh:4d}, gap={gap:3d}, high_pivs={nhigh:2d}, min_H/(h*B^2)={mh/(h*B*B):.5f}")

    print("\n--- Eisenstein B = p^k and p1*p2 (h = 2, 3) ---")
    eis_comp = [
        (7, "7"),
        (13, "13"),
        (19, "19"),
        (31, "31"),
        (37, "37"),
        (49, "7^2"),
        (91, "7*13"),
        (133, "7*19"),
    ]
    Bs_e, Hs_e = [], []
    for B, label in eis_comp:
        A = find_A_eis(B)
        assert A is not None
        max_H = max(80, int(0.20 * B * B) + 50)
        rows_1d, _ = enum_1d_eis(B, A, max_H)
        dim, mh, nhigh, hp = analyze_span_and_minH(rows_1d, 2, max_H)
        gap = dim - 1 - mh
        print(f"  B={B:3d} ({label:5s}, A={A:2d}, 1D_orb={len(rows_1d):2d}), h=2: dim={dim:4d}, min_H={mh:4d}, gap={gap:3d}, high_pivs={nhigh:2d}, min_H/B^2={mh/(B*B):.5f}")
        if B >= 19 and label in ("19", "31", "37"):
            Bs_e.append(B)
            Hs_e.append(mh)


def dissect_B25():
    print("\n=== 1C: Deep Dissection of B = 25 = 5^2 (gap = 6 at h = 2) ===")
    B, A = 25, 7
    max_H = 120
    rows_1d, P = enum_1d_gauss(B, A, max_H)
    for h in [2, 3, 4]:
        dim, mh, nhigh, hp = analyze_span_and_minH(rows_1d, h, max_H)
        gap = dim - 1 - mh
        print(f"  B=25, h={h}: dim={dim}, min_H={mh}, gap={gap}, high_pivs_count={nhigh}, high_pivs={hp[:15]}")


if __name__ == "__main__":
    test_prime_B_sweep()
    test_composite_and_prime_powers()
    dissect_B25()
