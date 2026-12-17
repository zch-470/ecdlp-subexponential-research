"""
Experiment 1: Degree-2 Siegel Modular Gram-Matrix Shells on Sp_4(Z)
Tests Variants 1A, 1B, 1C (and Eisenstein/Gaussian lattices) for B in {5, 7, 13, 17}
and h in {2, 3, 4} (plus larger h where feasible).

Compares:
  - Baseline degree-1 single-norm shell (shells.tex): N_level = H_base + 1
  - Variant 1A: Same 2h variables (v, w) with v + A*w == z (mod B),
      tracking 2x2 Gram matrix T = [[||v||^2, <v,w>], [<v,w>, ||w||^2]]
      and also 2-param (||v||^2 + ||w||^2, <v,w>).
  - Variant 1B: Splitting h = 2*h' coordinates into X = [x_1 | x_2] in Z^{h x 2},
      x_1 in L_B^{h'} + delta_{z1}, x_2 in L_B^{h'} + delta_{z2},
      tracking T = X^T X = [[||x_1||^2, <x_1,x_2>], [<x_1,x_2>, ||x_2||^2]].
      (Genuine degree-2 Siegel theta of L_B^{h'} on Sp_4(Z), level 4B, weight h/2.)
  - Variant 1C: Higher-rank 4h variables (x_1, x_2) in Z^{2h} x Z^{2h},
      pi(x_1) + u*pi(x_2) == z (mod B), tracking T = X^T X (degree-2 Siegel theta
      of L_B^h on Sp_4(Z), level 4B, weight h), compared vs diagonal bi-quadratic
      (t1, t2) without t12 and vs 4-var single norm (t1 + t2).
"""

import math
from itertools import product, combinations_with_replacement
from collections import defaultdict
import numpy as np

# Exact linear algebra over a large prime P (and exact check over Q via second prime)
MOD1 = 1000000007
MOD2 = 1000000009


def mod_rref_has_solution_for_all_ones(rows, mod=MOD1):
    """
    Given a list of rows (each a list of ints of length C), check whether there exists
    c in F_mod^C such that M @ c = 1 (all-ones vector).
    Equivalently, the all-ones vector is in the column space of M, i.e.,
    rank(M) == rank([M | 1]).
    Uses row reduction on M^T (or directly on [M | 1] transposed? Wait:
    M c = 1 has a solution iff NO vector b satisfies b^T M = 0 and b^T 1 != 0.
    Equivalently, appending the all-ones column does NOT increase rank(M)!)
    Let's do sparse/dense Gaussian elimination over F_mod on rows of [M | 1]
    to find rank(M) and whether [0,...,0, 1] is in the row space of [M | 1]!
    Wait: b^T [M | 1] = [0,...,0, 1] iff the vector [0,...,0, 1] is in rowspace([M | 1]).
    """
    if not rows:
        return True, 0
    ncols = len(rows[0])
    # Maintain basis of rowspace of [M | 1] keyed by pivot column 0..ncols
    basis = {}
    rank_M = 0
    inconsistent = False
    for r in rows:
        vec = [x % mod for x in r] + [1]
        for col in range(ncols + 1):
            val = vec[col]
            if val == 0:
                continue
            if col in basis:
                bvec = basis[col]
                # eliminate
                for j in range(col, ncols + 1):
                    if bvec[j]:
                        vec[j] = (vec[j] - val * bvec[j]) % mod
            else:
                if col == ncols:
                    inconsistent = True
                    break
                inv = pow(val, mod - 2, mod)
                basis[col] = [(x * inv) % mod for x in vec]
                rank_M += 1
                break
        if inconsistent:
            return False, rank_M
    return True, rank_M


def has_all_ones_solution_exact(rows):
    """Check over two large primes to guarantee exact Q result with 0 false positives."""
    ok1, r1 = mod_rref_has_solution_for_all_ones(rows, MOD1)
    ok2, r2 = mod_rref_has_solution_for_all_ones(rows, MOD2)
    assert ok1 == ok2 and r1 == r2, f"Prime mismatch: {(ok1,r1)} vs {(ok2,r2)}"
    return ok1, r1


def poly_mul_1d(a, b, H):
    res = [0] * (H + 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        lim = min(len(b), H + 1 - i)
        for j in range(lim):
            if b[j]:
                res[i + j] += ai * b[j]
    return res


def get_1d_gaussian_polys(B, A, H, eisenstein=False):
    """
    For each z in 0..B-1, return poly a_j(z) for j=0..H.
    Gaussian: R(v,w) = v^2 + w^2, v + A*w == z (mod B), A^2 == -1 (mod B).
    Eisenstein: R(v,w) = v^2 + v*w + w^2, v + A*w == z (mod B), A^2 - A + 1 == 0 (mod B).
    """
    polys = [[0] * (H + 1) for _ in range(B)]
    if not eisenstein:
        lim = int(math.isqrt(H))
        for v in range(-lim, lim + 1):
            v2 = v * v
            wlim = int(math.isqrt(H - v2))
            for w in range(-wlim, wlim + 1):
                z = (v + A * w) % B
                polys[z][v2 + w * w] += 1
    else:
        # v^2 + vw + w^2 = (v + w/2)^2 + 3/4 w^2 <= H => |w| <= sqrt(4H/3)
        wlim = int(math.isqrt((4 * H) // 3)) + 1
        for w in range(-wlim, wlim + 1):
            # (2v + w)^2 <= 4H - 3 w^2
            rem = 4 * H - 3 * w * w
            if rem < 0:
                continue
            r = int(math.isqrt(rem))
            vmin = math.ceil((-w - r) / 2)
            vmax = math.floor((-w + r) / 2)
            for v in range(vmin, vmax + 1):
                val = v * v + v * w + w * w
                if val <= H:
                    z = (v + A * w) % B
                    polys[z][val] += 1
    return polys


def baseline_min_H(B, A, h, Hmax, eisenstein=False):
    """Find exact min H for single-norm degree-1 theta shells."""
    p1 = get_1d_gaussian_polys(B, A, Hmax, eisenstein=eisenstein)
    # Deduplicate orbits in 1D first!
    unique_1d = []
    seen = set()
    for z in range(B):
        t = tuple(p1[z])
        if t not in seen:
            seen.add(t)
            unique_1d.append(p1[z])
    # Build h-fold products over distinct 1D orbit types (unordered multisets)
    rows_full = []
    for comb in combinations_with_replacement(range(len(unique_1d)), h):
        cur = [0] * (Hmax + 1)
        cur[0] = 1
        for idx in comb:
            cur = poly_mul_1d(cur, unique_1d[idx], Hmax)
        rows_full.append(cur)

    # Check total rank at Hmax
    ok_max, total_rank = has_all_ones_solution_exact(rows_full)
    if not ok_max:
        return None, total_rank, len(rows_full)

    # Binary search for min H
    lo, hi = 0, Hmax
    while lo < hi:
        mid = (lo + hi) // 2
        trunc = [r[: mid + 1] for r in rows_full]
        ok, _ = has_all_ones_solution_exact(trunc)
        if ok:
            hi = mid
        else:
            lo = mid + 1
    return lo, total_rank, len(rows_full)


def poly_mul_3d_dict(d1, d2, m1, m2, m12_cap=None):
    """
    Multiply two 3D generating polynomials stored as dicts (t1, t2, t12) -> coeff,
    truncating to t1 <= m1, t2 <= m2 (and keeping all t12 consistent with positive semidefiniteness).
    Note: for partial products, t12 can temporarily exceed m12_cap and cancel back down!
    Wait: for exact convolution, t1 and t2 are nonnegative so t1 <= m1 and t2 <= m2 is safe
    to truncate during convolution, while t12 can be negative! Because of Cauchy-Schwarz,
    |t12| <= sqrt(t1 * t2) ALWAYS holds for every term in every partial product!
    So keeping all t12 in partial products is automatically bounded by sqrt(m1*m2).
    """
    res = defaultdict(int)
    for (a1, a2, a12), c1 in d1.items():
        for (b1, b2, b12), c2 in d2.items():
            s1 = a1 + b1
            if s1 > m1:
                continue
            s2 = a2 + b2
            if s2 > m2:
                continue
            res[(s1, s2, a12 + b12)] += c1 * c2
    return res


def test_variant_1A(B, A, h, m_max, eisenstein=False):
    """
    Variant 1A: Same 2h variables (v, w) in Z^h x Z^h, v + A*w == z (mod B).
    Track T = (||v||^2, ||w||^2, <v, w>).
    Note: 1D factor for z_0 is sum_{v + Aw == z_0} q1^{v^2} q2^{w^2} q12^{vw}.
    Also test 2-param (R, t12) = (||v||^2 + ||w||^2, <v,w>).
    """
    # Build 1D 3D-polys for z in 0..B-1 up to t1 <= m_max, t2 <= m_max
    lim = int(math.isqrt(m_max))
    p1 = [defaultdict(int) for _ in range(B)]
    for v in range(-lim, lim + 1):
        v2 = v * v
        for w in range(-lim, lim + 1):
            w2 = w * w
            z = (v + A * w) % B
            p1[z][(v2, w2, v * w)] += 1

    # Deduplicate 1D polys
    unique_1d = []
    seen = set()
    for z in range(B):
        key = tuple(sorted(p1[z].items()))
        if key not in seen:
            seen.add(key)
            unique_1d.append(p1[z])

    # Build h-fold products
    prods = []
    for comb in combinations_with_replacement(range(len(unique_1d)), h):
        cur = {(0, 0, 0): 1}
        for idx in comb:
            cur = poly_mul_3d_dict(cur, unique_1d[idx], m_max, m_max)
        prods.append(cur)

    # 1) Test symmetric boxes t1 <= m, t2 <= m, |t12| <= m12
    best_3param = None
    best_3param_all_t12 = None
    for m in range(1, m_max + 1):
        # All valid t12 with t1<=m, t2<=m (i.e. |t12| <= m)
        cols = [(t1, t2, t12) for t1 in range(m + 1) for t2 in range(m + 1)
                for t12 in range(-int(math.isqrt(t1 * t2)), int(math.isqrt(t1 * t2)) + 1)]
        rows = [[d.get(c, 0) for c in cols] for d in prods]
        ok, rk = has_all_ones_solution_exact(rows)
        if ok:
            # Find smallest m12 <= m that works for this m
            best_m12 = m
            for m12 in range(0, m + 1):
                cols_sub = [c for c in cols if abs(c[2]) <= m12]
                rows_sub = [[d.get(c, 0) for c in cols_sub] for d in prods]
                ok_sub, _ = has_all_ones_solution_exact(rows_sub)
                if ok_sub:
                    best_m12 = m12
                    break
            N_box = (m + 1) * (m + 1) * (2 * best_m12 + 1)
            N_full = (m + 1) * (m + 1) * (2 * m + 1)
            # Also check WITHOUT t12 (diagonal (t1, t2))
            cols_diag = [(t1, t2) for t1 in range(m + 1) for t2 in range(m + 1)]
            rows_diag = []
            for d in prods:
                agg = defaultdict(int)
                for (t1, t2, t12), val in d.items():
                    if t1 <= m and t2 <= m:
                        agg[(t1, t2)] += val
                rows_diag.append([agg.get(c, 0) for c in cols_diag])
            ok_diag, rk_diag = has_all_ones_solution_exact(rows_diag)
            best_3param = (m, best_m12, N_box, N_full, len(cols), rk, ok_diag, rk_diag)
            break

    # 2) Test 2-param (R = t1+t2 <= H, t12) with H <= m_max
    best_2param = None
    for H in range(1, m_max + 1):
        cols = [(R, t12) for R in range(H + 1) for t12 in range(-(R // 2), (R // 2) + 1)]
        rows = []
        for d in prods:
            agg = defaultdict(int)
            for (t1, t2, t12), val in d.items():
                if t1 + t2 <= H:
                    agg[(t1 + t2, t12)] += val
            rows.append([agg.get(c, 0) for c in cols])
        ok, rk = has_all_ones_solution_exact(rows)
        if ok:
            # Note: in arithmetic.tex, if R <= H, |t12| can be up to H//2, so period for t12
            # without extra damping is >= H + 1! Thus N_freq = (H+1)*(H+1) or (H+1)*(2*(H//2)+1).
            # Let's also check if restricting |t12| <= m12 works (though aliasing still forces period H+1).
            best_m12 = H // 2
            for m12 in range(0, H // 2 + 1):
                cols_sub = [c for c in cols if abs(c[1]) <= m12]
                rows_sub = []
                for d in prods:
                    agg = defaultdict(int)
                    for (t1, t2, t12), val in d.items():
                        if t1 + t2 <= H and abs(t12) <= m12:
                            agg[(t1 + t2, t12)] += val
                    rows_sub.append([agg.get(c, 0) for c in cols_sub])
                ok_sub, _ = has_all_ones_solution_exact(rows_sub)
                if ok_sub:
                    best_m12 = m12
                    break
            N_freq_no_alias = (H + 1) * (2 * (H // 2) + 1)
            N_freq_optimistic = (H + 1) * (2 * best_m12 + 1)
            best_2param = (H, best_m12, N_freq_no_alias, N_freq_optimistic, len(cols), rk)
            break

    return best_3param, best_2param, len(prods)


def test_variant_1B(B, A, h_half, m_max):
    """
    Variant 1B: Split h = 2 * h_half coordinates into z = (z^(1), z^(2)),
    x_1 in L_B^{h'} + delta_{z^(1)}, x_2 in L_B^{h'} + delta_{z^(2)}.
    Here X = [x_1 | x_2] in Z^{2h' x 2}, and T = X^T X = [[||x_1||^2, <x_1, x_2>], [<x_1, x_2>, ||x_2||^2]].
    Genuine degree-2 Siegel theta series of L_B^{h'} on Sp_4(Z), weight h', level 4B!
    """
    # 1-coordinate pair factor for (z1, z2) in (Z/B)^2:
    # x1 = (v1, w1) with v1 + A*w1 == z1, x2 = (v2, w2) with v2 + A*w2 == z2
    # t1 = v1^2 + w1^2, t2 = v2^2 + w2^2, t12 = v1*v2 + w1*w2.
    lim = int(math.isqrt(m_max))
    pts_by_z = [[] for _ in range(B)]
    for v in range(-lim, lim + 1):
        v2 = v * v
        wlim = int(math.isqrt(m_max - v2))
        for w in range(-wlim, wlim + 1):
            z = (v + A * w) % B
            pts_by_z[z].append((v, w, v2 + w * w))

    # Build 1-pair 3D polys for all (z1, z2) in (Z/B)^2, deduplicated
    unique_pairs = []
    seen = set()
    # By diagonal isometry (x1, x2) -> (i*x1, i*x2), (z1, z2) ~ (A*z1, A*z2)
    for z1 in range(B):
        for z2 in range(B):
            d = defaultdict(int)
            for v1, w1, r1 in pts_by_z[z1]:
                for v2, w2, r2 in pts_by_z[z2]:
                    d[(r1, r2, v1 * v2 + w1 * w2)] += 1
            key = tuple(sorted(d.items()))
            if key not in seen:
                seen.add(key)
                unique_pairs.append(d)

    # Build h_half-fold products
    prods = []
    for comb in combinations_with_replacement(range(len(unique_pairs)), h_half):
        cur = {(0, 0, 0): 1}
        for idx in comb:
            cur = poly_mul_3d_dict(cur, unique_pairs[idx], m_max, m_max)
        prods.append(cur)

    best_siegel = None
    best_diag = None
    for m in range(1, m_max + 1):
        if best_siegel is None:
            cols = [(t1, t2, t12) for t1 in range(m + 1) for t2 in range(m + 1)
                    for t12 in range(-int(math.isqrt(t1 * t2)), int(math.isqrt(t1 * t2)) + 1)]
            rows = [[d.get(c, 0) for c in cols] for d in prods]
            ok, rk = has_all_ones_solution_exact(rows)
            if ok:
                best_m12 = m
                for m12 in range(0, m + 1):
                    cols_sub = [c for c in cols if abs(c[2]) <= m12]
                    rows_sub = [[d.get(c, 0) for c in cols_sub] for d in prods]
                    ok_sub, _ = has_all_ones_solution_exact(rows_sub)
                    if ok_sub:
                        best_m12 = m12
                        break
                best_siegel = (m, best_m12, (m + 1) ** 2 * (2 * best_m12 + 1),
                               (m + 1) ** 2 * (2 * m + 1), len(cols), rk)
        if best_diag is None:
            cols_d = [(t1, t2) for t1 in range(m + 1) for t2 in range(m + 1)]
            rows_d = []
            for d in prods:
                agg = defaultdict(int)
                for (t1, t2, t12), val in d.items():
                    if t1 <= m and t2 <= m:
                        agg[(t1, t2)] += val
                rows_d.append([agg.get(c, 0) for c in cols_d])
            ok_d, rk_d = has_all_ones_solution_exact(rows_d)
            if ok_d:
                best_diag = (m, (m + 1) ** 2, rk_d)
        if best_siegel is not None and best_diag is not None:
            break

    return best_siegel, best_diag, len(unique_pairs), len(prods)


def test_variant_1C(B, A, h, u, m_max, eisenstein=False):
    """
    Variant 1C (THE KEY STRESS TEST!):
    Higher-rank M = 4h variables: x_1, x_2 in Z^{2h}, with congruence
      pi(x_1) + u * pi(x_2) == z (mod B).
    Here Theta_z^{(2)}(Omega) = prod_{j=1}^h theta_{z_j}^{(2)}(Omega)
    is a degree-2 Siegel modular form of weight h and level 4B!
    Sphere packing ONLY forces (m1+1)(m2+1) >= B/36, leaving a huge potential window
    for (m1+1)(m2+1)(2*m12+1) ~ B^{3/2} << B^2!
    Let's test whether Siegel modular space allows beating B^2 or forces >= Omega(B^2)!
    """
    pts_by_z = [[] for _ in range(B)]
    if not eisenstein:
        lim = int(math.isqrt(m_max))
        for v in range(-lim, lim + 1):
            v2 = v * v
            wlim = int(math.isqrt(m_max - v2))
            for w in range(-wlim, wlim + 1):
                z = (v + A * w) % B
                pts_by_z[z].append((v, w, v2 + w * w))
    else:
        wlim = int(math.isqrt((4 * m_max) // 3)) + 1
        for w in range(-wlim, wlim + 1):
            rem = 4 * m_max - 3 * w * w
            if rem < 0:
                continue
            r = int(math.isqrt(rem))
            for v in range(math.ceil((-w - r) / 2), math.floor((-w + r) / 2) + 1):
                val = v * v + v * w + w * w
                if val <= m_max:
                    z = (v + A * w) % B
                    pts_by_z[z].append((v, w, val))

    # Build 1-coordinate 3D poly for each z in 0..B-1
    p1 = [defaultdict(int) for _ in range(B)]
    for z1 in range(B):
        for z2 in range(B):
            z = (z1 + u * z2) % B
            d = p1[z]
            for v1, w1, r1 in pts_by_z[z1]:
                for v2, w2, r2 in pts_by_z[z2]:
                    if not eisenstein:
                        ip = v1 * v2 + w1 * w2
                    else:
                        # Gram matrix [[2, 1], [1, 2]] -> inner prod 2*v1*v2 + v1*w2 + w1*v2 + 2*w1*w2
                        # Wait: norm is v^2 + vw + w^2, bilinear form is v1*v2 + (v1*w2 + w1*v2)/2 + w1*w2
                        # Multiply by 2 so it's integer: 2*v1*v2 + v1*w2 + w1*v2 + 2*w1*w2
                        ip = 2 * v1 * v2 + v1 * w2 + w1 * v2 + 2 * w1 * w2
                    d[(r1, r2, ip)] += 1

    # Deduplicate 1D polys
    unique_1d = []
    seen = set()
    for z in range(B):
        key = tuple(sorted(p1[z].items()))
        if key not in seen:
            seen.add(key)
            unique_1d.append(p1[z])

    # Build h-fold products
    prods = []
    for comb in combinations_with_replacement(range(len(unique_1d)), h):
        cur = {(0, 0, 0): 1}
        for idx in comb:
            cur = poly_mul_3d_dict(cur, unique_1d[idx], m_max, m_max)
        prods.append(cur)

    # 1. Full Siegel Gram box: t1 <= m, t2 <= m, |t12| <= m12
    best_siegel = None
    best_diag = None
    best_4var_1norm = None

    for m in range(1, m_max + 1):
        if best_siegel is None:
            if not eisenstein:
                cols = [(t1, t2, t12) for t1 in range(m + 1) for t2 in range(m + 1)
                        for t12 in range(-int(math.isqrt(t1 * t2)), int(math.isqrt(t1 * t2)) + 1)]
            else:
                cols = [(t1, t2, t12) for t1 in range(m + 1) for t2 in range(m + 1)
                        for t12 in range(-2 * int(math.isqrt(t1 * t2)), 2 * int(math.isqrt(t1 * t2)) + 1)]
            rows = [[d.get(c, 0) for c in cols] for d in prods]
            ok, rk = has_all_ones_solution_exact(rows)
            if ok:
                max_t12 = 2 * m if eisenstein else m
                best_m12 = max_t12
                for m12 in range(0, max_t12 + 1):
                    cols_sub = [c for c in cols if abs(c[2]) <= m12]
                    rows_sub = [[d.get(c, 0) for c in cols_sub] for d in prods]
                    ok_sub, _ = has_all_ones_solution_exact(rows_sub)
                    if ok_sub:
                        best_m12 = m12
                        break
                best_siegel = (m, best_m12, (m + 1) ** 2 * (2 * best_m12 + 1),
                               (m + 1) ** 2 * (2 * max_t12 + 1), len(cols), rk)
        if best_diag is None:
            cols_d = [(t1, t2) for t1 in range(m + 1) for t2 in range(m + 1)]
            rows_d = []
            for d in prods:
                agg = defaultdict(int)
                for (t1, t2, t12), val in d.items():
                    if t1 <= m and t2 <= m:
                        agg[(t1, t2)] += val
                rows_d.append([agg.get(c, 0) for c in cols_d])
            ok_d, rk_d = has_all_ones_solution_exact(rows_d)
            if ok_d:
                best_diag = (m, (m + 1) ** 2, rk_d)
        if best_siegel is not None and best_diag is not None:
            break

    # Also check 4-var single norm t1 + t2 <= H (for H <= m_max)
    for H in range(1, m_max + 1):
        rows_1n = []
        for d in prods:
            arr = [0] * (H + 1)
            for (t1, t2, t12), val in d.items():
                if t1 + t2 <= H:
                    arr[t1 + t2] += val
            rows_1n.append(arr)
        ok_1n, rk_1n = has_all_ones_solution_exact(rows_1n)
        if ok_1n:
            best_4var_1norm = (H, H + 1, rk_1n)
            break

    # Also check 2-param (R = t1+t2 <= H, t12) on 4h variables!
    best_2param_4h = None
    for H in range(1, m_max + 1):
        mult = 2 if eisenstein else 1
        cols = [(R, t12) for R in range(H + 1) for t12 in range(-mult * (R // 2), mult * (R // 2) + 1)]
        rows = []
        for d in prods:
            agg = defaultdict(int)
            for (t1, t2, t12), val in d.items():
                if t1 + t2 <= H:
                    agg[(t1 + t2, t12)] += val
            rows.append([agg.get(c, 0) for c in cols])
        ok, rk = has_all_ones_solution_exact(rows)
        if ok:
            N_no_alias = (H + 1) * (2 * mult * (H // 2) + 1)
            best_2param_4h = (H, N_no_alias, len(cols), rk)
            break

    return best_siegel, best_diag, best_4var_1norm, best_2param_4h, len(unique_1d), len(prods)


def main():
    print("=" * 88)
    print("EXPERIMENT 1: DEGREE-2 SIEGEL MODULAR GRAM-MATRIX SHELLS ON Sp_4(Z)")
    print("=" * 88)

    # Valid (B, A, eisenstein) pairs:
    # Gaussian: B=5 (A=2), B=13 (A=5 -> 25+1=26=2*13, wait 5^2=-1 mod 13), B=17 (A=4 -> 16+1=17)
    # Eisenstein: B=7 (A=3 -> 9-3+1=7), B=13 (A=4 -> 16-4+1=13)
    cases_gauss = [(5, 2), (13, 5), (17, 4)]
    cases_eis = [(7, 3), (13, 4)]

    print("\n--- SECTION 1: BASELINE SINGLE-NORM DEGREE-1 THETA SHELLS ---")
    base_cache = {}
    for B, A in cases_gauss:
        for h in [2, 3, 4]:
            Hmax = max(80, h * B * B // 2)
            Hmin, rk, norb = baseline_min_H(B, A, h, Hmax, eisenstein=False)
            base_cache[("G", B, h)] = (Hmin, rk, norb)
            print(f"  Gaussian B={B:2d} (A={A}), h={h}: min_H={Hmin:3d}, N_base={Hmin+1:3d}, rank={rk:3d}, #orbits={norb}")

    for B, A in cases_eis:
        for h in [2, 3, 4]:
            Hmax = max(80, h * B * B // 2)
            Hmin, rk, norb = baseline_min_H(B, A, h, Hmax, eisenstein=True)
            base_cache[("E", B, h)] = (Hmin, rk, norb)
            print(f"  Eisenst  B={B:2d} (A={A}), h={h}: min_H={Hmin:3d}, N_base={Hmin+1:3d}, rank={rk:3d}, #orbits={norb}")

    print("\n--- SECTION 2: VARIANT 1A (2h vars (v,w), Gram T = (||v||^2, ||w||^2, <v,w>)) ---")
    print("  Checking 3-param (t1, t2, t12) AND 2-param (R=t1+t2, t12):")
    for (B, A, m_max) in [(5, 2, 16), (13, 5, 20), (17, 4, 24)]:
        for h in [2, 3, 4]:
            if B == 17 and h == 4:
                m_use = 18
            elif B == 13 and h == 4:
                m_use = 18
            else:
                m_use = m_max
            res3, res2, norb = test_variant_1A(B, A, h, m_use)
            Hbase = base_cache[("G", B, h)][0]
            print(f"  B={B:2d}, h={h} (N_base={Hbase+1:3d}, #orbits={norb}):")
            if res3:
                m, bm12, Nbox, Nfull, ncols, rk, okd, rkd = res3
                print(f"    3-param: min_m={m}, min_m12={bm12}, N_opt={Nbox}, N_full={Nfull}, #T={ncols}, rk={rk} | diag_ok={okd} (rk_d={rkd})")
            else:
                print(f"    3-param: NO solution for m <= {m_use} (so N_full > {(m_use+1)**2 * (2*m_use+1)})")
            if res2:
                H2, bm12_2, Nnoa, Nopt2, ncols2, rk2 = res2
                print(f"    2-param (R,t12): min_H={H2}, min_m12={bm12_2}, N_no_alias={Nnoa}, N_opt={Nopt2}, #cols={ncols2}, rk={rk2}")
            else:
                print(f"    2-param (R,t12): NO solution for H <= {m_use}")

    print("\n--- SECTION 3: VARIANT 1B (Split h=2h' into X=[x1|x2], true Sp_4(Z) Siegel theta of L_B^{h'}) ---")
    for (B, A, h_half, m_max) in [(5, 2, 1, 10), (5, 2, 2, 12), (13, 5, 1, 12), (13, 5, 2, 10), (17, 4, 1, 14)]:
        h = 2 * h_half
        Hbase = base_cache[("G", B, h)][0]
        res_s, res_d, npairs, nprods = test_variant_1B(B, A, h_half, m_max)
        print(f"  B={B:2d}, h={h} (h'={h_half}, N_base={Hbase+1:3d}, #1pair={npairs}, #prods={nprods}):")
        if res_s:
            m, bm12, Nopt, Nfull, ncols, rk = res_s
            print(f"    Siegel 1B: min_m={m}, min_m12={bm12}, N_opt={Nopt}, N_full={Nfull}, #T={ncols}, rk={rk}")
        else:
            print(f"    Siegel 1B: NO solution for m <= {m_max}")
        if res_d:
            md, Nd, rkd = res_d
            print(f"    Diag   1B: min_m={md}, (m+1)^2={Nd}, rk={rkd}")
        else:
            print(f"    Diag   1B: NO solution for m <= {m_max}")

    print("\n--- SECTION 4: VARIANT 1C (Higher-rank M=4h, x1,x2 in Z^{2h}, pi(x1)+u*pi(x2)==z mod B) ---")
    print("  NOTE: Sphere packing ONLY forces (m+1)^2 >= B/36 -> potential window for N ~ B^{3/2} << B^2!")
    test_1c_specs = [
        (5, 2, 1, False, [2, 3, 4], 10),
        (5, 2, 2, False, [2, 3, 4], 10),
        (7, 3, 1, True,  [2, 3, 4], 10),
        (7, 3, 2, True,  [2, 3, 4], 10),
        (13, 5, 1, False, [2, 3, 4], 12),
        (13, 5, 2, False, [2, 3, 4], 12),
        (17, 4, 1, False, [2, 3, 4], 14),
        (17, 4, 2, False, [2, 3, 4], 14),
        (17, 4, 3, False, [2, 3, 4], 14),
    ]
    for B, A, u, eis, hs, m_max in test_1c_specs:
        tag = "E" if eis else "G"
        for h in hs:
            Hbase = base_cache[(tag, B, h)][0]
            # Adjust m_max slightly for speed if needed
            mu = min(m_max, 10) if (B >= 13 and h == 4) else m_max
            res_s, res_d, res_1n, res_2p, n1d, nprods = test_variant_1C(B, A, h, u, mu, eisenstein=eis)
            print(f"  {tag} B={B:2d}, u={u}, h={h} (N_base={Hbase+1:3d}, #1d={n1d}, #orb={nprods}):")
            if res_s:
                m, bm12, Nopt, Nfull, ncols, rk = res_s
                print(f"    Siegel 1C: min_m={m:2d}, m12={bm12:2d}, N_opt={Nopt:4d}, N_full={Nfull:4d}, #T={ncols:4d}, rk={rk:3d}  [ratio N_full/N_base={Nfull/(Hbase+1):.2f}, N_opt/N_base={Nopt/(Hbase+1):.2f}]")
            else:
                print(f"    Siegel 1C: NO sol for m <= {mu} (N_full > {(mu+1)**2*(2*mu+1)})")
            if res_d:
                md, Nd, rkd = res_d
                print(f"    Diag   1C: min_m={md:2d}, (m+1)^2={Nd:4d}, rk={rkd:3d}  [ratio={Nd/(Hbase+1):.2f}]")
            else:
                print(f"    Diag   1C: NO sol for m <= {mu}")
            if res_1n:
                H1, N1, rk1 = res_1n
                print(f"    4v-1N  1C: min_H={H1:2d}, H+1={N1:4d}, rk={rk1:3d}  [ratio={N1/(Hbase+1):.2f}]")
            else:
                print(f"    4v-1N  1C: NO sol for H <= {mu}")
            if res_2p:
                H2, N2, nc2, rk2 = res_2p
                print(f"    2p(R,t12): min_H={H2:2d}, N_no_alias={N2:4d}, #cols={nc2:4d}, rk={rk2:3d}  [ratio={N2/(Hbase+1):.2f}]")


if __name__ == "__main__":
    main()
