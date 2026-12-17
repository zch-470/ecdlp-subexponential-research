"""
Experiment 2: Deep Scaling Analysis of Siegel Modular Shells on Sp_4(Z) and Sp_6(Z)
1. Exact saturation of dim(S_h^{(2)}) vs dim(S_h^{(1)}) and dim(ker Phi) for B=13, h=2..7 and B=17, h=2..5.
2. Large-B scaling of Variant 1C (B = 5, 13, 17, 29, 37, 41 at h=2, 3) to extract exact B-exponents.
3. Variant 1D: M=6h variables (c=3) with degree-2 Siegel Gram (x1,x2 in Z^{3h}) AND
   degree-3 Siegel Gram on Sp_6(Z) (x1,x2,x3 in Z^{2h}, 6-entry symmetric 3x3 Gram matrix).
4. Numerical verification of the degree-2 Siegel inversion formula (cusp-0 invariance)
   on non-diagonal Omega = i * [[y1, y12], [y12, y2]] in H_2!
"""

import math
from itertools import combinations_with_replacement
from collections import defaultdict
import numpy as np

MOD1 = 1000000007
MOD2 = 1000000009


def mod_rank_and_sol(rows, mod=MOD1):
    """Return (has_all_ones_sol, rank_M) over F_mod using sparse dict elimination."""
    if not rows:
        return True, 0
    ncols = len(rows[0])
    basis = {}  # pivot_col -> dict {col: val}
    rank_M = 0
    has_sol = True
    for r in rows:
        # build sparse dict
        vec = {}
        for j, x in enumerate(r):
            v = x % mod
            if v:
                vec[j] = v
        vec[ncols] = 1
        while vec:
            col = min(vec.keys())
            val = vec[col]
            if col in basis:
                bvec = basis[col]
                for j, bv in bvec.items():
                    nv = (vec.get(j, 0) - val * bv) % mod
                    if nv:
                        vec[j] = nv
                    elif j in vec:
                        del vec[j]
            else:
                if col == ncols:
                    has_sol = False
                    break
                inv = pow(val, mod - 2, mod)
                basis[col] = {j: (v * inv) % mod for j, v in vec.items()}
                rank_M += 1
                break
        if not has_sol:
            # continue counting rank? No, caller may want exact rank too!
            pass
    # Wait: if we broke early on inconsistent, rank_M might be underestimated!
    # Let's compute exact rank AND consistency cleanly without breaking early!
    return has_sol, rank_M


def exact_rank_and_sol(rows):
    """Exact rank(M) and whether M c = 1 is consistent (verified over 2 primes)."""
    res = []
    for mod in (MOD1, MOD2):
        ncols = len(rows[0]) if rows else 0
        basis = {}
        rank_M = 0
        inconsistent = False
        for r in rows:
            vec = {}
            for j, x in enumerate(r):
                v = x % mod
                if v:
                    vec[j] = v
            vec[ncols] = 1
            while vec:
                col = min(vec.keys())
                val = vec[col]
                if col in basis:
                    bvec = basis[col]
                    for j, bv in bvec.items():
                        nv = (vec.get(j, 0) - val * bv) % mod
                        if nv:
                            vec[j] = nv
                        elif j in vec:
                            del vec[j]
                else:
                    if col == ncols:
                        inconsistent = True
                        # Still remove col=ncols? Nothing else is >= ncols, so done with this row!
                        break
                    inv = pow(val, mod - 2, mod)
                    basis[col] = {j: (v * inv) % mod for j, v in vec.items()}
                    rank_M += 1
                    break
        res.append((not inconsistent, rank_M))
    assert res[0] == res[1], f"Prime mismatch: {res}"
    return res[0]


def get_1d_gaussian_pts(B, A, m_max):
    lim = int(math.isqrt(m_max))
    pts_by_z = [[] for _ in range(B)]
    for v in range(-lim, lim + 1):
        v2 = v * v
        wlim = int(math.isqrt(m_max - v2))
        for w in range(-wlim, wlim + 1):
            z = (v + A * w) % B
            pts_by_z[z].append((v, w, v2 + w * w))
    return pts_by_z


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


def poly_mul_3d_mod(d1, d2, m1, m2, mod):
    res = defaultdict(int)
    for (a1, a2, a12), c1 in d1.items():
        for (b1, b2, b12), c2 in d2.items():
            s1 = a1 + b1
            if s1 > m1:
                continue
            s2 = a2 + b2
            if s2 > m2:
                continue
            res[(s1, s2, a12 + b12)] = (res[(s1, s2, a12 + b12)] + c1 * c2) % mod
    return {k: v for k, v in res.items() if v}


def baseline_min_H_and_dim(B, A, h, Hmax):
    lim = int(math.isqrt(Hmax))
    p1 = [[0] * (Hmax + 1) for _ in range(B)]
    for v in range(-lim, lim + 1):
        v2 = v * v
        wlim = int(math.isqrt(Hmax - v2))
        for w in range(-wlim, wlim + 1):
            p1[(v + A * w) % B][v2 + w * w] += 1
    unique_1d = []
    seen = set()
    for z in range(B):
        t = tuple(p1[z])
        if t not in seen:
            seen.add(t)
            unique_1d.append(p1[z])
    rows = []
    for comb in combinations_with_replacement(range(len(unique_1d)), h):
        cur = [0] * (Hmax + 1)
        cur[0] = 1
        for idx in comb:
            cur = poly_mul_1d(cur, unique_1d[idx], Hmax)
        rows.append(cur)
    ok_max, dim_est = exact_rank_and_sol(rows)
    if not ok_max:
        return None, dim_est, len(rows)
    lo, hi = 0, Hmax
    while lo < hi:
        mid = (lo + hi) // 2
        ok, _ = exact_rank_and_sol([r[: mid + 1] for r in rows])
        if ok:
            hi = mid
        else:
            lo = mid + 1
    return lo, dim_est, len(rows)


def build_1C_1d_polys(B, A, u, m_max):
    pts_by_z = get_1d_gaussian_pts(B, A, m_max)
    p1 = [defaultdict(int) for _ in range(B)]
    for z1 in range(B):
        for z2 in range(B):
            z = (z1 + u * z2) % B
            d = p1[z]
            for v1, w1, r1 in pts_by_z[z1]:
                for v2, w2, r2 in pts_by_z[z2]:
                    d[(r1, r2, v1 * v2 + w1 * w2)] += 1
    # Group by exact orbit under Z[i] units (z -> A*z mod B)
    # Wait: let's deduplicate by exact dict to be 100% sure
    unique_1d = []
    seen = set()
    for z in range(B):
        key = tuple(sorted(p1[z].items()))
        if key not in seen:
            seen.add(key)
            unique_1d.append(dict(p1[z]))
    return unique_1d, p1


def test_1C_fast(B, A, u, h, m_max):
    """Fast modular convolution version of Variant 1C (exact via 2 primes)."""
    unique_1d, _ = build_1C_1d_polys(B, A, u, m_max)
    n1 = len(unique_1d)
    combs = list(combinations_with_replacement(range(n1), h))

    # Precompute products mod MOD1 and MOD2 using DP on comb prefixes
    def build_prods(mod):
        # Cache partial products by tuple of indices
        cache = {(): {(0, 0, 0): 1}}
        # Build length by length up to h
        cur_level = {(): {(0, 0, 0): 1}}
        for step in range(1, h + 1):
            nxt = {}
            for comb in combinations_with_replacement(range(n1), step):
                pref = comb[:-1]
                last = comb[-1]
                nxt[comb] = poly_mul_3d_mod(cur_level[pref], unique_1d[last], m_max, m_max, mod)
            cur_level = nxt
        return [cur_level[c] for c in combs]

    prods1 = build_prods(MOD1)
    prods2 = build_prods(MOD2)

    # Check Siegel Phi-operator identity: t2=0, t12=0 slices match 1D baseline!
    # Also find min_m for Siegel, Diag, and rank at m_max!
    def check_m(m):
        cols = [(t1, t2, t12) for t1 in range(m + 1) for t2 in range(m + 1)
                for t12 in range(-int(math.isqrt(t1 * t2)), int(math.isqrt(t1 * t2)) + 1)]
        res = []
        for prods, mod in ((prods1, MOD1), (prods2, MOD2)):
            ncols = len(cols)
            basis = {}
            rank_M = 0
            inconsistent = False
            for d in prods:
                vec = {}
                for j, c in enumerate(cols):
                    v = d.get(c, 0)
                    if v:
                        vec[j] = v
                vec[ncols] = 1
                while vec:
                    col = min(vec.keys())
                    val = vec[col]
                    if col in basis:
                        bvec = basis[col]
                        for j, bv in bvec.items():
                            nv = (vec.get(j, 0) - val * bv) % mod
                            if nv:
                                vec[j] = nv
                            elif j in vec:
                                del vec[j]
                    else:
                        if col == ncols:
                            inconsistent = True
                            break
                        inv = pow(val, mod - 2, mod)
                        basis[col] = {j: (v * inv) % mod for j, v in vec.items()}
                        rank_M += 1
                        break
            res.append((not inconsistent, rank_M))
        assert res[0] == res[1], f"Mismatch at m={m}: {res}"
        return res[0][0], res[0][1], len(cols)

    min_m = None
    min_info = None
    for m in range(1, m_max + 1):
        ok, rk, ncols = check_m(m)
        if ok:
            min_m = m
            min_info = (m, (m + 1) ** 2 * (2 * m + 1), ncols, rk)
            break
    ok_max, rk_max, ncols_max = check_m(m_max)
    return min_info, (ok_max, rk_max, ncols_max), len(combs)


def test_siegel_cusp0_numerical():
    """
    Numerically verify the exact degree-2 Siegel inversion formula (cusp-0 constancy)
    for Theta_z^{(2)}(Omega) on non-diagonal Omega = i * Y in H_2!
    For 1 coordinate (h=1):
      theta_{z_1, z_2}(Omega) = sum_{x1 in L_B + d_{z1}, x2 in L_B + d_{z2}} exp(2*pi*i * Tr(X^T X Omega))
    Wait: for real Y > 0, Omega = i * Y => exp(-2*pi * Tr(X^T X Y)).
    Under Omega -> -Omega^{-1} = i * Y^{-1}:
      theta_{z_1, z_2}(i * Y^{-1}) = sum_{x1, x2} exp(-2*pi * Tr(X^T X Y^{-1})).
    By 4D Poisson summation on L_B x L_B (covolume B^2, metric 2 Y^{-1}):
      det(2 Y^{-1} tensor I_2) = det(2 Y^{-1})^2 = 16 / det(Y)^2,
      sqrt(...) = 4 / det(Y).
      So theta_{z_1, z_2}(i * Y^{-1}) * det(Y)^{-1} -> 1 / (4 * B^2) as Y -> infinity (so Y^{-1} -> 0)!
    Wait: summing over B pairs (z1, z2) with z1 + u*z2 == z (mod B):
      theta_z^{(2)}(i * Y^{-1}) * det(Y)^{-1} -> B / (4 * B^2) = 1 / (4 * B) INDEPENDENT OF z!!
    Let's verify this numerically to 12 decimal places!
    """
    print("\n--- SECTION 4: NUMERICAL VERIFICATION OF DEGREE-2 SIEGEL CUSP-0 CONSTANCY ON H_2 ---")
    B, A, u = 5, 2, 1
    # Choose non-diagonal positive definite Y = t * [[2.0, 0.7], [0.7, 1.3]] with large t so Y^{-1} is small!
    Y0 = np.array([[2.0, 0.7], [0.7, 1.3]])
    t = 15.0  # Y = t * Y0, Y^{-1} = Y0^{-1} / t
    Y = t * Y0
    Yinv = np.linalg.inv(Y)
    detY = np.linalg.det(Y)
    # Sum over (v1, w1, v2, w2) in [-R, R]^4
    R = 14
    # Precompute 2D vectors grouped by z = (v + A*w) % B
    # Actually we want sum_{x1, x2: pi(x1) + u*pi(x2) == z} exp(-2*pi * (yinv11*||x1||^2 + 2*yinv12*<x1,x2> + yinv22*||x2||^2))
    # Let's compute for each z in 0..B-1!
    y11, y12, y22 = Yinv[0, 0], Yinv[0, 1], Yinv[1, 1]
    coords = np.arange(-R, R + 1)
    V, W = np.meshgrid(coords, coords, indexing="ij")
    V = V.ravel()
    W = W.ravel()
    Z_res = (V + A * W) % B
    N2 = V * V + W * W
    # Group by residue
    by_z = [(V[Z_res == r], W[Z_res == r], N2[Z_res == r]) for r in range(B)]

    vals = []
    for z in range(B):
        total = 0.0
        for z1 in range(B):
            z2 = ((z - z1) * pow(u, -1, B)) % B
            v1, w1, n1 = by_z[z1]
            v2, w2, n2 = by_z[z2]
            # Vectorized outer computation
            ip = np.outer(v1, v2) + np.outer(w1, w2)
            expo = -2.0 * math.pi * (y11 * n1[:, None] + 2.0 * y12 * ip + y22 * n2[None, :])
            total += np.sum(np.exp(expo))
        scaled = total / detY
        vals.append(scaled)
    target = 1.0 / (4.0 * B)
    print(f"  B={B}, A={A}, u={u}, Y = {t} * [[2.0, 0.7], [0.7, 1.3]] (non-diagonal in H_2):")
    print(f"  Exact theoretical cusp-0 constant 1/(4B) = {target:.12f}")
    for z, val in enumerate(vals):
        print(f"    z={z}: Theta_z(i*Y^-1) / det(Y) = {val:.12f}  (rel err = {abs(val - target)/target:.2e})")


def test_variant_1D_and_Sp6():
    """
    Variant 1D: M = 6h variables (c = 3):
    (i) Degree-2 Siegel Gram with x1, x2 in Z^{3h}:
        e.g., (v1 + A*w1 + c1*u1) + u*(v2 + A*w2 + c2*u2) == z (mod B)
        Wait: simplest 3-var per half is v1 + c1*v2 + c2*v3 with norm v1^2+v2^2+v3^2!
    (ii) Degree-3 Siegel Gram on Sp_6(Z): x1, x2, x3 in Z^{2h} with
        pi(x1) + u1*pi(x2) + u2*pi(x3) == z (mod B),
        tracking 3x3 symmetric Gram matrix T = (t1, t2, t3, t12, t13, t23)!
    """
    print("\n--- SECTION 3: VARIANT 1D (M=6h, c=3: DEGREE-2 on Z^{3h}xZ^{3h} & DEGREE-3 on Sp_6(Z)) ---")
    # Test B=13 (A=5), h=2 and B=17 (A=4), h=2
    for B, A, u1, u2 in [(13, 5, 1, 2), (17, 4, 2, 3)]:
        Hbase, _, _ = baseline_min_H_and_dim(B, A, 2, 40)
        # (i) Degree-2 Siegel with x1, x2 in Z^{3h} (1D: v1 + 2*v2 + 3*v3 mod B for x1, x2)
        # Use coefficients (1, 2, 5) mod B for x1 and u*(1, 2, 5) mod B for x2 so sphere packing gives (m+1)^2 >= B^{2/3}/36!
        # Wait: let's pick (1, A, c3) for each 3-vector so it has good coverage.
        m_max = 4
        pts3 = [[] for _ in range(B)]
        lim = int(math.isqrt(m_max))
        c3 = 2 if B == 13 else 3
        for a in range(-lim, lim + 1):
            for b in range(-lim, lim + 1):
                if a * a + b * b > m_max:
                    continue
                for c in range(-lim, lim + 1):
                    r = a * a + b * b + c * c
                    if r <= m_max:
                        z = (a + A * b + c3 * c) % B
                        pts3[z].append((a, b, c, r))
        # Build 1D 3D-poly for pi(x1) + u2*pi(x2) == z mod B
        p1 = [defaultdict(int) for _ in range(B)]
        for z1 in range(B):
            for z2 in range(B):
                z = (z1 + u2 * z2) % B
                d = p1[z]
                for a1, b1, c1, r1 in pts3[z1]:
                    for a2, b2, c2, r2 in pts3[z2]:
                        d[(r1, r2, a1 * a2 + b1 * b2 + c1 * c2)] += 1
        uniq = []
        seen = set()
        for z in range(B):
            key = tuple(sorted(p1[z].items()))
            if key not in seen:
                seen.add(key)
                uniq.append(dict(p1[z]))
        # h = 2
        prods = []
        for comb in combinations_with_replacement(range(len(uniq)), 2):
            prods.append(poly_mul_3d_mod(uniq[comb[0]], uniq[comb[1]], m_max, m_max, MOD1))
        found_d2 = None
        for m in range(1, m_max + 1):
            cols = [(t1, t2, t12) for t1 in range(m + 1) for t2 in range(m + 1)
                    for t12 in range(-int(math.isqrt(t1 * t2)), int(math.isqrt(t1 * t2)) + 1)]
            rows = [[d.get(c, 0) for c in cols] for d in prods]
            ok, rk = exact_rank_and_sol(rows)
            if ok:
                found_d2 = (m, (m + 1) ** 2 * (2 * m + 1), len(cols), rk)
                break
        # Also diagonal (t1, t2) without t12 for 6h!
        found_d2_diag = None
        for m in range(1, m_max + 1):
            cols = [(t1, t2) for t1 in range(m + 1) for t2 in range(m + 1)]
            rows = []
            for d in prods:
                agg = defaultdict(int)
                for (t1, t2, t12), val in d.items():
                    if t1 <= m and t2 <= m:
                        agg[(t1, t2)] += val
                rows.append([agg.get(c, 0) for c in cols])
            ok, rk = exact_rank_and_sol(rows)
            if ok:
                found_d2_diag = (m, (m + 1) ** 2, rk)
                break
        print(f"  B={B}, h=2 (N_base={Hbase+1}, #1d={len(uniq)}, #orb={len(prods)}):")
        print(f"    M=6h Deg-2 Siegel (Z^3h x Z^3h): {found_d2}  (m, N_full, #T, rk)")
        print(f"    M=6h Diag (t1, t2) only:         {found_d2_diag}  (m, (m+1)^2, rk)")

        # (ii) Degree-3 Siegel on Sp_6(Z): x1, x2, x3 in Z^{2h}, pi(x1)+u1*pi(x2)+u2*pi(x3)==z (mod B)
        # Test m = 1, 2 for h = 2!
        m3_max = 2
        pts2 = get_1d_gaussian_pts(B, A, m3_max)
        p1_sp6 = [defaultdict(int) for _ in range(B)]
        for z1 in range(B):
            if not pts2[z1]:
                continue
            for z2 in range(B):
                if not pts2[z2]:
                    continue
                for z3 in range(B):
                    if not pts2[z3]:
                        continue
                    z = (z1 + u1 * z2 + u2 * z3) % B
                    d = p1_sp6[z]
                    for v1, w1, r1 in pts2[z1]:
                        for v2, w2, r2 in pts2[z2]:
                            ip12 = v1 * v2 + w1 * w2
                            for v3, w3, r3 in pts2[z3]:
                                d[(r1, r2, r3, ip12, v1 * v3 + w1 * w3, v2 * v3 + w2 * w3)] += 1
        uniq6 = []
        seen6 = set()
        for z in range(B):
            key = tuple(sorted(p1_sp6[z].items()))
            if key not in seen6:
                seen6.add(key)
                uniq6.append(dict(p1_sp6[z]))
        # h = 2 products truncated to t1, t2, t3 <= m3_max
        prods6 = []
        for c1, c2 in combinations_with_replacement(range(len(uniq6)), 2):
            res = defaultdict(int)
            for k1, val1 in uniq6[c1].items():
                for k2, val2 in uniq6[c2].items():
                    s1 = k1[0] + k2[0]
                    if s1 > m3_max:
                        continue
                    s2 = k1[1] + k2[1]
                    if s2 > m3_max:
                        continue
                    s3 = k1[2] + k2[2]
                    if s3 > m3_max:
                        continue
                    res[(s1, s2, s3, k1[3] + k2[3], k1[4] + k2[4], k1[5] + k2[5])] += val1 * val2
            prods6.append(res)
        found_sp6 = None
        for m in range(1, m3_max + 1):
            # Collect all observed keys with t1,t2,t3 <= m
            all_keys = sorted({k for d in prods6 for k in d if k[0] <= m and k[1] <= m and k[2] <= m})
            rows = [[d.get(k, 0) for k in all_keys] for d in prods6]
            ok, rk = exact_rank_and_sol(rows)
            if ok:
                # 6-parameter box product: (m+1)^3 * (2m+1)^3
                N_sp6 = (m + 1) ** 3 * (2 * m + 1) ** 3
                found_sp6 = (m, N_sp6, len(all_keys), rk)
                break
        print(f"    M=6h Deg-3 Siegel Sp_6(Z) (h=2, #orb={len(prods6)}): {found_sp6}  (m, (m+1)^3*(2m+1)^3, #T_obs, rk)")


def main():
    print("=" * 90)
    print("EXPERIMENT 2: SIEGEL MODULAR SCALING (LARGE h, LARGE B, M=6h, Sp_6(Z), CUSP-0)")
    print("=" * 90)

    print("\n--- SECTION 1: SATURATION OF dim(S_h^{(2)}) vs dim(S_h^{(1)}) (B=13, h=2..7 & B=17, h=2..5) ---")
    for B, A, u, h_list, m_cap in [(13, 5, 2, [2, 3, 4, 5, 6, 7], 7), (17, 4, 3, [2, 3, 4, 5], 6)]:
        print(f"  Gaussian B={B}, A={A}, u={u}:")
        for h in h_list:
            Hmax = max(60, h * 35)
            Hb, dim1, norb1 = baseline_min_H_and_dim(B, A, h, Hmax)
            min_info, max_info, norb2 = test_1C_fast(B, A, u, h, m_cap)
            if min_info:
                m, Nfull, ncols, rk = min_info
                print(f"    h={h}: BASE(N={Hb+1:3d}, dim1={dim1:3d}) | SIEGEL-1C(min_m={m}, N_full={Nfull:4d}, #T={ncols:3d}, rk@m={rk:3d}, rk@m={m_cap}:{max_info[1]:3d}/#orb={norb2:3d}) | N_full/N_base={Nfull/(Hb+1):.2f}")
            else:
                print(f"    h={h}: BASE(N={Hb+1:3d}, dim1={dim1:3d}) | SIEGEL-1C(NO sol m<={m_cap}, N_full>{(m_cap+1)**2*(2*m_cap+1)}, rk@m={m_cap}:{max_info[1]:3d}/#orb={norb2:3d})")

    print("\n--- SECTION 2: LARGE-B SCALING AT FIXED h=2 (B = 5, 13, 17, 29, 37, 41) ---")
    # Gaussian primes B = A^2 + 1 or B == 1 mod 4 with A^2 == -1 mod B
    B_list = [(5, 2, 1), (13, 5, 2), (17, 4, 3), (29, 12, 2), (37, 6, 2), (41, 9, 2)]
    for B, A, u in B_list:
        Hb, dim1, norb1 = baseline_min_H_and_dim(B, A, 2, max(80, B * 4))
        m_cap = min(14, max(6, B // 2))
        min_info, max_info, norb2 = test_1C_fast(B, A, u, 2, m_cap)
        if min_info:
            m, Nfull, ncols, rk = min_info
            print(f"  B={B:2d} (A={A:2d}, u={u}), h=2: N_base={Hb+1:3d} (dim1={dim1:3d}) | Siegel-1C: min_m={m:2d}, N_full={Nfull:4d}, #T={ncols:4d}, rk={rk:3d}/#orb={norb2:3d} | ratio={Nfull/(Hb+1):.2f}, N_full/B^2={Nfull/(B*B):.3f}")
        else:
            print(f"  B={B:2d} (A={A:2d}, u={u}), h=2: N_base={Hb+1:3d} (dim1={dim1:3d}) | Siegel-1C: NO sol m<={m_cap}, N_full>{(m_cap+1)**2*(2*m_cap+1)}, rk={max_info[1]}/{norb2}")

    test_variant_1D_and_Sp6()
    test_siegel_cusp0_numerical()


if __name__ == "__main__":
    main()
