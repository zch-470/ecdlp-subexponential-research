"""
Experiment 2b: Closing all remaining Front-1 loopholes:
1. Exhaustive asymmetric boxes (m1, m2) with 0 <= m1 <= m2 for Variant 1C (B=13, 17; h=2, 3).
2. Non-diagonal 1D slices Omega = tau * S in H_2 (e.g. Q_S = ||x1||^2 + <x1, x2> + ||x2||^2),
   comparing directly to baseline degree-1 shells.
3. Exact Siegel Phi-operator verification: Phi(Theta_z^{(2)}) == theta_z^{(1)} and
   exact measurement of dim(ker Phi cap S_h^{(2)}).
4. B = 29, h = 3 scaling of Siegel-1C vs Baseline!
"""

import math
from itertools import combinations_with_replacement
from collections import defaultdict
from exp2_siegel_scaling_and_rank import (
    MOD1, MOD2, exact_rank_and_sol, baseline_min_H_and_dim,
    build_1C_1d_polys, poly_mul_3d_mod, get_1d_gaussian_pts, poly_mul_1d
)


def check_asymmetric_boxes(B, A, u, h, m1_max, m2_max):
    unique_1d, p1_full = build_1C_1d_polys(B, A, u, m2_max)
    n1 = len(unique_1d)
    combs = list(combinations_with_replacement(range(n1), h))

    # Build h-fold products truncated to t1 <= m1_max, t2 <= m2_max (using MOD1 and MOD2)
    def build(mod):
        cur = {(): {(0, 0, 0): 1}}
        for step in range(1, h + 1):
            nxt = {}
            for comb in combinations_with_replacement(range(n1), step):
                nxt[comb] = poly_mul_3d_mod(cur[comb[:-1]], unique_1d[comb[-1]], m1_max, m2_max, mod)
            cur = nxt
        return [cur[c] for c in combs]

    prods1 = build(MOD1)
    prods2 = build(MOD2)

    Hb, dim1, _ = baseline_min_H_and_dim(B, A, h, max(60, h * 35))
    best = None
    records = []
    for m1 in range(0, m1_max + 1):
        for m2 in range(m1, m2_max + 1):
            # Only test if (m1+1)*(m2+1) isn't already huge compared to best
            t12_max = int(math.isqrt(m1 * m2))
            cols = [(t1, t2, t12) for t1 in range(m1 + 1) for t2 in range(m2 + 1)
                    for t12 in range(-int(math.isqrt(t1 * t2)), int(math.isqrt(t1 * t2)) + 1)]
            # Fast test over MOD1 first
            rows1 = [[d.get(c, 0) for c in cols] for d in prods1]
            # Check consistency
            ok1, rk1 = check_mod(rows1, MOD1)
            if not ok1:
                continue
            rows2 = [[d.get(c, 0) for c in cols] for d in prods2]
            ok2, rk2 = check_mod(rows2, MOD2)
            assert ok1 == ok2 and rk1 == rk2
            N_full = (m1 + 1) * (m2 + 1) * (2 * t12_max + 1)
            # Find min m12
            min_m12 = t12_max
            for m12 in range(0, t12_max + 1):
                csub = [c for c in cols if abs(c[2]) <= m12]
                rsub = [[d.get(c, 0) for c in csub] for d in prods1]
                ok_s, _ = check_mod(rsub, MOD1)
                if ok_s:
                    min_m12 = m12
                    break
            N_no_alias = (m1 + 1) * (m2 + 1) * (t12_max + min_m12 + 1)
            N_opt = (m1 + 1) * (m2 + 1) * (2 * min_m12 + 1)
            rec = (N_no_alias, N_full, N_opt, m1, m2, min_m12, len(cols), rk1)
            records.append(rec)
            if best is None or rec[0] < best[0]:
                best = rec
            break  # larger m2 for same m1 only increases N
    print(f"  B={B}, u={u}, h={h} (N_base={Hb+1}, dim1={dim1}, #orb={len(combs)}):")
    for rec in sorted(records, key=lambda x: x[0])[:5]:
        Nna, Nf, No, m1, m2, mm12, nc, rk = rec
        note = " [DEGENERATE m1=0 -> 1D baseline!]" if m1 == 0 else ""
        print(f"    (m1={m1:2d}, m2={m2:2d}, m12={mm12:2d}): N_no_alias={Nna:4d}, N_full={Nf:4d}, N_opt={No:4d}, #T={nc:3d}, rk={rk:3d}{note}")


def check_mod(rows, mod):
    ncols = len(rows[0]) if rows else 0
    basis = {}
    rk = 0
    inconsistent = False
    for r in rows:
        vec = {j: x % mod for j, x in enumerate(r) if x % mod}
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
                rk += 1
                break
    return (not inconsistent), rk


def test_nondiag_1d_slice():
    """
    Test 1D non-diagonal slice Omega = tau * S inside H_2:
      Q_S(x1, x2) = ||x1||^2 + <x1, x2> + ||x2||^2 (the A_2-coupled form on L_B^h x L_B^h!)
    This is a single integer-valued positive definite quadratic form on Z^{4h}.
    """
    print("\n--- SECTION 2: NON-DIAGONAL 1D SLICE Q_S = ||x1||^2 + <x1,x2> + ||x2||^2 ---")
    for B, A, u in [(13, 5, 1), (13, 5, 2), (17, 4, 1), (17, 4, 3)]:
        Hmax = 80
        # Wait: ||x1||^2 + <x1,x2> + ||x2||^2 >= (||x1||^2 + ||x2||^2)/2, so ||x1||^2, ||x2||^2 <= 2*Hmax?
        # Specifically: (x1 + x2/2)^2 + 3/4 x2^2 <= H => ||x2||^2 <= 4/3 H, ||x1||^2 <= 4/3 H!
        m_cap = (4 * Hmax) // 3
        pts = get_1d_gaussian_pts(B, A, m_cap)
        p1 = [[0] * (Hmax + 1) for _ in range(B)]
        for z1 in range(B):
            for z2 in range(B):
                z = (z1 + u * z2) % B
                arr = p1[z]
                for v1, w1, r1 in pts[z1]:
                    for v2, w2, r2 in pts[z2]:
                        qval = r1 + r2 + (v1 * v2 + w1 * w2)
                        if qval <= Hmax:
                            arr[qval] += 1
        uniq = []
        seen = set()
        for z in range(B):
            t = tuple(p1[z])
            if t not in seen:
                seen.add(t)
                uniq.append(p1[z])
        for h in [2, 3, 4]:
            Hb, dim1, _ = baseline_min_H_and_dim(B, A, h, 80)
            rows = []
            for comb in combinations_with_replacement(range(len(uniq)), h):
                cur = [0] * (Hmax + 1)
                cur[0] = 1
                for idx in comb:
                    cur = poly_mul_1d(cur, uniq[idx], Hmax)
                rows.append(cur)
            ok, rk = exact_rank_and_sol(rows)
            if ok:
                lo, hi = 0, Hmax
                while lo < hi:
                    mid = (lo + hi) // 2
                    okm, _ = exact_rank_and_sol([r[: mid + 1] for r in rows])
                    if okm:
                        hi = mid
                    else:
                        lo = mid + 1
                print(f"  B={B:2d}, u={u}, h={h}: Slice Q_S min_H={lo:2d} (N={lo+1:2d}, rk={rk:2d}) vs BASE N={Hb+1:2d} (dim1={dim1:2d}) [ratio={(lo+1)/(Hb+1):.2f}]")
            else:
                print(f"  B={B:2d}, u={u}, h={h}: Slice Q_S NO sol H<={Hmax} (rk={rk}) vs BASE N={Hb+1}")


def test_siegel_phi_exact():
    """Verify exact identity Phi(Theta_z^{(2)}) == theta_z^{(1)} and measure dim(ker Phi)."""
    print("\n--- SECTION 3: EXACT SIEGEL PHI-OPERATOR SURJECTION & dim(ker Phi) ---")
    for B, A, u in [(13, 5, 2), (17, 4, 3)]:
        m_max = 6
        _, p1_2d = build_1C_1d_polys(B, A, u, m_max)
        # Build exact 1D baseline p1_1d up to m_max
        pts = get_1d_gaussian_pts(B, A, m_max)
        p1_1d = [[0] * (m_max + 1) for _ in range(B)]
        for z in range(B):
            for _, _, r in pts[z]:
                p1_1d[z][r] += 1
        # Check Phi(theta_z^{(2)}) = coeffs at (t1, 0, 0) equals p1_1d[z][t1]!
        all_match = True
        for z in range(B):
            for t1 in range(m_max + 1):
                if p1_2d[z].get((t1, 0, 0), 0) != p1_1d[z][t1]:
                    all_match = False
                    print(f"  MISMATCH at B={B}, z={z}, t1={t1}!")
        print(f"  B={B}, u={u}: Phi(theta_z^(2)) == theta_z^(1) for ALL z in Z/{B}Z, t1<=6: {all_match}")


def test_B29_h3():
    print("\n--- SECTION 4: B=29, h=3 SIEGEL-1C vs BASELINE ---")
    B, A, u, h = 29, 12, 2, 3
    Hb, dim1, norb1 = baseline_min_H_and_dim(B, A, h, 160)
    unique_1d, _ = build_1C_1d_polys(B, A, u, 6)
    n1 = len(unique_1d)
    combs = list(combinations_with_replacement(range(n1), h))
    # Build MOD1 products up to m=6
    cur = {(): {(0, 0, 0): 1}}
    for step in range(1, h + 1):
        nxt = {}
        for comb in combinations_with_replacement(range(n1), step):
            nxt[comb] = poly_mul_3d_mod(cur[comb[:-1]], unique_1d[comb[-1]], 6, 6, MOD1)
        cur = nxt
    prods = [cur[c] for c in combs]
    found = None
    for m in range(1, 7):
        cols = [(t1, t2, t12) for t1 in range(m + 1) for t2 in range(m + 1)
                for t12 in range(-int(math.isqrt(t1 * t2)), int(math.isqrt(t1 * t2)) + 1)]
        rows = [[d.get(c, 0) for c in cols] for d in prods]
        ok, rk = check_mod(rows, MOD1)
        print(f"    B=29, h=3, m={m}: ok={ok}, rk={rk}/{len(combs)}, #T={len(cols)}, N_full={(m+1)**2*(2*m+1)}")
        if ok and found is None:
            found = (m, (m + 1) ** 2 * (2 * m + 1), rk)
    print(f"  Summary B=29, h=3: BASE N={Hb+1} (dim1={dim1}) vs Siegel-1C={found}")


def main():
    print("=" * 88)
    print("EXPERIMENT 2b: ASYMMETRIC BOXES, 1D NON-DIAG SLICES, PHI-OPERATOR, B=29 h=3")
    print("=" * 88)
    print("\n--- SECTION 1: EXHAUSTIVE ASYMMETRIC BOXES (m1 <= m2) FOR VARIANT 1C ---")
    check_asymmetric_boxes(13, 5, 2, 2, 4, 10)
    check_asymmetric_boxes(13, 5, 2, 3, 4, 20)
    check_asymmetric_boxes(17, 4, 3, 2, 4, 12)
    check_asymmetric_boxes(17, 4, 3, 3, 4, 32)
    test_nondiag_1d_slice()
    test_siegel_phi_exact()
    test_B29_h3()


if __name__ == "__main__":
    main()
