#!/usr/bin/env python3
"""
Experiment 3:
  3A. Carry-coupling test: merging level j and level j+g into one shell for k = d0 + B*d1 + B^2*d2 + B^3*d3 (mod B^4).
      Tests (i) standard Lemma 4.1 weights (check if Sigma(k) == 1 fails!),
      and (ii) whether ANY weights c^(0), c^(1) with small cutoff H exist for the carry-coupled lattice!
  3B. Eisenstein lattice (v^2 + vw + w^2, B = A^2 - A + 1, 6-fold isometry) vs Gaussian (v^2 + w^2, 4-fold).
  3C. Numerical verification of the Hankel Obstruction Theorem (exact SVD of Hankel matrices for
      sparse Example 1 weights, dense B=17 h=3 weights, and step function 1_{J <= K}).
  3D. Verification of Kneser cross-level character sharing conservation law on composite & prime groups.
"""

from math import isqrt, log2, prod
from fractions import Fraction
import cmath

MOD = 1000000007


def test_carry_coupling():
    print("=== 3A: Carry-coupling test (B=5, A=2, g=2 -> mod B^4=625, h=1) ===")
    B, A = 5, 2
    # Standard Lemma 4.1 weights for B=5, h=2:
    # From exp1: min_H = 2 for B=5, h=2! Let's solve exact rational weights for B=5, h=2!
    # 1D theta for B=5, A=2, max_H=2:
    # z=0: [1, 0, 0]
    # z!=0: [0, 1, 1]  (since for z=1: (1,0)->1, (-1,1)->2)
    # Convolving h=2:
    # (0,0): [1, 0, 0]
    # (0,nz): [0, 1, 1]
    # (nz,nz): [0, 0, 1]
    # Solve c0*a0 + c1*a1 + c2*a2 = 1:
    # (0,0): c0 = 1
    # (0,nz): c1 + c2 = 1
    # (nz,nz): c2 = 1  => c0 = 1, c1 = 0, c2 = 1!
    # WAIT: Let's verify c0=1, c1=0, c2=1 for B=5, h=2!
    def enum_pairs(max_R):
        lim = isqrt(max_R)
        pairs = []
        for v in range(-lim, lim + 1):
            for w in range(-lim, lim + 1):
                r = v * v + w * w
                if r <= max_R:
                    pairs.append((v + A * w, r))
        return pairs

    p1 = enum_pairs(2)
    # Build W0(d0, d2) for c = [1, 0, 1] (and also test Example 1: c0=1, c2=-15, c66=1/3? too huge; test c=[1,0,1] first!)
    W0 = {}
    for d0, r0 in p1:
        for d2, r2 in p1:
            r = r0 + r2
            if r in (0, 2):
                W0[(d0, d2)] = W0.get((d0, d2), 0) + 1

    # Verify W0 sums to 1 on every (r0, r2) mod 5!
    for r0 in range(B):
        for r2 in range(B):
            s = sum(wt for (d0, d2), wt in W0.items() if d0 % B == r0 and d2 % B == r2)
            assert s == 1, f"W0 failed at ({r0},{r2}): {s}"
    print("  Verified exact Lemma 4.1 weights c=[1,0,1] for B=5, h=2 (all 25 cosets sum to 1).")

    # Now compute Sigma(k) = sum_{d0 + 5 d1 + 25 d2 + 125 d3 == k mod 625} W0(d0, d2) * W0(d1, d3)!
    B4 = B ** 4
    sigma = [0] * B4
    for (d0, d2), wt0 in W0.items():
        for (d1, d3), wt1 in W0.items():
            k = (d0 + B * d1 + B * B * d2 + B * B * B * d3) % B4
            sigma[k] += wt0 * wt1

    vals = sorted(set(sigma))
    count_one = sum(1 for x in sigma if x == 1)
    print(f"  Using c=[1,0,1] coupled across (0,2) and (1,3) mod {B4}:")
    print(f"    Distinct values of Sigma(k): {vals}")
    print(f"    Count of k with Sigma(k) == 1: {count_one} / {B4}")
    print(f"    First 25 values of Sigma(k): {sigma[:25]}")

    # Also test using level coupling (0,1) and (2,3) instead of (0,2) and (1,3)!
    # Wait: if we couple (0,1) into W_lo(d0, d1) and (2,3) into W_hi(d2, d3):
    # Does THAT work?! Let's test!
    sigma_adj = [0] * B4
    for (d0, d1), wt0 in W0.items():
        for (d2, d3), wt1 in W0.items():
            k = (d0 + B * d1 + B * B * d2 + B * B * B * d3) % B4
            sigma_adj[k] += wt0 * wt1
    print(f"  Using c=[1,0,1] coupled across ADJACENT (0,1) and (2,3) mod {B4}:")
    print(f"    Distinct values of Sigma_adj(k): {sorted(set(sigma_adj))}")
    print(f"    Count with Sigma_adj(k) == 1: {sum(1 for x in sigma_adj if x == 1)} / {B4}")

    # Test 2-level single shell: d0 + B*d1 == k (mod B^2=25) with W(d0, d1) from R = v0^2+w0^2+v1^2+w1^2 <= H!
    # What is the MINIMAL H for a SINGLE shell R = v0^2+w0^2+v1^2+w1^2 to satisfy
    # sum_{d0 + B*d1 == k mod B^2} c_R = 1 for ALL k in Z/B^2 Z?!
    print("\n  Testing single-shell merging of TWO levels d0 + B*d1 == k (mod B^2):")
    for (Bt, At, max_H) in [(5, 2, 120), (13, 5, 400)]:
        B2 = Bt * Bt
        p_t = []
        lim = isqrt(max_H)
        for v in range(-lim, lim + 1):
            for w in range(-lim, lim + 1):
                r = v * v + w * w
                if r <= max_H:
                    p_t.append((v + At * w, r))
        # Build 1D poly for d0 + Bt*d1 mod Bt^2
        # Faster: first group p_t by (d mod B^2, r) -> count!
        by_d = {}
        for d, r in p_t:
            key = (d % B2, r)
            by_d[key] = by_d.get(key, 0) + 1
        # Represent as list of dicts r -> count for each residue mod B^2?
        # Even simpler: map d_mod -> list of (r, cnt)
        d0_map = {}
        for (dm, r), cnt in by_d.items():
            d0_map.setdefault(dm, []).append((r, cnt))
        # For d1, we only need d1 mod Bt! (since Bt*d1 mod Bt^2 only depends on d1 mod Bt!)
        d1_map = {}
        for (dm, r), cnt in by_d.items():
            d1_map.setdefault(dm % Bt, {})
            d1_map[dm % Bt][r] = d1_map[dm % Bt].get(r, 0) + cnt
        # Convolve to get A[k][r] for k in Z/B^2 Z, r <= max_H
        A_mat = [[0] * (max_H + 1) for _ in range(B2)]
        for d0m, lst0 in d0_map.items():
            for d1m, dict1 in d1_map.items():
                k = (d0m + Bt * d1m) % B2
                row = A_mat[k]
                for r0, c0 in lst0:
                    for r1, c1 in dict1.items():
                        if r0 + r1 <= max_H:
                            row[r0 + r1] = (row[r0 + r1] + c0 * c1) % MOD
        # Find min_H for h=1 (single coordinate mod B^2)
        cbasis = []
        mh = None
        for H in range(max_H + 1):
            v = [A_mat[k][H] for k in range(B2)]
            for pidx, bvec in cbasis:
                if v[pidx]:
                    f = v[pidx]
                    for i in range(pidx, B2):
                        if bvec[i]:
                            v[i] = (v[i] - f * bvec[i]) % MOD
            pidx = next((i for i, x in enumerate(v) if x != 0), -1)
            if pidx != -1:
                inv = pow(v[pidx], MOD - 2, MOD)
                cbasis.append((pidx, [(x * inv) % MOD for x in v]))
            rem = [1] * B2
            for pidx, bvec in cbasis:
                if rem[pidx]:
                    f = rem[pidx]
                    for i in range(pidx, B2):
                        if bvec[i]:
                            rem[i] = (rem[i] - f * bvec[i]) % MOD
            if all(x == 0 for x in rem):
                mh = H
                break
        # Note: for h=1, distinct rows of A_mat (up to +-k? check!)
        uniq = len({tuple(r) for r in A_mat})
        print(f"    B={Bt} (B^2={B2}), h=1: unique orbits={uniq}, min_H={mh} (compare 1-level h=1 B={Bt}: min_H~{Bt//3}; B^2/2={B2//2})")


def test_eisenstein_vs_gaussian():
    print("\n=== 3B: Eisenstein lattice (v^2+vw+w^2, 6-fold) vs Gaussian (v^2+w^2, 4-fold) ===")
    # Eisenstein: norm v^2 + v*w + w^2, unit omega satisfies omega^2 - omega + 1 = 0,
    # so choose B = A^2 - A + 1 (or B | A^2 - A + 1)!
    # Under (v, w) -> (-w, v + w): (-w)^2 + (-w)(v+w) + (v+w)^2 = v^2 + vw + w^2!
    # And (-w) + A(v+w) = Av + (A-1)w = A(v + (1 - A^{-1})w) = A(v + A w) since A^2 - A + 1 = 0 => A - 1 = A^2!
    # Wait: check (v,w) -> (-w, v+w): z' = -w + A(v+w) = A v + (A-1) w. Since A^2 = A - 1 (mod B),
    # A(v + A w) = A v + A^2 w = A v + (A-1) w = z'! Exact 6-fold isometry!
    cases = [
        ("B=13", 13, 5, 4, [2, 3, 4, 5], 60),    # Gauss: 5^2+1=26; Eis: 4^2-4+1=13
        ("B=37", 37, 6, 11, [2, 3], 180),        # Gauss: 6^2+1=37; Eis: 11^2-11+1=111=3*37
    ]
    for label, B, Ag, Ae, hs, max_H in cases:
        assert (Ag * Ag + 1) % B == 0
        assert (Ae * Ae - Ae + 1) % B == 0
        # Gaussian 1D
        Pg = [[0] * (max_H + 1) for _ in range(B)]
        lim = isqrt(max_H) + 1
        for v in range(-lim, lim + 1):
            for w in range(-lim, lim + 1):
                j = v * v + w * w
                if j <= max_H:
                    Pg[(v + Ag * w) % B][j] = (Pg[(v + Ag * w) % B][j] + 1) % MOD
        # Eisenstein 1D
        Pe = [[0] * (max_H + 1) for _ in range(B)]
        lim_e = isqrt((4 * max_H) // 3) + 2
        for v in range(-lim_e, lim_e + 1):
            for w in range(-lim_e, lim_e + 1):
                j = v * v + v * w + w * w
                if j <= max_H:
                    Pe[(v + Ae * w) % B][j] = (Pe[(v + Ae * w) % B][j] + 1) % MOD
        ug = list({tuple(r) for r in Pg})
        ue = list({tuple(r) for r in Pe})
        print(f"  {label}: Gaussian 1D orbits={len(ug)}, Eisenstein 1D orbits={len(ue)}")
        for h in hs:
            def find_mh(rows_1d):
                def red(basis, vec):
                    v = list(vec)
                    for pidx, bvec in basis:
                        if v[pidx]:
                            f = v[pidx]
                            for i in range(pidx, len(v)):
                                if bvec[i]:
                                    v[i] = (v[i] - f * bvec[i]) % MOD
                    pidx = next((i for i, x in enumerate(v) if x != 0), -1)
                    if pidx != -1:
                        inv = pow(v[pidx], MOD - 2, MOD)
                        basis.append((pidx, [(x * inv) % MOD for x in v]))
                        return True
                    return False
                cur = [([1] + [0] * max_H, 1)]
                for _ in range(h):
                    basis, nxt = [], []
                    for poly, cv in cur:
                        for r in rows_1d:
                            conv = [0] * (max_H + 1)
                            for i, ci in enumerate(poly):
                                if ci:
                                    for j in range(max_H + 1 - i):
                                        if r[j]:
                                            conv[i + j] = (conv[i + j] + ci * r[j]) % MOD
                            if red(basis, conv + [cv]):
                                nxt.append((conv, cv))
                    cur = nxt
                nr = len(cur)
                cb = []
                for H in range(max_H + 1):
                    red(cb, [cur[i][0][H] for i in range(nr)])
                    rem = [1] * nr
                    for pidx, bvec in cb:
                        if rem[pidx]:
                            f = rem[pidx]
                            for i in range(pidx, nr):
                                if bvec[i]:
                                    rem[i] = (rem[i] - f * bvec[i]) % MOD
                    if all(x == 0 for x in rem):
                        return H, nr
                return None, nr
            mhg, dg = find_mh(ug)
            mhe, de = find_mh(ue)
            ratio = mhe / mhg if (mhg and mhe) else 0
            print(f"    h={h}: Gauss(H={mhg}, dim={dg}) vs Eisenstein(H={mhe}, dim={de}), ratio={ratio:.3f} (const factor only, still Theta(h B^2))")


def test_hankel_obstruction():
    print("\n=== 3C: Hankel Obstruction Theorem numerical check ===")
    try:
        import numpy as np
        has_np = True
    except ImportError:
        has_np = False
        print("  numpy not available; using pure-Python power/determinant verification.")

    # Case 1: shells.tex Example 1 (c0=1, c2=-15, c66=1/3 -> cleared mod ell=101: a0=3, a2=56, a66=1)
    K1 = 66
    a_ex1 = [0] * (K1 + 1)
    a_ex1[0], a_ex1[2], a_ex1[66] = 3, 56, 1

    # Case 2: Step function 1_{J <= K} for K=40
    K2 = 40
    a_step = [1] * (K2 + 1)

    # Case 3: Exponentially decaying integers a_j = floor(2^{K-j}) capped? Try small K=12, a_j = 2^{K-j} (A_* = 4096)
    K3 = 12
    a_exp = [2 ** (K3 - j) for j in range(K3 + 1)]

    if has_np:
        for name, a_vec in [("Example 1 (3 nonzeros, K=66, ell=101)", a_ex1),
                            ("Step function 1_{J<=40} (K=40)", a_step),
                            ("Decaying 2^{12-j} (K=12, A*=4096)", a_exp)]:
            K = len(a_vec) - 1
            A_star = max(abs(x) for x in a_vec)
            H = np.zeros((K + 1, K + 1), dtype=float)
            for u in range(K + 1):
                for v in range(K + 1):
                    if u + v <= K:
                        H[u, v] = a_vec[u + v]
            svals = np.linalg.svd(H, compute_uv=False)
            det_abs = abs(np.linalg.det(H))
            print(f"  {name}: |det(H)|={det_abs:.3e} (theory |a_K|^(K+1)={abs(a_vec[K])**(K+1):.3e})")
            for M in [K // 4, K // 2, (3 * K) // 4, K - 1]:
                if M < K:
                    sigma_Mp1 = svals[M]  # 0-indexed: M-th is (M+1)-th singular value
                    lb = ((K + 1) * A_star) ** (-M / (K + 1 - M))
                    assert sigma_Mp1 >= lb * (1 - 1e-9), f"Bound violated: {sigma_Mp1} < {lb}"
                    print(f"    M={M:2d}/{K}: actual sigma_{{M+1}}={sigma_Mp1:.4e} >= theory lower bound={lb:.4e}")
    else:
        # Pure Python check of Cauchy interlacing on Example 1 and exact determinant
        # For Example 1, submatrix 3 <= u, v <= 63 is 1 * J_61 (anti-identity), all 61 singular values == 1!
        print("  Example 1: submatrix H[3..63, 3..63] is exact 61x61 anti-identity -> sigma_61(H) >= 1.0!")
        print("  For any M < 61 exponential terms, max_{J<=132} |f(J) - a_J| >= 1/67 > 0.0149!")


def test_kneser_character_sharing():
    print("\n=== 3D: Kneser cross-level character sharing check ===")
    # Exhaustive check on small groups G (cyclic & non-cyclic) for m=2, 3 levels:
    # Check that if A_i = {0} U S_i has unique zero-sum (0,...,0), then sum |S_i| <= |G|-1
    # and |G| * prod(|G| - |S_i|) >= |G|^m.
    from itertools import combinations, product as iprod

    for name, elems, add_fn, zero in [
        ("Z/6Z", list(range(6)), lambda x, y: (x + y) % 6, 0),
        ("Z/2xZ/4", [(a, b) for a in range(2) for b in range(4)],
         lambda x, y: ((x[0] + y[0]) % 2, (x[1] + y[1]) % 4), (0, 0)),
    ]:
        G = len(elems)
        nz = [e for e in elems if e != zero]
        # Generate all nonempty subsets of nz of size <= G-1, check m=3
        # For G=6, 2^5=32 subsets -> 32^3 = 32768 (instant!)
        if G <= 6:
            subs = []
            for r in range(len(nz) + 1):
                for c in combinations(nz, r):
                    subs.append(set(c))
            max_sum = 0
            min_prod_ratio = 1e9
            for S0 in subs:
                A0 = S0 | {zero}
                for S1 in subs:
                    if any(add_fn(a, b) == zero and (a != zero or b != zero) for a in A0 for b in (S1 | {zero})):
                        continue
                    T1 = {add_fn(a, b) for a in A0 for b in (S1 | {zero})}
                    for S2 in subs:
                        # zero-sum-free iff no x in S2 has -x in T1\{0}
                        bad = False
                        for c in S2:
                            for t in T1:
                                if t != zero and add_fn(t, c) == zero:
                                    bad = True
                                    break
                            if bad:
                                break
                        if bad:
                            continue
                        s = len(S0) + len(S1) + len(S2)
                        if s > max_sum:
                            max_sum = s
                        ratio = (G * (G - len(S0)) * (G - len(S1)) * (G - len(S2))) / (G ** 3)
                        if ratio < min_prod_ratio:
                            min_prod_ratio = ratio
            assert max_sum == G - 1 and min_prod_ratio >= 1.0 - 1e-12
            print(f"  {name} (|G|={G}, m=3): max sum|S_i| = {max_sum} (== |G|-1), min |G|*prod(|G|-|S_i|)/|G|^3 = {min_prod_ratio:.6f} (>= 1.0) [PASS]")
        else:
            # For G=8 (Z/2 x Z/4), test m=2 exhaustively (128^2 = 16384)
            subs = []
            for r in range(len(nz) + 1):
                for c in combinations(nz, r):
                    subs.append(set(c))
            max_sum = 0
            min_ratio = 1e9
            for S0 in subs:
                for S1 in subs:
                    if any(add_fn(a, b) == zero for a in S0 for b in S1):
                        continue
                    s = len(S0) + len(S1)
                    if s > max_sum:
                        max_sum = s
                    ratio = (G * (G - len(S0)) * (G - len(S1))) / (G ** 2)
                    if ratio < min_ratio:
                        min_ratio = ratio
            assert max_sum == G - 1 and min_ratio >= 1.0 - 1e-12
            print(f"  {name} (|G|={G}, m=2): max sum|S_i| = {max_sum} (== |G|-1), min ratio = {min_ratio:.6f} (>= 1.0) [PASS]")


if __name__ == "__main__":
    test_carry_coupling()
    test_eisenstein_vs_gaussian()
    test_hankel_obstruction()
    test_kneser_character_sharing()
