#!/usr/bin/env python3
"""
Experiment 4: Deep checks on remaining subtle angles:
  4A. Inspect B=5, h=1,2,3 (and B=7, 13) for 2-level merged shell d0 + B*d1 == k (mod B^2).
  4B. 4-variable bi-quadratic weights c_{j1, j2} on (v1 + A v2) + u*(v3 + A v4) == z (mod B)
      with Q1 = ||v1||^2+||v2||^2 <= m1, Q2 = ||v3||^2+||v4||^2 <= m2 (for both u=1 and u=2).
      Check whether (m1+1)*(m2+1) EVER beats single-quadratic baseline min_H + 1!
  4C. Overlapping 2-variable bi-quadratic weights c_{j1, j2} on v + A w == z (mod B)
      with Q1 = ||v||^2 + ||w||^2 <= m1, Q2 = ||v||^2 + 2||w||^2 (or ||v||^2) <= m2.
  4D. Direct numerical test of the Frattini-Nilpotent group bound log2 |H| <= 2M - 1
      on composite B = p1 * p2 * ... * pk.
"""

from math import isqrt

MOD = 1000000007


def find_min_H_from_rows(rows, max_H):
    """rows: list of lists (nrows x (max_H+1)). Returns (min_H, rank@min_H, total_rank)."""
    nrows = len(rows)
    cbasis = []
    min_H = None
    rk_at_min = None
    for H in range(max_H + 1):
        v = [rows[i][H] for i in range(nrows)]
        for pidx, bvec in cbasis:
            if v[pidx]:
                f = v[pidx]
                for i in range(pidx, nrows):
                    if bvec[i]:
                        v[i] = (v[i] - f * bvec[i]) % MOD
        pidx = next((i for i, x in enumerate(v) if x != 0), -1)
        if pidx != -1:
            inv = pow(v[pidx], MOD - 2, MOD)
            cbasis.append((pidx, [(x * inv) % MOD for x in v]))
        if min_H is None:
            rem = [1] * nrows
            for pidx, bvec in cbasis:
                if rem[pidx]:
                    f = rem[pidx]
                    for i in range(pidx, nrows):
                        if bvec[i]:
                            rem[i] = (rem[i] - f * bvec[i]) % MOD
            if all(x == 0 for x in rem):
                min_H = H
                rk_at_min = len(cbasis)
                return min_H, rk_at_min
    return None, len(cbasis)


def test_merged_2level():
    print("=== 4A: Inspecting 2-level merged shell d0 + B*d1 == k (mod B^2) ===")
    # Check B=5, A=2 for h=1, 2, 3!
    B, A = 5, 2
    B2 = B * B
    max_H = 120
    lim = isqrt(max_H) + 1
    by_d = {}
    for v in range(-lim, lim + 1):
        for w in range(-lim, lim + 1):
            r = v * v + w * w
            if r <= max_H:
                dm = (v + A * w) % B2
                by_d[(dm, r)] = by_d.get((dm, r), 0) + 1
    d0_map = {}
    d1_map = {}
    for (dm, r), cnt in by_d.items():
        d0_map.setdefault(dm, []).append((r, cnt))
        d1_map.setdefault(dm % B, {})
        d1_map[dm % B][r] = d1_map[dm % B].get(r, 0) + cnt
    P1 = [[0] * (max_H + 1) for _ in range(B2)]
    for d0m, lst0 in d0_map.items():
        for d1m, dict1 in d1_map.items():
            k = (d0m + B * d1m) % B2
            row = P1[k]
            for r0, c0 in lst0:
                for r1, c1 in dict1.items():
                    if r0 + r1 <= max_H:
                        row[r0 + r1] = (row[r0 + r1] + c0 * c1) % MOD
    # Print first 4 columns of P1 for B=5!
    print("  B=5 mod 25, first 5 cols (j=0..4) for k=0..12:")
    for k in range(13):
        print(f"    k={k:2d}: {P1[k][:5]}")
    # Unique rows
    uniq = list({tuple(r) for r in P1})
    print(f"  B=5 mod 25: unique 1D orbits = {len(uniq)}")
    # Test h=1, 2, 3
    def red_ins(basis, vec):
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
    for h in [1, 2, 3]:
        basis, nxt = [], []
        for poly, cv in cur:
            for r in uniq:
                conv = [0] * (max_H + 1)
                for i, ci in enumerate(poly):
                    if ci:
                        for j in range(max_H + 1 - i):
                            if r[j]:
                                conv[i + j] = (conv[i + j] + ci * r[j]) % MOD
                if red_ins(basis, conv + [cv]):
                    nxt.append((conv, cv))
        cur = nxt
        mh, rk = find_min_H_from_rows([c[0] for c in cur], max_H)
        print(f"  B=5 mod 25, h={h}: dim={len(cur)}, min_H={mh} (compare 2 separate levels of B=5: (h+1)^2={(h+1)**2})")


def test_4var_biquadratic():
    print("\n=== 4B: 4-variable bi-quadratic weights (v1+A v2) + u*(v3+A v4) == z (mod B) ===")
    # For B=13 (A=5), B=17 (A=4), h=2 and h=3:
    # Single quadratic baseline:
    #   B=13, h=2: base H=8 (cost 9); h=3: base H=19 (cost 20)
    #   B=17, h=2: base H=10 (cost 11); h=3: base H=31 (cost 32)
    for (B, A, u_list, h_list, max_m) in [
        (13, 5, [1, 2], [2, 3], 12),
        (17, 4, [1, 2], [2, 3], 15),
    ]:
        # Precompute 1D theta P1[z][j] for j <= max_m
        lim = isqrt(max_m) + 1
        P1 = [[0] * (max_m + 1) for _ in range(B)]
        for v in range(-lim, lim + 1):
            for w in range(-lim, lim + 1):
                j = v * v + w * w
                if j <= max_m:
                    P1[(v + A * w) % B][j] = (P1[(v + A * w) % B][j] + 1) % MOD

        for u in u_list:
            # 1D convolution over z = z1 + u*z2 (mod B):
            # A1[z][j1][j2] = sum_{z1} P1[z1][j1] * P1[u^{-1}(z - z1)][j2]
            inv_u = pow(u, -1, B)
            # Represent 2D poly as flat vector of length (max_m+1)^2?
            # Even better, use DFT over Z/B!
            # Wait: we need h-fold convolution in (j1, j2) for each z in (Z/B)^h!
            # Note: since all coordinates share (B, A, u), the output is S_h-symmetric AND <A>-symmetric!
            # Compute <A>-orbits of Z/B:
            orbit_id = [-1] * B
            reps = []
            for z in range(B):
                if orbit_id[z] == -1:
                    oid = len(reps)
                    reps.append(z)
                    cur = z
                    for _ in range(4):
                        orbit_id[cur] = oid
                        cur = (cur * A) % B
            norb1 = len(reps)

            # Build 1D 2-variable table T1[oid][j1][j2]
            T1 = [[[0] * (max_m + 1) for _ in range(max_m + 1)] for _ in range(norb1)]
            for oid, z in enumerate(reps):
                for z1 in range(B):
                    z2 = ((z - z1) * inv_u) % B
                    p1, p2 = P1[z1], P1[z2]
                    for j1 in range(max_m + 1):
                        c1 = p1[j1]
                        if c1:
                            row = T1[oid][j1]
                            for j2 in range(max_m + 1):
                                if p2[j2]:
                                    row[j2] = (row[j2] + c1 * p2[j2]) % MOD
            # Check <A>-invariance on z = A * reps[oid]
            for oid, z in enumerate(reps):
                za = (A * z) % B
                for j1 in range(min(4, max_m + 1)):
                    for j2 in range(min(4, max_m + 1)):
                        val = sum(P1[z1][j1] * P1[((za - z1) * inv_u) % B][j2] for z1 in range(B)) % MOD
                        assert val == T1[oid][j1][j2]

            for h in h_list:
                # Convolve T1 h times over <A>-orbit multisets!
                # Optimize: do h-fold convolution for a given box (m1, m2)
                # First compute full convolution up to max_m in both j1, j2!
                cur = {(): {(0, 0): 1}}
                # To be fast, convert T1[oid] to sparse dict of nonzero (j1, j2)
                T1_sp = []
                for oid in range(norb1):
                    d = {}
                    for j1 in range(max_m + 1):
                        for j2 in range(max_m + 1):
                            if T1[oid][j1][j2]:
                                d[(j1, j2)] = T1[oid][j1][j2]
                    T1_sp.append(d)

                # For speed, cap max_m for h=3
                mcap = max_m if h == 2 else min(max_m, 9)
                for _ in range(h):
                    nxt = {}
                    for key, poly in cur.items():
                        start = key[-1] if key else 0
                        for o in range(start, norb1):
                            d2 = T1_sp[o]
                            conv = {}
                            for (a1, a2), v1 in poly.items():
                                for (b1, b2), v2 in d2.items():
                                    s1, s2 = a1 + b1, a2 + b2
                                    if s1 <= mcap and s2 <= mcap:
                                        conv[(s1, s2)] = (conv.get((s1, s2), 0) + v1 * v2) % MOD
                            nxt[key + (o,)] = conv
                    cur = nxt

                keys = sorted(cur.keys())
                nrows = len(keys)
                # Test square cutoffs m = 0, 1, ..., mcap (all (j1, j2) with 0 <= j1, j2 <= m):
                cbasis = []
                min_m = None
                for m in range(mcap + 1):
                    # Add new pairs with max(j1, j2) == m
                    pairs = [(j1, m) for j1 in range(m + 1)] + [(m, j2) for j2 in range(m)]
                    for (j1, j2) in pairs:
                        v = [cur[k].get((j1, j2), 0) for k in keys]
                        for pidx, bvec in cbasis:
                            if v[pidx]:
                                f = v[pidx]
                                for i in range(pidx, nrows):
                                    if bvec[i]:
                                        v[i] = (v[i] - f * bvec[i]) % MOD
                        pidx = next((i for i, x in enumerate(v) if x != 0), -1)
                        if pidx != -1:
                            inv = pow(v[pidx], MOD - 2, MOD)
                            cbasis.append((pidx, [(x * inv) % MOD for x in v]))
                    rem = [1] * nrows
                    for pidx, bvec in cbasis:
                        if rem[pidx]:
                            f = rem[pidx]
                            for i in range(pidx, nrows):
                                if bvec[i]:
                                    rem[i] = (rem[i] - f * bvec[i]) % MOD
                    if all(x == 0 for x in rem):
                        min_m = m
                        break
                cost = (min_m + 1) ** 2 if min_m is not None else None
                # Also test rectangular m1 <= m2 (e.g. m1=1,2,3)
                print(f"  B={B}, u={u}, h={h} (orbits={nrows}): square min_m={min_m} (mcap={mcap}), freq (m+1)^2={cost}")


def test_overlapping_biquadratic():
    print("\n=== 4C: Overlapping 2-var bi-quadratic Q1=||v||^2+||w||^2, Q2=||v||^2 on Z^{2h} ===")
    # Note: Q1 = ||v||^2 + ||w||^2, Q2 = ||v||^2 is equivalent to (||v||^2, ||w||^2) <= (m1, m2)!
    # Wait: test BOTH (||v||^2, ||w||^2) AND (||v||^2+||w||^2, sum v_i w_i + ...)!
    for (B, A, h, mcap) in [(13, 5, 2, 10), (13, 5, 3, 8), (17, 4, 2, 12)]:
        lim = isqrt(mcap) + 1
        T1 = [{} for _ in range(B)]
        for v in range(-lim, lim + 1):
            v2 = v * v
            if v2 > mcap:
                continue
            for w in range(-lim, lim + 1):
                w2 = w * w
                if w2 > mcap:
                    continue
                z = (v + A * w) % B
                T1[z][(v2, w2)] = (T1[z].get((v2, w2), 0) + 1) % MOD
        # Convolve h times over S_h-multisets (not <A>-invariant because v^2 and w^2 swap under <A>!)
        # Actually invariant under +-z! Use +-z orbits (size (B+1)/2):
        pm_id = [min(z, (B - z) % B) for z in range(B)]
        pm_reps = sorted(set(pm_id))
        T1_pm = [T1[r] for r in pm_reps]
        norb = len(pm_reps)

        cur = {(): {(0, 0): 1}}
        for _ in range(h):
            nxt = {}
            for key, poly in cur.items():
                start = key[-1] if key else 0
                for o in range(start, norb):
                    d2 = T1_pm[o]
                    conv = {}
                    for (a1, a2), v1 in poly.items():
                        for (b1, b2), v2 in d2.items():
                            s1, s2 = a1 + b1, a2 + b2
                            if s1 <= mcap and s2 <= mcap:
                                conv[(s1, s2)] = (conv.get((s1, s2), 0) + v1 * v2) % MOD
                    nxt[key + (o,)] = conv
            cur = nxt
        keys = sorted(cur.keys())
        nrows = len(keys)
        cbasis = []
        min_m = None
        for m in range(mcap + 1):
            pairs = [(j1, m) for j1 in range(m + 1)] + [(m, j2) for j2 in range(m)]
            for (j1, j2) in pairs:
                v = [cur[k].get((j1, j2), 0) for k in keys]
                for pidx, bvec in cbasis:
                    if v[pidx]:
                        f = v[pidx]
                        for i in range(pidx, nrows):
                            if bvec[i]:
                                v[i] = (v[i] - f * bvec[i]) % MOD
                pidx = next((i for i, x in enumerate(v) if x != 0), -1)
                if pidx != -1:
                    inv = pow(v[pidx], MOD - 2, MOD)
                    cbasis.append((pidx, [(x * inv) % MOD for x in v]))
            rem = [1] * nrows
            for pidx, bvec in cbasis:
                if rem[pidx]:
                    f = rem[pidx]
                    for i in range(pidx, nrows):
                        if bvec[i]:
                            rem[i] = (rem[i] - f * bvec[i]) % MOD
            if all(x == 0 for x in rem):
                min_m = m
                break
        cost = (min_m + 1) ** 2 if min_m is not None else None
        print(f"  B={B}, h={h} (pm-orbits={nrows}): (||v||^2, ||w||^2) <= (m,m): min_m={min_m} (mcap={mcap}), freq (m+1)^2={cost}")


if __name__ == "__main__":
    test_merged_2level()
    test_4var_biquadratic()
    test_overlapping_biquadratic()
