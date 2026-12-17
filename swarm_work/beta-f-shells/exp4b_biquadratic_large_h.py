#!/usr/bin/env python3
"""
Experiment 4B: Test 4-variable bi-quadratic weights (v1+A v2) + u*(v3+A v4) == z (mod B)
with (Q1, Q2) <= (m1, m2) at LARGE h where #orbits >> baseline min_H!
Also test single-quadratic Q1 + Q2 on the same 4-variable lattice for comparison.
"""

from math import isqrt

MOD = 1000000007


def test_4var_large_h():
    cases = [
        (13, 5, [1, 2], [3, 4, 5, 6], 16),
        (17, 4, [1, 2], [3, 4, 5], 16),
        (29, 12, [1, 2], [2, 3], 18),
    ]
    for B, A, u_list, h_list, max_m in cases:
        print(f"\n===================================================")
        print(f"B={B}, A={A}")
        print(f"===================================================")
        lim = isqrt(max_m) + 1
        P1 = [[0] * (max_m + 1) for _ in range(B)]
        for v in range(-lim, lim + 1):
            for w in range(-lim, lim + 1):
                j = v * v + w * w
                if j <= max_m:
                    P1[(v + A * w) % B][j] = (P1[(v + A * w) % B][j] + 1) % MOD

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

        # Also compute baseline 2-var single quadratic min_H for comparison
        # (Use larger max_H for baseline)
        max_Hb = 150
        limb = isqrt(max_Hb) + 1
        P1b = [[0] * (max_Hb + 1) for _ in range(B)]
        for v in range(-limb, limb + 1):
            for w in range(-limb, limb + 1):
                j = v * v + w * w
                if j <= max_Hb:
                    P1b[(v + A * w) % B][j] = (P1b[(v + A * w) % B][j] + 1) % MOD
        P1b_orb = [P1b[r] for r in reps]

        base_costs = {}
        cur_b = {(): [1] + [0] * max_Hb}
        for hh in range(1, max(h_list) + 1):
            nxt_b = {}
            for key, poly in cur_b.items():
                start = key[-1] if key else 0
                for o in range(start, norb1):
                    r = P1b_orb[o]
                    conv = [0] * (max_Hb + 1)
                    for i, ci in enumerate(poly):
                        if ci:
                            for j in range(max_Hb + 1 - i):
                                if r[j]:
                                    conv[i + j] = (conv[i + j] + ci * r[j]) % MOD
                    nxt_b[key + (o,)] = conv
            cur_b = nxt_b
            if hh in h_list:
                keys = sorted(cur_b.keys())
                nr = len(keys)
                cb = []
                mh = None
                for H in range(max_Hb + 1):
                    v = [cur_b[k][H] for k in keys]
                    for pidx, bvec in cb:
                        if v[pidx]:
                            f = v[pidx]
                            for i in range(pidx, nr):
                                if bvec[i]:
                                    v[i] = (v[i] - f * bvec[i]) % MOD
                    pidx = next((i for i, x in enumerate(v) if x != 0), -1)
                    if pidx != -1:
                        inv = pow(v[pidx], MOD - 2, MOD)
                        cb.append((pidx, [(x * inv) % MOD for x in v]))
                    rem = [1] * nr
                    for pidx, bvec in cb:
                        if rem[pidx]:
                            f = rem[pidx]
                            for i in range(pidx, nr):
                                if bvec[i]:
                                    rem[i] = (rem[i] - f * bvec[i]) % MOD
                    if all(x == 0 for x in rem):
                        mh = H
                        break
                base_costs[hh] = (mh, nr)
                print(f"  [Baseline 2-var] h={hh} (orbits={nr}): min_H={mh}, cost={mh+1 if mh is not None else None}")

        for u in u_list:
            inv_u = pow(u, -1, B)
            # Single-quadratic Q1 + Q2 on 4-var:
            # Convolve P1b[z1] with P1b[(z-z1)*inv_u]
            P4_1d = [[0] * (max_Hb + 1) for _ in range(norb1)]
            for oid, z in enumerate(reps):
                for z1 in range(B):
                    z2 = ((z - z1) * inv_u) % B
                    p1, p2 = P1b[z1], P1b[z2]
                    row = P4_1d[oid]
                    for i, c1 in enumerate(p1):
                        if c1:
                            for j in range(max_Hb + 1 - i):
                                if p2[j]:
                                    row[i + j] = (row[i + j] + c1 * p2[j]) % MOD

            # Compute single-quadratic 4-var min_H for h in h_list
            cur4 = {(): [1] + [0] * max_Hb}
            for hh in range(1, max(h_list) + 1):
                nxt4 = {}
                for key, poly in cur4.items():
                    start = key[-1] if key else 0
                    for o in range(start, norb1):
                        r = P4_1d[o]
                        conv = [0] * (max_Hb + 1)
                        for i, ci in enumerate(poly):
                            if ci:
                                for j in range(max_Hb + 1 - i):
                                    if r[j]:
                                        conv[i + j] = (conv[i + j] + ci * r[j]) % MOD
                        nxt4[key + (o,)] = conv
                cur4 = nxt4
                if hh in h_list:
                    keys = sorted(cur4.keys())
                    nr = len(keys)
                    cb = []
                    mh = None
                    for H in range(max_Hb + 1):
                        v = [cur4[k][H] for k in keys]
                        for pidx, bvec in cb:
                            if v[pidx]:
                                f = v[pidx]
                                for i in range(pidx, nr):
                                    if bvec[i]:
                                        v[i] = (v[i] - f * bvec[i]) % MOD
                        pidx = next((i for i, x in enumerate(v) if x != 0), -1)
                        if pidx != -1:
                            inv = pow(v[pidx], MOD - 2, MOD)
                            cb.append((pidx, [(x * inv) % MOD for x in v]))
                        rem = [1] * nr
                        for pidx, bvec in cb:
                            if rem[pidx]:
                                f = rem[pidx]
                                for i in range(pidx, nr):
                                    if bvec[i]:
                                        rem[i] = (rem[i] - f * bvec[i]) % MOD
                        if all(x == 0 for x in rem):
                            mh = H
                            break
                    print(f"  [4-var SINGLE Q1+Q2, u={u}] h={hh}: min_H={mh} (vs base {base_costs[hh][0]})")

            # Bi-quadratic (Q1, Q2) <= (m, m) on 4-var:
            # FAST convolution using dense 2D arrays!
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
            # Precompute flat list of nonzero triples (j1, j2, val) for each oid
            T1_nz = [[(j1, j2, T1[o][j1][j2]) for j1 in range(max_m + 1) for j2 in range(max_m + 1) if T1[o][j1][j2]]
                     for o in range(norb1)]

            # Use dense flat 1D array of size (mcap+1)^2 for speed
            mcap = max_m
            S = mcap + 1
            cur2 = {(): [1] + [0] * (S * S - 1)}
            for hh in range(1, max(h_list) + 1):
                nxt2 = {}
                for key, arr in cur2.items():
                    start = key[-1] if key else 0
                    nz_a = [(idx // S, idx % S, val) for idx, val in enumerate(arr) if val]
                    for o in range(start, norb1):
                        conv = [0] * (S * S)
                        for a1, a2, v1 in nz_a:
                            for b1, b2, v2 in T1_nz[o]:
                                s1 = a1 + b1
                                if s1 <= mcap:
                                    s2 = a2 + b2
                                    if s2 <= mcap:
                                        idx = s1 * S + s2
                                        conv[idx] = (conv[idx] + v1 * v2) % MOD
                        nxt2[key + (o,)] = conv
                cur2 = nxt2
                if hh in h_list:
                    keys = sorted(cur2.keys())
                    nr = len(keys)
                    cb = []
                    min_m = None
                    for m in range(mcap + 1):
                        pairs = [(j1, m) for j1 in range(m + 1)] + [(m, j2) for j2 in range(m)]
                        for (j1, j2) in pairs:
                            idx = j1 * S + j2
                            v = [cur2[k][idx] for k in keys]
                            for pidx, bvec in cb:
                                if v[pidx]:
                                    f = v[pidx]
                                    for i in range(pidx, nr):
                                        if bvec[i]:
                                            v[i] = (v[i] - f * bvec[i]) % MOD
                            pidx = next((i for i, x in enumerate(v) if x != 0), -1)
                            if pidx != -1:
                                inv = pow(v[pidx], MOD - 2, MOD)
                                cb.append((pidx, [(x * inv) % MOD for x in v]))
                        rem = [1] * nr
                        for pidx, bvec in cb:
                            if rem[pidx]:
                                f = rem[pidx]
                                for i in range(pidx, nr):
                                    if bvec[i]:
                                        rem[i] = (rem[i] - f * bvec[i]) % MOD
                        if all(x == 0 for x in rem):
                            min_m = m
                            break
                    cost = (min_m + 1) ** 2 if min_m is not None else None
                    base_c = base_costs[hh][0] + 1 if base_costs[hh][0] is not None else None
                    print(f"  [4-var BI-QUAD (Q1,Q2), u={u}] h={hh} (orbits={nr}): min_m={min_m} (mcap={mcap}), freq (m+1)^2={cost} (vs base {base_c}), rank={len(cb)}")


if __name__ == "__main__":
    test_4var_large_h()
