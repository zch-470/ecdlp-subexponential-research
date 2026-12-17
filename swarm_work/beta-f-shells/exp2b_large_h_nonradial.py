#!/usr/bin/env python3
"""
Experiment 2B: Test non-radial families (P_4 harmonic, (-1)^(vw), multiple harmonics,
scale u, Hecke-like transforms, products) at LARGE h where number of <A>-orbits >> dim(S_h)!
Specifically:
  B=13 (4 <A>-orbits): h=3 (20 orbits), h=4 (35), h=5 (56), h=6 (84), h=7 (120), h=8 (165)
  B=17 (5 <A>-orbits): h=3 (35 orbits), h=4 (70), h=5 (126), h=6 (210)
  B=29 (8 <A>-orbits, A=12, 12^2+1=145=5*29): h=3 (120), h=4 (330)
"""

from math import isqrt

MOD = 1000000007


def get_A_orbits(B, A):
    """Partition Z/B into orbits under multiplication by <A> (A^2 = -1 mod B)."""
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
    return orbit_id, reps


def enumerate_1d_orbits(B, A, max_H, orbit_id, n_orbits, weight_fn=None, a=1, b=0, c=1):
    """
    Enumerate 1D weighted theta series on <A>-orbits (only valid when weight & form
    are invariant under (v,w) -> (-w, v), verified by assertion!).
    """
    disc = 4 * a * c - b * b
    lim_v = isqrt((4 * c * max_H) // disc) + 2
    lim_w = isqrt((4 * a * max_H) // disc) + 2
    full = [[0] * (max_H + 1) for _ in range(B)]
    for v in range(-lim_v, lim_v + 1):
        for w in range(-lim_w, lim_w + 1):
            j = a * v * v + b * v * w + c * w * w
            if 0 <= j <= max_H:
                z = (v + A * w) % B
                wt = 1 if weight_fn is None else weight_fn(v, w)
                full[z][j] = (full[z][j] + wt) % MOD
    # Verify <A>-invariance!
    orbits = [None] * n_orbits
    for z in range(B):
        oid = orbit_id[z]
        if orbits[oid] is None:
            orbits[oid] = full[z]
        else:
            assert orbits[oid] == full[z], f"Not <A>-invariant at z={z}!"
    return orbits


def convolve_h_orbits(P1_orb, h, max_H):
    m = len(P1_orb)
    cur = {(): [1] + [0] * max_H}
    for _ in range(h):
        nxt = {}
        for key, poly in cur.items():
            start = key[-1] if key else 0
            for o in range(start, m):
                r = P1_orb[o]
                conv = [0] * (max_H + 1)
                for i, ci in enumerate(poly):
                    if ci:
                        for j in range(max_H + 1 - i):
                            if r[j]:
                                conv[i + j] = (conv[i + j] + ci * r[j]) % MOD
                nxt[key + (o,)] = conv
        cur = nxt
    return cur


def convolve_h_additive_orbits(P1_plain, P1_wt, h, max_H):
    m = len(P1_plain)
    cur = {(): ([1] + [0] * max_H, [0] * (max_H + 1))}
    for _ in range(h):
        nxt = {}
        for key, (pp, wp) in cur.items():
            start = key[-1] if key else 0
            for o in range(start, m):
                rp, rw = P1_plain[o], P1_wt[o]
                np = [0] * (max_H + 1)
                nw = [0] * (max_H + 1)
                for i in range(max_H + 1):
                    pi, wi = pp[i], wp[i]
                    if pi:
                        for j in range(max_H + 1 - i):
                            if rp[j]:
                                np[i + j] = (np[i + j] + pi * rp[j]) % MOD
                            if rw[j]:
                                nw[i + j] = (nw[i + j] + pi * rw[j]) % MOD
                    if wi:
                        for j in range(max_H + 1 - i):
                            if rp[j]:
                                nw[i + j] = (nw[i + j] + wi * rp[j]) % MOD
                nxt[key + (o,)] = (np, nw)
        cur = nxt
    return {k: v[1] for k, v in cur.items()}


def solve_min_H(families, max_H):
    keys = sorted(families[0].keys())
    nrows = len(keys)
    r = len(families)
    cbasis = []

    def insert_col(col):
        v = list(col)
        for pidx, bvec in cbasis:
            if v[pidx]:
                f = v[pidx]
                for i in range(pidx, nrows):
                    if bvec[i]:
                        v[i] = (v[i] - f * bvec[i]) % MOD
        pidx = next((i for i, x in enumerate(v) if x != 0), -1)
        if pidx != -1:
            inv = pow(v[pidx], MOD - 2, MOD)
            v = [(x * inv) % MOD for x in v]
            cbasis.append((pidx, v))
            return True
        return False

    def ones_in_span():
        rem = [1] * nrows
        for pidx, bvec in cbasis:
            if rem[pidx]:
                f = rem[pidx]
                for i in range(pidx, nrows):
                    if bvec[i]:
                        rem[i] = (rem[i] - f * bvec[i]) % MOD
        return all(x == 0 for x in rem)

    for H in range(max_H + 1):
        for u in range(r):
            col = [families[u][k][H] for k in keys]
            insert_col(col)
        if ones_in_span():
            return H, len(cbasis), nrows
    return None, len(cbasis), nrows


def run():
    configs = [
        (13, 5, [3, 4, 5, 6, 7], 60),
        (17, 4, [3, 4, 5, 6], 90),
        (29, 12, [2, 3, 4], 150),
    ]
    for B, A, hs, max_H in configs:
        assert (A * A + 1) % B == 0
        orbit_id, reps = get_A_orbits(B, A)
        m = len(reps)
        print(f"\n=======================================================")
        print(f"B={B}, A={A}, #(<A>-orbits in Z/B)={m}")
        print(f"=======================================================")

        P_base = enumerate_1d_orbits(B, A, max_H, orbit_id, m)
        P_p4 = enumerate_1d_orbits(B, A, max_H, orbit_id, m,
                                   weight_fn=lambda v, w: v**4 - 6*v*v*w*w + w**4)
        P_p8 = enumerate_1d_orbits(B, A, max_H, orbit_id, m,
                                   weight_fn=lambda v, w: (v**8 - 28*v**6*w**2 + 70*v**4*w**4 - 28*v**2*w**6 + w**8) % MOD)
        P_vw_sign = enumerate_1d_orbits(B, A, max_H, orbit_id, m,
                                        weight_fn=lambda v, w: 1 if (v * w) % 2 == 0 else -1)
        P_even_vw = enumerate_1d_orbits(B, A, max_H, orbit_id, m,
                                        weight_fn=lambda v, w: 1 if (v + w) % 2 == 0 else 0)
        # Scale by u=2 (always coprime to odd B, check not in <A>)
        u_scale = 2
        if orbit_id[u_scale] == orbit_id[1]:
            u_scale = 3
        P_u = [P_base[orbit_id[(u_scale * reps[o]) % B]] for o in range(m)]
        # All cosets of (Z/B)^* / <A> (size m-1)
        nonzero_reps = [r for r in reps if r != 0]
        P_all_u = [[P_base[orbit_id[(u * reps[o]) % B]] for o in range(m)] for u in nonzero_reps]

        for h in hs:
            F_base = convolve_h_orbits(P_base, h, max_H)
            F_p4_add = convolve_h_additive_orbits(P_base, P_p4, h, max_H)
            F_p8_add = convolve_h_additive_orbits(P_base, P_p8, h, max_H)
            F_vw = convolve_h_orbits(P_vw_sign, h, max_H)
            F_ev = convolve_h_orbits(P_even_vw, h, max_H)
            F_u = convolve_h_orbits(P_u, h, max_H)
            F_all_u = [convolve_h_orbits(Pu, h, max_H) for Pu in P_all_u]
            F_avg = {k: [sum(Fu[k][j] for Fu in F_all_u) % MOD for j in range(max_H + 1)] for k in F_base}

            mh_b, rk_b, norb = solve_min_H([F_base], max_H)
            mh_p4, _, _ = solve_min_H([F_base, F_p4_add], max_H)
            mh_p48, _, _ = solve_min_H([F_base, F_p4_add, F_p8_add], max_H)
            mh_vw, _, _ = solve_min_H([F_base, F_vw], max_H)
            mh_ev, _, _ = solve_min_H([F_base, F_ev], max_H)
            mh_u, _, _ = solve_min_H([F_base, F_u], max_H)
            mh_avg, _, _ = solve_min_H([F_avg], max_H)
            mh_allu, _, _ = solve_min_H(F_all_u, max_H)

            print(f"  h={h} (#orbits={norb:4d}):")
            print(f"    base only      : H={mh_b:3d}, cost={mh_b+1:3d} (rank={rk_b})")
            print(f"    base + P4      : H={str(mh_p4):>3s}, 2*(H+1)={str(2*(mh_p4+1) if mh_p4 is not None else None):>4s}")
            print(f"    base + P4 + P8 : H={str(mh_p48):>3s}, 3*(H+1)={str(3*(mh_p48+1) if mh_p48 is not None else None):>4s}")
            print(f"    base + (-1)^vw : H={str(mh_vw):>3s}, 2*(H+1)={str(2*(mh_vw+1) if mh_vw is not None else None):>4s}")
            print(f"    base + 1_(v+w) : H={str(mh_ev):>3s}, 2*(H+1)={str(2*(mh_ev+1) if mh_ev is not None else None):>4s}")
            print(f"    base + scale u : H={str(mh_u):>3s}, 2*(H+1)={str(2*(mh_u+1) if mh_u is not None else None):>4s}")
            print(f"    Gamma0 avg({m-1}) : H={str(mh_avg):>3s}, (m-1)*(H+1)={str((m-1)*(mh_avg+1) if mh_avg is not None else None):>4s}")
            print(f"    Gamma0 ind({m-1}) : H={str(mh_allu):>3s}, (m-1)*(H+1)={str((m-1)*(mh_allu+1) if mh_allu is not None else None):>4s}")


if __name__ == "__main__":
    run()
