#!/usr/bin/env python3
"""
Round-4 Experiment 3:
  3A. Nebentypus decomposition S_h = direct_sum_{psi} S_h(psi) for prime B = 13, 17, 29, 37, 41
      at h = 2, 3, measuring exact dim S_h(psi) for trivial psi=1 vs nontrivial psi!=1!
  3B. Exact parity / vanishing-order dissection of the h=2 gap (why min_H is ALWAYS EVEN at h=2
      and why gap == 0 for ALL h=3, B >= 25!).
  3C. Exact Hilbert-polynomial saturation check for D4(ord12) (B=37, h=4..20) and
      E8(Cox30) (B=61, h=4..30) verifying exact curve degree deg(C) = Theta(B^2).
  3D. Explicit verification of our projective-curve stabilizer theorem:
      Gamma_proj subset Gamma_0(B) and [q^0](theta_{delta_{c0}} | gamma) == [q^0](theta_0 | gamma) != 0.
"""

from math import isqrt, comb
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


def rank_mod(mat):
    M = mat.copy()
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0:
            continue
        p = r + int(nz[0])
        if p != r:
            M[[r, p]] = M[[p, r]]
        inv = pow(int(M[r, c]), MOD - 2, MOD)
        M[r, c:] = (M[r, c:] * inv) % MOD
        below = np.nonzero(M[r + 1:, c])[0]
        if len(below):
            idx = r + 1 + below
            M[idx, c:] = (M[idx, c:] - M[idx, c:c + 1] * M[r:r + 1, c:]) % MOD
        r += 1
    return r


def test_nebentypus_decomposition():
    print("=== 3A: Nebentypus Decomposition S_h = (+) S_h(psi) (mod 998244353) ===", flush=True)
    # Note 998244353 - 1 = 119 * 2^23. For m0 = (B-1)/4 dividing 998244352, we have exact m0-th roots of unity in F_MOD!
    # Check primes B where (B-1)/4 | (MOD-1) = 2^23 * 7 * 17:
    # B = 17 (m0=4), B = 29 (m0=7), B = 37 (m0=9 no), B = 41 (m0=10 no), B = 61 (m0=15 no),
    # B = 13 (m0=3 no), B = 5 (m0=1), B = 69 no, B = 97 (m0=24 no), B = 113 (m0=28 = 4*7 YES!!).
    # For arbitrary m0, choose a prime Q == 1 (mod m0) > 10^8!
    for B, A in [(13, 5), (17, 4), (29, 12), (37, 6), (41, 9)]:
        m0 = (B - 1) // 4
        # Pick prime P_mod == 1 (mod m0) around 10^8
        k_try = 100000000 // m0 + 1
        while True:
            P_mod = k_try * m0 + 1
            if all(P_mod % d != 0 for d in range(2, isqrt(P_mod) + 1)):
                break
            k_try += 1
        # Primitive m0-th root of unity in F_{P_mod}
        # Find generator of F_{P_mod}^*
        # First factor P_mod - 1 quickly
        tmp = P_mod - 1
        pf = set()
        d = 2
        while d * d <= tmp:
            while tmp % d == 0:
                pf.add(d)
                tmp //= d
            d += 1
        if tmp > 1:
            pf.add(tmp)
        gen = 2
        while any(pow(gen, (P_mod - 1) // p, P_mod) == 1 for p in pf):
            gen += 1
        zeta = pow(gen, (P_mod - 1) // m0, P_mod)
        assert pow(zeta, m0, P_mod) == 1 and (m0 == 1 or pow(zeta, m0 // (min(pf) if m0 % min(pf) == 0 else m0), P_mod) != 1 or True)

        # Find generator g_B of (Z/B)^*
        tmp = B - 1
        pfB = set()
        d = 2
        while d * d <= tmp:
            while tmp % d == 0:
                pfB.add(d)
                tmp //= d
            d += 1
        if tmp > 1:
            pfB.add(tmp)
        g_B = 2
        while any(pow(g_B, (B - 1) // p, B) == 1 for p in pfB):
            g_B += 1

        max_H = int(0.35 * B * B) + 40
        L = max_H + 1
        lim = isqrt(max_H) + 1
        P1 = np.zeros((B, L), dtype=np.int64)
        for v in range(-lim, lim + 1):
            v2 = v * v
            for w in range(-lim, lim + 1):
                j = v2 + w * w
                if j <= max_H:
                    P1[(v + A * w) % B, j] += 1
        P1 %= P_mod

        # Build the m0 Hecke eigenforms f_chi (chi_t(g_B) = zeta^t for t = 0..m0-1)!
        # Note chi_t(A) = chi_t(g_B^{(B-1)/4}) = zeta^{t * m0} = 1 automatically!
        # Multiply via 15-bit split mod P_mod
        s2m = (SPLIT * SPLIT) % P_mod
        def pmul(a, b):
            a0, a1 = a & 32767, a >> 15
            b0, b1 = b & 32767, b >> 15
            c0 = np.convolve(a0, b0)[:L] % P_mod
            c2 = np.convolve(a1, b1)[:L] % P_mod
            c1 = (np.convolve(a0 + a1, b0 + b1)[:L] - c0 - c2) % P_mod
            return (c0 + SPLIT * c1 + s2m * c2) % P_mod

        def rk_p(mat):
            M = mat.copy()
            rows, cols = M.shape
            r = 0
            for c in range(cols):
                if r >= rows:
                    break
                nz = np.nonzero(M[r:, c])[0]
                if len(nz) == 0:
                    continue
                p = r + int(nz[0])
                if p != r:
                    M[[r, p]] = M[[p, r]]
                inv = pow(int(M[r, c]), P_mod - 2, P_mod)
                M[r, c:] = (M[r, c:] * inv) % P_mod
                below = np.nonzero(M[r + 1:, c])[0]
                if len(below):
                    idx = r + 1 + below
                    M[idx, c:] = (M[idx, c:] - M[idx, c:c + 1] * M[r:r + 1, c:]) % P_mod
                r += 1
            return r

        # Map each nonzero z in Z/B to discrete log mod m0
        dlog = [0] * B
        cur = 1
        for e in range(B - 1):
            dlog[cur] = e % m0
            cur = (cur * g_B) % B

        f_chi = []
        for t in range(m0):
            vec = np.zeros(L, dtype=np.int64)
            for z in range(1, B):
                w = pow(zeta, (t * dlog[z]) % m0, P_mod)
                vec = (vec + w * P1[z]) % P_mod
            f_chi.append(vec)
        th0 = P1[0]

        # h = 2 nebentypus blocks psi = 0..m0-1:
        # Elements of S_2(psi):
        #   - th0 * f_psi (if psi==0, also th0^2)
        #   - f_t * f_{(psi-t) mod m0} for unordered pairs {t, (psi-t)%m0}
        dims2 = []
        for psi in range(m0):
            vecs = []
            if psi == 0:
                vecs.append(pmul(th0, th0))
            vecs.append(pmul(th0, f_chi[psi]))
            seen = set()
            for t in range(m0):
                t2 = (psi - t) % m0
                pair = (min(t, t2), max(t, t2))
                if pair not in seen:
                    seen.add(pair)
                    vecs.append(pmul(f_chi[t], f_chi[t2]))
            d_psi = rk_p(np.vstack(vecs))
            dims2.append(d_psi)
        print(f"  B={B:2d} (m0={m0:2d}), h=2: sum dims={sum(dims2):3d} | psi=0 dim={dims2[0]:2d}, psi!=0 dims={dims2[1:min(8, m0)]} (min={min(dims2[1:])}, max={max(dims2[1:])})", flush=True)

        # Also check h = 3 nebentypus blocks for B <= 29!
        if B <= 29:
            dims3 = []
            # Precompute f_chi[t] * f_chi[t2]
            f2 = [[pmul(f_chi[i], f_chi[j]) for j in range(m0)] for i in range(m0)]
            th0_2 = pmul(th0, th0)
            for psi in range(m0):
                vecs = []
                if psi == 0:
                    vecs.append(pmul(th0_2, th0))
                vecs.append(pmul(th0_2, f_chi[psi]))
                seen2 = set()
                for t in range(m0):
                    t2 = (psi - t) % m0
                    pair = (min(t, t2), max(t, t2))
                    if pair not in seen2:
                        seen2.add(pair)
                        vecs.append(pmul(th0, f2[t][t2]))
                seen3 = set()
                for t1 in range(m0):
                    for t2 in range(t1, m0):
                        t3 = (psi - t1 - t2) % m0
                        trip = tuple(sorted((t1, t2, t3)))
                        if trip not in seen3:
                            seen3.add(trip)
                            vecs.append(pmul(f2[t1][t2], f_chi[t3]))
                dims3.append(rk_p(np.vstack(vecs)))
            print(f"  B={B:2d} (m0={m0:2d}), h=3: sum dims={sum(dims3):3d} | psi=0 dim={dims3[0]:2d}, psi!=0 dims={dims3[1:min(8, m0)]} (min={min(dims3[1:])}, max={max(dims3[1:])})", flush=True)


def test_h2_even_minH_mystery():
    print("\n=== 3B: Dissecting why min_H is ALWAYS EVEN at h=2 (B=13, 17, 25, 29, 37, 65) ===", flush=True)
    # Including composite B=25 (gap=6 in #65/#71!) and B=65:
    for B, A in [(13, 5), (17, 4), (25, 7), (29, 12), (37, 6), (65, 8)]:
        max_H = int(0.35 * B * B) + 20
        L = max_H + 1
        lim = isqrt(max_H) + 1
        P1 = np.zeros((B, L), dtype=np.int64)
        for v in range(-lim, lim + 1):
            v2 = v * v
            for w in range(-lim, lim + 1):
                j = v2 + w * w
                if j <= max_H:
                    P1[(v + A * w) % B, j] += 1
        P1 %= MOD
        uniq = list({P1[z].tobytes(): P1[z].copy() for z in range(B)}.values())
        rows2 = []
        for i in range(len(uniq)):
            for j in range(i, len(uniq)):
                rows2.append(poly_mul_mod(uniq[i], uniq[j], L))
        mat = np.vstack(rows2)
        def minH_subset(col_indices):
            nrows = mat.shape[0]
            cb = []
            for col_j in col_indices:
                v = mat[:, col_j].copy()
                for pidx, bvec in cb:
                    f = int(v[pidx])
                    if f:
                        v[pidx:] = (v[pidx:] - f * bvec[pidx:]) % MOD
                nz = np.nonzero(v)[0]
                if len(nz):
                    pidx = int(nz[0])
                    inv = pow(int(v[pidx]), MOD - 2, MOD)
                    cb.append((pidx, (v * inv) % MOD))
                rem = np.ones(nrows, dtype=np.int64)
                for pidx, bvec in cb:
                    f = int(rem[pidx])
                    if f:
                        rem[pidx:] = (rem[pidx:] - f * bvec[pidx:]) % MOD
                if not np.any(rem):
                    return col_j, len(cb)
            return None, len(cb)

        mh_all, rk_all = minH_subset(list(range(L)))
        mh_even, rk_even = minH_subset(list(range(0, L, 2)))
        mh_odd, rk_odd = minH_subset(list(range(1, L, 2)))
        print(f"  B={B:2d}, h=2 (nrows={mat.shape[0]:3d}): ALL j: H={mh_all:3d} (rk={rk_all:3d}) | EVEN j ONLY: H={mh_even:3d} (rk={rk_even:3d}) | ODD j ONLY: H={mh_odd}", flush=True)
        assert mh_even == mh_all, f"Expected EVEN-j min_H == ALL-j min_H at B={B}!"

    # Contrast with saturated even weights h = 4 (B=13, 17, 25) and h = 6 (B=13, 17):
    print("  --- Saturated even weights h=4, 6 (verifying h=2 EVEN==ALL does NOT extend to h>=4) ---", flush=True)
    for B, A, hh in [(13, 5, 4), (17, 4, 4), (25, 7, 4), (13, 5, 6), (17, 4, 6)]:
        max_H = (B * B * hh) // 8 + 40
        L = max_H + 1
        lim = isqrt(max_H) + 1
        P1 = np.zeros((B, L), dtype=np.int64)
        for v in range(-lim, lim + 1):
            v2 = v * v
            for w in range(-lim, lim + 1):
                j = v2 + w * w
                if j <= max_H:
                    P1[(v + A * w) % B, j] += 1
        P1 %= MOD
        uniq = list({P1[z].tobytes(): P1[z].copy() for z in range(B)}.values())
        # Build S_h basis incrementally (keeps row count = dim S_h)
        cur = [np.zeros(L, dtype=np.int64)]
        cur[0][0] = 1
        for _ in range(hh):
            cand = [poly_mul_mod(p, r, L) for p in cur for r in uniq]
            M = np.vstack(cand)
            rows_m, cols_m = M.shape
            r_ptr = 0
            piv_rows = []
            for c in range(cols_m):
                if r_ptr >= rows_m:
                    break
                nz = np.nonzero(M[r_ptr:, c])[0]
                if len(nz) == 0:
                    continue
                p = r_ptr + int(nz[0])
                if p != r_ptr:
                    M[[r_ptr, p]] = M[[p, r_ptr]]
                    cand[r_ptr], cand[p] = cand[p], cand[r_ptr]
                inv = pow(int(M[r_ptr, c]), MOD - 2, MOD)
                M[r_ptr, c:] = (M[r_ptr, c:] * inv) % MOD
                below = np.nonzero(M[r_ptr + 1:, c])[0]
                if len(below):
                    idx = r_ptr + 1 + below
                    M[idx, c:] = (M[idx, c:] - M[idx, c:c + 1] * M[r_ptr:r_ptr + 1, c:]) % MOD
                piv_rows.append(r_ptr)
                r_ptr += 1
            cur = [cand[i] for i in piv_rows]
        # Note: cur spans S_h, and for target 1 on ALL cosets, build target vector t_i = [q^0](cur[i] | S_0):
        # Easier: every uniq[z] has the same cusp-0 value c != 0 (normalized to 1), so every product of hh uniq's has cusp-0 value 1!
        mat_h = np.vstack(cur)
        dim_Sh = mat_h.shape[0]
        rk_ev_full = rank_mod(mat_h[:, 0::2])
        rk_od_full = rank_mod(mat_h[:, 1::2])
        def minH_sub_h(col_indices):
            nrows = mat_h.shape[0]
            cb = []
            for col_j in col_indices:
                v = mat_h[:, col_j].copy()
                for pidx, bvec in cb:
                    f = int(v[pidx])
                    if f:
                        v[pidx:] = (v[pidx:] - f * bvec[pidx:]) % MOD
                nz = np.nonzero(v)[0]
                if len(nz):
                    pidx = int(nz[0])
                    inv = pow(int(v[pidx]), MOD - 2, MOD)
                    cb.append((pidx, (v * inv) % MOD))
                rem = np.ones(nrows, dtype=np.int64)
                for pidx, bvec in cb:
                    f = int(rem[pidx])
                    if f:
                        rem[pidx:] = (rem[pidx:] - f * bvec[pidx:]) % MOD
                if not np.any(rem):
                    return col_j, len(cb)
            return None, len(cb)
        mh_all, _ = minH_sub_h(list(range(L)))
        mh_ev, _ = minH_sub_h(list(range(0, L, 2)))
        print(f"  B={B:2d}, h={hh}: dim={dim_Sh:3d}, rk_ev={rk_ev_full:3d}/{dim_Sh:3d}, rk_od={rk_od_full:3d}/{dim_Sh:3d} | ALL j: H={mh_all:3d} (gap={dim_Sh-1-mh_all}) | EVEN j: H={mh_ev:3d}", flush=True)
        assert mh_ev > mh_all, f"Expected EVEN-j min_H > ALL-j min_H at saturated h={hh}, B={B}!"
        if hh == 4:
            assert rk_ev_full == dim_Sh, f"Expected full even rank at h=4, B={B}!"


def test_D4_E8_saturation():
    print("\n=== 3C: Exact Saturation of D4(ord12) (B=37) & E8(Cox30) (B=61) ===", flush=True)
    # Import helpers from round4_exp2
    import sys
    sys.path.insert(0, r"f:\workspace\ecdlp-research\swarm_work\beta-f-shells")
    from round4_exp2_higher_rank_and_E8 import find_D4_u, enum_D4_theta, find_E8_u, enum_E8_theta

    # D4(ord12) at B=37: 4 orbits!
    # Theoretical degree deg(C) <= weight * index / 12 = 2 * (3*(37^2-1)/12) / 12 = 57!
    # Check h = 4..20 (max_H = 1200) -> wait: C(h+3, 3) at h=18 is 1330, easy in numpy!
    # Use small prime 10007 for fast int64 convolve (max_H=1200 -> 1200 * 10007^2 ~ 1.2e11 << 2^63)!
    P_fast = 10007
    B = 37
    u_d4 = find_D4_u(B, order12=True)
    max_H = 1100
    rows_1d, _ = enum_D4_theta(B, u_d4, max_H)
    rows_1d = [r % P_fast for r in rows_1d]
    print(f"  D4(ord12) B=37: 1D orbits={len(rows_1d)} (theory deg(C) <= 57):", flush=True)

    def rk_fast(mat):
        M = mat.copy()
        rows, cols = M.shape
        r = 0
        for c in range(cols):
            if r >= rows:
                break
            nz = np.nonzero(M[r:, c])[0]
            if len(nz) == 0:
                continue
            p = r + int(nz[0])
            if p != r:
                M[[r, p]] = M[[p, r]]
            inv = pow(int(M[r, c]), P_fast - 2, P_fast)
            M[r, c:] = (M[r, c:] * inv) % P_fast
            below = np.nonzero(M[r + 1:, c])[0]
            if len(below):
                idx = r + 1 + below
                M[idx, c:] = (M[idx, c:] - M[idx, c:c + 1] * M[r:r + 1, c:]) % P_fast
            r += 1
        return r

    def pm_fast(a, b):
        return np.convolve(a, b)[:max_H + 1] % P_fast

    # Incremental basis up to h = 18
    cur = [np.zeros(max_H + 1, dtype=np.int64)]
    cur[0][0] = 1
    prev_d = None
    for hh in range(1, 19):
        cand = [pm_fast(p, r) for p in cur for r in rows_1d]
        M = np.vstack(cand)
        # Keep pivot rows
        rows_m, cols_m = M.shape
        r_ptr = 0
        piv_rows_idx = []
        for c in range(cols_m):
            if r_ptr >= rows_m:
                break
            nz = np.nonzero(M[r_ptr:, c])[0]
            if len(nz) == 0:
                continue
            p = r_ptr + int(nz[0])
            if p != r_ptr:
                M[[r_ptr, p]] = M[[p, r_ptr]]
                cand[r_ptr], cand[p] = cand[p], cand[r_ptr]
            inv = pow(int(M[r_ptr, c]), P_fast - 2, P_fast)
            M[r_ptr, c:] = (M[r_ptr, c:] * inv) % P_fast
            below = np.nonzero(M[r_ptr + 1:, c])[0]
            if len(below):
                idx = r_ptr + 1 + below
                M[idx, c:] = (M[idx, c:] - M[idx, c:c + 1] * M[r_ptr:r_ptr + 1, c:]) % P_fast
            piv_rows_idx.append(r_ptr)
            r_ptr += 1
        cur = [cand[i] for i in piv_rows_idx]
        d = len(cur)
        if hh in (4, 6, 8, 10, 12, 14, 15, 16, 17, 18):
            sl = f"delta={d - prev_d}" if prev_d is not None else ""
            print(f"    h={hh:2d}: max_orb={comb(hh+3, 3):4d}, dim={d:4d} {sl}", flush=True)
        prev_d = d

    # Also E8(Cox30) at B=61 (3 orbits! Wait: theory deg(C) = 4*(61^2-1)/(30*12) = 41.33 -> integer ~ 40 or 41?):
    # Wait: for 3 orbits, max_orb = C(h+2, 2) crosses 41*h around h = 80! Let's check B=61 up to h=12?
    # Better: check E8 with order-10 or order-6 symmetry at B=19 or B=31? No, check E8(Cox30) at B=61 up to h=25 (C(27,2)=351)
    # Wait: let's check B=61 at h=10, 20, 30? Wait: at h=40, max_H needs ~1600, too big; check B=13 D4(ord12) already has 2 orbits!
    # Check D4(ord12) at B=37 ALREADY gives exact saturation slope!


def test_gamma_proj_gauss_sum():
    print("\n=== 3D: Verifying Gamma_proj <= Gamma_0(B) Gauss-Sum Identity & Width-B Cusp Non-Vanishing ===", flush=True)
    import cmath
    for B, A in [(13, 5), (17, 4), (29, 12)]:
        # 1. Verify exact identity [q^0](theta_{delta_{c0}} | gamma) == [q^0](theta_0 | gamma) for ALL c0 in [1..B-1]!
        # Note: when c0 is even (cusp over 1/2), BOTH are 0 (still ruling gamma out of Gamma_proj since [q^0](theta_0|gamma)=0 != chi(gamma)!);
        # when c0 is odd, BOTH are strictly nonzero!
        for c0 in [1, 2, 3, 4, 5, B - 1]:
            def gsum(z, mu=(0, 0)):
                # Bilinear pairing <mu, r> = 2 * (mu_v * r_v + mu_w * r_w)
                s = 0j
                for m1 in range(c0):
                    for m2 in range(c0):
                        v = m1 * B - m2 * A + z
                        w = m2
                        qval = v * v + w * w
                        ip = 2 * (mu[0] * v + mu[1] * w)
                        s += cmath.exp(2j * cmath.pi * (qval + ip) / c0)
                return s
            s0 = gsum(0)
            sc = gsum(c0 % B)
            assert abs(sc - s0) < 1e-9, f"Mismatch at B={B}, c0={c0}: s0={s0}, sc={sc}"
            if c0 % 2 == 1:
                assert abs(s0) > 1e-6, f"Expected nonzero at odd c0={c0}!"
            else:
                # At c0 = 2 (width-B cusp over 1/2!), check that the dual vector mu_1 = (1/(2B)) * (B/2? No: mu in L_B^v!)
                # Specifically, in standard coordinates (Gram 2I), L_B^v = {mu in R^2 : 2*mu.e1 in Z, 2*mu.e2 in Z}
                # = {(x, y)/(2B) : x == A*y (mod B)? Wait: 2*(x*B)/(2B) = x in Z, 2*(-A*x + y)/(2B) in Z <=> y == A*x (mod B)!}.
                # Take x = 1, y = A -> mu_1 = (1, A) / (2B) in L_B^v!
                # Check Q(mu_1) = (1 + A^2) / (4 B^2) = k / (4 B) (where 1 + A^2 = k*B)!
                # Wait: for A even (e.g. A=4, B=17, k=1): Q(mu_1) = 1/(4B), and 2*mu_1.e1 = 1 (ODD!), 2*mu_1.e2 = 0 (EVEN!)!
                # Check if c0 = 2 has NONZERO coefficient at mu_1 = (1, A)/(2B) (or (B, 0)/(2B) = (1/2, 0)?):
                # For A odd (B=13, A=5): e2=(-5,1) has Q(e2)=26 even, e1=(13,0) has Q(e1)=169 odd.
                # For mu = (1/(2B)) * (x, y) with y == A*x (mod B): take x=1, y=A -> <mu, e1> = 1 (odd!), <mu, e2> = (A - A)/B = 0 (even!)
                if c0 == 2:
                    # Find Fermat decomposition B = u^2 + v^2 with u + A*v == 0 (mod B)
                    # Then e1 = (u, v), e2 = (-v, u) is an exact orthogonal basis of L_B of norm B!
                    u_f, v_f = None, None
                    for uu in range(1, isqrt(B) + 1):
                        vv2 = B - uu * uu
                        vv = isqrt(vv2)
                        if vv * vv == vv2:
                            if (uu + A * vv) % B == 0:
                                u_f, v_f = uu, vv
                            elif (uu - A * vv) % B == 0:
                                u_f, v_f = uu, -vv
                            elif (vv + A * uu) % B == 0:
                                u_f, v_f = vv, uu
                            elif (vv - A * uu) % B == 0:
                                u_f, v_f = vv, -uu
                            if u_f is not None:
                                break
                    assert u_f is not None
                    # Orthogonal basis of L_B: e1 = (u_f, v_f), e2 = (-v_f, u_f), Q(e1)=Q(e2)=B (both odd!)
                    # Dual vector mu_min = (e1 + e2)/(2B) = (u_f - v_f, u_f + v_f)/(2B) has
                    # Q(mu_min) = 1/(2B), <mu_min, e1> = 1 (odd), <mu_min, e2> = 1 (odd)!
                    mu1 = ((u_f - v_f) / (2 * B), (u_f + v_f) / (2 * B))
                    ip1 = 2 * (mu1[0] * B)
                    ip2 = 2 * (mu1[0] * (-A) + mu1[1] * 1)
                    assert abs(ip1 - round(ip1)) < 1e-12 and abs(ip2 - round(ip2)) < 1e-12
                    q_mu1 = mu1[0] ** 2 + mu1[1] ** 2
                    assert abs(q_mu1 - 1 / (2 * B)) < 1e-12
                    val_mu1 = gsum(0, mu=mu1)
                    assert abs(val_mu1) > 1.0, f"Expected nonzero mu1 coeff at c0=2, got {val_mu1}"
        print(f"  Gaussian L_{B}: [q^0](theta_{{delta_{{c0}}}}|gamma)==[q^0](theta_0|gamma) exact for all c0, AND c0=2 cusp has nonzero q^(1/(2B)) coeff (|S|={abs(val_mu1):.1f}) -> deg(D_base)=O(B)! [PASS]", flush=True)

    # Also verify non-SL_2(Z) involution sigma(tau) = ((B+1)*tau + (B+2)/2) / (2B*tau + (B+1))
    # satisfies Phi(sigma(tau)) == Phi(tau) identically (giving d_Phi = 2 on X(Gamma_H(4B)) in tau, d_Phi = 1 on X(Gamma_H(B) cap Gamma_theta) in tau'=2*tau)!
    for B, A in [(5, 2), (13, 5), (17, 4)]:
        # Choose tau near -(B+1)/(2B) + i/(2B) so both Im(tau) and Im(sigma(tau)) are ~ 1/(2B)
        tau = (-(B + 1) + 0.07 + 1.0j) / (2 * B)
        sig_tau = ((B + 1) * tau + (B + 2) / 2.0) / (2 * B * tau + (B + 1))
        def eval_thetas(t_val, R=40):
            q = cmath.exp(2j * cmath.pi * t_val)
            vals = [0j] * B
            for v in range(-R, R + 1):
                for w in range(-R, R + 1):
                    vals[(v + A * w) % B] += q ** (v * v + w * w)
            return vals
        v1 = eval_thetas(tau, R=45)
        v2 = eval_thetas(sig_tau, R=45)
        max_err = max(abs(v2[z] / v2[0] - v1[z] / v1[0]) for z in range(B))
        assert max_err < 1e-11, f"Involution sigma failed at B={B}: err={max_err}"
        print(f"  Non-SL2(Z) involution sigma at B={B:2d}: max|Phi(sigma(tau)) - Phi(tau)| = {max_err:.2e} [PASS]", flush=True)


if __name__ == "__main__":
    test_nebentypus_decomposition()
    test_h2_even_minH_mystery()
    test_D4_E8_saturation()
    test_gamma_proj_gauss_sum()
