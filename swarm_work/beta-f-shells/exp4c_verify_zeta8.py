#!/usr/bin/env python3
"""
Experiment 4C: Confirm that Z[zeta_8] (4-var single Q1+Q2 with u^4 = -1 mod B)
exhibits exact weight-vs-index cancellation at large h and larger B (B=17 h=3..14, B=41 h=2..5).
"""

from math import isqrt

MOD = 1000000007


def test_zeta8():
    # B=17: 2^4 = 16 = -1 mod 17, 1^2+2^2+4^2+8^2 = 85 = 5*17 == 0 mod 17!
    # B=41: find u with u^4 == -1 mod 41: 3^4=81=-1 mod 41!
    # Check 1 + 3^2 + 9^2 + 27^2 = 1 + 9 + 81 + 729 = 820 = 20 * 41 == 0 mod 41!
    # Also compare with Gaussian Z[i] on B=41: 9^2 + 1 = 82 = 2*41!
    for (B, A_g, u_8, hs, max_H) in [
        (17, 4, 2, [3, 4, 5, 6, 8, 10, 12], 220),
        (41, 9, 3, [2, 3, 4], 320),
    ]:
        assert (A_g * A_g + 1) % B == 0
        assert (pow(u_8, 4, B) + 1) % B == 0
        coeffs8 = [pow(u_8, j, B) for j in range(4)]
        assert sum(c * c for c in coeffs8) % B == 0

        # Gaussian 1D
        lim = isqrt(max_H) + 1
        Pg = [[0] * (max_H + 1) for _ in range(B)]
        for v in range(-lim, lim + 1):
            for w in range(-lim, lim + 1):
                j = v * v + w * w
                if j <= max_H:
                    Pg[(v + A_g * w) % B][j] = (Pg[(v + A_g * w) % B][j] + 1) % MOD
        ug = list({tuple(r) for r in Pg})

        # Z[zeta_8] 1D: convolve Pg with u_8-scaled Pg!
        # Wait: (v1 + u^2 v2) + u (v3 + u^2 v4) == v1 + u v3 + u^2 v2 + u^3 v4 (mod B)!
        # Note A_g == +- u^2 mod B! Let's use u^2 directly:
        A8 = (u_8 * u_8) % B
        P2 = [[0] * (max_H + 1) for _ in range(B)]
        for v in range(-lim, lim + 1):
            for w in range(-lim, lim + 1):
                j = v * v + w * w
                if j <= max_H:
                    P2[(v + A8 * w) % B][j] = (P2[(v + A8 * w) % B][j] + 1) % MOD
        inv_u = pow(u_8, -1, B)
        P8 = [[0] * (max_H + 1) for _ in range(B)]
        for z in range(B):
            row = P8[z]
            for z1 in range(B):
                z2 = ((z - z1) * inv_u) % B
                p1, p2 = P2[z1], P2[z2]
                for i, c1 in enumerate(p1):
                    if c1:
                        for j in range(max_H + 1 - i):
                            if p2[j]:
                                row[i + j] = (row[i + j] + c1 * p2[j]) % MOD
        u8 = list({tuple(r) for r in P8})
        print(f"\n=== B={B}: Z[i] 1D orbits={len(ug)}, Z[zeta_8] 1D orbits={len(u8)} ===")

        def run_series(rows_1d, max_h_val):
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
            out = {}
            for hh in range(1, max_h_val + 1):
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
                if hh in hs:
                    nr = len(cur)
                    cb = []
                    mh = None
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
                            mh = H
                            break
                    out[hh] = (mh, nr)
            return out

        og = run_series(ug, max(hs))
        o8 = run_series(u8, max(hs))
        for hh in hs:
            mg, dg = og[hh]
            m8, d8 = o8[hh]
            # theoretical max orbits C(len(u8)+hh-1, hh)
            from math import comb
            max_o8 = comb(len(u8) + hh - 1, hh)
            print(f"  h={hh:2d}: Z[i](H={mg}, dim={dg}) | Z[zeta_8](H={m8}, dim={d8}, max_orbits={max_o8})")


if __name__ == "__main__":
    test_zeta8()
