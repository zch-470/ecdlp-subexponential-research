#!/usr/bin/env python3
"""
Experiment 4D: Watch Z[zeta_8] on B=17 saturate past max_orbits = C(h+2, 2)
into linear-in-h modular form growth (h = 16..38) and compare slope to Z[i]!
Uses exact int64 numpy.convolve mod 10007 (max sum <= 700 * 10007^2 < 10^11 << 2^63).
"""

from math import isqrt, comb
import numpy as np

MOD = 10007


def run():
    B, A_g, u_8 = 17, 4, 2
    max_H = 680
    lim = isqrt(max_H) + 1
    P2 = np.zeros((B, max_H + 1), dtype=np.int64)
    for v in range(-lim, lim + 1):
        v2 = v * v
        for w in range(-lim, lim + 1):
            j = v2 + w * w
            if j <= max_H:
                P2[(v + A_g * w) % B, j] += 1
    P2 %= MOD

    inv_u = pow(u_8, -1, B)
    reps8 = [0, 1, 3]
    u8 = []
    for z in reps8:
        row = np.zeros(max_H + 1, dtype=np.int64)
        for z1 in range(B):
            z2 = ((z - z1) * inv_u) % B
            row += np.convolve(P2[z1], P2[z2])[:max_H + 1]
        u8.append(row % MOD)

    def pmul(a, b):
        return np.convolve(a, b)[:max_H + 1] % MOD

    max_h = 38
    pows = [[None] * (max_h + 1) for _ in range(3)]
    for r in range(3):
        p = np.zeros(max_H + 1, dtype=np.int64)
        p[0] = 1
        pows[r][0] = p
        for k in range(1, max_h + 1):
            pows[r][k] = pmul(pows[r][k - 1], u8[r])

    def rank_mod(mat):
        M = mat.copy()
        rows, cols = M.shape
        r = 0
        for c in range(cols):
            if r >= rows:
                break
            piv = -1
            for i in range(r, rows):
                if M[i, c] != 0:
                    piv = i
                    break
            if piv == -1:
                continue
            if piv != r:
                M[[r, piv]] = M[[piv, r]]
            inv = pow(int(M[r, c]), MOD - 2, MOD)
            M[r] = (M[r] * inv) % MOD
            # Eliminate below
            nz = np.nonzero(M[r + 1:, c])[0] + (r + 1)
            if len(nz):
                factors = M[nz, c:c + 1]
                M[nz, c:] = (M[nz, c:] - factors * M[r:r + 1, c:]) % MOD
            r += 1
        return r

    print("B=17, Z[zeta_8] (rank 4, order-8 isometry, weight=2h) vs Z[i] (slope 16/h):")
    prev_d = None
    prev_h = None
    for h in [12, 16, 20, 24, 28, 30, 32, 34, 36, 38]:
        vecs = []
        for a in range(h + 1):
            pa = pows[0][a]
            for b in range(h - a + 1):
                c = h - a - b
                vecs.append(pmul(pmul(pa, pows[1][b]), pows[2][c]))
        mat = np.vstack(vecs)
        d = rank_mod(mat)
        slope_str = f"delta_d/delta_h={(d - prev_d)/(h - prev_h):.2f}" if prev_d is not None else ""
        print(f"  h={h:2d}: max_orbits={comb(h+2, 2):3d}, dim(S_h)={d:3d}, dim/h={d/h:.2f} {slope_str}")
        prev_d, prev_h = d, h


if __name__ == "__main__":
    run()
