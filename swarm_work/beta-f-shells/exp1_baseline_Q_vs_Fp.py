#!/usr/bin/env python3
"""
Experiment 1: Baseline radial shells (shells.tex Lemma 4.1 & Example 1)
over Q (large prime) vs small primes p, plus exact minimal table length min_H
and exact rank of the theta matrix (a_j(z)) over Q and F_p.
"""

from math import isqrt
from fractions import Fraction


def compute_1d_theta(B, A, max_H, q_func=None):
    """
    Compute a_j(z) = #{(v,w) in Z^2 : v + A*w == z (mod B), q(v,w) == j}
    for 0 <= z < B, 0 <= j <= max_H.
    Default q(v,w) = v^2 + w^2.
    """
    if q_func is None:
        lim = isqrt(max_H)
        res = [[0] * (max_H + 1) for _ in range(B)]
        for v in range(-lim, lim + 1):
            v2 = v * v
            for w in range(-lim, lim + 1):
                j = v2 + w * w
                if j <= max_H:
                    z = (v + A * w) % B
                    res[z][j] += 1
        return res
    else:
        return q_func(B, A, max_H)


def check_example1():
    print("=== Checking shells.tex Example 1 (A=2, B=5, h=2, H=66) ===")
    B, A, max_H = 5, 2, 66
    P1 = compute_1d_theta(B, A, max_H)
    # Convolve for h=2
    for z1 in range(B):
        for z2 in range(B):
            a0 = P1[z1][0] * P1[z2][0]
            a2 = sum(P1[z1][i] * P1[z2][2 - i] for i in range(3))
            a66 = sum(P1[z1][i] * P1[z2][66 - i] for i in range(67))
            val = Fraction(1) * a0 + Fraction(-15) * a2 + Fraction(1, 3) * a66
            if z1 == 0 and z2 == 0:
                print(f"  z=(0,0): a0={a0}, a1={sum(P1[z1][i]*P1[z2][1-i] for i in range(2))}, a2={a2}, a66={a66}, sum={val}")
            elif z1 == 0 and z2 == 1:
                print(f"  z=(0,1): a0={a0}, a1={sum(P1[z1][i]*P1[z2][1-i] for i in range(2))}, a2={a2}, a66={a66}, sum={val}")
            elif z1 == 1 and z2 == 1:
                print(f"  z=(1,1): a0={a0}, a1={sum(P1[z1][i]*P1[z2][1-i] for i in range(2))}, a2={a2}, a66={a66}, sum={val}")
            assert val == 1, f"Failed at z=({z1},{z2}): a0={a0}, a2={a2}, a66={a66}, val={val}"
    print("  Example 1 check (with standard v^2+w^2): ALL 25 residues give 1!")


def min_H_mod_p(rows_1d, h, max_H, mod):
    """
    Find minimal H <= max_H such that sum_{j=0}^H c_j a_j(z) = 1 (mod mod)
    for all z in (Z/B)^h, where rows_1d is the set of distinct 1D theta vectors.
    Uses incremental basis reduction modulo prime `mod`.
    """
    def reduce_insert(basis, vec):
        v = list(vec)
        for pidx, bvec in basis:
            if v[pidx]:
                f = v[pidx]
                for i in range(pidx, len(v)):
                    if bvec[i]:
                        v[i] = (v[i] - f * bvec[i]) % mod
        pidx = next((i for i, x in enumerate(v) if x != 0), -1)
        if pidx != -1:
            inv = pow(v[pidx], mod - 2, mod)
            v = [(x * inv) % mod for x in v]
            basis.append((pidx, v))
            return True
        return False

    cur = [([1] + [0] * max_H, 1)]
    for stage in range(h):
        basis = []
        nxt = []
        for poly, cv in cur:
            for r in rows_1d:
                conv = [0] * (max_H + 1)
                for i, ci in enumerate(poly):
                    if ci:
                        for j in range(max_H + 1 - i):
                            if r[j]:
                                conv[i + j] = (conv[i + j] + ci * r[j]) % mod
                if reduce_insert(basis, conv + [cv]):
                    nxt.append((conv, cv))
        cur = nxt

    nrows = len(cur)
    # Check consistency first (does (0,...,0,1) lie in span? i.e., last pivot is at max_H+1)
    # Now add columns H = 0, 1, ..., max_H until all-ones vector is in column span!
    cbasis = []
    for H in range(max_H + 1):
        col = [cur[i][0][H] for i in range(nrows)]
        reduce_insert(cbasis, col)
        rem = [1] * nrows
        for pidx, bvec in cbasis:
            if rem[pidx]:
                f = rem[pidx]
                for i in range(pidx, nrows):
                    if bvec[i]:
                        rem[i] = (rem[i] - f * bvec[i]) % mod
        if all(x == 0 for x in rem):
            return H, nrows
    return None, nrows


def test_baseline_Q_vs_Fp():
    print("\n=== Baseline min_H over Q (mod 1000000007) vs small primes p ===")
    configs = [
        (2, 5, [1, 2, 3, 4], 40),
        (4, 17, [1, 2, 3, 4], 120),
        (6, 37, [1, 2, 3], 250),
    ]
    primes = [1000000007, 2, 3, 5, 7, 11, 13, 17, 37, 101]
    for A, B, hs, max_H in configs:
        P1 = compute_1d_theta(B, A, max_H)
        unique_rows = sorted(list({tuple(r) for r in P1}))
        print(f"\nA={A}, B={B} (unique 1D orbits={len(unique_rows)}):")
        for h in hs:
            res_str = []
            for p in primes:
                mh, dim = min_H_mod_p(unique_rows, h, max_H, p)
                label = "Q" if p == 1000000007 else f"F_{p}"
                res_str.append(f"{label}:(H={mh},d={dim})")
            print(f"  h={h}: " + ", ".join(res_str[:5]))
            print(f"       " + ", ".join(res_str[5:]))


if __name__ == "__main__":
    check_example1()
    test_baseline_Q_vs_Fp()
