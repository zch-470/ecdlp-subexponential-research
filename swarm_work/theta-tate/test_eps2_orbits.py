"""
Exploration script 5:
1. Compute S_{eps^2}(c) for various c (symmetric [-log(eps), +log(eps)], asymmetric [0, 2*log(eps)], etc.)
   and compare against 2 * Lambda(t) * H_b(Z, t) (and against Lambda(t) * H_b(Z, t))!
2. Inspect the EXACT orbits of eps^2 AND eps^1 AND reflections on the set of solutions
   to 4D = (b^2-1)*X^2 - Y^2 for each residue class mu mod (b^2 - 1)!
   Specifically: WHY did tate.tex get away with width log(eps) ([0, log(eps)]) instead of 2*log(eps),
   and can we shift THAT width-log(eps) domain to [-1/2*log(eps), +1/2*log(eps)]?!
"""
from collections import defaultdict
import math
from test_theta_expansions import H_b_tate_eq126, T, SGN

def test_eps2_sum(b, max_t):
    H_ref = H_b_tate_eq126(b, max_t)
    # Test symmetric eps^2 fundamental domain: |Y| <= ((b^2 - 1)/b) * X  <=>  |b*Y| <= (b^2 - 1)*X
    # Wait: on |b*Y| <= (b^2 - 1)*|X|:
    #   (b^2 - 1)*X^2 - Y^2 >= ((b^2-1)/b^2) * X^2
    #   8*E + 1 >= X^2 / b^2  =>  |X| <= b * sqrt(8*max_t + 1)
    #   |b*L + K0| <= sqrt(8*(b^2-1)*(max_t + 1))
    #   |L| <= sqrt(8*(max_t+1)) * 2
    max_X = int(b * math.sqrt(8 * max_t + 9)) + 5
    max_L = int(math.sqrt(8 * max_t + 9) * 2) + 5

    res = defaultdict(lambda: defaultdict(int))
    for X in range(-max_X, max_X + 1):
        if X % 2 == 0:
            continue
        limY = ((b * b - 1) * abs(X)) // b + 1
        for L in range(-max_L, max_L + 1):
            if L % 2 == 0:
                continue
            k0_lo = math.ceil((-limY - L) / b)
            k0_hi = math.floor((limY - L) / b)
            for K0 in range(k0_lo, k0_hi + 1):
                if K0 % 2 == 0:
                    continue
                Y = L + b * K0
                # Cone: (b^2 - 1)*X + b*Y > 0 and (b^2 - 1)*X - b*Y >= 0 (wait: check both half-lines!)
                # Sign function: I[(b^2-1)*X + b*Y > 0] - I[(b^2-1)*X - b*Y <= 0]
                a1 = (b * b - 1) * X + b * Y
                a2 = (b * b - 1) * X - b * Y
                chi = (1 if a1 > 0 else 0) - (1 if a2 <= 0 else 0)
                if chi == 0:
                    continue
                l = (L + 1) // 2
                k = (K0 - 1) // 2
                nu = (X - K0) // 2
                E = T(l) + T(nu + 1) + nu * k
                if E <= max_t:
                    res[E][b * l + k] += SGN(l + nu) * chi
    clean = {tt: {z: c for z, c in zd.items() if c != 0} for tt, zd in res.items() if any(c != 0 for c in zd.values())}
    H_ref2 = {tt: {z: 2 * c for z, c in zd.items()} for tt, zd in H_ref.items()}
    print(f"b={b}, K={max_t}: S_{{eps^2}} == 2 * H_ref? {clean == H_ref2} | == H_ref? {clean == H_ref}")
    if clean != H_ref2:
        for tt in range(min(4, max_t + 1)):
            d1, d2 = clean.get(tt, {}), H_ref2.get(tt, {})
            diffs = [(z, d1.get(z, 0), d2.get(z, 0)) for z in sorted(set(d1) | set(d2)) if d1.get(z, 0) != d2.get(z, 0)]
            if diffs:
                print(f"  t={tt} diffs vs 2*H_ref: {diffs[:10]}")

def inspect_orbits(b, max_t=6):
    """For each (E, w) in H_ref, list ALL lattice points (l, nu, k) with |X| <= 200 giving that (E, w),
    their (X, Y), hyperbolic angle atanh(Y / (sqrt(b^2-1)*X)), and sign (-1)^(l+nu),
    and see WHICH points are in tate.tex's cone vs symmetric cone!"""
    print(f"\n=== Orbit inspection for b = {b} ===")
    sb = math.sqrt(b * b - 1)
    log_eps = math.log(b + sb)
    for w in range(b):
        # Look at E = 0 and E = 1
        for target_E in [0, 1]:
            pts = []
            for X in range(-80, 81, 2):
                pass
            for X in range(-81, 82, 2):
                # 4D = (b^2-1)*X^2 - Y^2
                # r = w - (b-1)/2; 2r = 2w - b + 1
                r2 = 2 * w - (b - 1)
                # 4D = (b^2-1)*(8*E + 1) - (2r)^2
                D4 = (b * b - 1) * (8 * target_E + 1) - r2 * r2
                Y2 = (b * b - 1) * X * X - D4
                if Y2 < 0:
                    continue
                Y_abs = math.isqrt(Y2)
                if Y_abs * Y_abs != Y2:
                    continue
                for Y in ([0] if Y_abs == 0 else [-Y_abs, Y_abs]):
                    # Check (b^2-1)*L = b*(2r) - Y and (b^2-1)*K0 = b*Y - 2r
                    if (b * r2 - Y) % (b * b - 1) != 0:
                        continue
                    L = (b * r2 - Y) // (b * b - 1)
                    K0 = (b * Y - r2) // (b * b - 1)
                    if L % 2 == 0 or K0 % 2 == 0:
                        continue
                    l = (L + 1) // 2
                    k = (K0 - 1) // 2
                    nu = (X - K0) // 2
                    assert T(l) + T(nu + 1) + nu * k == target_E
                    assert b * l + k == w
                    sgn = SGN(l + nu)
                    chi_tate = (1 if nu >= 0 else 0) - (1 if k < 0 else 0)
                    # hyperbolic angle (in units of log_eps), with sign of X noted:
                    theta = math.atanh(Y / (sb * abs(X))) / log_eps
                    pts.append((X, Y, l, nu, k, sgn, chi_tate, round(theta, 4)))
            if target_E == 0 or w <= 2:
                print(f"  E={target_E}, w={w} (r={w-(b-1)//2}):")
                for p in sorted(pts, key=lambda x: (1 if x[0] > 0 else 0, x[7])):
                    X, Y, l, nu, k, sgn, ct, th = p
                    print(f"    X={X:4d}, Y={Y:5d} | (l,nu,k)=({l:3d},{nu:3d},{k:3d}) | sgn={sgn:+d} | chi_tate={ct:+d} | theta/log(eps)={th:+.4f}")

if __name__ == "__main__":
    for b in [3, 5]:
        test_eps2_sum(b, 15)
    inspect_orbits(5)
