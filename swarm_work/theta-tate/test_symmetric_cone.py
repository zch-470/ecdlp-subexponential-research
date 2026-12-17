"""
CRITICAL TEST: Does the boosted/symmetric Hecke cone
    |Y_var| <= (b - 1) * X
with X = 2*(k + nu) + 1, Y_var = 2*(l + b*k) + b - 1 = L + b*K_0,
give the EXACT series Lambda(t) * H_b(Z, t) with:
  - E >= 0 everywhere on the support,
  - max |l| ~ sqrt(2K),
  - max |nu|, max |k| ~ O(sqrt(b*K)) = O(Y^{3/2}) instead of O(K) = O(Y^2) ?!

Let's test BOTH the naive centered cone |Y_var| <= (b-1)*X AND shifted vertex versions
to check exact equality with H_b_tate_eq126(b, max_t)!
"""
from collections import defaultdict
import math
from test_theta_expansions import H_b_tate_eq126, T, SGN

def test_symmetric_cone(b, max_t):
    H_ref = H_b_tate_eq126(b, max_t)
    # In our cone:
    # X = 2*(k + nu) + 1 (odd integer)
    # Y_var = L + b*K_0 = (2l - 1) + b*(2k + 1)
    # E = T_l + T_{nu+1} + nu*k = (L^2 + X^2 - K_0^2 - 1) / 8
    # Note: 8*E + 1 = ((b*L + K_0)^2 + (b^2-1)*X^2 - Y_var^2) / (b^2 - 1)
    # Let's test sign function:
    #   chi_sym = I[ (b-1)*X + Y_var > 0 ] - I[ (b-1)*X - Y_var <= 0 ]
    # WAIT: What if X < 0?
    #   If X > 0 and |Y_var| < (b-1)*X: first is 1, second is 0 => chi_sym = +1.
    #   If X < 0 and |Y_var| < -(b-1)*X = (b-1)*|X|:
    #       (b-1)*X + Y_var < 0 (first = 0), (b-1)*X - Y_var < 0 (second = 1) => chi_sym = -1!
    #   If |Y_var| > (b-1)*|X|:
    #       if Y_var > (b-1)|X|: first = 1, second = 1 => chi_sym = 0!
    #       if Y_var < -(b-1)|X|: first = 0, second = 0 => chi_sym = 0!
    # WAIT: Let's check ALL 4 boundary conventions (strict/nonstrict on the two half-lines)!
    max_X = int(2 * math.sqrt((b + 1) * (max_t + 1))) + 5
    max_L = int(math.sqrt(8 * (max_t + 1)) + 2 * math.sqrt((max_t + 1) / b)) + 5

    for mode in ["gt_le", "ge_lt", "gt_lt", "ge_le", "half_boundary"]:
        res = defaultdict(lambda: defaultdict(int))
        max_abs_l = 0
        max_abs_nu = 0
        max_abs_k = 0
        min_E = 10**9
        # Enumerate all (X, K0, L) in the cone with E <= max_t!
        # Wait: since X = 2(k+nu)+1 is odd, K0 = 2k+1 is odd, L = 2l-1 is odd,
        # and |Y_var| = |L + b*K0| <= (b-1)*|X|,
        # we can loop over odd X with |X| <= max_X, odd L with |L| <= max_L,
        # and odd K0 with |L + b*K0| <= (b-1)*|X|!
        for X in range(-max_X, max_X + 1):
            if X % 2 == 0:
                continue
            limY = (b - 1) * abs(X)
            for L in range(-max_L, max_L + 1):
                if L % 2 == 0:
                    continue
                # -limY <= L + b*K0 <= limY
                k0_lo = math.ceil((-limY - L) / b)
                k0_hi = math.floor((limY - L) / b)
                for K0 in range(k0_lo, k0_hi + 1):
                    if K0 % 2 == 0:
                        continue
                    Y_var = L + b * K0
                    # Compute chi according to mode:
                    a1 = (b - 1) * X + Y_var
                    a2 = (b - 1) * X - Y_var
                    if mode == "gt_le":
                        chi = (1 if a1 > 0 else 0) - (1 if a2 <= 0 else 0)
                    elif mode == "ge_lt":
                        chi = (1 if a1 >= 0 else 0) - (1 if a2 < 0 else 0)
                    elif mode == "gt_lt":
                        chi = (1 if a1 > 0 else 0) - (1 if a2 < 0 else 0)
                    elif mode == "ge_le":
                        chi = (1 if a1 >= 0 else 0) - (1 if a2 <= 0 else 0)
                    elif mode == "half_boundary":
                        s1 = 1 if a1 > 0 else (-1 if a1 < 0 else 0)
                        s2 = 1 if a2 > 0 else (-1 if a2 < 0 else 0)
                        chi = (s1 + s2) / 2.0
                    if chi == 0:
                        continue
                    # Recover l, k, nu:
                    l = (L + 1) // 2
                    k = (K0 - 1) // 2
                    nu = (X - K0) // 2
                    E = T(l) + T(nu + 1) + nu * k
                    if E < min_E:
                        min_E = E
                    if E <= max_t:
                        w = b * l + k
                        val = SGN(l + nu) * chi
                        res[E][w] += val
                        max_abs_l = max(max_abs_l, abs(l))
                        max_abs_nu = max(max_abs_nu, abs(nu))
                        max_abs_k = max(max_abs_k, abs(k))
        clean = {tt: {z: c for z, c in zd.items() if c != 0} for tt, zd in res.items() if any(c != 0 for c in zd.values())}
        ok = (clean == H_ref)
        print(f"b={b}, K={max_t}, mode={mode:13s}: MATCH={ok} | min_E={min_E}, max|l|={max_abs_l}, max|nu|={max_abs_nu}, max|k|={max_abs_k}")
        if not ok and mode in ["gt_le", "ge_lt", "half_boundary"]:
            # Show first few differences!
            diffs = []
            for tt in range(min(5, max_t + 1)):
                d1 = clean.get(tt, {})
                d2 = H_ref.get(tt, {})
                for z in sorted(set(d1) | set(d2)):
                    if d1.get(z, 0) != d2.get(z, 0):
                        diffs.append((tt, z, d1.get(z, 0), d2.get(z, 0)))
            print(f"    Sample diffs (t, z, got, ref): {diffs[:10]}")

if __name__ == "__main__":
    for b, max_t in [(3, 20), (5, 25), (7, 20)]:
        test_symmetric_cone(b, max_t)
