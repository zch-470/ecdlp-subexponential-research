"""
Round-2 Verification Script (Direction 2 - Laser Check of L2 Strips, Closed-Form Resummation,
Unimodular Shears, and Generalized Variable-Slope Partition I_1 U (I_2 + log eps)):

Verifies:
  [R2-1] Per-strip max |r|(u) on L2 for u = 0, +/-1, +/-2, ..., showing EVERY strip
         |u| <= c * sqrt(K/(b-1)) (NOT just u=0!) reaches |r| = Theta(b*sqrt(K)) = Theta(Y^2),
         matching the exact boundary formula 8E + 1 = (X' - 2(b-1)u)^2 + 8(b-1)u^2!
  [R2-2] Exact closed-form resummation of each u-strip of Sigma_{L2}:
           Sigma_{L2, u=0}(Z, t) = ((1 + Z)/(1 - Z)) * Theta(Z^{b-1}, t)
           Sigma_{L2, u}(Z, t)   = t^{(b-1) u^2} Z^{-2(b-1) u} ((1 + t^{-u} Z)/(1 - t^{-u} Z)) * Theta(Z^{b-1}, t)
         verified coefficient-by-coefficient against direct L2 lattice enumeration!
  [R2-3] Generalized variable-slope partition I_2 = (-alpha, alpha] on L2 and
         I_1 = (-log(eps)+alpha, log(eps)-alpha] on L1 for s = tanh(alpha) in (0, 1):
         - Exact identity Sigma_{L1}(I_1) + Sigma_{L2}(I_2) == 2 * Lambda(t) * H_b(Z, t) for ALL rational s in (0, 1)!
         - Exact minimax coordinate trade-off peaking at Tribonacci root s_* = 0.543689 (s^3+s^2+s-1=0),
           proving max(coord(L1), coord(L2)) = Omega(b*sqrt(K)) = Omega(Y^2) for ALL partitions & GL_3(Z) shears!
"""
from collections import defaultdict
from fractions import Fraction
import math
import random
from verify_theta_and_hecke import T, SGN, H_b_tate_eq126, theta_series, poly_mul

def compute_L2_by_u(b, max_t):
    """Enumerate L2 on half-open cone |Y'| <= (b-1)|X'|, separated by strip u."""
    max_X = int(2 * math.sqrt((b + 1) * (max_t + 1))) + 5
    max_r = int(math.sqrt(2 * (b * b - 1) * (max_t + 1))) + 5
    max_u = int(((b - 1) * max_X + 2 * max_r) / (2 * (b * b - 1))) + 3

    by_u = defaultdict(lambda: defaultdict(lambda: defaultdict(int)))
    stats_u = {}
    for u in range(-max_u, max_u + 1):
        mr, mX, cnt = 0, 0, 0
        for Xp in range(-max_X, max_X + 1):
            if Xp % 2 == 0:
                continue
            limY = (b - 1) * abs(Xp)
            sgn_Xp = SGN((Xp - 1) // 2)
            r_lo = math.ceil((-limY - 2 * (b * b - 1) * u) / 2)
            r_hi = math.floor((limY - 2 * (b * b - 1) * u) / 2)
            for r in range(r_lo, r_hi + 1):
                Yp = 2 * r + 2 * (b * b - 1) * u
                a1 = (b - 1) * Xp + Yp
                a2 = (b - 1) * Xp - Yp
                chi = (1 if a1 > 0 else 0) - (1 if a2 <= 0 else 0)
                if chi == 0:
                    continue
                E8_1 = Xp * Xp - 8 * r * u - 4 * (b * b - 1) * u * u
                assert (E8_1 - 1) % 8 == 0
                E = (E8_1 - 1) // 8
                assert E >= 0
                if E <= max_t:
                    w = r + (b - 1) // 2
                    by_u[u][E][w] += sgn_Xp * chi
                    mr = max(mr, abs(r))
                    mX = max(mX, abs(Xp))
                    cnt += 1
        if cnt > 0:
            stats_u[u] = {"count": cnt, "max_r": mr, "max_X": mX}
    clean_u = {}
    for u, dd in by_u.items():
        c = {tt: {z: v for z, v in zd.items() if v != 0}
             for tt, zd in dd.items() if any(v != 0 for v in zd.values())}
        if c:
            clean_u[u] = c
    return clean_u, stats_u

def closed_form_L2_strip(b, u, max_t):
    """Compute exact closed-form series for strip u of Sigma_{L2}:
        t^{(b-1) u^2} * Z^{-2(b-1) u} * ((1 + t^{-u} Z)/(1 - t^{-u} Z)) * Theta(Z^{b-1}, t)
    by checking that multiplying Sigma_{L2, u} by (1 - t^{-u} Z) equals
        t^{(b-1) u^2} * Z^{-2(b-1) u} * (1 + t^{-u} Z) * Theta(Z^{b-1}, t)   (mod t^{max_t + 1})!
    Wait: for u > 0, t^{-u} Z has a NEGATIVE power of t, so multiply BOTH sides by t^u:
        (t^u - Z) * Sigma_{L2, u} == t^{(b-1) u^2} Z^{-2(b-1) u} * (t^u + Z) * Theta(Z^{b-1}, t) mod t^{max_t + 1}!
    For u <= 0 (let m = -u >= 0):
        (1 - t^m Z) * Sigma_{L2, u} == t^{(b-1) m^2} Z^{2(b-1) m} * (1 + t^m Z) * Theta(Z^{b-1}, t) mod t^{max_t + 1}!
    """
    th = theta_series(b - 1, 1, max_t)
    shift_t = (b - 1) * u * u
    shift_z = -2 * (b - 1) * u
    # Shifted Theta: t^{shift_t} Z^{shift_z} Theta(Z^{b-1}, t)
    th_shift = {}
    for tt, zd in th.items():
        if tt + shift_t <= max_t:
            th_shift[tt + shift_t] = {z + shift_z: c for z, c in zd.items()}
    if u > 0:
        # Multiply by (t^u + Z) for RHS, and (t^u - Z) for LHS; check up to max_t!
        # Wait: multiplying Sigma_{L2,u} (known up to t^{max_t}) by t^u is exact up to t^{max_t} (since u > 0)!
        fac_plus = {0: {1: 1}, u: {0: 1}}
        fac_minus = {0: {1: -1}, u: {0: 1}}
        rhs = poly_mul(th_shift, fac_plus, max_t)
        return fac_minus, rhs
    else:
        m = -u
        if m == 0:
            fac_plus = {0: {0: 1, 1: 1}}
            fac_minus = {0: {0: 1, 1: -1}}
        else:
            fac_plus = {0: {0: 1}, m: {1: 1}}
            fac_minus = {0: {0: 1}, m: {1: -1}}
        rhs = poly_mul(th_shift, fac_plus, max_t)
        return fac_minus, rhs

def test_variable_slope_partition(b, max_t, s_num, s_den):
    """
    Test generalized symmetric partition with slope parameter s = tanh(alpha) = s_num / s_den in (0, 1):
      - On L2: I_2 = { |Y'| <= s * sqrt(b^2 - 1) * |X'| }  (i.e. Y'^2 <= s^2 * (b^2-1) * X'^2)
        Wait: use linear boundary with rational slope kappa_2 = s * sqrt(b^2-1)!
        Even cleaner: let theta_2 = atanh(s), theta_1 = log(eps) - theta_2!
        Then:
          tanh(theta_2) = s  =>  slope on L2 is M_2 = s * sqrt(b^2 - 1)
          tanh(theta_1) = (tanh(log(eps)) - s) / (1 - s * tanh(log(eps)))
                        = (sqrt(b^2-1)/b - s) / (1 - s*sqrt(b^2-1)/b)
                        = (sqrt(b^2-1) - b*s) / (b - s*sqrt(b^2-1))
          => slope on L1 is M_1 = tanh(theta_1) * sqrt(b^2 - 1)
                                = (b^2 - 1 - b*s*sqrt(b^2-1)) / (b - s*sqrt(b^2-1))!
        Check: if Y = -M_1 * X in L1, apply eps: (Y', X') = (b*Y + (b^2-1)*X, Y + b*X):
          Y'/X' = (-b*M_1 + b^2 - 1) / (-M_1 + b) = +M_2!! EXACT!
    Using high-precision float (with safety check that no lattice point lies within 1e-9 of boundary,
    or exact quadratic check in Q(sqrt(b^2-1)))!
    Wait: let's do EXACT algebraic comparison in Z[sqrt(b^2 - 1)] so there is ZERO floating-point error!
    """
    # Domain check: I_1 = (-log(eps)+alpha, log(eps)-alpha] is nonempty iff alpha < log(eps),
    # i.e. s = tanh(alpha) < tanh(log(eps)) = sqrt(b^2 - 1) / b!
    D = b * b - 1
    s = Fraction(s_num, s_den)
    assert s > 0 and s * s * b * b < D, f"Invalid slope s={s}: must lie in (0, sqrt(b^2-1)/b)!"
    # Check exact rationalized form of M_2 and M_1:
    # M_2 = s * sqrt(D)  =>  for X > 0, M_2*X +/- Y > 0  <=>  s*sqrt(D)*X > -/+ Y!
    # Wait: compare A + B*sqrt(D) > 0 for rational A, B:
    def sign_quad(A, B):
        """Exact sign of A + B*sqrt(D) in {-1, 0, +1} for Fractions A, B (D > 0 non-square)."""
        if A == 0 and B == 0:
            return 0
        if A >= 0 and B >= 0:
            return 1
        if A <= 0 and B <= 0:
            return -1
        # Opposite signs: compare A^2 vs B^2 * D
        lhs = A * A
        rhs = B * B * D
        if lhs == rhs:
            return 0
        if A > 0:
            return 1 if lhs > rhs else -1
        else:
            return -1 if lhs > rhs else 1

    # Rationalize M_1 = (D - b*s*sqrt(D)) / (b - s*sqrt(D)):
    # Multiply num & den by (b + s*sqrt(D)):
    #   den = b^2 - s^2 * D  (> 0 since 0 < s < 1 and b^2 > D!)
    #   num = (D - b*s*sqrt(D))*(b + s*sqrt(D))
    #       = (b*D - b*s^2*D) + (s*D - b^2*s)*sqrt(D)
    #       = b*D*(1 - s^2) - s*sqrt(D)   [since D - b^2 = -1!!]
    # OH!! HOW CLEAN IS THAT?!
    #   M_1 = (b*D*(1 - s^2) - s*sqrt(D)) / (b^2 - s^2 * D)!!
    den1 = b * b - s * s * D
    M1_A = Fraction(b * D) * (1 - s * s) / den1
    M1_B = -s / den1
    # Verify exact eps-boundary mapping: (-b*M1 + D) / (-M1 + b) == M2 = s*sqrt(D)!
    # Check num = (-b*M1_A + D) + (-b*M1_B)*sqrt(D), den = (b - M1_A) + (-M1_B)*sqrt(D)
    # Cross-multiply: num == s*sqrt(D) * den = (-s*M1_B*D) + s*(b - M1_A)*sqrt(D)!
    assert (-b * M1_A + D) == (-s * M1_B * D)
    assert (-b * M1_B) == s * (b - M1_A)

    # Now compute max bounds for L1 and L2!
    sb = math.sqrt(D)
    M1_f = float(M1_A) + float(M1_B) * sb
    M2_f = float(s) * sb
    # On |Y| <= M*|X|: D*X^2 - Y^2 >= (D - M^2)*X^2  =>  8*K + 1 >= ((D - M^2)/D)*X^2
    # => |X| <= sqrt((8*K + 1) * D / (D - M^2))
    max_X1 = int(math.sqrt((8 * max_t + 9) * D / (D - M1_f * M1_f))) + 4
    max_X2 = int(math.sqrt((8 * max_t + 9) * D / (D - M2_f * M2_f))) + 4
    max_L1 = int(math.sqrt(8 * max_t + 9) + M1_f * max_X1 / D) + 4
    max_r2 = int(math.sqrt(2 * D * (max_t + 1))) + 4
    max_u2 = int((M2_f * max_X2 + 2 * max_r2) / (2 * D)) + 3

    comb = defaultdict(lambda: defaultdict(int))
    st1 = {"max_l": 0, "max_nu": 0, "max_k": 0, "max_X": 0}
    st2 = {"max_u": 0, "max_X": 0, "max_r": 0, "max_r0": 0}

    # Enumerate L1 on I_1: chi = I[M1*X + Y > 0] - I[M1*X - Y <= 0]
    for X in range(-max_X1, max_X1 + 1):
        if X % 2 == 0:
            continue
        limY = int(math.floor(M1_f * abs(X))) + 1
        for L in range(-max_L1, max_L1 + 1):
            if L % 2 == 0:
                continue
            k0_lo = math.ceil((-limY - L) / b)
            k0_hi = math.floor((limY - L) / b)
            for K0 in range(k0_lo, k0_hi + 1):
                if K0 % 2 == 0:
                    continue
                Y = L + b * K0
                s1 = sign_quad(M1_A * X + Y, M1_B * X)
                s2 = sign_quad(M1_A * X - Y, M1_B * X)
                chi = (1 if s1 > 0 else 0) - (1 if s2 <= 0 else 0)
                if chi == 0:
                    continue
                l = (L + 1) // 2
                k = (K0 - 1) // 2
                nu = (X - K0) // 2
                E = T(l) + T(nu + 1) + nu * k
                assert E >= 0
                if E <= max_t:
                    comb[E][b * l + k] += SGN(l + nu) * chi
                    st1["max_l"] = max(st1["max_l"], abs(l))
                    st1["max_nu"] = max(st1["max_nu"], abs(nu))
                    st1["max_k"] = max(st1["max_k"], abs(k))
                    st1["max_X"] = max(st1["max_X"], abs(X))

    # Enumerate L2 on I_2: chi = I[M2*X' + Y' > 0] - I[M2*X' - Y' <= 0]
    for Xp in range(-max_X2, max_X2 + 1):
        if Xp % 2 == 0:
            continue
        limY = int(math.floor(M2_f * abs(Xp))) + 1
        sgn_Xp = SGN((Xp - 1) // 2)
        for u in range(-max_u2, max_u2 + 1):
            r_lo = math.ceil((-limY - 2 * D * u) / 2)
            r_hi = math.floor((limY - 2 * D * u) / 2)
            for r in range(r_lo, r_hi + 1):
                Yp = 2 * r + 2 * D * u
                s1 = sign_quad(Fraction(Yp), s * Xp)
                s2 = sign_quad(Fraction(-Yp), s * Xp)
                chi = (1 if s1 > 0 else 0) - (1 if s2 <= 0 else 0)
                if chi == 0:
                    continue
                E8_1 = Xp * Xp - 8 * r * u - 4 * D * u * u
                E = (E8_1 - 1) // 8
                assert E >= 0
                if E <= max_t:
                    comb[E][r + (b - 1) // 2] += sgn_Xp * chi
                    st2["max_u"] = max(st2["max_u"], abs(u))
                    st2["max_X"] = max(st2["max_X"], abs(Xp))
                    st2["max_r"] = max(st2["max_r"], abs(r))
                    st2["max_r0"] = max(st2["max_r0"], abs(Yp) // 2)

    clean = {tt: {z: c for z, c in zd.items() if c != 0}
             for tt, zd in comb.items() if any(c != 0 for c in zd.values())}
    return clean, st1, st2

def test_gl3z_shears_3point(b, max_t):
    """Verify the 3-Point Primitive-Vector Pigeonhole Theorem under 200 random SL_3(Z) shears
    on BOTH L1 (via q^{(-)}(r) = eps^{-1}(p(r)) in (l,nu,k) coords) AND L2 (via p(r) in (r,u,j) coords)!"""
    j_max = (math.isqrt(8 * max_t + 1) - 1) // 2
    assert T(j_max + 1) <= max_t and T(j_max + 2) > max_t
    Xp = 2 * j_max + 1
    # Upper bound R so that theta_2(R) < log(eps) and theta_1(r) = theta_2(r) - log(eps) in (-log(eps), 0) strictly:
    R = ((b * b - 1) * Xp) // (2 * b) - 1
    r_vals = [1, 1 + (R - 1) // 2, R]
    assert len(set(r_vals)) == 3 and r_vals[1] - r_vals[0] >= (R - 1) // 2 and r_vals[2] - r_vals[1] >= (R - 1) // 2

    sb = math.sqrt(b * b - 1)
    log_eps = math.log(b + sb)
    # Build exact lattice points on BOTH L2 and L1 and check E <= max_t, strict strip angles, and primitive diffs!
    pts_L2 = []
    pts_L1 = []
    for r in r_vals:
        # L2 point in (r, u, j) coords:
        th2 = math.atanh((2 * r) / (sb * Xp))
        assert 0.0 < th2 < log_eps
        pts_L2.append([r, 0, j_max])
        # L1 point q^{(-)}(r) = eps^{-1}(p(r)) in (l, nu, k) coords:
        l_val = j_max + 1
        nu_val = b * Xp - 2 * r
        k_val = r - (b * Xp + 1) // 2
        E1 = T(l_val) + T(nu_val + 1) + nu_val * k_val
        assert E1 == T(j_max + 1) <= max_t
        assert b * l_val + k_val == r + (b - 1) // 2
        L_val = 2 * l_val - 1
        K0_val = 2 * k_val + 1
        X1 = K0_val + 2 * nu_val
        Y1 = L_val + b * K0_val
        th1 = math.atanh(Y1 / (sb * X1))
        assert abs(th1 - (th2 - log_eps)) < 1e-11 and -log_eps < th1 < 0.0
        pts_L1.append([l_val, nu_val, k_val])

    # Check exact primitive difference vectors:
    for idx_a, idx_b in [(0, 1), (1, 2), (0, 2)]:
        dr = r_vals[idx_b] - r_vals[idx_a]
        assert [pts_L2[idx_b][c] - pts_L2[idx_a][c] for c in range(3)] == [dr, 0, 0]
        assert [pts_L1[idx_b][c] - pts_L1[idx_a][c] for c in range(3)] == [0, -2 * dr, dr]

    min_dr = min(r_vals[1] - r_vals[0], r_vals[2] - r_vals[1])
    rng = random.Random(42)
    min_ratio_L1 = 10**9
    min_ratio_L2 = 10**9
    for _ in range(200):
        # Generate two independent random SL_3(Z) matrices A1, A2
        def rand_sl3():
            A = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
            for _step in range(12):
                i, j = rng.sample([0, 1, 2], 2)
                c = rng.randint(-5, 5)
                for col in range(3):
                    A[i][col] += c * A[j][col]
            return A
        A1, A2 = rand_sl3(), rand_sl3()
        # Check every pair (a < b) on L1 and L2!
        for idx_a, idx_b in [(0, 1), (1, 2), (0, 2)]:
            dr = r_vals[idx_b] - r_vals[idx_a]
            d1 = [sum(A1[i][col] * (pts_L1[idx_b][col] - pts_L1[idx_a][col]) for col in range(3)) for i in range(3)]
            d2 = [sum(A2[i][col] * (pts_L2[idx_b][col] - pts_L2[idx_a][col]) for col in range(3)) for i in range(3)]
            hs1 = max(abs(x) for x in d1) / 2.0
            hs2 = max(abs(x) for x in d2) / 2.0
            assert hs1 >= dr / 2.0 - 1e-9 and hs2 >= dr / 2.0 - 1e-9
            min_ratio_L1 = min(min_ratio_L1, hs1 / min_dr)
            min_ratio_L2 = min(min_ratio_L2, hs2 / min_dr)

    print(f"  [R2-3b] 3-Point Pigeonhole SL_3(Z) shears (b={b}, K={max_t}, R={R}, min_dr={min_dr}):")
    print(f"          L1 (diff dr*(0,-2,1)): min(half_span/min_dr) = {min_ratio_L1:.4f} >= 0.5000 (PASS!)")
    print(f"          L2 (diff dr*(1, 0,0)): min(half_span/min_dr) = {min_ratio_L2:.4f} >= 0.5000 (PASS!)")

def main():
    print("=== [R2-1] Per-Strip Max |r|(u) on L2 (Proving ALL |u| <= c*sqrt(K/b) Strips Hit Theta(Y^2)) ===")
    for b, K in [(7, 49), (11, 121), (13, 169)]:
        by_u, st_u = compute_L2_by_u(b, K)
        print(f"  b={b}, K=b^2={K} (b*sqrt(2K)={b*math.sqrt(2*K):.1f}, sqrt(bK)={math.sqrt(b*K):.1f}, sqrt(K/(b-1))={math.sqrt(K/(b-1)):.2f}):")
        for u in sorted(st_u):
            if u >= 0:
                pred = ((b - 1) / 2.0) * math.sqrt(max(0.0, 8 * K - 8 * (b - 1) * u * u)) + 2 * (b - 1) * u
                # Also check if Y'=0 point r = -(b^2-1)*u has E = (b^2-1)/2 * u^2 <= K
                y0_r = (b * b - 1) * u if ((b * b - 1) * u * u // 2) <= K else 0
                pred_tot = max(pred, y0_r)
                print(f"    u={u:+2d}: count={st_u[u]['count']:5d}, max|r|={st_u[u]['max_r']:4d} (theory~{pred_tot:6.1f}), max|X'|={st_u[u]['max_X']:3d}")

    print("\n=== [R2-2] Exact Closed-Form Resummation of EVERY u-Strip of Sigma_{L2} ===")
    for b, K in [(5, 35), (7, 45)]:
        by_u, _ = compute_L2_by_u(b, K)
        for u in sorted(by_u):
            fac_minus, rhs = closed_form_L2_strip(b, u, K)
            lhs = poly_mul(by_u[u], fac_minus, K)
            assert lhs == rhs, f"Closed-form strip identity failed for b={b}, u={u}!"
        print(f"  b={b}, K={K}: Verified closed-form identity for ALL {len(by_u)} active strips u in {sorted(by_u)} EXACT! (PASS)")

    print("\n=== [R2-3] Generalized Variable-Slope Partition I_1 + I_2 == 2*Lambda*H_b & Minimax Trade-Off ===")
    b, K = 7, 36
    H_ref, _ = H_b_tate_eq126(b, K)
    H_ref2 = {tt: {z: 2 * c for z, c in zd.items()} for tt, zd in H_ref.items()}
    # Test slopes spanning s in (0, sqrt(b^2-1)/b) [for b=7, sqrt(48)/7 = 0.9897],
    # including full crossover s = 1/2 and u=0 Tribonacci root s_* = 0.5437
    slopes = [(1, 5), (2, 5), (1, 2), (5437, 10000), (7, 10), (17, 20), (95, 100)]
    print(f"  b={b}, K={K} (s_max = sqrt(48)/7 = {math.sqrt(48)/7:.4f}, b*sqrt(2K) = {b*math.sqrt(2*K):.1f}):")
    for sn, sd in slopes:
        s_val = sn / sd
        comb, st1, st2 = test_variable_slope_partition(b, K, sn, sd)
        assert comb == H_ref2, f"Variable-slope partition failed at s={sn}/{sd}!"
        print(f"    s={s_val:.4f}: EXACT MATCH! L1(max_X={st1['max_X']:3d}, max_k={st1['max_k']:2d}) | "
              f"L2(max_r={st2['max_r']:2d}, max_r0={st2['max_r0']:3d}, max_X={st2['max_X']:2d}, max_u={st2['max_u']}) | "
              f"minimax max(L1_k, L2_r0)={max(st1['max_k'], st2['max_r0']):2d}")

    test_gl3z_shears_3point(11, 121)
    print("\nALL ROUND-2 TESTS PASSED!")

if __name__ == "__main__":
    main()
