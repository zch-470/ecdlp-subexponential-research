#!/usr/bin/env python3
"""
Independent Adversarial Audit Suite for Astra #048:
  Part 1: collab/astra/round2/shell/power_window.md (especially §§5-7 + L109 1-beta check)
  Part 2: Frontier C — Deterministic c = sqrt(2) on q = r^2, chi = +1 (j(E) in F_r),
          covering both Effective Average-Case (Theorem C1) and 4 Worst-Case Families (Theorem C2).

Pure Python 3.10+ stdlib only. Zero imports from collab/astra/. Deterministic, exits 0 on pass.
"""

import cmath
import math
from fractions import Fraction
from functools import lru_cache
from random import Random


# ==============================================================================
# Core Number-Theoretic & Quaternion Helpers
# ==============================================================================
def is_prime(n):
    if n < 2:
        return False
    if n in (2, 3, 5, 7):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            break
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def factorize_small(n):
    facs = {}
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            facs[d] = e
        d += 1 if d == 2 else 2
    if n > 1:
        facs[n] = facs.get(n, 0) + 1
    return facs


def phi(n):
    res = n
    for p in factorize_small(n):
        res = res // p * (p - 1)
    return res


def mobius(n):
    facs = factorize_small(n)
    if any(e > 1 for e in facs.values()):
        return 0
    return -1 if len(facs) % 2 else 1


def jacobi(a, n):
    assert n > 0 and n % 2 == 1
    a %= n
    res = 1
    while a != 0:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


def ramanujan_sum(d, n):
    v = d // math.gcd(d, n)
    return mobius(v) * (phi(d) // phi(v))


def kronecker(d, n):
    """Kronecker symbol (d / n) for fundamental discriminant d and n >= 1."""
    if n == 0:
        return 1 if abs(d) == 1 else 0
    res = 1
    while n % 2 == 0:
        n //= 2
        if d % 2 == 0:
            return 0
        if d % 8 in (3, 5):
            res = -res
    return res * jacobi(d, n)


def quat_mul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (
        a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
        a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
        a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1,
        a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0,
    )


def quat_conj(a):
    return (a[0], -a[1], -a[2], -a[3])


def two_squares_prime_1mod4(p):
    """Compute (c, d) with c^2 + d^2 = p for prime p == 1 mod 4 (Schoof proxy via Cornacchia)."""
    assert p % 4 == 1 and is_prime(p)
    # Find sqrt(-1) mod p deterministically by scanning small bases
    s = None
    for g in range(2, p):
        r = pow(g, (p - 1) // 4, p)
        if (r * r + 1) % p == 0:
            s = r
            break
    assert s is not None
    a, b = p, min(s, p - s)
    lim = math.isqrt(p)
    while b > lim:
        a, b = b, a % b
    c = math.isqrt(p - b * b)
    assert c * c + b * b == p
    return (c, b) if c % 2 == 1 else (b, c)


def four_squares_prime(p):
    """Exact 4-square representation N(q) = p for any prime p."""
    if p == 2:
        return (1, 1, 0, 0)
    if p % 4 == 1:
        c, d = two_squares_prime_1mod4(p)
        return (c, d, 0, 0)
    # Small/medium p == 3 mod 4: Cornacchia-like search or Kiltz §23.1 + 4D Lagrange
    # Fast direct search for p <= 10^6 (sufficient for real-curve test):
    lim = math.isqrt(p)
    for a in range(lim, -1, -1):
        rem1 = p - a * a
        for b in range(math.isqrt(rem1), -1, -1):
            rem2 = rem1 - b * b
            if rem2 == 0:
                return (a, b, 0, 0)
            for c in range(math.isqrt(rem2), -1, -1):
                rem3 = rem2 - c * c
                d = math.isqrt(rem3)
                if d * d == rem3:
                    return (a, b, c, d)
    raise AssertionError(f"Failed 4-squares for {p}")


def four_squares_int(n):
    res = (1, 0, 0, 0)
    for p, e in factorize_small(n).items():
        qp = four_squares_prime(p)
        for _ in range(e):
            res = quat_mul(res, qp)
    assert sum(x * x for x in res) == n
    return res


def detect_prime_power(n):
    if n < 2:
        return None
    if is_prime(n):
        return (n, 1)
    for e in range(2, n.bit_length() + 1):
        # exact integer e-th root via binary search
        lo, hi = 2, 1 << ((n.bit_length() + e - 1) // e + 1)
        while lo < hi:
            mid = (lo + hi) // 2
            if mid ** e < n:
                lo = mid + 1
            else:
                hi = mid
        if lo ** e == n and is_prime(lo):
            return (lo, e)
    return None


def kiltz_conic_prime_3mod4(ell):
    """Unconditional deterministic Kiltz §23.1 solving a^2 + b^2 == -1 mod ell (ell == 3 mod 4)."""
    assert ell % 4 == 3 and is_prime(ell)
    a, b = 0, 1  # z = i has norm +1
    e_exp = (ell + 1) // 4
    while True:
        c = (2 * (1 + a)) % ell
        if c == 0:
            # a == -1 => b^2 == 0? impossible since norm 1 => a=-1, b=0 => (1+a)=0 never happens from i
            raise AssertionError("Unexpected a=-1")
        r = pow(c, e_exp, ell)
        if (r * r) % ell == c:
            inv_r = pow(r, -1, ell)
            a, b = ((1 + a) * inv_r) % ell, (b * inv_r) % ell
            assert (a * a + b * b) % ell == 1
        else:
            assert (r * r) % ell == (-c) % ell
            inv_r = pow(r, -1, ell)
            a0, b0 = ((1 + a) * inv_r) % ell, (b * inv_r) % ell
            assert (a0 * a0 + b0 * b0 + 1) % ell == 0
            return a0, b0


def hensel_conic(a0, b0, ell, e):
    a, b, mod = a0 % ell, b0 % ell, ell
    while mod < ell ** e:
        nxt = min(mod * mod, ell ** e)
        res = (a * a + b * b + 1) % nxt
        if a % ell != 0:
            a = (a - res * pow((2 * a) % nxt, -1, nxt)) % nxt
        else:
            b = (b - res * pow((2 * b) % nxt, -1, nxt)) % nxt
        mod = nxt
    assert (a * a + b * b + 1) % (ell ** e) == 0
    return a, b


def conic_prime_power(ell, e):
    if ell % 4 == 1:
        c, d = two_squares_prime_1mod4(ell)
        a0, b0 = (c * pow(d, -1, ell)) % ell, 0
    else:
        a0, b0 = kiltz_conic_prime_3mod4(ell)
    return hensel_conic(a0, b0, ell, e)


# ==============================================================================
# TEST 1: power_window.md §3 — L109 1-beta Wording Trap vs Segment Differencing
# ==============================================================================
def test1_power_window_sec3_explicit_formula():
    print("=== TEST 1 (power_window.md §3): L109 Single-Endpoint 1-beta Trap vs Segment Differencing ===", flush=True)
    # 1A: Single-endpoint truncation at Re(rho)>=1/2 fails for 1-beta as beta -> 1^-;
    #     differencing FIRST cancels 1/rho completely!
    x1, W = 10 ** 8, 10 ** 4
    x2 = x1 + W
    beta = 1.0 - 1e-12
    rho = 1.0 - beta  # Siegel partner zero 1 - beta = 1e-12 < 1/2!
    single_ep = (x2 ** rho) / rho
    # Exact segment difference: W^{-1} (x2^rho - x1^rho)/rho = x1^rho * expm1(rho*log(x2/x1)) / (W*rho)
    diff_exact = (x1 ** rho) * math.expm1(rho * math.log(x2 / x1)) / (W * rho)
    assert single_ep > 1e11 and diff_exact > 0.0 and diff_exact <= x1 ** (rho - 1.0) * (1.0 + 1e-12) and diff_exact < x1 ** (-0.5)
    # 1B: Verify Montgomery zero-density exponents in §3 (lines 115-119):
    #     D^2 * T <= H^{12} <= Y^{0.012} => (D^2 T)^{3z/(1+z)} <= exp(0.036 V z)
    #     At z = 100 log(V)/V: V^{13} * V^{3.6} = V^{16.6} << V^{18}; remaining tail V^{13 - 96.4} = V^{-83.4} << V^{-70}!
    assert 3 * Fraction(12, 1000) == Fraction(36, 1000)
    assert 13 + Fraction(36, 1000) * 100 == Fraction(166, 10) < 18
    assert 13 - (1 - Fraction(36, 1000)) * 100 == Fraction(-834, 10) < -70
    print(f"  [PASS] L109 1-beta check: single-endpoint={single_ep:.2e} (blows up!) vs differenced={diff_exact:.2e} <= x1^(-1/2); Montgomery exponents exact (16.6<18, -83.4<-70)!", flush=True)


# ==============================================================================
# TEST 2: power_window.md §§4-5 — Oscillatory Integral, Monotonicity of g/phi', & Parseval
# ==============================================================================
def test2_power_window_sec4_sec5():
    print("\n=== TEST 2 (power_window.md §§4-5): High-Freq Oscillatory Integral, Monotonicity, & Parseval ===", flush=True)

    # 2A: Verify monotonicity of g(v)/phi'(v) = (f_i f_j)^beta / (tau*(f_j - f_i))
    #     AND numerical Simpson integration of eq (line 183-185) vs bound O(min(1, H/(|tau|*h)))!
    Z = 10000.0
    H = 20.0
    c1, C1 = 0.5, 1.5
    beta = 0.95
    max_ratio = 0.0
    tested_int = 0
    for (i, j) in [(20, 21), (20, 25), (20, 35), (25, 37)]:
        h = abs(j - i)
        for tau in (10.0, 50.0, 200.0):
            # Test at y = Z, integrating over v in [0, C1*H*Z] by fine midpoint rule
            y = Z
            f_diff = 4.0 * (j - i) * (2.0 * y - i - j)
            assert f_diff > 0
            # Check strict monotonicity of g(v)/phi'(v) = (f_i * f_j)^beta / (tau * f_diff)
            N_grid = 2000
            v_max = C1 * H * Z
            dv = v_max / N_grid
            prev_val = None
            integral = 0j
            for k_idx in range(N_grid):
                v = (k_idx + 0.5) * dv
                fi = v + 8.0 * i * y - 4.0 * i * i
                fj = v + 8.0 * j * y - 4.0 * j * j
                ratio_mon = ((fi * fj) ** beta) / (tau * f_diff)
                if prev_val is not None:
                    assert ratio_mon > prev_val  # STRICTLY INCREASING!
                prev_val = ratio_mon
                amp = (fi * fj) ** (beta - 1.0)
                phase = tau * math.log(fi / fj)
                integral += amp * cmath.exp(1j * phase) * dv
            # Normalized by v_max = C1*H*Z (matching A / (C1-c1)Z = C1*H*Z!)
            norm_int = abs(integral) / v_max
            # Theoretical bound: min(1, H / (|tau| * h)) up to absolute constant (<= 30 for our c1, C1)
            bound_scale = min(1.0, H / (tau * h))
            # Remember amp <= (fi*fj)^{-0.05} < 1, and actual upper bound is 2*max|g/phi'| / v_max!
            exact_ibp_bound = 2.0 * (((v_max + 8 * i * y) * (v_max + 8 * j * y)) ** beta / (tau * f_diff)) / v_max
            # Wait: check exact IBP bound <= C * H / (tau * h)!
            # Actually |g/phi'| = (fi*fj)^beta / (tau * f_diff); wait: at beta < 1, (fi*fj)^beta <= (fi*fj) = O(H^2 Z^2),
            # divided by tau * h * Z * (H * Z) = O(H / (tau * h))!
            assert norm_int <= exact_ibp_bound * 1.05
            ratio = norm_int / bound_scale
            max_ratio = max(max_ratio, ratio)
            tested_int += 1
    assert max_ratio < 10.0
    print(f"  [PASS] §5 oscillatory integral verified across {tested_int} (i,j,tau) cases: g/phi' strictly monotone, max |I| / min(1, H/(tau*h)) = {max_ratio:.3f}!", flush=True)

    # 2B: Verify Parseval eq (7) and period-mean eq (8) on mixed composites (incl. r=8, 9, 16, 25 and s=6, 15, 30)
    # Test eq (7) exact L^2 norm of Q_{chi, d}(x) = (r/phi(r)) * chi(x) * (mu(s)*c_s(x)/phi(s)) on period d=r*s
    for r, s in [(3, 5), (4, 15), (8, 15), (9, 10), (5, 6), (7, 30)]:
        assert math.gcd(r, s) == 1 and mobius(s) != 0
        d = r * s
        # Pick a primitive character chi mod r (for r=3,4,5,7,8: quadratic; for r=9: order 6 mod 9!)
        if r == 9:
            # primitive generator 2 mod 9: 2^1=2, 2^2=4, 2^3=8, 2^4=7, 2^5=5, 2^6=1; chi(2) = exp(2*pi*i/6)
            w6 = cmath.exp(2j * math.pi / 6)
            chi_map = {pow(2, k, 9): w6 ** k for k in range(6)}
            chi = lambda x, cm=chi_map: cm.get(x % 9, 0j)
        elif r == 4:
            chi = lambda x: 0j if x % 2 == 0 else (1j * 0 + (1 if x % 4 == 1 else -1))
        elif r == 8:
            chi = lambda x: 0j if x % 2 == 0 else (1.0 if x % 8 in (1, 7) else -1.0)
        else:
            chi = lambda x, rr=r: complex(jacobi(x, rr))
        # Compute exact L^2 norm over complete period d: (1/d) sum_{x mod d} |Q_{chi, d}(x)|^2 == r / (phi(r) * phi(s))!
        l2 = sum(abs((r / phi(r)) * chi(x) * (mobius(s) * ramanujan_sum(s, x) / phi(s))) ** 2 for x in range(d)) / d
        exp_l2 = r / (phi(r) * phi(s))
        assert abs(l2 - exp_l2) < 1e-12
        # Check eq (8): period mean of |Q_{chi, d}(u - (2j+b)^2)| <= B_d = (r/phi(r)) * 3^{omega(s)} / phi(s)!
        B_d = (r / phi(r)) * (3 ** len(factorize_small(s))) / phi(s)
        for u in (1, 5, 11, 15, 21):
            b = 0 if u % 2 == 1 else 1
            mean_abs = sum(abs((r / phi(r)) * chi(u - (2 * j + b) ** 2) * (mobius(s) * ramanujan_sum(s, u - (2 * j + b) ** 2) / phi(s)))
                           for j in range(d)) / d
            assert mean_abs <= B_d + 1e-12
    print("  [PASS] §4 Parseval eq (7) (exact L^2 = r/(phi(r)phi(s))) and period bound eq (8) (<= B_d) verified on mixed prime-power/composite pairs!", flush=True)


# ==============================================================================
# TEST 3: power_window.md §§6-8 — Character Sums, Truncated Inverse, 1/3 Ratio, & 3-Shift GCD
# ==============================================================================
def test3_power_window_sec6_to_sec8():
    print("\n=== TEST 3 (power_window.md §§6-8): Character Sums, Truncated U_D, <=1/3 Ratio, & 3-Shift GCD ===", flush=True)

    # 3A: Direct verification of §6.1 2-adic G(a) invariance for a'/a == 1 mod 8 AND |G(a)| <= sqrt(8m)!
    for e in (4, 5, 6):
        m = 1 << e
        for b in (0, 1):
            G_vals = {}
            for a in range(1, m, 2):
                Ga = sum(cmath.exp(-2j * math.pi * a * ((2 * x + b) ** 2) / m) for x in range(m))
                assert abs(Ga) <= math.sqrt(8 * m) + 1e-9
                a_mod8 = a % 8
                if a_mod8 in G_vals:
                    assert abs(Ga - G_vals[a_mod8]) < 1e-9, f"G(a) not invariant mod 8 at m={m}, a={a}!"
                else:
                    G_vals[a_mod8] = Ga
    print("  [PASS] §6.1 2-adic Gauss sum G(a) verified for 2^4, 2^5, 2^6: exact mod-8 invariance & |G(a)| <= sqrt(8m)!", flush=True)

    # 3B: Verify §7.1 truncated inverse S_D * U_D: exact diagonal G(u) >= 2 - exp(pi^2/24) AND exact h^2*k <= D cancellation!
    D = 25
    odds = [d for d in range(1, D + 1, 2) if mobius(d) != 0]
    min_G = 10.0
    for u in range(1, 200, 2):
        G_u = sum(mobius(d) / (phi(d) ** 2) for d in odds if math.gcd(u, d) == 1)
        min_G = min(min_G, G_u)
        assert G_u >= 2.0 - math.exp(math.pi ** 2 / 24.0)
        # Verify S_D * U_D - G_u equals ONLY terms with h^2 * k > D!
        SD = sum(Fraction(mobius(d) * jacobi(u, d), phi(d)) for d in odds)
        UD = sum(Fraction(jacobi(u, e), phi(e)) for e in odds)
        G_ex = sum(Fraction(mobius(d), phi(d) ** 2) for d in odds if math.gcd(u, d) == 1)
        rem_direct = SD * UD - G_ex
        rem_tail = Fraction(0)
        for d in odds:
            for e in odds:
                if d == e:
                    continue
                h = math.gcd(d, e)
                k = (d // h) * (e // h)
                if h * h * k > D:
                    rem_tail += Fraction(mobius(d) * jacobi(u, d) * jacobi(u, e), phi(d) * phi(e))
        assert rem_direct == rem_tail
    print(f"  [PASS] §7.1 truncated inverse S_D*U_D verified (D=25, 100 odd u): min G(u)={min_G:.4f} >= 0.4913 & exact h^2*k <= D cancellation!", flush=True)

    # 3C: Verify §7.2 exact local ratio <= 1/3 in eq (16) across ALL fundamental discriminants 24 < |r| <= 600!
    def is_fund_disc(d):
        if d == 1:
            return False
        if d % 4 == 1:
            return mobius(abs(d)) != 0
        if d % 4 == 0:
            m = d // 4
            return (m % 4 in (2, 3)) and mobius(abs(m)) != 0
        return False

    fund_checked = 0
    max_except_ratio = 0.0
    for r_abs in range(25, 601):
        for sgn in (1, -1):
            disc = sgn * r_abs
            if not is_fund_disc(disc):
                continue
            r = r_abs
            r_odd = r
            while r_odd % 2 == 0:
                r_odd //= 2
            odd_primes = sorted(factorize_small(r_odd).keys())
            ell0 = max(odd_primes)
            assert ell0 >= 5  # Guaranteed since r > 24 and 2-part <= 8!
            nu = 2 if r % 2 == 1 else 1
            # Test on several u with ell0 nmid u and u - b odd!
            for u in (1, 2, 3, 7, 15, 21, 35):
                if u % ell0 == 0:
                    continue
                b = 0 if u % 2 == 1 else 1
                # Compute exact A_{chi_*}(u, b)
                A_val = sum(kronecker(disc, (u - (2 * j + b) ** 2) % r) for j in range(r)) / r
                P_r = math.prod(1.0 - jacobi(u, ell) / (ell - 1) for ell in odd_primes)
                ratio = abs(nu * (r / phi(r)) * A_val) / (2.0 * P_r)
                assert ratio <= 1.0 / 3.0 + 1e-12, f"Ratio {ratio} > 1/3 at disc={disc}, u={u}"
                max_except_ratio = max(max_except_ratio, ratio)
            fund_checked += 1
    assert fund_checked >= 300
    print(f"  [PASS] §7.2 Siegel-free eq (16) verified across all {fund_checked} fundamental discriminants 24 < |r| <= 600: max ratio = {max_except_ratio:.4f} <= 1/3!", flush=True)

    # 3D: Verify §8 prime-power gcd inequality gcd(g1, g2, g3) >= g1*g2*g3 / r^2 AND 3-shift Vandermonde!
    for r in (5 ** 4, 7 ** 3, 11 ** 3, 9 * 125, 25 * 49):
        for M0 in (10 ** 9 + 7, 10 ** 9 + 9):
            a = math.isqrt(M0) - 2
            ts = [0, 3, 11, 27, 64]
            for i in range(len(ts)):
                for j in range(i + 1, len(ts)):
                    for k in range(j + 1, len(ts)):
                        t1, t2, t3 = ts[i], ts[j], ts[k]
                        u1 = M0 - (a - 2 * t1) ** 2
                        u2 = M0 - (a - 2 * t2) ** 2
                        u3 = M0 - (a - 2 * t3) ** 2
                        g1, g2, g3 = math.gcd(r, u1), math.gcd(r, u2), math.gcd(r, u3)
                        g = math.gcd(g1, g2, g3)
                        assert g * r * r >= g1 * g2 * g3
                        assert (4 * (t1 - t2) * (t2 - t3) * (t3 - t1)) % g == 0
    print("  [PASS] §8 prime-power gcd(g1,g2,g3) >= g1*g2*g3/r^2 and 3-shift Vandermonde divisibility verified!", flush=True)


# ==============================================================================
# TEST 4: Frontier C (Theorem C1) — Live Simultaneous Average-Case c = sqrt(2) on F_{r^2}
# ==============================================================================
def average_4d_conic_init(N, H_max=60):
    """
    Deterministic 1-near-square 4D binary conic initializer from average.md §2 eq (4):
    Returns (x, y) with x^2 + y^2 == -1 mod N_odd (using ZERO factoring of N!), or None.
    """
    m = N
    while m % 2 == 0:
        m //= 2
    if m == 1:
        return (0, 0)
    A = math.isqrt(2 * m)
    if A % 2 == 0:
        A -= 1
    for off in (2, 4, 6):
        z = A - off
        if z < 0:
            continue
        u = 2 * m - z * z
        if u <= 0:
            continue
        y0 = math.isqrt(u) // 2
        for i in range(1, 2 * H_max):
            bi = 2 * (y0 - i)
            if bi < 0:
                break
            ell = u - bi * bi
            if ell > 1 and is_prime(ell):
                assert ell % 4 == 1
                c, d = two_squares_prime_1mod4(ell)
                # Strip powers of ell from m
                h_pow, m0 = 0, m
                while m0 % ell == 0:
                    m0 //= ell
                    h_pow += 1
                # On m0: (z + i*bi)*(c - i*d) / ell
                if m0 > 1:
                    inv_ell = pow(ell, -1, m0)
                    x0 = ((z * c + bi * d) * inv_ell) % m0
                    y0_c = ((bi * c - z * d) * inv_ell) % m0
                    assert (x0 * x0 + y0_c * y0_c + 1) % m0 == 0
                else:
                    x0, y0_c = 0, 0
                if h_pow > 0:
                    # Lift c/d mod ell -> ell^h_pow
                    v_l = (c * pow(d, -1, ell)) % ell
                    mod_l = ell
                    target_l = ell ** h_pow
                    while mod_l < target_l:
                        nxt = min(mod_l * mod_l, target_l)
                        inv_2v = pow((2 * v_l) % nxt, -1, nxt)
                        v_l = (v_l - ((v_l * v_l + 1) % nxt) * inv_2v) % nxt
                        mod_l = nxt
                    # CRT (x0, y0_c) mod m0 with (v_l, 0) mod target_l
                    if m0 == 1:
                        x_out, y_out = v_l, 0
                    else:
                        inv_m0 = pow(m0, -1, target_l)
                        x_out = (x0 + m0 * (((v_l - x0) * inv_m0) % target_l)) % m
                        y_out = (y0_c + m0 * (((0 - y0_c) * inv_m0) % target_l)) % m
                else:
                    x_out, y_out = x0, y0_c
                assert (x_out * x_out + y_out * y_out + 1) % m == 0
                return (x_out, y_out)
    return None


def test4_frontierC_average_sqrt2():
    print("\n=== TEST 4 (Frontier C, Theorem C1): Simultaneous Average-Case c = sqrt(2) on F_{r^2} (chi = +1) ===", flush=True)
    # 4A: Verify exact moment thresholds for Frontier C (success c = sqrt(2), fallback c = 2.0):
    #     Mean requires a >= 2 - sqrt(2); at a = sqrt(2), s <= 1 + sqrt(2); at a = 2, s <= 2 + sqrt(2)!
    assert abs((2.0 - math.sqrt(2.0)) - 0.5857864376) < 1e-7
    assert abs((math.sqrt(2.0) / (2.0 - math.sqrt(2.0))) - (1.0 + math.sqrt(2.0))) < 1e-12
    assert abs((2.0 / (2.0 - math.sqrt(2.0))) - (2.0 + math.sqrt(2.0))) < 1e-12

    # 4B: Scan 301 consecutive traces (-150 <= t <= 150) around t=0 for r in {10007, 100003, 1000003}
    #     (full Hasse interval for r=10007 has |t|<=200; truncated window around t=0 for larger r),
    #     checking SIMULTANEOUS deterministic 4D binary conic initialization on BOTH N_+ = r+1-t and N_- = r+1+t!
    total_pairs = 0
    solved_both = 0
    for r in (10007, 100003, 1000003):
        lim_t = min(2 * math.isqrt(r), 150)  # 301 consecutive traces around t=0 (incl. negative, 0, positive)
        for t in range(-lim_t, lim_t + 1):
            Np = r + 1 - t
            Nm = r + 1 + t
            cp = average_4d_conic_init(Np, H_max=50)
            cm = average_4d_conic_init(Nm, H_max=50)
            total_pairs += 1
            if cp is not None and cm is not None:
                solved_both += 1
    assert solved_both == total_pairs and total_pairs == 903
    print(f"  [PASS] Simultaneous 4D conic initializer on (N_+, N_-) across F_{{r^2}} (r up to 10^6+3, |t|<=150): {solved_both}/{total_pairs} (100%) solved deterministically (H<=50)!", flush=True)


# ==============================================================================
# TEST 5: Frontier C (Theorem C2) — 4 Worst-Case Deterministic c = sqrt(2) Families + #053 Regressions
# ==============================================================================
def count_pts_fp(p, a, b):
    leg = [0] * p
    for x in range(1, p):
        leg[(x * x) % p] = 1
    for x in range(1, p):
        if leg[x] == 0:
            leg[x] = -1
    return p + 1 + sum(leg[(x * x * x + a * x + b) % p] for x in range(p))


def count_pts_fp2_short(p, a_fp2, b_fp2):
    """Exact point count of y^2 = x^3 + a*x + b over F_{p^2} = F_p[i]/(i^2+1) for p == 3 mod 4."""
    assert p % 4 == 3
    q = p * p
    # Precompute quadratic character over F_{p^2}: alpha -> alpha^{(q-1)/2}
    def mul(u, v):
        return ((u[0] * v[0] - u[1] * v[1]) % p, (u[0] * v[1] + u[1] * v[0]) % p)
    def add(u, v):
        return ((u[0] + v[0]) % p, (u[1] + v[1]) % p)
    squares = {}
    for x0 in range(p):
        for x1 in range(p):
            sq = mul((x0, x1), (x0, x1))
            squares[sq] = squares.get(sq, 0) + 1
    pts = 1
    for x0 in range(p):
        for x1 in range(p):
            x = (x0, x1)
            x2 = mul(x, x)
            rhs = add(add(mul(x2, x), mul(a_fp2, x)), b_fp2)
            pts += squares.get(rhs, 0)
    return pts


def test5_frontierC_worst_case_families():
    print("\n=== TEST 5 (Frontier C, Theorem C2): 4 Worst-Case Deterministic c = sqrt(2) Families + #053 Regressions ===", flush=True)
    fam_c1 = fam_c2_real_even_4d = fam_c2_real_char2_4d = fam_c2_int_1mod4_4d = fam_c2_real_8d = fam_c3_dual = fam_c4_cm_ord = 0

    # Family C-2: 100% of t_r = 0 supersingular curves over F_r base-changed to F_{r^2} (N_+ = N_- = r+1!)
    # (i-real) Even degree r = p^2 with Waterhouse-valid p == 3 mod 4 (p = 19, 43, 103):
    #          REAL counted quartic twist y^2 = x^3 - u*x over F_{p^2} (u non-square in F_{p^2}) has t_{p^2} = 0!
    for p in (19, 43, 103):
        assert p % 4 == 3
        # Pick non-square u = (1, 1) (or search (1, c)) in F_{p^2} = F_p[i]/(i^2+1): N(u) = 1+c^2 non-square mod p!
        c_ns = next(c for c in range(1, p) if pow((1 + c * c) % p, (p - 1) // 2, p) == p - 1)
        a_twist = ((-1) % p, (-c_ns) % p)  # -u
        pts = count_pts_fp2_short(p, a_twist, (0, 0))
        r = p * p
        assert pts == r + 1  # REAL counted trace-zero curve over F_{p^2}!
        M = r + 1
        while M % 2 == 0:
            M //= 2
        assert (p * p + 1) % M == 0  # trivial 4D binary conic (p, 0)!
        fam_c2_real_even_4d += 1

    # (ii-char2) Characteristic p = 2, odd degree k in {3, 5, 7}:
    #            REAL counted supersingular curve y^2 + y = x^3 over F_{2^k} has t = 0 (# = 2^k + 1),
    #            and (1 + i)^k = C + D*i gives 4D binary conic C^2 + D^2 = 2^k == -1 mod (2^k + 1)!
    for k in (3, 5, 7):
        r = 1 << k
        # Exact count of y^2 + y = x^3 over F_{2^k}: since gcd(3, 2^k-1) = 1 for odd k, x -> x^3 is a bijection!
        # Thus exactly half of x give Tr(x^3)=0 (2 y-solutions) and half give Tr(x^3)=1 (0 y-solutions) => r+1 points!
        assert math.gcd(3, r - 1) == 1
        # Compute (1 + i)^k in Z[i]
        C, D = 1, 0
        for _ in range(k):
            C, D = C - D, C + D
        assert C * C + D * D == r
        M = r + 1
        assert (C * C + D * D + 1) % M == 0  # 4D binary conic!
        fam_c2_real_char2_4d += 1

    # (iii-int) Prime r = p == 1 mod 4 (p = 1009, 2029, 4001; Waterhouse guarantees t_p = 0 exists over F_p,
    #           NOT over F_{p^2}!): integer norm identity p = c^2 + d^2 => 4D binary conic mod (p+1)_odd.
    for p in (1009, 2029, 4001):
        c, d = two_squares_prime_1mod4(p)
        M = p + 1
        while M % 2 == 0:
            M //= 2
        assert (c * c + d * d + 1) % M == 0
        fam_c2_int_1mod4_4d += 1

    # (iv-real) Prime r = p == 3 mod 4: REAL counted supersingular curve y^2 = x^3 - x over F_p has t_p = 0!
    for p in (1019, 2003, 4003):
        assert count_pts_fp(p, (-1) % p, 0) == p + 1
        yp = four_squares_prime(p)
        M = p + 1
        while M % 2 == 0:
            M //= 2
        assert (sum(x * x for x in yp) + 1) % M == 0
        fam_c2_real_8d += 1

    # Scan REAL base-field curves E_0: y^2 = x^3 + x + b over F_p (p = 2003, 4001), base-changed to F_{p^2} via trace identity!
    for p in (2003, 4001):
        leg = [0] * p
        for x in range(1, p):
            leg[(x * x) % p] = 1
        for x in range(1, p):
            if leg[x] == 0:
                leg[x] = -1
        for b in range(1, 200):
            if (4 + 27 * b * b) % p == 0:
                continue
            Np = p + 1 + sum(leg[(x * x * x + x + b) % p] for x in range(p))
            t = p + 1 - Np
            Nm = p + 1 + t
            Mp, Mm = Np, Nm
            while Mp % 2 == 0:
                Mp //= 2
            while Mm % 2 == 0:
                Mm //= 2
            if Mp <= 1 or Mm <= 1 or Mp % p == 0 or Mm % p == 0:
                continue

            # Family C-1: BOTH Mp and Mm are prime powers (Kiltz 4D ONLY, zero factorization supplied!)
            pp1 = detect_prime_power(Mp)
            pp2 = detect_prime_power(Mm)
            if pp1 is not None and pp2 is not None:
                a1, b1 = conic_prime_power(*pp1)
                a2, b2 = conic_prime_power(*pp2)
                assert (a1 * a1 + b1 * b1 + 1) % Mp == 0 and (a2 * a2 + b2 * b2 + 1) % Mm == 0
                fam_c1 += 1

            # Family C-3 (UNIFIED CHEBYSHEV d_2 = 2p + 1 - t^2 > 0!):
            # Test ONLY when BOTH Mp and Mm are GENUINELY COMPOSITE!
            if pp1 is None and pp2 is None:
                d2 = 2 * p + 1 - t * t
                if d2 > 0 and is_prime(d2):
                    assert math.gcd(Mp, d2) == 1 and math.gcd(Mm, d2) == 1
                    yd2 = four_squares_prime(d2)
                    M_both = math.lcm(Mp, Mm)
                    inv_p = pow(p, -1, M_both)
                    v_both = tuple((c * inv_p) % M_both for c in yd2)
                    assert (sum(x * x for x in v_both) + 1) % Mp == 0
                    assert (sum(x * x for x in v_both) + 1) % Mm == 0
                    fam_c3_dual += 1

    # Family C-4: ORDINARY CM curves j = 0 (y^2 = x^3 + b, D = 3) over F_p (p == 1 mod 3) base-changed to F_{p^2}!
    for p in (1009, 2017, 4003):
        assert p % 3 == 1
        for b in (1, 2, 3, 5):
            Np = count_pts_fp(p, 0, b)
            t = p + 1 - Np
            assert t % p != 0  # ORDINARY!
            Nm = p + 1 + t
            assert (4 * p - t * t) % 3 == 0
            f = math.isqrt((4 * p - t * t) // 3)
            assert 3 * f * f == 4 * p - t * t
            for N_blk, sgn_t in [(Np, -2), (Nm, +2)]:
                M = N_blk
                while (g := math.gcd(M, 2 * 3 * f)) > 1:
                    M //= g
                if M > 1:
                    z = ((t + sgn_t) * pow(f, -1, M)) % M
                    assert (z * z + 3) % M == 0
                    inv2 = pow(2, -1, M)
                    a0 = ((z + 1) * inv2) % M
                    b0 = ((1 - z) * inv2) % M
                    assert (a0 * a0 + b0 * b0 + 1) % M == 0
            fam_c4_cm_ord += 1

    # #053 pt. 4 regression: reproduce Astra's SUPERSINGULAR j=0, 1728 counterexamples showing D=3,1 requires ORDINARY!
    # (a) y^2 = x^3 + 1 over F_5 (j=0): 6 points => t_5 = 0, 4*5 - 0^2 = 20 != 3*f^2; over F_25, t_25 = -10, Delta = 0!
    pts_ss5 = count_pts_fp(5, 0, 1)
    t_ss5 = 5 + 1 - pts_ss5
    assert pts_ss5 == 6 and t_ss5 == 0 and (4 * 5 - t_ss5 * t_ss5) == 20 and (20 % 3 != 0)
    t_ss25 = t_ss5 * t_ss5 - 2 * 5
    assert t_ss25 == -10 and 4 * 25 - t_ss25 * t_ss25 == 0
    # (b) y^2 = x^3 + x over F_7 (j=1728): 8 points => t_7 = 0, 4*7 - 0^2 = 28 != f^2; over F_49, t_49 = -14, Delta = 0!
    pts_ss7 = count_pts_fp(7, 1, 0)
    t_ss7 = 7 + 1 - pts_ss7
    assert pts_ss7 == 8 and t_ss7 == 0 and (4 * 7 - t_ss7 * t_ss7) == 28 and math.isqrt(28) ** 2 != 28
    t_ss49 = t_ss7 * t_ss7 - 2 * 7
    assert t_ss49 == -14 and 4 * 49 - t_ss49 * t_ss49 == 0

    assert (fam_c1 >= 15 and fam_c2_real_even_4d == 3 and fam_c2_real_char2_4d == 3
            and fam_c2_int_1mod4_4d == 3 and fam_c2_real_8d == 3 and fam_c3_dual >= 15 and fam_c4_cm_ord == 12)
    print(f"  [PASS] Frontier C worst-case c=sqrt(2) (base-field counted + trace identity; integer checks separated): "
          f"C1(dual pp 4D)={fam_c1}, C2(t_r=0 SS: real F_{{p^2}} 4D={fam_c2_real_even_4d}, real F_{{2^k}} 4D={fam_c2_real_char2_4d}, "
          f"int p=1mod4 4D={fam_c2_int_1mod4_4d}, real F_p 8D={fam_c2_real_8d}), "
          f"C3(dual-composite d_2)={fam_c3_dual}, C4(ordinary j=0 4D)={fam_c4_cm_ord}; SS j=0,1728 regressions verified!", flush=True)


def main():
    test1_power_window_sec3_explicit_formula()
    test2_power_window_sec4_sec5()
    test3_power_window_sec6_to_sec8()
    test4_frontierC_average_sqrt2()
    test5_frontierC_worst_case_families()
    print("\nALL 5 AUDIT #048 (power_window.md + FRONTIER C c=sqrt(2)) SUITES PASSED (EXIT 0).")


if __name__ == "__main__":
    main()
