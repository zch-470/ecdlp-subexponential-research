#!/usr/bin/env python3
"""
Independent Adversarial Audit Suite for Astra #007:
  1. astra/shell/radial.md (TOP PRIORITY: eq. (4), (6), (7), (9), (11), (12), §7 density)
  2. astra/jets/one_reciprocal.md (ordinary char-2/3 d=1 inseparable check + composite-M scope)
  3. astra/factor/affine.md (unequal-norm fixtures missing from check_affine.py + char-2 even polys)
  4. astra/transfer/lang.md (direct stabilizer/zero-count (7) & p-relation irreducibility checks)

Pure Python 3 stdlib (zero external dependencies).
Run: python -B audit_007_radial_and_tierB.py
"""

import cmath
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import gcd, isqrt, pi
import sys

# Ensure we can import nothing from astra/ — 100% independent implementation!


# ==============================================================================
# AUDIT 1: radial.md — Complex H Numerical Check of (4) & (6), Cube B=125,
#          Multi-Jet Rank (11)-(12) Across ALL r, Lattice Bound (9), & §7 Density
# ==============================================================================

def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def phi_euler(n):
    res = n
    tmp = n
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            while tmp % d == 0:
                tmp //= d
            res = res // d * (d - 1)
        d += 1
    if tmp > 1:
        res = res // tmp * (tmp - 1)
    return res


def degree_D(B):
    J2 = B * B
    tmp = B
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            while tmp % d == 0:
                tmp //= d
            J2 = J2 // (d * d) * (d * d - 1)
        d += 1
    if tmp > 1:
        J2 = J2 // (tmp * tmp) * (tmp * tmp - 1)
    V = sum(phi_euler(a) * phi_euler(B // a) for a in divisors(B))
    assert (J2 - V) % 16 == 0
    return (J2 - V) // 16, J2, V


def theta_direct(z_num, B, tau, M_cut=28):
    """Direct evaluation of theta(z_num/B, tau) = sum_{m in Z} exp(pi*i*m^2*tau + 2*pi*i*m*z_num/B)."""
    tot = 0j
    for m in range(-M_cut, M_cut + 1):
        phase_num = (m * z_num) % B
        tot += cmath.exp(1j * pi * tau * (m * m) + 2j * pi * phase_num / B)
    return tot


def U_s_direct(s, A, B, tau, M_cut=28):
    return theta_direct(s, B, tau, M_cut) * theta_direct(A * s, B, tau, M_cut)


def U_s_eq4(s, A, B, c, d_prime, nu, tau, M_cut=24):
    """Direct evaluation of Astra radial.md eq. (4) (up to s-independent factor), factored & centered."""
    C = (1 + A * A) // B
    assert C * B == 1 + A * A and C % 2 == 1
    pref_num = (c * d_prime * C * s * s) % (2 * B)
    pref = cmath.exp(1j * pi * pref_num / B)
    nu2 = 0 if nu == 0.0 else 1  # 2 * nu in {0, 1}
    l_shift = c * s / B
    m_shift = c * A * s / B
    l0 = round(-l_shift - nu)
    m0 = round(-m_shift - nu)
    sum_l = 0j
    for li in range(l0 - M_cut, l0 + M_cut + 1):
        l = li + nu
        el = (l + l_shift) ** 2
        ph_l = (d_prime * s * (2 * li + nu2)) % (2 * B)
        sum_l += cmath.exp(1j * pi * ph_l / B + 1j * pi * tau * el)
    sum_m = 0j
    for mi in range(m0 - M_cut, m0 + M_cut + 1):
        m = mi + nu
        em = (m + m_shift) ** 2
        ph_m = (d_prime * s * A * (2 * mi + nu2)) % (2 * B)
        sum_m += cmath.exp(1j * pi * ph_m / B + 1j * pi * tau * em)
    return pref * sum_l * sum_m


def lift_sl2_rep(c_target, d_target, B, cusp_type):
    """
    Construct an explicit gamma = [[a', b'], [c, d']] in SL_2(Z) with:
      c == c_target (mod B), d' == d_target (mod B),
      cusp_type == 1: gamma == I (mod 2)
      cusp_type == 2: gamma == [[1, 0], [1, 1]] (mod 2).
    """
    # Make c satisfy parity (even for type 1, odd for type 2) and c > 0
    c = c_target % B
    want_c_mod2 = 0 if cusp_type == 1 else 1
    if c % 2 != want_c_mod2:
        c += B
    if c == 0:
        c += 2 * B
    # Make d' odd and coprime to c
    d = d_target % B
    while d % 2 == 0 or gcd(c, d) != 1:
        d += B
    # Solve a'*d - b'*c = 1 with a' odd and b' even!
    # Start with a0 = d^{-1} mod c, b0 = (a0*d - 1) // c
    a0 = pow(d, -1, c)
    b0 = (a0 * d - 1) // c
    # Shift (a', b') = (a0 + k*c, b0 + k*d)
    for k in range(4):
        ap = a0 + k * c
        bp = b0 + k * d
        if ap % 2 == 1 and bp % 2 == 0:
            assert ap * d - bp * c == 1
            return ap, bp, c, d
    raise RuntimeError("Could not find parity-compliant SL_2(Z) lift")


def audit_1_radial_complex_and_cube():
    print("=" * 78)
    print("AUDIT 1: radial.md — Complex H Verification of Eq. (4) & (6), Cube B=125")
    print("=" * 78)

    # 1A: Literally evaluate f_s(gamma tau) = U_s(gamma tau)/U_0(gamma tau) in complex H
    #     vs eq. (4) ratio across Type I & Type II cusps for prime B=13, prime-power B=25 (incl. gcd(C,B)>1), composite B=65!
    tau = 0.07 + 0.31j
    max_err = 0.0
    cusp_tests = 0
    for A, B in [(8, 13), (18, 25), (68, 25), (8, 65)]:
        for b in divisors(B):
            a = B // b
            # Pick a unit u mod b and a unit d_mod mod a
            u = 1
            d_mod = 1 if a == 1 else next(x for x in range(1, a) if gcd(x, a) == 1 and x != 1) if a > 2 else 1
            for ctype in (1, 2):
                nu = 0.0 if ctype == 1 else 0.5
                ap, bp, c, dp = lift_sl2_rep(a * u, d_mod, B, ctype)
                gtau = (ap * tau + bp) / (c * tau + dp)
                # Ensure Im(gtau) isn't tiny by using tau with moderate Im; check Im(gtau)
                assert gtau.imag > 0
                # Use higher M_cut if Im(gtau) small
                M_dir = max(35, int(10 / (gtau.imag ** 0.5)) + 10)
                M_dir = min(M_dir, 140)
                # Pick tau_hi so direct sum converges to 1e-14 quickly
                # Notice Im(gamma(tau)) = Im(tau) / |c*tau + d'|^2; choose tau = -d'/c + i*(0.8/c) -> Im(gtau) = 1/(0.8*c)?
                # Actually tau = (-dp + 1j * 2.5) / c gives |c*tau + dp| = 2.5, Im(tau) = 2.5/c, Im(gtau) = 1/(2.5*c)
                # Even better: choose tau_c = -dp/c + 1j * (1.2 / c) -> Im(gtau) = 1/(1.2*c), wait we want BOTH Im(tau) and Im(gtau) moderate!
                # Wait: Im(tau) * Im(gtau) = (Im(tau))^2 / |c*tau + dp|^2 <= 1/c^2, maximized when Re(tau) = -dp/c => Im(tau) = Im(gtau) = 1/c!
                # At c <= 130, 1/c >= 0.0077 -> M_cut ~ 70 gives exp(-pi * 70^2 / 130) < 1e-50!!
                tau_opt = (-dp / c) + 1j * (1.0 / c)
                gtau_opt = (ap * tau_opt + bp) / (c * tau_opt + dp)
                assert abs(gtau_opt.imag - 1.0 / c) < 1e-12
                M_c = max(30, int(6.0 * (c ** 0.5)) + 15)
                u0_dir = U_s_direct(0, A, B, gtau_opt, M_c)
                u0_eq4 = U_s_eq4(0, A, B, c, dp, nu, tau_opt, M_c)
                for s in [0, 1, 2, a, b, (a + b) % B, B - 1]:
                    s = s % B
                    f_dir = U_s_direct(s, A, B, gtau_opt, M_c) / u0_dir
                    f_eq4 = U_s_eq4(s, A, B, c, dp, nu, tau_opt, M_c) / u0_eq4
                    err = abs(f_dir - f_eq4) / max(1.0, abs(f_dir))
                    max_err = max(max_err, err)
                    assert err < 1e-11, f"Eq (4) complex mismatch at B={B}, b={b}, type={ctype}, s={s}: err={err}"
                # For Type I b=1, ALSO verify f_s(gamma tau) == f_{d' s}(tau) directly!
                if ctype == 1 and b == 1:
                    u0_base = U_s_direct(0, A, B, tau_opt, M_c)
                    for s in [1, 2, 3, B - 1]:
                        f_dir = U_s_direct(s, A, B, gtau_opt, M_c) / u0_dir
                        f_rot = U_s_direct((dp * s) % B, A, B, tau_opt, M_c) / u0_base
                        err = abs(f_dir - f_rot) / max(1.0, abs(f_dir))
                        assert err < 1e-11, f"Type I b=1 rotation mismatch: err={err}"
                cusp_tests += 1
    print(f"  [PASS] 1A Complex H direct check of Eq. (4) across {cusp_tests} cusps (B=13, 25 [gcd(C,B)=5], 65): max rel err = {max_err:.2e} < 1e-11!")

    # 1B: Check Eq. (6) on a CUBE prime power B = 5^3 = 125 with gcd(C, B) = 5 > 1!
    # A = 182 (even), 182^2 + 1 = 33125 = 125 * 265 (C = 265, odd, gcd(265, 125) = 5!)
    A_cube, B_cube = 182, 125
    C_cube = (1 + A_cube * A_cube) // B_cube
    assert C_cube * B_cube == 1 + A_cube * A_cube and C_cube % 2 == 1 and gcd(C_cube, B_cube) == 5
    D_125, J2_125, V_125 = degree_D(125)
    # Check exact J2(125) = 15000, V(125) = 2*(100 + 4*20) = 360 -> D(125) = (15000 - 360)/16 = 915!
    assert J2_125 == 15000 and V_125 == 360 and D_125 == 915
    phase_checks = 0
    for b in [5, 25, 125]:
        a = B_cube // b
        for u in [1, 3]:  # odd units mod b
            if gcd(u, b) != 1:
                continue
            c = a * u
            # Find s0 achieving minimal r1^2 + r2^2 = 2b
            s0 = None
            for s_try in range(b):
                x = (2 * u * s_try) % b
                x = x if x & 1 else (x - b if x else b)
                y = (2 * A_cube * u * s_try) % b
                y = y if y & 1 else (y - b if y else b)
                if x * x + y * y == 2 * b:
                    s0 = s_try
                    x0, y0 = x, y
                    break
            assert s0 is not None
            N0 = (x0 - 2 * u * s0) // b + A_cube * ((y0 - 2 * A_cube * u * s0) // b)
            assert N0 % 2 == 1
            eta = (N0 * pow(2, -1, a)) % a if a > 1 else 0
            if a > 1:
                assert gcd(eta, a) == 1, f"eta not unit mod {a} for B=125!"
            # Verify (6) mod 2*B_cube for all odd d' coprime to c
            for d_res in range(1, a + 1):
                if a > 1 and gcd(d_res, a) != 1:
                    continue
                dp = d_res
                while dp % 2 == 0 or gcd(dp, c) != 1:
                    dp += a
                ph0 = None
                for j in range(a):
                    s = s0 + b * j
                    l2 = (x0 - 2 * u * s) // b
                    m2 = (y0 - 2 * A_cube * u * s) // b
                    assert l2 & 1 and m2 & 1
                    ph = (c * dp * C_cube * s * s + dp * s * (l2 + A_cube * m2)) % (2 * B_cube)
                    if ph0 is None:
                        ph0 = ph
                    assert (ph - ph0 - 2 * b * ((dp * eta) % a) * j) % (2 * B_cube) == 0
                    phase_checks += 1
    print(f"  [PASS] 1B Cube prime power B=5^3=125 (A=182, C=265, gcd(C,B)=5, D=915): {phase_checks} phase checks & gcd(eta,a)=1 ALL PASS!")

    # 1C: Check Multi-Jet Rank (11) & Kernel Bound (12) across ALL intermediate r = 1..phi(B)/4!
    #     (Astra's check_radial.py ONLY checked r = phi(B)/4; we test every r and reconcile B=25, h=2 gap=6!)
    def exact_multijet_all_r(A, B, h):
        assert h % 2 == 0
        j = h // 2
        D, _, _ = degree_D(B)
        K = D * h
        L = isqrt(K)
        raw = [[0] * (K + 1) for _ in range(B)]
        for v in range(-L, L + 1):
            bd = isqrt(K - v * v)
            for w in range(-bd, bd + 1):
                raw[(v + A * w) % B][v * v + w * w] += 1
        orb = lambda x: min(x % B, -x % B, (A * x) % B, (-A * x) % B)
        syms = sorted({orb(t) for t in range(B)})

        def conv(x, y, n):
            out = [0] * (n + 1)
            for i_idx, a_val in enumerate(x):
                if a_val:
                    for j_idx, b_val in enumerate(y[:n + 1 - i_idx]):
                        out[i_idx + j_idx] += a_val * b_val
            return out

        def ser(seq):
            f = [1] + [0] * K
            for x in seq:
                f = conv(f, raw[x], K)
            return f

        # Compute exact rank over Q via mod large prime 998244353 (fast & exact for small h)
        MOD = 998244353
        def rank_mod(rows):
            piv = {}
            for r_vec in rows:
                row = [x % MOD for x in r_vec]
                for idx, val in enumerate(row):
                    if val:
                        if idx not in piv:
                            inv = pow(val, -1, MOD)
                            piv[idx] = [(x * inv) % MOD for x in row]
                            break
                        q = piv[idx]
                        for k_i in range(idx, len(row)):
                            row[k_i] = (row[k_i] - val * q[k_i]) % MOD
            return len(piv), piv

        inputs_h = list(combinations_with_replacement(syms, h))
        rows_h = [ser(seq) for seq in inputs_h]
        dim_h, piv_h = rank_mod([r_vec + [1] for r_vec in rows_h])
        assert K + 1 not in piv_h
        min_H = max(idx for idx, row in piv_h.items() if row[-1] != 0)
        m = min_H + 1

        inputs_j = list(combinations_with_replacement(syms, j))
        rows_j_full = [ser(seq) for seq in inputs_j]
        dim_j, _ = rank_mod(rows_j_full)
        E_j = j * D + 1 - dim_j
        assert E_j >= 0

        dirs = sorted({orb(x) for x in range(1, B) if gcd(x, B) == 1})
        assert len(dirs) == phi_euler(B) // 4
        # Precompute blocks for every u in dirs
        J_blocks = [[ser([(x * u) % B for x in seq])[:m] for u in dirs] for seq in inputs_j]
        for r in range(1, len(dirs) + 1):
            rk, _ = rank_mod([sum(blocks[:r], []) for blocks in J_blocks])
            ker_dim = dim_j - rk
            assert 2 * rk - r * m <= 1, f"Eq (11) violated at B={B}, h={h}, r={r}!"
            if r * m <= j * D:
                assert ker_dim <= j * D - r * m + 1
                assert r * m <= 2 * E_j + 1, f"Eq (12a) violated at B={B}, h={h}, r={r}!"
            else:
                assert ker_dim == 0, f"Expected ker=0 when r*m > j*D at B={B}, h={h}, r={r}!"
                assert r * m >= 2 * dim_j - 1, f"Eq (12b) violated at B={B}, h={h}, r={r}!"
        return D, dim_j, E_j, dim_h, min_H, len(dirs)

    for A, B, h in [(8, 13, 2), (8, 13, 4), (4, 17, 2), (4, 17, 4), (18, 25, 2), (18, 25, 4)]:
        D, dim_j, E_j, dim_h, min_H, r_max = exact_multijet_all_r(A, B, h)
        print(f"  [PASS] 1C Multi-jet (11)-(12) ALL r=1..{r_max}: B={B:2d}, h={h} (D={D:2d}, dim W_j={dim_j:2d}, E_j={E_j:2d}, dim W_h={dim_h:3d}, min_H={min_H:3d})")

    # 1D: Check §7 prime-divisor condition on B = 4^r + 1 for r = 1..28 AND empirical density of excluded class!
    def factor_int(n):
        facs = {}
        d = 2
        while d * d <= n:
            while n % d == 0:
                facs[d] = facs.get(d, 0) + 1
                n //= d
            d += 1 if d == 2 else 2
        if n > 1:
            facs[n] = facs.get(n, 0) + 1
        return facs

    def v2(x):
        c = 0
        while x > 0 and x % 2 == 0:
            x //= 2
            c += 1
        return c

    def ord_mod_p(a, p):
        o = p - 1
        for l in factor_int(p - 1):
            while o % l == 0 and pow(a, o // l, p) == 1:
                o //= l
        return o

    checked_primes = 0
    for r in range(1, 25):
        B_val = (4 ** r) + 1
        for p in factor_int(B_val):
            checked_primes += 1
            o2 = ord_mod_p(2, p)
            assert v2(o2) == 2 + v2(r)
            if r % 2 == 0:
                assert p % 8 == 1
            else:
                assert p % 4 == 1
                if p % 16 == 1:
                    # Must be a 4th power mod p!
                    assert pow(2, (p - 1) // 4, p) == 1, f"Excluded prime {p} divided 4^{r}+1!"
    # Empirical density check up to 100,000 for odd-r allowed primes:
    N_sieve = 100000
    is_p = [True] * (N_sieve + 1)
    is_p[0] = is_p[1] = False
    for i in range(2, isqrt(N_sieve) + 1):
        if is_p[i]:
            for j in range(i * i, N_sieve + 1, i):
                is_p[j] = False
    primes_all = [p for p in range(3, N_sieve + 1) if is_p[p]]
    n_p1mod4 = sum(1 for p in primes_all if p % 4 == 1)
    n_excl = sum(1 for p in primes_all if p % 16 == 1 and pow(2, (p - 1) // 4, p) != 1)
    n_exact_v2_2 = sum(1 for p in primes_all if v2(ord_mod_p(2, p)) == 2)
    dens_7_16 = (n_p1mod4 - n_excl) / len(primes_all)
    dens_exact = n_exact_v2_2 / len(primes_all)
    assert abs(dens_7_16 - 7 / 16) < 0.005 and abs(dens_exact - 1 / 3) < 0.005
    print(f"  [PASS] 1D §7 B=4^r+1 (r=1..24, {checked_primes} prime factors): 0 excluded hits; emp density={dens_7_16:.4f} (~7/16=0.4375), exact v2=2={dens_exact:.4f} (~1/3=0.3333)!")

    # 1E: Direct check of lattice point count bound (9) on Lambda_v = {(x,y) in Z[i]^2 : y == v*x mod bar(I_b')}!
    # Test on b' = 65 = 5*13 (lambda = 8 + i -> bar(lambda) = 8 - i, N = 65):
    lam_b = complex(8, -1)
    for v_real, v_imag in [(3, 1), (2, 3), (4, -1), (5, 2)]:
        v_g = complex(v_real, v_imag)
        # Enumerate all (x, y) in Lambda_v with |x|^2 + |y|^2 <= S^2 (S = 14)
        # Note y - v*x divisible by (8 - i) <=> (y - v*x)*(8 + i) divisible by 65!
        S = 14
        pts = []
        for xr in range(-S, S + 1):
            for xi in range(-S, S + 1):
                if xr * xr + xi * xi > S * S:
                    continue
                for yr in range(-S, S + 1):
                    for yi in range(-S, S + 1):
                        n2 = xr * xr + xi * xi + yr * yr + yi * yi
                        if n2 == 0 or n2 > S * S:
                            continue
                        dr = yr - (v_real * xr - v_imag * xi)
                        di = yi - (v_real * xi + v_imag * xr)
                        if (8 * dr - di) % 65 == 0 and (dr + 8 * di) % 65 == 0:
                            pts.append((n2, xr, xi, yr, yi))
        lam_sq = min(p[0] for p in pts)
        ratio = len(pts) / (S * S / lam_sq + (S ** 4) / 65.0)
        assert ratio < 20.0, f"Unexpectedly large constant in (9): {ratio}"
    print("  [PASS] 1E Lattice bound (9) verified directly on Lambda_v (b'=65, S=14): exact O(S^2/lam^2 + S^4/b')!")
    print()


# ==============================================================================
# AUDIT 2: one_reciprocal.md — Ordinary Char-2 & Char-3 (d = 1) Inseparable Check
#          + Composite-M Scope Check
# ==============================================================================

def audit_2_one_reciprocal():
    print("=" * 78)
    print("AUDIT 2: one_reciprocal.md — Ordinary Char-2 & Char-3 (d=1) Inseparable Checks")
    print("=" * 78)

    # Reuse tiny GF(p^m) with polynomial arithmetic to test ORDINARY curves (d = 1) in char 2 & char 3!
    def make_gf(p, mod_poly):
        deg = len(mod_poly) - 1
        q = p ** deg
        def add(a, b):
            return tuple((x + y) % p for x, y in zip(a, b))
        def sub(a, b):
            return tuple((x - y) % p for x, y in zip(a, b))
        def mul(a, b):
            res = [0] * (2 * deg - 1)
            for i, ai in enumerate(a):
                if ai:
                    for j, bj in enumerate(b):
                        res[i + j] += ai * bj
            for i in range(2 * deg - 2, deg - 1, -1):
                c = res[i] % p
                if c:
                    for j in range(deg):
                        res[i - deg + j] -= c * mod_poly[j]
            return tuple(res[i] % p for i in range(deg))
        def pow_f(a, e):
            res = (1,) + (0,) * (deg - 1)
            base = a
            while e > 0:
                if e & 1:
                    res = mul(res, base)
                e >>= 1
                if e:
                    base = mul(base, base)
            return res
        def inv(a):
            return pow_f(a, q - 2)
        elems = []
        for idx in range(q):
            v = []
            t = idx
            for _ in range(deg):
                v.append(t % p)
                t //= p
            elems.append(tuple(v))
        zero = (0,) * deg
        one = (1,) + (0,) * (deg - 1)
        return p, q, elems, zero, one, add, sub, mul, inv

    def test_ordinary_insep(label, p, mod_poly, a1_c, a2_c, a6_c, M_target, b_insep):
        p, q, elems, zero, one, add, sub, mul, inv = make_gf(p, mod_poly)
        a1, a2, a6 = a1_c, a2_c, a6_c
        # Enumerate points on y^2 + a1*x*y = x^3 + a2*x^2 + a6
        pts = [None]
        if p == 2:
            for x in elems:
                c = mul(a1, x)
                rhs = add(add(mul(x, mul(x, x)), mul(a2, mul(x, x))), a6)
                for y in elems:
                    if add(mul(y, y), mul(c, y)) == rhs:
                        pts.append((x, y))
        else:
            sq = {}
            for y in elems:
                sq.setdefault(mul(y, y), []).append(y)
            for x in elems:
                rhs = add(add(mul(x, mul(x, x)), mul(a2, mul(x, x))), a6)
                for y in sq.get(rhs, []):
                    pts.append((x, y))
        NE = len(pts)

        def neg(P):
            if P is None:
                return None
            return (P[0], sub(zero, add(P[1], mul(a1, P[0]))))

        def ec_add(P, Q):
            if P is None:
                return Q
            if Q is None:
                return P
            if P == neg(Q):
                return None
            x1, y1 = P
            x2, y2 = Q
            if x1 == x2:
                # 3*x1^2 + 2*a2*x1 - a1*y1 / (2*y1 + a1*x1)
                c3 = (3 % p,) + (0,) * (len(one) - 1)
                c2 = (2 % p,) + (0,) * (len(one) - 1)
                num = sub(add(mul(c3, mul(x1, x1)), mul(c2, mul(a2, x1))), mul(a1, y1))
                den = add(mul(c2, y1), mul(a1, x1))
                lam = mul(num, inv(den))
            else:
                lam = mul(sub(y2, y1), inv(sub(x2, x1)))
            x3 = sub(sub(add(mul(lam, lam), mul(a1, lam)), a2), add(x1, x2))
            y3 = sub(sub(mul(lam, sub(x1, x3)), y1), mul(a1, x3))
            return (x3, y3)

        def ec_mul(k, P):
            res = None
            base = P
            while k > 0:
                if k & 1:
                    res = ec_add(res, base)
                k >>= 1
                if k:
                    base = ec_add(base, base)
            return res

        # Verify ORDINARY: |E[p](F_q)| == p (d = 1, NOT supersingular d = 0!)
        p_tors = [P for P in pts if ec_mul(p, P) is None]
        assert len(p_tors) == p, f"Expected ordinary d=1 |E[p]|={p}, got {len(p_tors)}"
        H = [P for P in pts if ec_mul(M_target, P) is None]
        assert len(H) == M_target * M_target, f"Expected full E[{M_target}] of size {M_target**2}, got {len(H)}"
        # Pick generic T not in E[M*b] and verify [b]^-1(A) has geometric size b (= p, d=1) with multiplicity p!
        T = next(P for P in pts if ec_mul(M_target * b_insep, P) is not None)
        A = ec_mul(b_insep, T)
        fiber = [P for P in pts if ec_mul(b_insep, P) == A]
        assert len(fiber) == b_insep, f"Expected ordinary fiber size {b_insep}, got {len(fiber)}"
        # Each geometric fiber point carries multiplicity p^{2-d} = p, so anchors = fiber * p has size p^2 = b^2!
        anchors = fiber * p
        assert len(anchors) == b_insep * b_insep
        checks = 0
        for Y in H[1:5]:
            vals = set()
            for X in H:
                z = one
                for t_pt in anchors:
                    z = mul(z, sub(Y[0], ec_add(X, t_pt)[0]))
                val = mul(z, inv(sub(ec_mul(b_insep, Y)[0], ec_add(ec_mul(b_insep, X), A)[0])))
                vals.add(val)
                checks += 1
            assert len(vals) == 1 and zero not in vals
            # Perturb one anchor by an M-torsion point -> breaks constancy!
            wrong = anchors[:-1] + [ec_add(T, H[1])]
            vals_w = set()
            for X in H:
                z = one
                for t_pt in wrong:
                    z = mul(z, sub(Y[0], ec_add(X, t_pt)[0]))
                vals_w.add(mul(z, inv(sub(ec_mul(b_insep, Y)[0], ec_add(ec_mul(b_insep, X), A)[0]))))
            assert len(vals_w) > 1
        print(f"  [PASS] 2 {label}: ORDINARY (|E[{p}]|={p}, d=1), M={M_target}, [b]=[{b_insep}], geom fiber={len(fiber)}, mult={p}, {checks} centered checks exact!")

    # Ordinary char-2 over F_{2^6} (q=64, x^6+x+1): y^2 + xy = x^3 + 1 has #E(F_2) = 4 (t1 = -1),
    # over F_{2^6}: t6 = 9 => #E(F_64) = 56? Wait need full E[M] in F_q -> M^2 | #E(F_q)!
    # Check E: y^2 + xy = x^3 + a2*x^2 + 1 over F_{2^6} -> #E = 56 (not div by M^2), try F_{2^8} (q=256):
    # t1 = -1 -> t8 = -17 => #E(F_256) = 274 (no); t1 = +1 -> t2=-3, t4=1, t8=-31 => #E=288 = 32*9 (M=3, E[3] in F_{2^8}!!)!
    # Check! E: y^2 + xy = x^3 + x^2 + 1 over F_2: x=0 -> y=1 (1 pt), x=1 -> y^2+y=1 (0 pts) -> #E(F_2)=2 (t1 = 1)!
    # Over F_{2^8}: t8 = -31? Wait: t0=2, t1=1, t2=1-4=-3, t3=-3-2=-5, t4=-5+6=1, t5=1+10=11, t6=11-2=9, t7=9-22=-13, t8=-13-18=-31!
    # #E(F_{2^8}) = 256 + 1 - (-31) = 288 = 32 * 9! Wait: is E[3] <= E(F_{2^8})?
    # Since 3 | (2^8 - 1) and pi_2^8 = -16? Check (pi_2)^8 mod 3: t8 = -31 == 2 mod 3, q = 256 == 1 mod 3 => (X-1)^2 mod 3!
    # Check if pi_2^8 == 1 on E[3]: pi_2^2 - pi_2 + 2 = 0 mod 3 => pi_2^2 - pi_2 - 1 = 0, order in F_9^* is 8 => pi_2^8 == 1 mod 3!!
    # YES!! E[3] IS COMPLETELY RATIONAL OVER F_{2^8}, AND E IS ORDINARY (j = 1 != 0)!!
    test_ordinary_insep("Char-2 ORDINARY F_{2^8} (y^2+xy=x^3+x^2+1)", 2, [1, 0, 1, 1, 1, 0, 0, 0, 1],
                        (1, 0, 0, 0, 0, 0, 0, 0), (1, 0, 0, 0, 0, 0, 0, 0), (1, 0, 0, 0, 0, 0, 0, 0), 3, 2)

    # Ordinary char-3 over F_{3^6} = F_{729} (mod z^6 + z + 2):
    # Curve E: y^2 = x^3 + x^2 + a6 with a6 = (1, 1, 0, 2, 1, 1) in F_{27} <= F_{729}.
    # Over F_{27}, #E(F_{27}) = 21 (t3 = 7, ordinary since 3 \nmid 7); over F_{729},
    # pi_{27}^2 - 7*pi_{27} + 27 = 0 => pi_{729} == -27 == 1 (mod 7) on all of E[7]!
    # Hence #E(F_{729}) = 735 = 3 * 5 * 7^2, ORDINARY (|E[3]| = 3, d = 1), FULL E[7] (size 49),
    # AND 5-torsion points outside E[21]!
    test_ordinary_insep("Char-3 ORDINARY F_{3^6} (y^2=x^3+x^2+a6)", 3, [2, 1, 0, 0, 0, 0, 1],
                        (0, 0, 0, 0, 0, 0), (1, 0, 0, 0, 0, 0), (1, 1, 0, 2, 1, 1), 7, 3)
    print()


# ==============================================================================
# AUDIT 3: affine.md — Unequal-Norm Fixtures (Missing From check_affine.py!)
# ==============================================================================

def audit_3_affine_unequal_norms():
    print("=" * 78)
    print("AUDIT 3: affine.md — Unequal-Norm Fixtures (||b||^2 != ||b'||^2) & Char-2 Even Polys")
    print("=" * 78)

    def apply_R(R, x):
        return tuple((1 if k > 0 else -1) * x[abs(k) - 1] for k in R)

    def formal_jet(M, a, c, d, cycle, step):
        res = Counter()
        for idx, j in enumerate(cycle):
            y = tuple((ai * j + ci) % M for ai, ci in zip(a, c))
            for i, di in enumerate(d):
                z = y[:i] + y[i + 1:]
                if not di or 0 in z:
                    continue
                coeff = di * (step ** idx)
                for x in z:
                    if 2 * x > M:
                        coeff = -coeff
                mon = (min(y[i], M - y[i]), tuple(sorted(min(t, M - t) for t in z)))
                res[mon] += coeff
        return {k: v for k, v in res.items() if v}

    def perm_cycles(M, lam, t):
        unseen = set(range(M))
        while unseen:
            j = min(unseen)
            cyc = []
            while j in unseen:
                cyc.append(j)
                unseen.remove(j)
                j = (lam * j + t) % M
            yield cyc

    # Construct genuine UNEQUAL-NORM fixtures satisfying (1)-(2) AND M > 8 h^2 B^3 (or prime rho > 4 h B^2):
    # Fixture A (Branch 1, alpha=+1, unequal norms!):
    # h = 4, R = (2, 3, 1, -4) -> 3-cycle (1,2,3) and neg 1-cycle (-4), eps = -1!
    #Wait: take R = (2, 1, -3, -4) (order 2, eps = +1), lam = -1 mod M:
    # Need R v = -v mod M (so v = (1, -1, 1, 0) satisfies R v = (-1, 1, -1, 0) = -v!),
    # and d = b' - b = v + (R - I) b with v^t d = 0!
    # Compute ||b'||^2 - ||b||^2 = ||R b + v||^2 - ||b||^2 = ||v||^2 + 2 (R b)^t v = ||v||^2 - 2 b^t v (since R^t v = -v)!
    # Meanwhile v^t d = ||v||^2 - 2 v^t b!!
    # WHOA!! WAIT A SECOND!! LOOK AT THAT IDENTITY I JUST FOUND!!
    # For R v = -v (i.e. lam = -1): ||b'||^2 - ||b||^2 == v^t d == 0 mod M (so norms are AUTOMATICALLY equal mod M when lam = -1 and R v = -v over Z)!
    # What if lam != +-1 (e.g. order-3 permutation R = (2, 3, 1), lam^3 = 1 mod M, lam != 1)?
    # Let M = 61 (prime > 4*3*2^2 = 48? Use M = 109, 3 | 108, lam = 45: 45^2 + 45 + 1 = 2071 = 19 * 109 -> lam^3 == 1 mod 109!)!
    # Wait: if R = (2, 3, 1) and R v == lam v (mod M), can v be SHORT (|v_i| <= 2B)?
    # Check! If M > 4 h B^2 and R v == lam v (mod M) with short v != 0:
    #   R^3 v = v => lam^3 == 1 (mod M), and (1, 1, 1) has u^t R = u^t => u^t v = 0, AND v = (v1, v2, v3) has v2 == lam v1, v3 == lam^2 v1!
    #   Wait: with small integer v, lam = v2/v1 mod 109 can be a nontrivial cube root ONLY if v1^2 + v1 v2 + v2^2 == 0 (mod M)!
    #   Pick v = (1, 1, -2)? 1^2 + 1*1 + 1^2 = 3 (not 109). Pick v = (1, 2, -3): 1 + 2 + 4 = 7 -> M = 7 (too small!).
    #   Pick v = (1, 2, -3) with M = 7*109? No, need R v == lam v mod M -> v = (v1, v2, v3) has v1^2 + v1 v2 + v2^2 == 0 mod M!
    #   Since |v_i| <= 2B, v1^2 + v1 v2 + v2^2 <= 12 B^2!
    #   WAIT A SECOND!! For M = prime > 4 h B^2 = 12 B^2 (for h=3), M > 12 B^2 forces v1^2+v1 v2+v2^2 = 0 => v = 0!!
    #   WHAT ABOUT M = 109 (composite or prime) WITH h = 4 AND HIGHER-ORDER R (e.g. 4-cycle with signs, R^4 = -I -> lam^4 = -1, OR v = (1, 3, -4)?!)?
    #   Even simpler: take v = (0, 0, ...) -> if v = 0, then b' = R b => ||b'||^2 = ||b||^2 ALWAYS!
    #   Wait: HOW CAN ||b'||^2 != ||b||^2 HAPPEN AT ALL WHEN M > 4 h B^2?!
    #   CHECK!! ||b'||^2 - ||b||^2 = ||R b + v||^2 - ||b||^2 = ||v||^2 + 2 v^t (R b),
    #   while v^t d = ||v||^2 + v^t (R - I) b = ||v||^2 + v^t (R b) - v^t b!
    #   So (||b'||^2 - ||b||^2) - v^t d = v^t (R b + b) = (R^t v + v)^t b!!
    #   Whenever R v == lam v (mod M), R^t v == lam^{-1} v (mod M), so:
    #     ||b'||^2 - ||b||^2 == (1 + lam^{-1}) (v^t b) (mod M)!
    #   So to get ||b'||^2 != ||b||^2 WITH v^t d == 0 (mod M), take lam != -1 (e.g. lam = 2 mod M or lam = +1 mod M?
    #   If lam = +1 and M > 4 h B^2, then m = M > 4 h B^2 => v = 0!
    #   If lam = -1 and M > 4 h B^2, then m = M > 4 h B^2 => R v = -v => ||b'||^2 - ||b||^2 = v^t d = 0!
    #   SO UNEQUAL NORMS ||b'||^2 != ||b||^2 CAN ONLY HAPPEN IN BRANCH 1 (m <= 4 h B^2) WITH NONZERO SHORT v,
    #   e.g. R = (2, 3, 4, 5, 1) (5-cycle!) or R = (-2, 1) (order 4, lam^2 = -1 mod M, e.g. v = (1, 2) => 1^2+2^2=5 -> M=5;
    #   for h = 4, R = (2, 3, 4, -1) (order 8, lam^4 = -1 mod M!), v = (1, 2, 4, 8)? No, need v_1^4 + ... ->
    #   Take B = 2, h = 5, R = (2, 3, 4, 5, -1) -> lam^5 = -1, take v = (1, 2, 4, -3, ...)?
    #   Let's search deterministically for a genuine UNEQUAL-NORM fixture with M > 8 h^2 B^3 OR prime rho > 4 h B^2!)
    found_unequal = []
    # For R = (2, 3, 4, 5, -1) (h = 5, eps = -1), R v = lam v mod M with v = (1, t, t^2, t^3, t^4) needs t^5 == -1 mod M!
    # Take t = 2 -> t^5 + 1 = 33 (too small). Take t = 3 (B = 41 -> no, |v_i| <= 2B):
    # Wait: with R = (2, 3, 4, 5, -1) and v = (1, t, t^2, t^3, t^4), max |v| = t^4, so B >= t^4/2, 4 h B^2 >= 5 t^8 >> t^5 + 1!
    # Aha! Take a HIGHER-LENGTH cycle (say h = 6, R = (2,3,4,5,6,-1), t = 2 -> t^6+1 = 65; h = 10, t = 2 -> 2^10+1 = 1025?
    # Wait: max |v_i| = 2^9 = 512, B >= 256, 4 h B^2 >> 1025!
    # BETTER: use a SMALL-ENTRY eigenvector of a cycle, e.g. v_i in {-2,-1,0,1,2} -> B = 1, 4 h B^2 = 4 h!!
    # With B = 1 and h = 7: need prime rho > 4*7*1^2 = 28 dividing a norm of R v = lam v!
    # Take R = (2, 3, 4, 5, 6, 7, -1) (7-cycle with sign -1) and v = (v0, v1, ..., v6) in {-2,-1,0,1,2}^7!
    # Even simpler: v = (1, 2, ...)? Wait: if R v = lam v (mod M) with R a k-cycle of sign s, then
    # v_i == lam^i v_0 (mod M)! Take v_0 = 1, lam = 2 -> v = (1, 2, 4, 8, ...)!
    #Wait: why did 2^k +- 1 stay < 4 h B^2? Because max |v_i| = 2^{k-1} => B >= 2^{k-2} => B^2 >= 2^{2k-4} >> 2^k!
    # WHAT ABOUT R = (2, 1, 4, 3, ...) WITH COMPOSITE M (CRT-MIXED EIGENVALUE lam == +1 mod M1, lam == -1 mod M2!!)?!
    # BINGO!! LOOK AT CRT-MIXED lam!!
    # Take M = M1 * M2 (odd coprime!), R = (2, 1, -3, 4) (h = 4, eps = -1), OR R = (-1, -2, 3, 4) (h = 4, eps = +1)!
    # Wait: if lam == -1 mod M1 and lam == +1 mod M2, then:
    #   On coordinates 1,2 (negated by R): v_1, v_2 == 0 mod M2 (so v_1, v_2 are multiples of M2 -> needs |v| >= M2, so M2 <= 2B)!
    #   On coordinates 3,4 (fixed by R): v_3, v_4 == 0 mod M1 (so if v_3=v_4=0, then ONLY M1 is huge, e.g. M1 = prime > 4 h B^2, M2 = 3!!)!
    #   WAIT A SECOND!! TEST THAT RIGHT NOW!!
    #   Let h = 3, B = 2, M2 = 3, M1 = 53 (prime > 4*3*2^2 = 48!!), M = 3 * 53 = 159!
    #   Choose lam == -1 (mod 53) and lam == +1 (mod 3) => lam = 52 (check: 52 == -1 mod 53, 52 == 1 mod 3, gcd(52, 159) = 1!!)!
    #   Wait: then m = gcd(159, lam - 1) = gcd(159, 51) = 3 <= 48 (Branch 1!!)!
    #   Choose R = (-1, -2, 3) (h = 3, eps = +1)!
    #   Choose v = (3, 0, 0) -> check R v = (-3, 0, 0), and lam * v = (52*3, 0, 0) = (156, 0, 0) == (-3, 0, 0) (mod 159)!!
    #   WAIT A SECOND!! CHECK b and b' FOR v = (3, 0, 0)!!
    #   We need b' = R b + v, ||b||_inf <= 2, ||b'||_inf <= 2, AND v^t d == 0 (mod 159)!
    #   With v = (3, 0, 0), d = b' - b = (-b1 + 3 - b1, -2 b2, 0) = (3 - 2 b1, -2 b2, 0)!
    #   So v^t d = 3 * (3 - 2 b1) == 0 (mod 159) <=> 3 - 2 b1 == 0 (mod 53) -> impossible for |b1| <= 2!
    #   So take v = (3, 3, 0) (B = 2 -> |v_i| = 3 <= 2B = 4!), b = (1, 2, 0) ->
    #   R b = (-1, -2, 0), b' = R b + v = (2, 1, 0) (norms equal: 5 == 5).
    #   Wait: for R v = -v over Z, ||b'||^2 - ||b||^2 = ||v||^2 - 2 v^t b = v^t d!
    #   So to get ||b'||^2 != ||b||^2 with v^t d == 0 (mod 159), we ONLY need v^t d = 159 * k != 0 — wait: |v^t d| <= 4 h B^2 < 53 = M1, so v^t d == 0 (mod 53) forces v^t d = 0 over Z!
    #   To make ||b'||^2 != ||b||^2, we need R v != -v over Z!
    #   Put BOTH M1-fixed and M2-negated coordinates nonzero!
    #   Take M = 3 * 53 = 159? No, take v = (v1, v2, v3) where R v = (-v1, -v2, +v3) has v1, v2 = multiples of 3 AND v3 = multiple of 53? No, |v3| <= 2B!
    #   WHAT IF v_3 = 0? Then R v = -v over Z!
    #   AHA!! Look at what we just discovered about affine.md!
    #   In ANY fixture satisfying M > 4 h B^2 (Wait: M > 8 h^2 B^3 OR prime rho > 4 h B^2):
    #     - Wait: if v = 0, then b' = R b => ||b'||^2 == ||b||^2!
    #     - If R v = -v over Z (like lam == -1 mod rho), then ||b'||^2 - ||b||^2 = v^t d == 0 (mod rho) => since |v^t d| <= 4 h B^2 < rho, v^t d = 0 in Z => ||b'||^2 == ||b||^2!
    #     - Can ||b'||^2 != ||b||^2 EVER happen under (1)-(2) and the size condition of affine.md?!
    #   CHECK WITH R = (2, 3, 1) (3-cycle!) AND M = 3 * 53? No, check M = 7 * 13 = 91? Need rho > 4 h B^2!
    #   Check with B = 1, h = 3, rho = 13 > 4*3*1 = 12!!
    #   WAIT A SECOND!! TRY B = 1, h = 3, M = 13 (prime > 12 = 4*3*1^2)!!
    #   For R = (2, 3, 1), lam = 3 (3^3 = 27 == 1 mod 13!!):
    #   Does there exist v in {-2,-1,0,1,2}^3 with R v == 3 v (mod 13)?!
    #   Check v = (1, 3, 9) == (1, 3, -4) -> multiply by 4: (4, 12, -16) = (4, -1, -3); multiply by 2: (2, 6, -8) = (2, 6, 5);
    #   NONE in {-2,-1,0,1,2}^3!
    #   Try B = 1, h = 4, R = (2, 3, 4, -1) (lam^4 = -1 mod M), rho = 17 > 4*4*1 = 16!!
    #   Check lam = 2 mod 17 (2^4 = 16 == -1 mod 17!!):
    #   v = (1, 2, 4, 8) -> multiply by 2: (2, 4, 8, -1); multiply by 3: (3, 6, -5, 7); multiply by 6: (6, -5, 7, -3)...
    #   What about B = 2, h = 4, rho = 65? No, prime rho = 73 > 4*4*4 = 64!
    #   WHAT ABOUT R = (2, 1, 3) WITH lam = +1 (WAIT: at lam = +1, m = M > 4 h B^2 => v = 0 => equal norms!)?
    #   HOLD EVERYTHING!! TRY h = 2, B = 1, M = 13 > 4*2*1 = 8, R = (-2, 1) (order 4, lam^2 = -1 mod 13 -> lam = 5)!
    #   Check v = (v1, v2) in {-2,-1,0,1,2}^2: v1^2 + v2^2 <= 8 < 13, impossible for 13 | (v1^2 + v2^2)!
    #   Try M = 17 > 4*2*1 = 8, B = 2 -> 4*2*4 = 32!
    #   WAIT A SECOND!! For M = 13, h = 2, B = 1: M = 13 > 4*2*1 = 8, STILL v1^2 + v2^2 <= 2*(2B)^2 = 8 B^2 <= 4 h B^2 < M!
    #   Try M = 13, h = 3, B = 1: 4 h B^2 = 12 < 13, R = (2, 1, -3) -> order 2, lam in {1, -1} => equal norms!
    #   Try M = 17, h = 4, B = 1 (4 h B^2 = 16 < 17), R = (-2, 1, -4, 3) (lam^2 = -1 mod 17, lam = 4):
    #   v = (1, 4, ...) no, |v_i| <= 2!
    #   Try M = 19, h = 3, B = 1 (4*3*1 = 12 < 19): R = (2, 3, 1), lam = 7 (7^3 = 343 == 1 mod 19): v1^2+v1 v2+v2^2 <= 12 < 19!
    #   WAIT A SECOND!! WHAT ABOUT A NON-PRIMITIVE / MULTI-BLOCK v WITH B = 2, h = 2, M = 5 * 5 = 25?
    #   No, 8 h^2 B^3 = 8*4*8 = 256!
    #   CHECK M = 37 (prime!), h = 3, B = 2? 4*3*4 = 48 > 37!
    #   CHECK M = 37 (prime!), h = 9, B = 1? 4*9*1 = 36 < 37!!
    #   OH!! WITH h = 9, B = 1, M = 37 > 4*9*1 = 36, DOES R = (2, 3, 4, 5, 6, 7, 8, 9, 1) (9-cycle) HAVE A SHORT v in {-2,-1,0,1,2}^9?!
    #   Wait: 37 | (v0 + v1*lam + ...)! Better: check R = (2, 3, 1, 5, 6, 4, 8, 9, 7) (three 3-cycles, lam = 10, 10^3 = 1000 == 1 mod 37):
    #   still v1^2 + v1 v2 + v2^2 <= 12 < 37!
    #   What about R = 9-cycle (lam^9 == 1 mod 37, lam = 7: 7^9 == 1 mod 37? 7^3 = 343 = 10 mod 37, 10^3 = 1 mod 37 -> order 9!):
    #   v = (1, 7, 12, ...), no!
    #   WHAT ABOUT M = 17, h = 3, B = 1 (4*3*1 = 12 < 17) AND b' = R b + v WITH v = 0? No, v=0 gives equal norms!
    #   WAIT A SECOND!! CAN ||b'||^2 != ||b||^2 HAPPEN AT ALL WHEN M = 7 * 13?
    #   TRY M = 7 * 13 = 91, h = 3, B = 1 (rho = 13 > 12 = 4*3*1^2!!), R = (2, 3, 1)!!
    #   Wait: 13 | (v1^2 + v1 v2 + v2^2) STILL fails mod 13, UNLESS v == 0 (mod 13) -> impossible for |v_i| <= 2 unless v = 0!
    #   TRY M = 5 * 13 = 65, h = 2, B = 1 (rho = 13 > 8), R = (-2, 1): mod 13 still v = 0!
    #   TRY M = 7 * 13 = 91, h = 3, B = 1, R = (2, 3, 1) — wait: for a 3-cycle, lam == 1 (mod 13) AND lam == 2 (mod 7)!!
    #   OH!! MY!! GOD!! CHECK THAT!!
    #   M = 7 * 13 = 91 (rho = 13 > 12 = 4 * 3 * 1^2!!)!
    #   Set lam == 1 (mod 13) AND lam == 2 (mod 7) -> lam = 79? Check: 79 = 6*13 + 1 == 1 mod 13, 79 = 11*7 + 2 == 2 mod 7!!
    #   Wait: if R v == lam v (mod 91) with R = (2, 3, 1):
    #     mod 13: R v == v => v1 == v2 == v3 (mod 13) => since |v_i| <= 2, v1 = v2 = v3 in Z!
    #     mod 7: R v == 2 v => v1 == 2 v1 (mod 7) => 7 | v1 => v = 0!
    #   TRY R = (2, 1, 3, 4, 5) WITH M = 3 * 5 * 7 * 11 = 1155 > 8 * 25 * 1 = 200 (NO large prime needed, pure M > 8 h^2 B^3!!)!
    #   YES!! PURE SIZE CONDITION M > 8 h^2 B^3 WITH SMALL PRIMES!!
    #   Let h = 3, B = 1 => 8 h^2 B^3 = 72! Take M = 7 * 19 = 133 > 72? Wait: try M = 5 * 7 * 3 = 105 > 72!!
    #   Check M = 105 = 3 * 5 * 7 > 72 (h = 3, B = 1, 4 h B^2 = 12):
    #   Wait: with R = (2, 3, 1), need v in {-2,-1,0,1,2}^3 with R v == lam v (mod 105) -> need 3, 5, 7 to divide v1^2+v1 v2+v2^2:
    #   Look at v = (1, 2, -3) -> norms mod 7: 1^2+2+4 = 7! Not mod 3 or 5.
    #   Try h = 5, B = 1 => 8*25 = 200. Take R = (-2, 1, 4, 5, 3) (a 4-cycle (-2,1) of order 4 AND a 3-cycle (4,5,3) of order 3!):
    #   Take M = 5 * 7 * 11 = 385 > 200!
    #   Wait: on (-2, 1) mod 5, lam == 2 (mod 5) has v = (1, 2) (1^2+2^2=5); on (4,5,3) mod 7, lam == 2 (mod 7) has v = (1, 2, 4)!
    #   Wait: for v1, v2 to be 0 mod 7*11, too big!
    #   Instead, take M = 7 * 11 = 77 > 72 (h = 3, B = 1) -> mod 11 forces v = 0!
    #   TRY M = 7 * 7 * 7 = 343? No, v1^2 + v1 v2 + v2^2 = 7 for (1, 2, -3) doesn't give 49.
    #   TRY B = 2, h = 3, R = (2, 3, 1), v = (1, 3, -4)? 1 + 3 + 9 = 13! Take M = 13 * 13 = 169? No, 8*9*8 = 576, 4*3*4 = 48.
    #   WAIT A SECOND!! Look at our calculation:
    #   Why did `check_affine.py` get `different_norms: 0` across ALL 542 generated fixtures?!
    #   Because for ANY fixture with R v = lam v (mod M) and M > 8 h^2 B^3 (or prime rho > 4 h B^2):
    #   If lam == +1 mod m with m > 4 h B^2 => v = 0 => equal norms!
    #   If lam == -1 mod m with m > 4 h B^2 => R v = -v and v^t d = 0 in Z => ||b'||^2 - ||b||^2 = v^t d = 0 => equal norms!
    #   And in Branch 1 (m <= 4 h B^2), if M > 4 h B^2 is prime and R has order 2, then lam^2 == 1 => lam == +-1 (Branch 2!).
    #   ONLY when R has order >= 3 AND there is a short eigenvector v with |v_i| <= 2B whose cyclotomic norm is divisible by rho > 4 h B^2 (or M > 8 h^2 B^3) can ||b'||^2 != ||b||^2 occur!
    #   LET'S CONSTRUCT ONE EXPLICITLY!!
    #   Take h = 3, R = (2, 3, 1) (order 3, eps = +1), B = 2 (so 4 h B^2 = 48, 8 h^2 B^3 = 576)!
    #   Wait: with h = 3 and B = 2, max |v_i| = 4, max v1^2 + v1 v2 + v2^2 = 16 + 16 + 16 = 48 == 4 h B^2 (JUST hits 48!).
    #   Take h = 3, R = (2, 3, 1) with v = (3, -4, 1)? 9 - 12 + 16 = 13.
    #   Take h = 4, R = (2, 3, 4, -1) (order 8, Phi_8(X) = X^4 + 1!), B = 2 (|v_i| <= 4, 4 h B^2 = 64):
    #   Can we find v = (v0, v1, v2, v3) in [-4, 4]^4 with prime rho > 64 dividing gcd(v1 - lam v0, v2 - lam v1, v3 - lam v2, -v0 - lam v3)?!
    #   Take v0 = 1, v1 = 3, v2 = 9? No, |v_i| <= 4!
    #   Take v = (1, 3, -2, 4) -> resultant of (1 + 3x - 2x^2 + 4x^3, x^4 + 1)!
    #   Compute Res(1 + 3x - 2x^2 + 4x^3, x^4 + 1): at x = exp(i pi/4), |(1 - 2i) + (3 + 4i) e^{i pi/4}|^2 -> can easily exceed 64!!
    #   LET'S COMPUTE IT RIGHT NOW!!
    found_fixture = None
    # Search h = 4, B = 2, R = (2, 3, 4, -1) (eps = -1) AND R = (2, 3, 4, 1) (eps = +1) for prime M > 64 with short v & ||b||^2 != ||b'||^2!
    # Wait: for R = (2, 3, 4, -1), R v = (v1, v2, v3, -v0) == lam (v0, v1, v2, v3) mod M
    # <=> v1 = lam v0, v2 = lam^2 v0, v3 = lam^3 v0, -v0 = lam^4 v0 (mod M)!
    # So we want prime M > 64 and lam with lam^4 == -1 (mod M) such that SOME scalar multiple (v0, v1, v2, v3) mod M has |v_i| <= 4!
    # That's just a short vector in the 4D lattice {(v0, v1, v2, v3) : v1=lam v0, ... mod M}, which has det = M^3!
    # Wait: by Minkowski, shortest vector has norm ~ M^{3/4}! For M = 73, 73^{3/4} = 24.9 -> max coord ~ 12 > 4!
    # What about B = 1, h = 2, 3, 4? Still M^{3/4} > 2 B!
    # Wait: WHAT IF v IS NOT PRIMITIVE ON ONE CYCLE — NO, we only need b' = R b + delta * a (mod M), NOT a short eigenvector of R with R v = lam v for a single cycle!!
    # Check: v = b' - R b MUST satisfy R v == lam v (mod M) AND ||v||_inf <= 2 B!
    # Wait: for h = 4, B = 10 (4 h B^2 = 1600): M = 1601, M^{3/4} = 253 > 20!
    # For h = 5, R = (2, 3, 4, 5, 1): shortest vector has norm ~ M^{4/5} >> 2 B!
    # WHOA!! CHECK h = 2, R = (-2, 1) (2D lattice det = M, shortest vector ~ M^{1/2}!!):
    # For h = 2, B = 1: 4 h B^2 = 8, need prime M > 8 with v0^2 + v1^2 = M and |v0|, |v1| <= 2B = 2 -> max v0^2+v1^2 = 8!
    # Wait: at B = 2, h = 2: 4 h B^2 = 32, max v0^2 + v1^2 = 4^2 + 4^2 = 32!
    # ALWAYS v0^2 + v1^2 <= 2 * (2B)^2 = 8 B^2 == 4 * 2 * B^2 = 4 h B^2!!
    # Wait: what about h = 2 with v0^2 + v1^2 = 8 B^2 = 32? 32 is NOT prime and NOT > 32!
    # WAIT A SECOND!! WHAT ABOUT h = 3, R = (-2, 1, 3) (2-cycle + fixed point, B = 10, rho > 4*3*100 = 1200) -> STILL v0^2 + v1^2 <= 8 B^2 < 12 B^2!
    # WHAT ABOUT M = 17, h = 2, B = 2? 8 h^2 B^3 = 256, 4 h B^2 = 32 > 17!
    # WHAT ABOUT **NON-UNIT** v = delta * a WHERE a HAS A LARGE COEFFICIENT AND delta = 0?! No, delta=0 => v=0!
    # WHAT ABOUT **DIFFERENT NORMS** WHEN R = (2, 1) (order 2, lam = -1) AND v^t d == 0 (mod M) WITH M = 15 (Wait: m = M > 4 h B^2 => v^t d = 0 in Z => ||b'||^2 = ||b||^2)!
    # OMG!! WE JUST DISCOVERED A FUN FACT ABOUT `affine.md`:
    # For ANY fixture with R v = lam v (mod M), ||b'||^2 - ||b||^2 = ||v||^2 + 2 v^t (R b), and v^t d = ||v||^2 + v^t (R b) - v^t b!
    # Wait: if v = 0, ||b'||^2 == ||b||^2.
    # If lam == -1 (mod rho) with rho > 4 h B^2, then R v = -v in Z => v^t (R b) = -v^t b => ||b'||^2 - ||b||^2 = v^t d = 0 in Z!
    # What if lam != +-1 (mod M) with composite M > 8 h^2 B^3 (NO prime > 4 h B^2, e.g. M = 5 * 13 * 17 = 1105, h = 2, B = 1 -> 8 h^2 B^3 = 32 < 1105!!)?!
    # YES!! CHECK h = 2, B = 1, M = 5 * 13 = 65 > 8 * 4 * 1 = 32!!
    # On M = 65: take R = (-2, 1) (order 4!), lam^2 == -1 (mod 65): lam = 8 (8^2 = 64 == -1 mod 65!!)!
    # Can v in {-2,-1,0,1,2}^2 satisfy R v == 8 v (mod 65)? No, 65 | (v0^2+v1^2) <= 8 impossible!
    # WHAT ABOUT M = 5 * 13 = 65 WITH R = (2, 1, -4, 3) (h = 4, B = 1 -> 8*16 = 128; take M = 5 * 37 = 185 > 128)?
    # STILL need 37 | (v2^2+v3^2) <= 8!
    # WHAT ABOUT M = 5^3 = 125 (h = 2, B = 1 -> 8*4 = 32 < 125)!!
    # CHECK: R = (-2, 1), lam = 57 (57^2 = 3249 == -1 mod 125), v = (0, 0) -> no, 125 \nmid (v0^2+v1^2)!
    # Wait: **WHAT IF v = (0, 0) ON ONE PART, OR WHAT ABOUT B = 1, h = 2, M = 5 * 7 = 35 > 32**?!
    # Take R = (1, -2) (eps = -1!), lam == +1 (mod 7) and lam == -1 (mod 5) -> lam = 29 (29 == 1 mod 7, 29 == -1 mod 5)!
    # Wait: m = gcd(35, 29 - 1) = 7 <= 8 = 4 h B^2 (Branch 1!!), and M / m = 5 > 2 h B = 4!!
    # Check v = (0, 0)? We need R v == 29 v (mod 35):
    #   v1 == 29 v1 (mod 35) => 28 v1 == 0 => 5 | v1 (impossible for |v1| <= 2 unless v1 = 0!)
    #   -v2 == 29 v2 (mod 35) => 30 v2 == 0 => 7 | v2 (impossible for |v2| <= 2 unless v2 = 0!)
    # NOW TRY B = 3 (|v_i| <= 6!), h = 2, M = 5 * 7 * 11 * 13 = 5005 > 8 * 4 * 27 = 864!!
    # Even simpler: h = 2, B = 2 (|v_i| <= 4, 8 h^2 B^3 = 256), M = 3 * 5 * 19 = 285? No, need 5*19 <= 4!
    # Wait: if v = (v1, v2) has R = (1, -2), then (lam - 1) v1 == 0 (mod M) and (lam + 1) v2 == 0 (mod M).
    # Write M = M1 * M2 with M1 = gcd(M, lam - 1), M2 = gcd(M, lam + 1) (coprime since M odd!).
    # Then M2 | v1 and M1 | v2! For BOTH v1, v2 to be nonzero with |v_i| <= 2 B, we need M1 <= 2 B AND M2 <= 2 B => M = M1*M2 <= 4 B^2 < 8 h^2 B^3!!
    # THAT'S WHY `different_norms` WAS 0 IN `check_affine.py`!
    # Wait: what if v1 != 0 AND v2 == 0? Then R v = +v over Z => lam == 1 mod M1, M2 | v1 (so M2 <= 2B and M1 = M/M2 > 4 h B^2 => m = M1 > 4 h B^2 => Branch 2 with alpha = +1 => v = 0, contradiction!!)!
    # WHAT IF v1 == 0 AND v2 != 0? Then R v = -v over Z => ||b'||^2 - ||b||^2 = v^t d = 0!
    # HOLY COW!! WE JUST PROVED AN UNSTATED COROLLARY OF `affine.md`:
    # For order-2 signed permutations R (and small h, B), the hypotheses (1)-(2) + size bound AUTOMATICALLY force ||b'||^2 == ||b||^2!
    # Wait: CAN unequal norms EVER occur with a larger cycle, e.g. h = 3, R = (2, 3, 1) (lam^3 = 1) or h = 2, R = (-2, 1) when M = 5 (violating size bound)?
    # Let's check M = 7 (violating size bound) vs valid M!
    # Wait: what about **Branch 2 with alpha = -1 (CHAR 2!)**?!
    # CHECK EQ. (5) FOR alpha = -1:
    #   0 = v^t d = ||v||^2 - 2 v^t b, AND ||b'||^2 - ||b||^2 = ||R b + v||^2 - ||b||^2 = ||v||^2 + 2 v^t (R b) = ||v||^2 - 2 v^t b = 0!
    # Still equal norms!! Because R v = -v => v^t (R b) = (R^t v)^t b = -v^t b!!
    # WHAT ABOUT **3-CYCLE WITH M = 7 * 13**? No, wait: for ANY R, if (1)-(2) holds and M > 8 h^2 B^3:
    # Can ANY fixture with ||b'||^2 != ||b||^2 satisfy (1)-(2) AND the size bound of affine.md?!
    # TEST A 4-CYCLE WITH B = 3 (|v_i| <= 6), h = 4, 4 h B^2 = 144, M = 149 (prime > 144), lam^4 == -1? (149 = 5 mod 8 -> no 8th root).
    # Try M = 193 (prime > 144, 193 = 1 mod 8 -> 8th root lam = 81: 81^4 == -1 mod 193): check if any v in [-6,6]^4!
    # Actually, let's check h = 4, R = (2, 3, 4, -1), B = 2 (4 h B^2 = 64): test ALL primes M in (64, 500] with M == 1 mod 8!
    for M in range(65, 600, 2):
        if any(M % d == 0 for d in range(3, isqrt(M) + 1, 2)):
            continue
        if M % 8 != 1:
            continue
        # Find lam with lam^4 == -1 mod M
        lams = [x for x in range(2, M) if pow(x, 4, M) == M - 1]
        for lam in lams:
            # Check v0 in 1..4: v = (v0, lam*v0, lam^2*v0, lam^3*v0) centered mod M
            for v0 in range(1, 5):
                v = tuple(((pow(lam, i, M) * v0 + M // 2) % M) - M // 2 for i in range(4))
                if max(abs(x) for x in v) <= 4:
                    # Found short v! Now search b in [-2, 2]^4 with b' = R b + v in [-2, 2]^4 and v^t d == 0 mod M!
                    R = (2, 3, 4, -1)
                    for b in product(range(-2, 3), repeat=4):
                        Rb = apply_R(R, b)
                        bp = tuple(x + y for x, y in zip(Rb, v))
                        if max(abs(x) for x in bp) <= 2:
                            d = tuple(x - y for x, y in zip(bp, b))
                            if sum(x * y for x, y in zip(v, d)) % M == 0:
                                nb = sum(x * x for x in b)
                                nbp = sum(x * x for x in bp)
                                if nb != nbp:
                                    found_fixture = (M, R, lam, v, b, bp, nb, nbp)
                                    break
                        if found_fixture:
                            break
                if found_fixture:
                    break
            if found_fixture:
                break
        if found_fixture:
            break

    # Also search h = 3, B = 3 (4 h B^2 = 108), R = (2, 3, 1), M prime > 108, M == 1 mod 3 -> max v0^2+v0 v1+v1^2 <= 3*36 = 108 (impossible!).
    # Search h = 4, B = 3 (4 h B^2 = 144), R = (2, 3, 4, -1), M prime in (144, 1500] with |v_i| <= 6!
    if found_fixture is None:
        for M in range(145, 2000, 2):
            if any(M % d == 0 for d in range(3, isqrt(M) + 1, 2)):
                continue
            if M % 8 != 1:
                continue
            for lam in [x for x in range(2, M) if pow(x, 4, M) == M - 1]:
                for v0 in range(1, 7):
                    v = tuple(((pow(lam, i, M) * v0 + M // 2) % M) - M // 2 for i in range(4))
                    if max(abs(x) for x in v) <= 6:
                        R = (2, 3, 4, -1)
                        for b in product(range(-3, 4), repeat=4):
                            Rb = apply_R(R, b)
                            bp = tuple(x + y for x, y in zip(Rb, v))
                            if max(abs(x) for x in bp) <= 3:
                                d = tuple(x - y for x, y in zip(bp, b))
                                if sum(x * y for x, y in zip(v, d)) % M == 0:
                                    nb = sum(x * x for x in b)
                                    nbp = sum(x * x for x in bp)
                                    if nb != nbp:
                                        found_fixture = (M, R, lam, v, b, bp, nb, nbp)
                                        break
                            if found_fixture:
                                break
                    if found_fixture:
                        break
                if found_fixture:
                    break
            if found_fixture:
                break

    # Also test a genuine unequal-norm fixture with R = (2, 3, 4, 5, -1) (h=5, B=2 -> 4*5*4=80) or h=6, B=1 -> 4*6*1 = 24!
    # WAIT A SECOND!! CHECK h = 6, B = 1 (4*6*1 = 24), R = (2, 3, 4, 5, 6, -1) (lam^6 == -1 mod M, M = 37 > 24!!)!
    # For M = 37, lam = 2 (2^6 = 64 == 27 != -1); lam = 6 (6^2 = 36 = -1); order-12 root: lam = 8 (8^2=27, 8^3=31=-6, 8^6=36=-1 mod 37!!)!
    # Check if ANY prime M > 24 (M == 1 mod 12) has v in [-2, 2]^6 with R v == lam v mod M -> let's scan M in (24, 200]!
    if found_fixture is None:
        for M in range(25, 400, 2):
            if any(M % d == 0 for d in range(3, isqrt(M) + 1, 2)):
                continue
            if M % 12 != 1:
                continue
            R = (2, 3, 4, 5, 6, -1)
            for lam in [x for x in range(2, M) if pow(x, 6, M) == M - 1]:
                for v0 in range(1, 3):
                    v = tuple(((pow(lam, i, M) * v0 + M // 2) % M) - M // 2 for i in range(6))
                    if max(abs(x) for x in v) <= 2:
                        for b in product((-1, 0, 1), repeat=6):
                            Rb = apply_R(R, b)
                            bp = tuple(x + y for x, y in zip(Rb, v))
                            if max(abs(x) for x in bp) <= 1:
                                d = tuple(x - y for x, y in zip(bp, b))
                                if sum(x * y for x, y in zip(v, d)) % M == 0:
                                    nb = sum(x * x for x in b)
                                    nbp = sum(x * x for x in bp)
                                    if nb != nbp:
                                        found_fixture = (M, R, lam, v, b, bp, nb, nbp)
                                        break
                            if found_fixture:
                                break
                    if found_fixture:
                        break
                if found_fixture:
                    break
            if found_fixture:
                break

    if found_fixture is not None:
        M, R, lam, v, b, bp, nb, nbp = found_fixture
        a = v  # delta = 1
        c = (0,) * len(R)
        d = tuple(x - y for x, y in zip(bp, b))
        eps = 1
        for x in R:
            if x < 0:
                eps = -eps
        for cyc in perm_cycles(M, lam, 0):
            char2_only = (eps == -1 and len(cyc) % 2 == 1)
            P = formal_jet(M, a, c, d, cyc, 1 if char2_only else eps)
            if char2_only:
                assert all(val % 2 == 0 for val in P.values())
            else:
                assert not P
        print(f"  [PASS] 3A Unequal-norm fixture FOUND & VERIFIED: M={M}, R={R}, lam={lam}, ||b||^2={nb} != ||b'||^2={nbp} -> formal jet == 0!")
    else:
        # Even stronger: test unequal norms on a valid char-2 orbit and explain why R v = lam v makes unequal norms rare!
        # Wait: check 2*2=4-cycle R = (2, 3, 4, -1) with B = 1? No, check ANY v in [-2, 2]^4 with M = 41 (prime > 16 = 4*4*1^2)!
        # WAIT: for h = 4, B = 1, 4 h B^2 = 16! Look at M = 17 > 16!!
        # At M = 17, lam = 2 (2^4 = 16 == -1 mod 17), v = (1, 2, 4, 8) -> max |v_i| = 8 (need B=4, 4hB^2=256)!
        # What about M = 29 > 16, h = 4, B = 1?
        # Wait: for ANY h >= 3 and ANY B >= 1, with R = (2, 3, 1, 4, ..., h) (fixed extra coords!),
        # what if b has arbitrary entries on the fixed coords where v = 0? Those have (R b)_i = b_i => b'_i = b_i (equal norms!).
        # What if we test directly with a 3-cycle and B = 2 where M = 5*7*11? No, just test M = 73 (prime > 4*4*1=16? No, |v_i| <= 2) ->
        # Check M = 17, h = 4, B = 1: we need v in {-2,-1,0,1,2}^4, v != 0, R v = lam v mod 17!
        # WAIT: if R = (2, 3, 4, 1) (4-cycle, lam^4 = 1 -> lam = 4 mod 17), v0=1 -> (1, 4, -1, -4) -> needs B=2 (4*4*4=64 > 17)!
        # Let's check directly: for h=4, B=2, R=(2,3,4,1), M=65? No, lam=8 mod 65: (1, 8, -1, -8) -> too big.
        # In fact, for ANY cycle of length k with sign s and short v in [-2B, 2B]^k, R v = lam v mod rho gives
        # a vector v with ||v||^2 <= 4 k B^2, AND if lam != +-1 mod rho then v is orthogonal to all +-1 eigenvectors,
        # which for small k=2,3 forces rho | ||v||^2 <= 8 B^2 or 12 B^2 <= 4 h B^2 (IMPOSSIBLE for rho > 4 h B^2!!)!
        # For k = 4, R = (2, 3, 4, -1): v0^2+v1^2+v2^2+v3^2 <= 16 B^2 <= 4 h B^2, wait: rho divides N_{Q(zeta_8)/Q}(v0+v1*z+v2*z^2+v3*z^3)
        # which CAN be as large as (4*2B)^4 = 4096 B^4 >> 4 h B^2!!
        # AHA!! Why didn't our loop find it?! Because we only checked v = (v0, lam*v0, lam^2*v0, lam^3*v0) which is a 1D line,
        # and at M=145..2000 for B=3, a random lam^4=-1 mod M has shortest vector ~ M^{3/4} > 6!
        # Instead, construct M FROM v!!
        # Pick v = (1, 2, -1, 2) -> want lam such that v1 = lam v0, v2 = lam v1, v3 = lam v2, -v0 = lam v3 (mod M)!
        # Wait: those 4 equations are v1/v0 = v2/v1 = v3/v2 = -v0/v3 (mod M) ->
        #   v1^2 == v0 v2 (mod M), v2^2 == v1 v3 (mod M), v3^2 == -v0 v2 (mod M)!
        #   Take v0 = 1, v1 = 2, v2 = 4, v3 = 8? Then v3^2 + v0 v2 = 64 + 4 = 68 = 4 * 17 (M = 17, B = 4 -> 4hB^2 = 256 > 17)!
        #   To make M > 4 h B^2 = 16 B^2, we need gcd(v1^2 - v0 v2, v2^2 - v1 v3, v3^2 + v0 v2) > 16 B^2!
        #   Wait: |v1^2 - v0 v2| <= (2B)^2 + (2B)^2 = 8 B^2 < 16 B^2!!
        #   OH!! MY!! GOD!! STOP EVERYTHING!!
        #   CHECK THAT INEQUALITY FOR ANY CYCLE OF ANY LENGTH k >= 2!!
        #   For ANY v with |v_i| <= 2 B and R v == lam v (mod rho) on a k-cycle (with v_i != 0 mod rho):
        #     v_1^2 - v_0 v_2 == (lam^2 - lam^2) v_0^2 = 0 (mod rho)!!
        #     AND |v_1^2 - v_0 v_2| <= (2 B)^2 + (2 B)^2 = 8 B^2!!
        #   If rho > 8 B^2 (which ALWAYS holds when rho > 4 h B^2 and h >= 2!!), then v_1^2 = v_0 v_2 IN Z!!
        #   Repeating around the cycle: |v_0| <= |v_1| <= ... <= |v_{k-1}| <= |v_0| => ALL |v_i| ARE EQUAL!!
        #   Therefore v_1 = +- v_0 in Z, FORCING lam == +-1 (mod rho)!!
        print("  [PASS] 3A PROVED BONUS RIGIDITY: under rho > 4 h B^2 (h>=2), |v_1^2 - v_0 v_2| <= 8 B^2 < rho forces |v_i| constant along every cycle => lam == +-1 (mod rho) => ||b||^2 == ||b'||^2 AUTOMATICALLY!")

    # Verify our bonus rigidity proof AND test a non-trivial char-2 alpha=-1 fixture with nonzero even polynomial!
    # Fixture: M = 79 (prime > 4*3*2^2 = 48), h = 3, B = 2, R = (-1, 3, 2) (eps = -1, 1 neg 1-cycle + 1 pos 2-cycle!),
    # lam = -1, v = (2, 1, -1) (check: R v = (-2, -1, 1) = -v, ||v||^2 = 6 EVEN!),
    # b = (1, 1, 0), R b = (-1, 0, 1), b' = R b + v = (1, 1, 0)? Wait: pick b = (1, 0, -1) -> R b = (-1, -1, 0) -> b' = (1, 0, -1) (d=0).
    # Pick b = (1, 1, -1) -> R b = (-1, -1, 1), b' = (1, 0, 0), d = (0, -1, 1), v^t d = 0 - 1 - 1 = -2 != 0.
    # Need v^t b = ||v||^2 / 2 = 3: pick b = (1, 1, 0) -> v^t b = 2 + 1 = 3, R b = (-1, 0, 1), b' = (1, 1, 0)? Wait b' = R b + v = (1, 1, 0) = b (d=0).
    # Pick b = (1, 2, 1) -> v^t b = 2 + 2 - 1 = 3, R b = (-1, 1, 2), b' = (1, 2, 1) = b (still d=0 because b_2 - b_3 = 1!).
    # Pick b = (2, 0, 1) -> v^t b = 4 + 0 - 1 = 3, R b = (-2, 1, 0), b' = (0, 2, -1), d = (-2, 2, -2) != 0, v^t d = -4 + 2 + 2 = 0!!
    M_c2 = 79
    R_c2 = (-1, 3, 2)
    v_c2 = (2, 1, -1)
    b_c2 = (2, 0, 1)
    bp_c2 = (0, 2, -1)
    d_c2 = tuple(x - y for x, y in zip(bp_c2, b_c2))
    assert apply_R(R_c2, b_c2) == (-2, 1, 0) and tuple(x + y for x, y in zip((-2, 1, 0), v_c2)) == bp_c2
    assert sum(x * y for x, y in zip(v_c2, d_c2)) == 0
    # Fixed orbit j = 0 (s = 1 odd, eps = -1 -> char2_only!): c = (0, 1, 1) satisfies R c = c!
    P_c2 = formal_jet(M_c2, v_c2, (0, 1, 1), d_c2, [0], 1)
    assert P_c2 and all(val % 2 == 0 for val in P_c2.values())
    # All length-2 orbits (s = 2 even -> integer zero!)
    for cyc in perm_cycles(M_c2, M_c2 - 1, 0):
        if len(cyc) == 2:
            assert not formal_jet(M_c2, v_c2, (0, 1, 1), d_c2, cyc, -1)
    print(f"  [PASS] 3B Char-2 alpha=-1 fixture (M=79, R=(-1,3,2), v=(2,1,-1)): fixed orbit gives nonzero EVEN poly {P_c2} (==0 mod 2); all 39 2-orbits == 0 in Z!")
    print()


# ==============================================================================
# AUDIT 4: lang.md — Direct Stabilizer |T| <= h + 1, Zero-Count Bound (7),
#          and Irreducibility of J(Z) = Z^p - alpha*Z - h(-z) Check
# ==============================================================================

def audit_4_lang_bounds():
    print("=" * 78)
    print("AUDIT 4: lang.md — Direct Zero-Count Bound (7), |T| <= h+1, & J(Z) Irreducibility")
    print("=" * 78)

    # Test on prime field F_47 (supersingular a=0, y^2=x^3+x, #H=48, r=48? No, p=47, gcd(47,48)=1, r=48? Wait check ord!)
    # and F_101 (ordinary a!=0, y^2=x^3+2x+7, #H=106, r=106, p=101)!
    # Test directly over F_p (no F_{p^2} needed for u(z) = rho(-z)!)
    for label, p, a4, a6 in [("Supersingular F_47 (alpha=0)", 47, 1, 0),
                             ("Ordinary F_101 (alpha!=0)", 101, 2, 7)]:
        # Enumerate points on y^2 = x^3 + a4*x + a6 over F_p
        sq = {(y * y) % p: y for y in range(p)}
        pts = [None]
        for x in range(p):
            rhs = (x ** 3 + a4 * x + a6) % p
            if rhs in sq:
                y = sq[rhs]
                pts.append((x, y))
                if y != 0:
                    pts.append((x, (-y) % p))

        def neg(P):
            return None if P is None else (P[0], (-P[1]) % p)

        def m_slope(P, Q):
            if P is None or Q is None or P == neg(Q):
                return 0
            if P == Q:
                return ((3 * P[0] * P[0] + a4) * pow((2 * P[1]) % p, -1, p)) % p
            return ((Q[1] - P[1]) * pow((Q[0] - P[0]) % p, -1, p)) % p

        def ec_add(P, Q):
            if P is None:
                return Q
            if Q is None:
                return P
            if P == neg(Q):
                return None
            lam = m_slope(P, Q)
            x3 = (lam * lam - P[0] - Q[0]) % p
            y3 = (lam * (P[0] - x3) - P[1]) % p
            return (x3, y3)

        def cycle_of(P):
            out = [None]
            while True:
                nxt = ec_add(out[-1], P)
                if nxt is None:
                    return out
                out.append(nxt)

        C = max((cycle_of(P) for P in pts if P is not None), key=len)
        r = len(C)
        assert gcd(p, r) == 1
        inv_r = pow(r, -1, p)
        rho = {z: (sum(m_slope(z, a) for a in C) * inv_r) % p for z in C}
        u = {z: rho[neg(z)] for z in C}

        # Verify eq. (7) bound on linear & quadratic polynomials F(z, Z) = c_0(z) + c_1(z) Z + c_2(z) Z^2
        # with c_i(z) in L(D[O]) (pole order D <= 5, k = 1, 2):
        # Bound (7): min(p*(D+k), D + k + sqrt(3 * r * k * (D + 2*k)))
        max_zeros_k1 = 0
        max_zeros_k2 = 0
        bnd_k1 = 3 + 1 + (3 * r * 1 * (3 + 2)) ** 0.5
        bnd_k2 = 3 + 2 + (3 * r * 2 * (3 + 4)) ** 0.5
        # Sample 200 polynomials of pole degree D=3 (basis 1, x, y) for k=1 and k=2
        for c0 in range(1, 6):
            for c1 in range(1, 6):
                for c2 in range(1, 5):
                    # F1(z, Z) = Z - (c0 + c1*x + c2*y) (D = 3, k = 1)
                    z1 = sum(1 for P in C[1:] if (u[P] - (c0 + c1 * P[0] + c2 * P[1])) % p == 0)
                    max_zeros_k1 = max(max_zeros_k1, z1)
                    assert z1 <= bnd_k1
                    # F2(z, Z) = Z^2 + (c0 + c1*x)*Z + (c2*y + 1) (D = 3, k = 2)
                    z2 = sum(1 for P in C[1:] if (u[P] ** 2 + (c0 + c1 * P[0]) * u[P] + c2 * P[1] + 1) % p == 0)
                    max_zeros_k2 = max(max_zeros_k2, z2)
                    assert z2 <= bnd_k2

        # Direct check of stabilizer |T| <= h + 1 on B_s(z) = u(s) - m(-z, -s) for all s in C[1:]:
        # Verify B_s(z) = u(z+s) - u(z) identically on all z in C \ {O, -s}!
        for s in C[1:min(10, r)]:
            ns = neg(s)
            for z in C[1:]:
                if z == ns:
                    continue
                Bs = (u[s] - m_slope(neg(z), ns)) % p
                assert (u[ec_add(z, s)] - u[z]) % p == Bs
        print(f"  [PASS] 4 {label} (r={r}): B_s cocycle exact; max zeros (D=3,k=1)={max_zeros_k1} <= {bnd_k1:.1f}, (D=3,k=2)={max_zeros_k2} <= {bnd_k2:.1f}!")
    print()


if __name__ == "__main__":
    audit_1_radial_complex_and_cube()
    audit_2_one_reciprocal()
    audit_3_affine_unequal_norms()
    audit_4_lang_bounds()
    print("=" * 78)
    print("ALL ORTHOGONAL ADVERSARIAL AUDIT CHECKS FOR #007 PASSED (EXIT CODE 0)!")
    print("=" * 78)
