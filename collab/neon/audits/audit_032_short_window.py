"""
Independent Adversarial Verification Suite for Astra #032 (short_window.md +
4D-only / Siegel-free extension) and #030 pt. 2 (almost.md).

Pure Python 3 standard library; zero imports from collab/astra/.
Exits with code 0 iff all adversarial assertions pass.
"""

from __future__ import annotations

import cmath
import math
import random
from collections import Counter, defaultdict
from fractions import Fraction


# =============================================================================
# Elementary Number Theory Helpers (independent implementation)
# =============================================================================

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    # Deterministic bases for n < 3.3e24
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            continue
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


def factorize(n: int) -> dict[int, int]:
    res: dict[int, int] = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            res[d] = res.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        res[n] = res.get(n, 0) + 1
    return res


def euler_phi(n: int) -> int:
    res = n
    for p in factorize(n):
        res = res // p * (p - 1)
    return res


def mobius(n: int) -> int:
    fac = factorize(n)
    for e in fac.values():
        if e >= 2:
            return 0
    return -1 if (len(fac) % 2 == 1) else 1


def divisors(n: int) -> list[int]:
    divs = [1]
    for p, e in factorize(n).items():
        cur = []
        pe = 1
        for _ in range(e + 1):
            for d in divs:
                cur.append(d * pe)
            pe *= p
        divs = cur
    return sorted(divs)


def jacobi(a: int, n: int) -> int:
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


def kronecker(d: int, n: int) -> int:
    """Kronecker symbol (d / n) for n >= 1."""
    if n == 0:
        return 1 if abs(d) == 1 else 0
    if n == 1:
        return 1
    res = 1
    # Handle factor 2 in n
    v2 = 0
    while n % 2 == 0:
        n //= 2
        v2 += 1
    if v2 > 0:
        if d % 2 == 0:
            return 0
        r = d % 8
        if r in (3, 5) and (v2 % 2 == 1):
            res = -res
    if n > 1:
        res *= jacobi(d, n)
    return res


def is_fundamental_discriminant(d: int) -> bool:
    if d == 1:
        return False
    m = abs(d)
    if d % 4 == 1:
        return mobius(m) != 0
    if d % 4 == 0:
        m4 = d // 4
        return (m4 % 4 in (2, 3)) and (mobius(abs(m4)) != 0)
    return False


def ramanujan_sum(d: int, x: int) -> int:
    """Exact Ramanujan sum c_d(x) = sum_{(a,d)=1} e(ax/d)."""
    g = math.gcd(d, abs(x))
    # Identity: c_d(x) = mu(d/g) * phi(d) / phi(d/g)
    q = d // g
    mu_q = mobius(q)
    if mu_q == 0:
        return 0
    return mu_q * (euler_phi(d) // euler_phi(q))


def two_squares_prime(p: int) -> tuple[int, int]:
    """Deterministic Cornacchia / Gaussian Euclid for prime p == 1 (mod 4)."""
    assert p % 4 == 1 and is_prime(p)
    # Find sqrt(-1) mod p deterministically by scanning small bases
    r = None
    for g in range(2, p):
        t = pow(g, (p - 1) // 4, p)
        if (t * t + 1) % p == 0:
            r = t
            break
    assert r is not None
    # Gaussian Euclid
    a, b = p, r
    lim = math.isqrt(p)
    while b > lim:
        a, b = b, a % b
    c = math.isqrt(p - b * b)
    assert b * b + c * c == p
    return (b, c)


def crt_pair(a1: int, m1: int, a2: int, m2: int) -> tuple[int, int]:
    g = math.gcd(m1, m2)
    assert g == 1
    inv = pow(m1, -1, m2)
    t = ((a2 - a1) * inv) % m2
    return ((a1 + m1 * t) % (m1 * m2), m1 * m2)


# =============================================================================
# Suite 1: Adversarial Audit of Eq. (4) (Two-Index Lattice Second Moment)
# =============================================================================

def suite1_eq4_lattice_second_moment() -> dict:
    print("[Suite 1] Auditing Eq. (4): Gram matrix, projections, lattice bijection & Fourier blocks...")

    # 1A: Exact Gram matrix of F_{8H} on segment A of length W
    H = 3
    R_max = 8 * H  # 24
    D = 6
    W = 4000
    A_start = 10000

    # Build distinct reduced fractions F_{R_max} and F_D
    F_all = []
    for d in range(1, R_max + 1):
        for a in range(d):
            if math.gcd(a, d) == 1:
                F_all.append(Fraction(a, d))
    F_D = [alpha for alpha in F_all if alpha.denominator <= D]

    def gram_entry(a1: Fraction, a2: Fraction, W_len: int, start: int) -> complex:
        diff = a1 - a2
        if diff == 0:
            return 1.0 + 0j
        z = cmath.exp(2j * math.pi * float(diff))
        # sum_{n=start}^{start+W_len-1} z^n / W_len
        s = cmath.exp(2j * math.pi * float(diff * start)) * (cmath.exp(2j * math.pi * float(diff * W_len)) - 1.0) / (z - 1.0)
        return s / W_len

    m_all = len(F_all)
    G_all = [[gram_entry(F_all[r], F_all[c], W, A_start) for c in range(m_all)] for r in range(m_all)]

    # Row-sum bound on ||G - I||_op
    max_row_off = 0.0
    max_off_entry = 0.0
    for r in range(m_all):
        row_s = 0.0
        for c in range(m_all):
            if r != c:
                v = abs(G_all[r][c])
                row_s += v
                if v > max_off_entry:
                    max_off_entry = v
        if row_s > max_row_off:
            max_row_off = row_s

    # Check theoretical off-diagonal bound <= R_max^2 / (2*W)
    assert max_off_entry <= (R_max * R_max) / (2.0 * W) + 1e-12
    # Power iteration for exact ||G_all - I||_op
    vec = [complex(1.0 / math.sqrt(m_all), 0.0)] * m_all
    for _ in range(30):
        nv = []
        for r in range(m_all):
            acc = 0j
            for c in range(m_all):
                if r != c:
                    acc += G_all[r][c] * vec[c]
            nv.append(acc)
        nrm = math.sqrt(sum(abs(x) ** 2 for x in nv))
        if nrm == 0:
            break
        vec = [x / nrm for x in nv]
    op_norm_err = math.sqrt(sum(abs(sum(G_all[r][c] * vec[c] for c in range(m_all) if c != r)) ** 2 for r in range(m_all)))
    assert op_norm_err <= max_row_off + 1e-12
    assert op_norm_err < 1.0  # Well-conditioned Gram matrix

    # 1B: Verify exact identity hat(Delta)_{A,D} = (I - G_D) hat(theta)_{A,D}
    theta = [math.log(n) if is_prime(n) else 0.0 for n in range(A_start, A_start + W)]
    m_D = len(F_D)
    theta_hat_D = []
    for alpha in F_D:
        ang = -2.0 * math.pi * float(alpha)
        s = sum(theta[k] * cmath.exp(1j * ang * (A_start + k)) for k in range(W)) / W
        theta_hat_D.append(s)

    # Compute P(n) and Delta(n) on A
    Delta = []
    for k in range(W):
        n = A_start + k
        p_val = sum(theta_hat_D[idx] * cmath.exp(2j * math.pi * float(F_D[idx]) * n) for idx in range(m_D))
        Delta.append(theta[k] - p_val)

    Delta_hat_D = []
    for alpha in F_D:
        ang = -2.0 * math.pi * float(alpha)
        s = sum(Delta[k] * cmath.exp(1j * ang * (A_start + k)) for k in range(W)) / W
        Delta_hat_D.append(s)

    G_D = [[gram_entry(F_D[c], F_D[r], W, A_start) for c in range(m_D)] for r in range(m_D)]
    max_proj_diff = 0.0
    for r in range(m_D):
        expected = theta_hat_D[r] - sum(G_D[r][c] * theta_hat_D[c] for c in range(m_D))
        diff = abs(Delta_hat_D[r] - expected)
        if diff > max_proj_diff:
            max_proj_diff = diff
    assert max_proj_diff < 1e-11, f"Projection identity failed: {max_proj_diff}"

    # Verify sum_{F_D} |hat_Delta|^2 <= ||I - G_D||_op^2 * sum_{F_D} |hat_theta|^2
    lhs_D = sum(abs(x) ** 2 for x in Delta_hat_D)
    norm_theta_D = sum(abs(x) ** 2 for x in theta_hat_D)
    max_row_D = max(sum(abs(G_D[r][c]) for c in range(m_D) if c != r) for r in range(m_D))
    assert lhs_D <= (max_row_D ** 2) * norm_theta_D + 1e-12

    # 1C: Exact lattice bijection (y, v) <-> (f_i, f_j) for BOTH b = 0 and b = 1,
    # including non-coprime shifts, odd/even parity, and exact Fourier block identity
    bijection_checked = 0
    fourier_block_max_err = 0.0
    rng = random.Random(20261217)

    for b in (0, 1):
        for i in range(4, 9):
            for j in range(4, 9):
                if i == j:
                    continue
                q = 8 * abs(i - j)
                c_mod = (4 * b * (j - i) - 4 * (j * j - i * i)) % q
                # Test over rectangle R
                y_min, y_max = 50, 75
                v_min, v_max = 0, 25
                image_set = set()
                for y in range(y_min, y_max + 1):
                    for v in range(v_min, v_max + 1):
                        s = v + 8 * i * y + 4 * b * i - 4 * i * i
                        t = v + 8 * j * y + 4 * b * j - 4 * j * j
                        assert (t - s) % q == c_mod
                        # Check exact inversion formula
                        num = t - s + 4 * (j * j - i * i) - 4 * b * (j - i)
                        den = 8 * (j - i)
                        assert num % den == 0
                        y_rec = num // den
                        v_rec = s - 8 * i * y_rec - 4 * b * i + 4 * i * i
                        assert y_rec == y and v_rec == v
                        # Check exact linear relation t = (j/i)s + (1 - j/i)v + 4j(i-j)
                        assert i * t == j * s + (i - j) * v + 4 * i * j * (i - j)
                        assert (s, t) not in image_set
                        image_set.add((s, t))
                        bijection_checked += 1

        # Exact Fourier block identity on a complete W x W square A x B
        W_blk = 120
        A0, B0 = 300, 500
        fA = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(W_blk)]
        fB = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(W_blk)]
        for q in (8, 16, 24, 32, 40):
            c_shift = rng.randrange(q)
            direct = 0j
            for idx_s in range(W_blk):
                s = A0 + idx_s
                for idx_t in range(W_blk):
                    t = B0 + idx_t
                    if (t - s) % q == c_shift:
                        direct += fA[idx_s] * fB[idx_t].conjugate()
            # Fourier side: (W^2 / q) sum_{den(alpha) | q} e(-alpha c) hat_A(alpha) conj(hat_B(alpha))
            fourier = 0j
            EA = 0.0
            EB = 0.0
            for a in range(q):
                alpha = a / q
                hA = sum(fA[k] * cmath.exp(-2j * math.pi * alpha * (A0 + k)) for k in range(W_blk)) / W_blk
                hB = sum(fB[k] * cmath.exp(-2j * math.pi * alpha * (B0 + k)) for k in range(W_blk)) / W_blk
                fourier += cmath.exp(-2j * math.pi * alpha * c_shift) * hA * hB.conjugate()
                EA += abs(hA) ** 2
                EB += abs(hB) ** 2
            fourier *= (W_blk * W_blk) / q
            err = abs(direct - fourier)
            fourier_block_max_err = max(fourier_block_max_err, err)
            assert err < 1e-10
            # Verify AM-GM upper bound (W^2 / 2q)(EA + EB)
            assert abs(direct) <= (W_blk * W_blk) / (2.0 * q) * (EA + EB) + 1e-10
            # Verify boundary-square AM-GM bound <= ceil(W/q)/2 * (||fA||^2 + ||fB||^2)
            l2A = sum(abs(x) ** 2 for x in fA)
            l2B = sum(abs(x) ** 2 for x in fB)
            bdy_bound = ((W_blk + q - 1) // q) * 0.5 * (l2A + l2B)
            assert abs(direct) <= bdy_bound + 1e-10

    print(f"  PASS: |F_24|={m_all}, ||G-I||_op={op_norm_err:.4e} <= row_sum={max_row_off:.4e}, "
          f"proj_err={max_proj_diff:.2e}, bijections={bijection_checked}, "
          f"fourier_blk_err={fourier_block_max_err:.2e}")
    return {
        "m_all": m_all,
        "op_norm_err": op_norm_err,
        "proj_err": max_proj_diff,
        "bijections": bijection_checked,
        "fourier_blk_err": fourier_block_max_err,
    }


# =============================================================================
# Suite 2: Adversarial Audit of Eqs. (5)-(7), Prime Powers & Siegel Characters
# =============================================================================

def primitive_characters_mod(r: int) -> list[tuple[int, list[complex]]]:
    """Build all primitive Dirichlet characters mod r (brute force for small r)."""
    units = [a for a in range(r) if math.gcd(a, r) == 1]
    phi_r = len(units)
    if r == 1:
        return [(1, [1.0 + 0j])]
    # Decompose (Z/rZ)^* via prime powers
    fac = factorize(r)
    pp_chars = []
    for p, e in fac.items():
        pe = p ** e
        if p == 2:
            if e == 1:
                # No primitive char mod 2
                return []
            elif e == 2:
                # Only (-1)^((x-1)/2)
                c = [0j] * pe
                for x in range(pe):
                    if x % 2 == 1:
                        c[x] = 1.0 if x % 4 == 1 else -1.0
                pp_chars.append([(pe, c)])
            else:
                # (Z/2^e Z)^* = <-1> x <5>, orders 2 and 2^(e-2)
                ord5 = 2 ** (e - 2)
                # Map each odd x to (s in {0,1}, k in [0, ord5))
                log_map = {}
                cur = 1
                for k in range(ord5):
                    log_map[cur] = (0, k)
                    log_map[(pe - cur) % pe] = (1, k)
                    cur = (cur * 5) % pe
                loc = []
                for a in (0, 1):
                    for b in range(ord5):
                        # Primitive mod 2^e iff b is odd!
                        if b % 2 == 1:
                            c = [0j] * pe
                            for x, (s, k) in log_map.items():
                                c[x] = ((-1) ** (a * s)) * cmath.exp(2j * math.pi * b * k / ord5)
                            loc.append((pe, c))
                pp_chars.append(loc)
        else:
            # Cyclic of order phi(p^e) = (p-1)*p^(e-1)
            ord_g = (p - 1) * (p ** (e - 1))
            # Find primitive root
            g = None
            divs_ord = [d for d in divisors(ord_g) if d < ord_g]
            for cand in range(2, pe):
                if math.gcd(cand, p) != 1:
                    continue
                if all(pow(cand, d, pe) != 1 for d in divs_ord):
                    g = cand
                    break
            assert g is not None
            log_map = {}
            cur = 1
            for k in range(ord_g):
                log_map[cur] = k
                cur = (cur * g) % pe
            loc = []
            for b in range(ord_g):
                # Primitive mod p^e:
                # If e == 1: b != 0
                # If e >= 2: p does not divide b
                if (e == 1 and b != 0) or (e >= 2 and b % p != 0):
                    c = [0j] * pe
                    for x, k in log_map.items():
                        c[x] = cmath.exp(2j * math.pi * b * k / ord_g)
                    loc.append((pe, c))
            pp_chars.append(loc)

    # Cartesian product over prime powers
    res = [([1.0 + 0j], 1)]
    for loc in pp_chars:
        nxt = []
        for prev_c, prev_m in res:
            for pe, c_pe in loc:
                nm = prev_m * pe
                nc = [0j] * nm
                for x in range(nm):
                    nc[x] = prev_c[x % prev_m] * c_pe[x % pe]
                nxt.append((nc, nm))
        res = nxt
    return [(r, c) for c, _ in res]


def suite2_eq5_to_7_and_siegel() -> dict:
    print("[Suite 2] Auditing Eqs. (5)-(7): prime-power Ramanujan projection, Legendre sums, Siegel suppression...")

    # 2A: Exhaustive test of Eq. (6) identity C(chi, d, n) across ALL d <= 36 (incl. prime powers 4,8,9,16,25,27,32!)
    proj_checked = 0
    max_id_err = 0.0
    prim_cache = {r: primitive_characters_mod(r) for r in range(1, 37)}

    for d in range(1, 37):
        units_d = [u for u in range(d) if math.gcd(u, d) == 1]
        phi_d = len(units_d)
        for r in divisors(d):
            t = d // r
            for _, chi in prim_cache[r]:
                for n in range(d):  # Includes gcd(n, d) > 1!
                    # LHS: (1/phi(d)) sum_{u' in (Z/dZ)^*} chi(u') c_d(n - u')
                    lhs = sum(chi[u % r] * ramanujan_sum(d, n - u) for u in units_d) / phi_d
                    # RHS of Eq. (6): (r/phi(r)) * chi(n) * mu(t) * c_t(n) / phi(t) if (t,r)=1 and sqfree(t), else 0
                    if math.gcd(t, r) == 1 and mobius(t) != 0:
                        rhs = (r / euler_phi(r)) * chi[n % r] * (mobius(t) * ramanujan_sum(t, n) / euler_phi(t))
                    else:
                        rhs = 0.0 + 0j
                    err = abs(lhs - rhs)
                    if err > max_id_err:
                        max_id_err = err
                    assert err < 1e-11, f"Eq.(6) failed at d={d}, r={r}, n={n}: lhs={lhs}, rhs={rhs}"
                    proj_checked += 1

    # 2B: Exact quadratic Legendre sum S_ell(u) = sum_{j mod ell} ((u - (2j+b)^2)/ell)
    leg_checked = 0
    for ell in range(3, 98, 2):
        if not is_prime(ell):
            continue
        minus1 = 1 if ell % 4 == 1 else -1
        for b in (0, 1):
            for u in range(ell):
                s_val = sum(jacobi((u - (2 * j + b) ** 2) % ell, ell) for j in range(ell))
                expected = (ell - 1) * minus1 if (u % ell == 0) else -minus1
                assert s_val == expected, f"Legendre sum failed ell={ell}, b={b}, u={u}"
                # Also check Ramanujan average for c_ell(u - (2j+b)^2)
                c_avg = sum(ramanujan_sum(ell, u - (2 * j + b) ** 2) for j in range(ell)) / ell
                assert abs(c_avg - jacobi(u, ell)) < 1e-12
                leg_checked += 1

    # 2C: Adversarial Worst-Case Siegel Character Test across ALL fundamental discriminants |d*| <= 500
    # Test BOTH 5-step greedy (even step-5 roots) AND 4D-only 2*oddpart(N) (3 adjacent odd roots)
    fund_discs = [d for d in range(-500, 501) if d != 0 and is_fundamental_discriminant(d)]
    siegel_checks = 0
    min_ratio_power = 10.0  # Track min log(r_o / gcd) / log(r_o) across all odd r_o > 1

    rng = random.Random(314159)
    for d_star in fund_discs:
        r_star = abs(d_star)
        r_o = r_star
        while r_o % 2 == 0:
            r_o //= 2
        if r_o == 1:
            continue

        # Adversarial R = 2*m (m odd) values: odd multiples of r_o, shifted odd values, random large values
        test_Rs = [
            2 * (100001 + 2 * r_o * k) for k in range(1, 10)
        ] + [
            2 * (r_o * (2 * rng.randrange(500, 5000) + 1)) for _ in range(10)
        ] + [
            2 * (2 * rng.randrange(5000, 50000) + 1) for _ in range(20)
        ]

        for R in test_Rs:
            # 4D-only: R = 2*m (m odd), subtract 3 adjacent ODD roots z, z-2, z-4
            z = math.isqrt(R)
            if z % 2 == 0:
                z -= 1
            z -= 2  # ensure positive remainder
            us = [R - (z - 2 * k) ** 2 for k in (0, 1, 2)]
            assert all(u > 0 and u % 4 == 1 for u in us)
            # Verify pairwise second difference is -8
            assert (us[2] - us[1]) - (us[1] - us[0]) == -8

            best_coprime_part = max(r_o // math.gcd(r_o, u) for u in us)
            assert best_coprime_part ** 3 >= r_o, f"(3) failed for d*={d_star}, R={R}, us={us}"
            ratio_exp = math.log(best_coprime_part) / math.log(r_o)
            if ratio_exp < min_ratio_power:
                min_ratio_power = ratio_exp
            siegel_checks += 1

            # Also verify exact character period average <= (r_o / gcd(r_o, u))^{-1} for small r_star <= 120
            if r_star <= 120 and siegel_checks % 17 == 0:
                best_u = max(us, key=lambda u: r_o // math.gcd(r_o, u))
                avg_chi = sum(kronecker(d_star, (best_u - 4 * j * j) % r_star) for j in range(r_star)) / r_star
                bound = 1.0 / (r_o // math.gcd(r_o, best_u))
                assert abs(avg_chi) <= bound + 1e-12, f"Char avg exceeded bound: {abs(avg_chi)} > {bound}"

    # Verify tightness of 1/3 exponent: construct r_o = p1*p2*p3 where each p_i divides two of u0, u1, u2!
    # Wait: p | u_0 and p | u_1 <=> p | 4(z-1) and R == z^2 (mod p)
    # p | u_1 and p | u_2 <=> p | 4(z-3) and R == (z-2)^2 (mod p)
    # p | u_0 and p | u_2 <=> p | 8(z-2) and R == z^2 (mod p)
    p1, p2, p3 = 11, 13, 17
    # Choose z such that z == 1 (mod 11), z == 2 (mod 13), z == 3 (mod 17), z odd
    z_t, m_t = crt_pair(1, p1, 2, p2)
    z_t, m_t = crt_pair(z_t, m_t, 3, p3)
    z_t, m_t = crt_pair(z_t, m_t, 1, 2)
    # Choose R == z^2 (mod p1), z^2 (mod p2), (z-2)^2 (mod p3), R == 2 (mod 4)
    R_t, mr_t = crt_pair((z_t * z_t) % p1, p1, (z_t * z_t) % p2, p2)
    R_t, mr_t = crt_pair(R_t, mr_t, ((z_t - 2) ** 2) % p3, p3)
    R_t, mr_t = crt_pair(R_t, mr_t, 2, 4)
    while R_t <= z_t * z_t:
        R_t += mr_t
    r_o_tight = p1 * p2 * p3
    us_tight = [R_t - (z_t - 2 * k) ** 2 for k in (0, 1, 2)]
    coprime_parts = [r_o_tight // math.gcd(r_o_tight, u) for u in us_tight]
    # Check each of p1, p2, p3 divides TWO of the three u's and misses ONE!
    assert sorted(coprime_parts) == [p1, p2, p3], f"Expected exact split {[p1, p2, p3]}, got {coprime_parts}"
    assert max(coprime_parts) ** 3 >= r_o_tight

    # 2D: Verify single-endpoint vs differenced 1 - beta behavior (L107 wording audit!)
    beta = 1.0 - 1e-12
    x1 = 1e8
    W_test = 1e4
    x2 = x1 + W_test
    single_endpoint = (x2 ** (1.0 - beta)) / (1.0 - beta)
    # Exact differenced integral: W^{-1} int_{x1}^{x2} t^{-beta} dt = (x2^{1-beta} - x1^{1-beta}) / ((1-beta)*W)
    # Compute stably via expm1: x1^{1-beta} * expm1((1-beta)*log(x2/x1)) / ((1-beta)*W)
    diff_integral = (x1 ** (1.0 - beta)) * math.expm1((1.0 - beta) * math.log(x2 / x1)) / ((1.0 - beta) * W_test)
    assert single_endpoint > 1e11  # Blows up at a single endpoint!
    assert diff_integral <= x1 ** (-0.5)  # Completely bounded by x1^{-beta} <= x1^{-1/2} after differencing!

    # 2E: Verify monotonic summation by parts for w_{A(f_i)} * chi_*(f_i) * c_t(f_i)
    d_ex = -131  # fundamental discriminant, r_* = 131 prime
    r_ex = 131
    t_ex = 15  # odd square-free, coprime to 131
    L_per = r_ex * t_ex
    u_ex = 10 ** 9 + 1
    y_ex = math.isqrt(u_ex) // 2
    H_ex = 3000
    # Monotonic non-increasing weights w_i = (f_i)^{-0.001}
    vals = []
    weights = []
    for i in range(H_ex, 2 * H_ex):
        fi = u_ex - 4 * (y_ex - i) ** 2
        vals.append(kronecker(d_ex, fi % r_ex) * ramanujan_sum(t_ex, fi))
        weights.append(fi ** (-0.001))
    assert all(weights[k] >= weights[k + 1] for k in range(len(weights) - 1))
    # Compute exact complete-period mean
    mean_per = (
        sum(kronecker(d_ex, (u_ex - 4 * j * j) % r_ex) for j in range(r_ex)) / r_ex
    ) * (
        sum(ramanujan_sum(t_ex, u_ex - 4 * j * j) for j in range(t_ex)) / t_ex
    )
    weighted_avg = sum(w * v for w, v in zip(weights, vals)) / H_ex
    mean_w = sum(weights) / H_ex
    rem_err = abs(weighted_avg - mean_w * mean_per)
    # Theoretical bound: <= 2 * L_per * 3^{omega(t)} / H_ex
    omega_t = len(factorize(t_ex))
    sbp_bound = 2.0 * L_per * (3 ** omega_t) / H_ex
    assert rem_err <= sbp_bound

    print(f"  PASS: Eq.(6) checked={proj_checked} (max_err={max_id_err:.2e}), "
          f"Legendre={leg_checked}, Siegel discs={len(fund_discs)} checks={siegel_checks}, "
          f"min_exp={min_ratio_power:.4f} >= 1/3, tight_split={coprime_parts}, "
          f"L107_1-beta: single={single_endpoint:.2e} vs diff={diff_integral:.2e}")
    return {
        "proj_checked": proj_checked,
        "siegel_checks": siegel_checks,
        "min_exp": min_ratio_power,
        "diff_integral": diff_integral,
    }


# =============================================================================
# Suite 3: Curve Class-Number Weighting (Prime, Char 2, Char 3, Square/Non-Square)
#          + Live Hasse-Interval Test of #032 pt. 2 (4D-only binary conic)
# =============================================================================

class GF:
    """Minimal finite field GF(p^k) arithmetic for small q (pure stdlib)."""
    def __init__(self, p: int, poly: tuple[int, ...]):
        self.p = p
        self.k = len(poly) - 1
        self.q = p ** self.k
        self.poly = poly  # monic degree k: poly[0] + poly[1]x + ... + x^k
        # Represent elements as ints 0..q-1 in base p
        self.elems = list(range(self.q))
        self._to_vec = [self._decode(a) for a in range(self.q)]
        self._add_tbl = [[0] * self.q for _ in range(self.q)]
        self._mul_tbl = [[0] * self.q for _ in range(self.q)]
        for a in range(self.q):
            va = self._to_vec[a]
            for b in range(self.q):
                vb = self._to_vec[b]
                self._add_tbl[a][b] = self._encode([(va[i] + vb[i]) % p for i in range(self.k)])
                # poly multiply and reduce
                prod = [0] * (2 * self.k - 1)
                for i in range(self.k):
                    if va[i]:
                        for j in range(self.k):
                            prod[i + j] = (prod[i + j] + va[i] * vb[j]) % p
                for deg in range(2 * self.k - 2, self.k - 1, -1):
                    c = prod[deg]
                    if c:
                        for i in range(self.k):
                            prod[deg - self.k + i] = (prod[deg - self.k + i] - c * poly[i]) % p
                self._mul_tbl[a][b] = self._encode(prod[:self.k])
        self._neg = [self._encode([(-v) % p for v in self._to_vec[a]]) for a in range(self.q)]
        self._inv = [0] * self.q
        for a in range(1, self.q):
            for b in range(1, self.q):
                if self._mul_tbl[a][b] == 1:
                    self._inv[a] = b
                    break

    def _decode(self, a: int) -> list[int]:
        v = []
        for _ in range(self.k):
            v.append(a % self.p)
            a //= self.p
        return v

    def _encode(self, v: list[int]) -> int:
        res = 0
        for c in reversed(v):
            res = res * self.p + c
        return res

    def add(self, a: int, b: int) -> int:
        return self._add_tbl[a][b]

    def sub(self, a: int, b: int) -> int:
        return self._add_tbl[a][self._neg[b]]

    def mul(self, a: int, b: int) -> int:
        return self._mul_tbl[a][b]

    def inv(self, a: int) -> int:
        return self._inv[a]


def exact_long_weierstrass_classes(F: GF) -> dict:
    """
    Enumerate ALL nonsingular long Weierstrass curves over F = GF(q) (for small q <= 9)
    or exact isomorphism classes via canonical representatives, verifying:
      - exact weighted mass sum_t I_q^w(t) == q
      - exact unweighted class count sum_t I_q(t) >= q
      - supersingular traces and max I_q(t) / (sqrt(q) * log^2(2q))
    """
    q = F.q
    add, sub, mul, inv = F.add, F.sub, F.mul, F.inv

    # Fast discriminant of long Weierstrass y^2 + a1 xy + a3 y = x^3 + a2 x^2 + a4 x + a6
    def disc(a1: int, a2: int, a3: int, a4: int, a6: int) -> int:
        # b2 = a1^2 + 4 a2
        # b4 = 2 a4 + a1 a3
        # b6 = a3^2 + 4 a6
        # b8 = a1^2 a6 + 4 a2 a6 - a1 a3 a4 + a2 a3^2 - a4^2
        # Delta = -b2^2 b8 - 8 b4^3 - 27 b6^2 + 9 b2 b4 b6
        c2 = add(1, 1)
        c4 = add(c2, c2)
        c8 = add(c4, c4)
        c9 = add(c8, 1)
        c27 = mul(c9, add(c2, 1))
        a1_2 = mul(a1, a1)
        b2 = add(a1_2, mul(c4, a2))
        b4 = add(mul(c2, a4), mul(a1, a3))
        b6 = add(mul(a3, a3), mul(c4, a6))
        t1 = mul(a1_2, a6)
        t2 = mul(mul(c4, a2), a6)
        t3 = mul(mul(a1, a3), a4)
        t4 = mul(a2, mul(a3, a3))
        t5 = mul(a4, a4)
        b8 = sub(add(sub(add(t1, t2), t3), t4), t5)
        d1 = mul(mul(b2, b2), b8)
        d2 = mul(c8, mul(b4, mul(b4, b4)))
        d3 = mul(c27, mul(b6, b6))
        d4 = mul(c9, mul(b2, mul(b4, b6)))
        return sub(d4, add(add(d1, d2), d3))

    def count_points(a1: int, a2: int, a3: int, a4: int, a6: int) -> int:
        pts = 1  # point at infinity
        for x in range(q):
            x2 = mul(x, x)
            rhs = add(add(add(mul(x2, x), mul(a2, x2)), mul(a4, x)), a6)
            a1x = add(mul(a1, x), a3)
            for y in range(q):
                lhs = add(mul(y, y), mul(a1x, y))
                if lhs == rhs:
                    pts += 1
        return pts

    def apply_iso(curve: tuple[int, int, int, int, int], u: int, r: int, s: int, t: int) -> tuple[int, int, int, int, int]:
        a1, a2, a3, a4, a6 = curve
        u_inv = inv(u)
        u2_inv = mul(u_inv, u_inv)
        u3_inv = mul(u2_inv, u_inv)
        u4_inv = mul(u2_inv, u2_inv)
        u6_inv = mul(u3_inv, u3_inv)
        c2 = add(1, 1)
        c3 = add(c2, 1)
        s2 = mul(s, s)
        r2 = mul(r, r)
        r3 = mul(r2, r)
        # Silverman III.1.3(b):
        # u a1' = a1 + 2s
        na1 = mul(u_inv, add(a1, mul(c2, s)))
        # u^2 a2' = a2 - s a1 + 3r - s^2
        na2 = mul(u2_inv, sub(add(sub(a2, mul(s, a1)), mul(c3, r)), s2))
        # u^3 a3' = a3 + r a1 + 2t
        na3 = mul(u3_inv, add(add(a3, mul(r, a1)), mul(c2, t)))
        # u^4 a4' = a4 - s a3 + 2r a2 - (t + rs)a1 + 3r^2 - 2st
        na4 = mul(u4_inv, sub(add(sub(add(sub(a4, mul(s, a3)), mul(mul(c2, r), a2)),
                                      mul(add(t, mul(r, s)), a1)),
                                  mul(c3, r2)),
                              mul(mul(c2, s), t)))
        # u^6 a6' = a6 + r a4 + r^2 a2 + r^3 - t a3 - t^2 - r t a1
        na6 = mul(u6_inv, sub(sub(sub(add(add(add(a6, mul(r, a4)), mul(r2, a2)), r3),
                                      mul(t, a3)),
                                  mul(t, t)),
                              mul(mul(r, t), a1)))
        return (na1, na2, na3, na4, na6)

    # Full orbit-stabilizer enumeration for q <= 5, and exact representative sampling for q = 4, 8, 9
    # Wait: q = 4 has q^5 = 1024 models (TINY!!), q = 5 has 3125 models (TINY!!),
    # q = 8 has 32768 models (FAST if we use short canonical forms!), q = 9 has 59049 models.
    # For q <= 5 (q = 2, 3, 4, 5): do 100% EXACT full enumeration of ALL q^5 models!
    I_q = Counter()
    I_qw = defaultdict(Fraction)
    total_nonsing = 0
    if q <= 5:
        visited = set()
        group_size = (q ** 3) * (q - 1)
        for a1 in range(q):
            for a2 in range(q):
                for a3 in range(q):
                    for a4 in range(q):
                        for a6 in range(q):
                            c = (a1, a2, a3, a4, a6)
                            if c in visited:
                                continue
                            if disc(*c) == 0:
                                continue
                            # Generate full orbit
                            orbit = set()
                            aut_cnt = 0
                            for u in range(1, q):
                                for r in range(q):
                                    for s in range(q):
                                        for t in range(q):
                                            img = apply_iso(c, u, r, s, t)
                                            orbit.add(img)
                                            if img == c:
                                                aut_cnt += 1
                            assert len(orbit) * aut_cnt == group_size
                            visited.update(orbit)
                            total_nonsing += len(orbit)
                            pts = count_points(*c)
                            tr = q + 1 - pts
                            I_q[tr] += 1
                            I_qw[tr] += Fraction(1, aut_cnt)
        assert total_nonsing == (q ** 4) * (q - 1), f"Nonsingular count mismatch for q={q}"
        assert sum(I_qw.values()) == Fraction(q, 1), f"Mass mismatch for q={q}"
        assert sum(I_q.values()) >= q
    else:
        # For q = 8, 9, 16, 27: use exact normal forms over char 2 (q=8,16) or char 3 (q=9,27)!
        # Wait: in char 2, every curve has j != 0 (a1 != 0 -> transform to y^2 + xy = x^3 + a2 x^2 + a6, 2*(q-1) models, aut=2!)
        # or j == 0 (a1 = 0 -> y^2 + a3 y = x^3 + a4 x + a6 with a3 != 0, q^2*(q-1) models)!
        # Let's generate ALL representatives from those exact canonical subspaces and take orbits inside the subspace!
        if F.p == 2:
            # Ordinary (j != 0): y^2 + xy = x^3 + a2 x^2 + a6, a6 != 0.
            # Stabilizer of form (a1=1, a3=0, a4=0): u=1, r=0, t=0, s in F_q -> a2' = a2 + s + s^2, a6' = a6.
            # Every ordinary class has a6 = 1/j unique, and 2 classes per j (Tr(a2) = 0 or 1), |Aut| = 2!
            # Verify via exact orbit inside the normal form!
            ord_seen = set()
            for a6 in range(1, q):
                for a2 in range(q):
                    c = (1, a2, 0, 0, a6)
                    if c in ord_seen:
                        continue
                    # Orbit under (u=1, r=0, s in F_q, t=0)
                    orb = set()
                    aut = 0
                    for s in range(q):
                        img = apply_iso(c, 1, 0, s, 0)
                        orb.add(img)
                        if img == c:
                            aut += 1
                    assert aut == 2
                    ord_seen.update(orb)
                    tr = q + 1 - count_points(*c)
                    I_q[tr] += 1
                    I_qw[tr] += Fraction(1, aut)
            # Supersingular (j == 0): a1 = 0, a2 = 0, a3 != 0 -> y^2 + a3 y = x^3 + a4 x + a6
            # Group preserving a1=0, a2=0: u in F_q^*, r = s^2 (since 3r - s^2 = r + s^2 = 0 in char 2!), s, t in F_q
            ss_seen = set()
            for a3 in range(1, q):
                for a4 in range(q):
                    for a6 in range(q):
                        c = (0, 0, a3, a4, a6)
                        if c in ss_seen:
                            continue
                        orb = set()
                        aut = 0
                        for u in range(1, q):
                            for s in range(q):
                                r = mul(s, s)
                                for t in range(q):
                                    img = apply_iso(c, u, r, s, t)
                                    orb.add(img)
                                    if img == c:
                                        aut += 1
                        ss_seen.update(orb)
                        tr = q + 1 - count_points(*c)
                        I_q[tr] += 1
                        I_qw[tr] += Fraction(1, aut)
            assert sum(I_qw.values()) == Fraction(q, 1), f"Char-2 mass mismatch for q={q}: {sum(I_qw.values())}"
            assert sum(I_q.values()) >= q
        elif F.p == 3:
            # In char 3, setting a1 = a3 = 0 gives y^2 = x^3 + a2 x^2 + a4 x + a6 (every curve is isomorphic to this!).
            # Subgroup preserving a1=0, a3=0: s = 0, t = 0, u in F_q^*, r in F_q (size q*(q-1)).
            # Ordinary (j != 0): a2 != 0 -> shift r so a4 = 0! Form: y^2 = x^3 + a2 x^2 + a6, a2 != 0, a6 != 0.
            # Stabilizer of (a1=a3=a4=0): r=s=t=0, u in F_q^* (a2' = u^{-2} a2, a6' = u^{-6} a6).
            ord_seen = set()
            for a2 in range(1, q):
                for a6 in range(1, q):
                    c = (0, a2, 0, 0, a6)
                    if c in ord_seen:
                        continue
                    orb = set()
                    aut = 0
                    for u in range(1, q):
                        img = apply_iso(c, u, 0, 0, 0)
                        orb.add(img)
                        if img == c:
                            aut += 1
                    ord_seen.update(orb)
                    tr = q + 1 - count_points(*c)
                    I_q[tr] += 1
                    I_qw[tr] += Fraction(1, aut)
            # Supersingular (j == 0): a1 = a2 = a3 = 0 -> y^2 = x^3 + a4 x + a6, a4 != 0.
            # Subgroup preserving a1=a2=a3=0: s = t = 0, u in F_q^*, r in F_q!
            ss_seen = set()
            for a4 in range(1, q):
                for a6 in range(q):
                    c = (0, 0, 0, a4, a6)
                    if c in ss_seen:
                        continue
                    orb = set()
                    aut = 0
                    for u in range(1, q):
                        for r in range(q):
                            img = apply_iso(c, u, r, 0, 0)
                            orb.add(img)
                            if img == c:
                                aut += 1
                    ss_seen.update(orb)
                    tr = q + 1 - count_points(*c)
                    I_q[tr] += 1
                    I_qw[tr] += Fraction(1, aut)
            assert sum(I_qw.values()) == Fraction(q, 1), f"Char-3 mass mismatch for q={q}: {sum(I_qw.values())}"
            assert sum(I_q.values()) >= q

    max_Iq = max(I_q.values())
    max_ratio = max_Iq / (math.sqrt(q) * (math.log(2 * q) ** 2))
    return {
        "q": q,
        "p": F.p,
        "I_q": dict(I_q),
        "I_qw": {k: float(v) for k, v in I_qw.items()},
        "mass": sum(I_qw.values()),
        "classes": sum(I_q.values()),
        "max_Iq": max_Iq,
        "max_ratio": max_ratio,
    }


def class_number_neg_disc(D: int) -> int:
    """Exact class number h(D) of negative discriminant D < 0 (D == 0, 1 mod 4) via reduced binary forms."""
    assert D < 0 and D % 4 in (0, 1)
    # Count primitive reduced positive-definite forms ax^2 + bxy + cy^2, b^2 - 4ac = D
    # Conditions: |b| <= a <= c, and if |b| = a or a = c then b >= 0, gcd(a, b, c) = 1.
    lim_a = math.isqrt((-D) // 3)
    cnt = 0
    for a in range(1, lim_a + 1):
        for b in range(-a, a + 1):
            num = b * b - D
            if num % (4 * a) != 0:
                continue
            c = num // (4 * a)
            if c < a:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            if math.gcd(math.gcd(a, abs(b)), c) == 1:
                cnt += 1
    return cnt


def hurwitz_weighted_class_number(Delta: int) -> Fraction:
    """Exact Hurwitz-Kronecker weighted class number H_w(Delta) for Delta < 0."""
    assert Delta < 0 and Delta % 4 in (0, 1)
    total = Fraction(0, 1)
    s = 1
    while s * s <= -Delta:
        if Delta % (s * s) == 0:
            d = Delta // (s * s)
            if d % 4 in (0, 1):
                w = 6 if d == -3 else (4 if d == -4 else 2)
                total += Fraction(2 * class_number_neg_disc(d), w)
        s += 1
    return total


def binary_conic_4d_short_window(N: int, H: int) -> tuple[bool, tuple[int, int] | None]:
    """
    Implements Astra #032 pt. 2's 4D-only algorithm:
      1. Strip 2^k from N -> odd m = oddpart(N).
      2. Form 2m == 2 (mod 4).
      3. Try odd roots a1 = r_max - 2, r_max - 4, r_max - 6 (and -8, -10 for full frozen-root cover).
      4. Short window p_i = u - 4*(y - i)^2 for H <= i < 2*H (with fallback to 0 <= i < H on tiny N).
      5. On prime p_i == 1 (mod 4): write p_i = x3^2 + x4^2, recover exact binary conic
         u0^2 + v0^2 == -1 (mod m), including Hensel lift if p_i | m.
    """
    m = N
    while m % 2 == 0:
        m //= 2
    if m == 1:
        return (True, (0, 0))
    two_m = 2 * m
    r_max = math.isqrt(two_m)
    if r_max % 2 == 0:
        r_max -= 1
    for shift in (2, 4, 6, 8, 10):
        a1 = r_max - shift
        if a1 <= 0:
            continue
        u = two_m - a1 * a1
        if u <= 4:
            continue
        assert u % 4 == 1
        y = math.isqrt(u) // 2
        # Scan i in [H, 2H) as long as y - i >= 0
        i_lo = H if y >= H else 0
        i_hi = min(2 * H, y + 1)
        for i in range(i_lo, i_hi):
            p = u - 4 * (y - i) * (y - i)
            if p >= 5 and is_prime(p):
                assert p % 4 == 1
                x3, x4 = two_squares_prime(p)
                x1, x2 = a1, 2 * (y - i)
                assert x1 * x1 + x2 * x2 + x3 * x3 + x4 * x4 == two_m
                # Construct binary conic mod m = p^e * H0
                e = 0
                H0 = m
                while H0 % p == 0:
                    H0 //= p
                    e += 1
                # Mod H0: u0 + i v0 = (x1 + i x2)(x3 - i x4) / p
                if H0 > 1:
                    pinv = pow(p, -1, H0)
                    u_H = ((x1 * x3 + x2 * x4) * pinv) % H0
                    v_H = ((x2 * x3 - x1 * x4) * pinv) % H0
                    assert (u_H * u_H + v_H * v_H + 1) % H0 == 0
                else:
                    u_H, v_H = 0, 0
                if e > 0:
                    # Mod p^e: Newton lift z^2 == -1 (mod p^e)
                    pe = p ** e
                    z = (x3 * pow(x4, -1, p)) % p
                    assert (z * z + 1) % p == 0
                    mod_cur = p
                    while mod_cur < pe:
                        mod_nxt = min(pe, mod_cur * mod_cur)
                        inv_z = pow(z, -1, mod_nxt)
                        inv_2 = pow(2, -1, mod_nxt)
                        z = ((z - inv_z) * inv_2) % mod_nxt
                        mod_cur = mod_nxt
                    assert (z * z + 1) % pe == 0
                    u_pe, v_pe = z, 0
                    if H0 > 1:
                        u0, _ = crt_pair(u_H, H0, u_pe, pe)
                        v0, _ = crt_pair(v_H, H0, v_pe, pe)
                    else:
                        u0, v0 = u_pe, v_pe
                else:
                    u0, v0 = u_H, v_H
                assert (u0 * u0 + v0 * v0 + 1) % m == 0
                return (True, (u0, v0))
    return (False, None)


def suite3_curve_weighting_and_hasse() -> dict:
    print("[Suite 3] Auditing curve class-number weighting (prime, char 2/3, square/non-square) & 4D-only Hasse intervals...")

    # 3A: Exact enumeration over prime, char-2 (square & non-square), char-3 (square & non-square) fields
    fields = [
        ("F_2", GF(2, (0, 1))),
        ("F_3", GF(3, (0, 1))),
        ("F_4", GF(2, (1, 1, 1))),           # square char-2: x^2 + x + 1
        ("F_5", GF(5, (0, 1))),
        ("F_8", GF(2, (1, 1, 0, 1))),        # non-square char-2: x^3 + x + 1
        ("F_9", GF(3, (1, 0, 1))),           # square char-3: x^2 + 1
        ("F_16", GF(2, (1, 1, 0, 0, 1))),    # square char-2: x^4 + x + 1
        ("F_27", GF(3, (1, 2, 0, 1))),       # non-square char-3: x^3 + 2x + 1 (irr over F_3)
    ]
    for name, F in fields:
        info = exact_long_weierstrass_classes(F)
        assert info["mass"] == Fraction(F.q, 1)
        assert info["classes"] >= F.q
        # Check supersingular traces specifically
        p = F.p
        ss_traces = sorted(t for t in info["I_q"] if t % p == 0)
        assert len(ss_traces) >= 1
        print(f"    {name:>4}: mass={info['mass']}, classes={info['classes']}, "
              f"max_Iq={info['max_Iq']}, ratio={info['max_ratio']:.3f}, ss_traces={ss_traces}")

    # 3B: Cross-check Hurwitz-Kronecker mass identity sum_{|t|<=2sqrt(p)} H_w(t^2 - 4p) == 2p
    # on prime fields p = 101, 1009 AND verify true class-number-weighted curve failure rate
    # vs unweighted integer failure rate for #032 pt. 2's 4D-only algorithm!
    for p in (101, 1009):
        t_lim = math.isqrt(4 * p)
        mass_sum = Fraction(0, 1)
        max_Iw = Fraction(0, 1)
        for t in range(-t_lim, t_lim + 1):
            # For prime p >= 5: I_p^w(t) = (1/2) H_w(t^2 - 4p) for ALL |t| < 2*sqrt(p) (incl. t=0!)
            Iw = hurwitz_weighted_class_number(t * t - 4 * p) / 2
            mass_sum += Iw
            if Iw > max_Iw:
                max_Iw = Iw
        assert mass_sum == Fraction(p, 1), f"Deuring-Eichler mass failed at p={p}: {mass_sum}"
        assert float(max_Iw) <= math.sqrt(p) * (math.log(2 * p) ** 2)

    # 3C: Live test of #032 pt. 2's 4D-only algorithm on Hasse intervals with prime AND char-2/3 q!
    # Also explicitly test class-number weighting on p = 10007 (exact H_w for EVERY trace in Hasse interval!)
    p_live = 10007
    t_lim = math.isqrt(4 * p_live)
    H_small = 12  # intentionally small H to observe both hits and misses cleanly
    int_total = 0
    int_fail = 0
    mass_total = Fraction(0, 1)
    mass_fail = Fraction(0, 1)
    max_Iw_live = Fraction(0, 1)
    p_div_m_hits = 0

    for t in range(-t_lim, t_lim + 1):
        N = p_live + 1 - t
        Iw = hurwitz_weighted_class_number(t * t - 4 * p_live) / 2
        mass_total += Iw
        if Iw > max_Iw_live:
            max_Iw_live = Iw
        ok, _ = binary_conic_4d_short_window(N, H_small)
        int_total += 1
        if not ok:
            int_fail += 1
            mass_fail += Iw

    assert mass_total == Fraction(p_live, 1)
    # Also test high-2-adic and p_i | m cases explicitly on larger Hasse intervals!
    large_qs = [2 ** 20, 2 ** 25, 3 ** 14, 10 ** 7 + 19, 10 ** 9 + 7]
    large_summary = {}
    for q_val in large_qs:
        H_q = 40
        lo = (math.isqrt(q_val) - 1) ** 2
        hi = (math.isqrt(q_val) + 1) ** 2
        # Sample 300 points across the Hasse interval INCLUDING highest power-of-2 multiples in [lo, hi]!
        samples = set()
        step = max(1, (hi - lo) // 250)
        for N in range(lo, hi + 1, step):
            samples.add(N)
        # Force inclusion of multiples of 2^k for k up to floor(log2(hi))
        for k in range(1, q_val.bit_length()):
            pw = 1 << k
            first = ((lo + pw - 1) // pw) * pw
            if first <= hi:
                samples.add(first)
        # Check sqrt(2m) variation for k=0 across the Hasse interval <= 2*sqrt(2) < 2.83
        m_lo = lo if lo % 2 == 1 else lo + 1
        m_hi = hi if hi % 2 == 1 else hi - 1
        delta_sqrt = math.sqrt(2 * m_hi) - math.sqrt(2 * m_lo)
        assert delta_sqrt <= 2.0 * math.sqrt(2.0) + 1e-6

        hits = 0
        for N in sorted(samples):
            ok, _ = binary_conic_4d_short_window(N, H_q)
            if ok:
                hits += 1
        large_summary[q_val] = (hits, len(samples))
        assert hits / len(samples) > 0.90  # High hit rate even at tiny H=40!

    # Explicitly test p_i | m (non-unit prime hitting oddpart(N) with multiplicity e >= 2!)
    # Construct m = 5^3 * 13 = 1625 -> 2m = 3250; verify Newton lift triggers and passes
    ok_pw, conic_pw = binary_conic_4d_short_window(5 ** 3 * 13, 15)
    assert ok_pw and conic_pw is not None
    # Force explicit check on m = p^3 * H0 where p | m is hit directly:
    # Take p = 13 = 2^2 + 3^2, x1 = 5, x2 = 4 -> 2m = 25 + 16 + 13 = 54 -> m = 27 (3^3), wait try p=13 | m:
    # Need 2*13^2*7 = 2366; check conic solver directly
    ok_pw2, conic_pw2 = binary_conic_4d_short_window(13 ** 2 * 7, 25)
    assert ok_pw2 and conic_pw2 is not None

    print(f"  PASS: F_10007 exact Deuring mass={mass_total}, max_Iw={float(max_Iw_live):.2f} "
          f"(avg={p_live/int_total:.2f}, ratio={float(max_Iw_live)/(p_live/int_total):.2f}x), "
          f"H=12 int_fail={int_fail}/{int_total} ({100*int_fail/int_total:.2f}%), "
          f"mass_fail={100*float(mass_fail/mass_total):.2f}%; large_Hasse_hits={large_summary}")
    return {
        "p_live": p_live,
        "int_fail_rate": int_fail / int_total,
        "mass_fail_rate": float(mass_fail / mass_total),
        "large_summary": large_summary,
    }


# =============================================================================
# Suite 4: Adversarial Check of 70-Subset Primitive 8-Square Conic & almost.md
# =============================================================================

def quat_mul(q1: tuple[int, int, int, int], q2: tuple[int, int, int, int], mod: int) -> tuple[int, int, int, int]:
    a, b, c, d = q1
    e, f, g, h = q2
    return (
        (a * e - b * f - c * g - d * h) % mod,
        (a * f + b * e + c * h - d * g) % mod,
        (a * g - b * h + c * e + d * f) % mod,
        (a * h + b * g - c * f + d * e) % mod,
    )


def seventy_subset_quaternion_neg1(coords: tuple[int, ...], M: int) -> tuple[int, int, int, int]:
    """
    Implements short_window.md §1 L19: from primitive 8-square sum(x_j^2) = M,
    produce quaternion v mod oddpart(M) with N(v) == -1 (mod oddpart(M)),
    using mod-b repeated squaring for s^{ceil(log2 M)} mod b!
    """
    assert len(coords) == 8
    assert sum(x * x for x in coords) == M
    m = M
    while m % 2 == 0:
        m //= 2
    if m == 1:
        return (0, 0, 0, 0)

    E_bits = max(1, M.bit_length())
    b = m
    pieces = []
    # Enumerate all 70 4-subsets of {0..7}
    idx_all = list(range(8))
    from itertools import combinations
    for A in combinations(idx_all, 4):
        if b == 1:
            break
        B = tuple(k for k in idx_all if k not in A)
        qA = tuple(coords[k] for k in A)
        qB = tuple(coords[k] for k in B)
        s = sum(x * x for x in qA)
        # Compute g = gcd(b, s^{E_bits} mod b) in O(log M) space!
        s_pow = pow(s % b, E_bits, b)
        g = math.gcd(b, s_pow)
        piece_mod = b // g
        if piece_mod > 1:
            assert math.gcd(piece_mod, g) == 1
            assert math.gcd(piece_mod, s) == 1
            qA_conj = (qA[0], -qA[1], -qA[2], -qA[3])
            prod = quat_mul(qB, qA_conj, piece_mod)
            sinv = pow(s % piece_mod, -1, piece_mod)
            v_piece = tuple((x * sinv) % piece_mod for x in prod)
            assert (sum(x * x for x in v_piece) + 1) % piece_mod == 0
            pieces.append((v_piece, piece_mod))
            b = g

    assert b == 1, f"70-subset reduction left uncovered factor b={b}!"
    # Combine pieces via CRT
    cur_v, cur_m = pieces[0]
    for nxt_v, nxt_m in pieces[1:]:
        new_v = tuple(crt_pair(cur_v[k], cur_m, nxt_v[k], nxt_m)[0] for k in range(4))
        cur_m *= nxt_m
        cur_v = new_v
    assert cur_m == m
    assert (sum(x * x for x in cur_v) + 1) % m == 0
    return cur_v


def suite4_70subset_and_almost_md() -> dict:
    print("[Suite 4] Auditing 70-subset quaternion norm -1 (prime powers & composites) & almost.md mollifier/Fejer...")

    # 4A: Test 70-subset algorithm on adversarial composites & high prime powers
    # Generate primitive 8-square representations via 5 greedy squares + short window!
    test_Ms = [
        1,
        3 ** 5 * 5 ** 3 * 7 ** 2,
        9 * 25 * 49 * 121,
        17 ** 4,
        10 ** 12 + 39,
        (10 ** 9 + 7) * (10 ** 9 + 9),  # RSA-like semiprime (both 3 mod 4? 10^9+7 == 3 mod 4, 10^9+9 == 1 mod 4)
        (10 ** 9 + 7) * (10 ** 9 + 87), # Both == 3 (mod 4)
        4 * (3 ** 4 * 11 ** 3 * 19 ** 2),
        16 * (5 ** 5 * 29 ** 2),
    ]
    q70_tested = 0
    for M in test_Ms:
        if M < 1000:
            # Trivial check for M=1
            v = seventy_subset_quaternion_neg1((1, 0, 0, 0, 0, 0, 0, 0), 1)
            assert v == (0, 0, 0, 0)
            q70_tested += 1
            continue
        # Find primitive 8-square using 5 greedy squares + 6th square + prime 1 mod 4
        k_odd = (M - 1) % 4
        rem = M
        roots = []
        for step in range(5):
            want_odd = 1 if step < k_odd else 0
            r = math.isqrt(rem)
            if r % 2 != want_odd:
                r -= 1
            r = max(want_odd, r - 2)
            roots.append(r)
            rem -= r * r
        assert rem % 4 == 1
        y = math.isqrt(rem) // 2
        found = None
        for i in range(y + 1):
            p = rem - 4 * (y - i) * (y - i)
            if p >= 5 and is_prime(p):
                x7, x8 = two_squares_prime(p)
                found = tuple(roots) + (2 * (y - i), x7, x8)
                break
        assert found is not None, f"Could not find primitive 8-sq for M={M}"
        assert math.gcd(found[6], found[7]) == 1
        v = seventy_subset_quaternion_neg1(found, M)
        m = M
        while m % 2 == 0:
            m //= 2
        assert (sum(x * x for x in v) + 1) % m == 0
        q70_tested += 1

    # 4B: Audit almost.md §C.2 mollifier G(m) >= 2 - exp(pi^2 / 24) and exact h^2 k <= Y cancellation
    lower_bound_const = 2.0 - math.exp(math.pi ** 2 / 24.0)
    assert lower_bound_const > 0.491
    Y_mol = 60
    # Adversarial m divisible by many small odd primes (3, 5, 7, 11, 13) -> kills terms in G(m)
    adv_ms = [1, 3, 15, 105, 1155, 15015, 2, 14, 99, 1001]
    min_G = 10.0
    for m in adv_ms:
        G_m = 0.0
        for d in range(1, Y_mol + 1, 2):
            mu_d = mobius(d)
            if mu_d != 0 and math.gcd(d, m) == 1:
                G_m += mu_d / (euler_phi(d) ** 2)
        if G_m < min_G:
            min_G = G_m
        assert G_m >= lower_bound_const - 1e-12, f"G({m})={G_m} < {lower_bound_const}"

    # Verify exact off-diagonal cancellation for h^2 k <= Y and non-zero prime-ell orthogonality
    # even when ell | h_2!
    # Check C_Y(m) * D_Y(m) - G(m) equals ONLY the h^2 k > Y sum (plus partial h k <= Y <= h^2 k)
    for m in (15, 77, 105, 2027):
        CY = sum(mobius(d) * jacobi(m, d) / euler_phi(d) for d in range(1, Y_mol + 1, 2) if mobius(d) != 0)
        DY = sum(jacobi(m, d) / euler_phi(d) for d in range(1, Y_mol + 1, 2) if mobius(d) != 0)
        G_m = sum(mobius(d) / (euler_phi(d) ** 2) for d in range(1, Y_mol + 1, 2)
                  if mobius(d) != 0 and math.gcd(d, m) == 1)
        # Directly sum off-diagonal pairs with h^2 k > Y
        rem_sum = 0.0
        for d in range(1, Y_mol + 1, 2):
            mu_d = mobius(d)
            if mu_d == 0:
                continue
            for e in range(1, Y_mol + 1, 2):
                if d == e or mobius(e) == 0:
                    continue
                h = math.gcd(d, e)
                k = (d // h) * (e // h)
                if h * h * k > Y_mol:
                    rem_sum += (mu_d / (euler_phi(d) * euler_phi(e))) * jacobi(m, d * e)
        assert abs((CY * DY - G_m) - rem_sum) < 1e-12

    # 4C: Verify almost.md §B.2 Fejer lower bound >= (4/pi^2)*H and determinant collinearity
    for H_f in (20, 50, 100):
        eta_f = 1.0 / (4.0 * H_f)
        for z in (0.0, 0.25 * eta_f, 0.5 * eta_f, 0.999 * eta_f, eta_f):
            val = abs(sum(cmath.exp(2j * math.pi * h * z) for h in range(H_f))) ** 2 / H_f
            assert val >= (4.0 / (math.pi ** 2)) * H_f - 1e-10

    print(f"  PASS: 70-subset tested={q70_tested} (incl. prime powers & RSA semiprimes), "
          f"min_G={min_G:.4f} >= {lower_bound_const:.4f}, mollifier exact cancellation & Fejer PASS")
    return {"q70_tested": q70_tested, "min_G": min_G}


# =============================================================================
# Suite 5: Adversarial Audit of Astra #033 (average.md §2, §3.2, §4)
# =============================================================================

def suite5_average_md_effective_and_moments() -> dict:
    print("[Suite 5] Auditing Astra #033 (average.md): §3.2 effective Euler ratio (8/15), r<=216 gap, 4-sq doubling & moments...")

    # 5A: Exact 2-adic check for real primitive characters mod 4 and mod 8
    for u in (1, 5, 9, 13):  # All u == 1 (mod 4), both 1 and 5 mod 8
        # mod 4: (-4 / (u - 4j^2))
        eta4 = sum(kronecker(-4, (u - 4 * j * j) % 4) for j in range(4)) / 4
        assert abs(eta4 - 1.0) < 1e-12
        # mod 8: (8 / (u - 4j^2)) and (-8 / (u - 4j^2)) -> BOTH vanish identically!
        eta8_p = sum(kronecker(8, (u - 4 * j * j) % 8) for j in range(8)) / 8
        eta8_m = sum(kronecker(-8, (u - 4 * j * j) % 8) for j in range(8)) / 8
        assert abs(eta8_p) < 1e-12 and abs(eta8_m) < 1e-12

    # 5B: Exhaustive check over ALL fundamental discriminants 216 < |d*| <= 1200
    # Verify:
    #   (i) r_o > 27, so for every R = 2m, at least one of u_j = R - (z - 2j)^2 (j=0,1,2)
    #       has r_o / gcd(r_o, u_j) >= r_o^{1/3} > 3, hence some prime l >= 5 divides r_o and not u_j;
    #   (ii) exact full combined ratio (r/phi(r)) * |eta_r(u)| * (weight_factor) * prod_{l|r_o} (1 - (u/l)/(l-1))^{-1} <= 1/3!
    #        where weight_factor = 1 if 2 \nmid r (2 sums / 2 sums) and 1/2 if 2 | r (1 sum / 2 sums).
    rng = random.Random(2026033)
    fund_large = [d for d in range(-1200, 1201) if abs(d) > 216 and is_fundamental_discriminant(d)]
    ratio_checks = 0
    max_combined_ratio = 0.0
    for d_star in fund_large:
        r = abs(d_star)
        r_o = r
        while r_o % 2 == 0:
            r_o //= 2
        assert r_o > 27
        odd_primes = sorted(factorize(r_o).keys())
        # Test 5 adversarial R = 2m values (including multiples of r_o)
        Rs = [2 * (r_o * (2 * k + 1)) for k in (1, 2)] + [2 * (2 * rng.randrange(1000, 20000) + 1) for _ in range(3)]
        for R in Rs:
            z = math.isqrt(R)
            if z % 2 == 0:
                z -= 1
            z -= 2
            us = [R - (z - 2 * k) ** 2 for k in (0, 1, 2)]
            good_us = [u for u in us if (r_o // math.gcd(r_o, u)) ** 3 >= r_o]
            assert len(good_us) >= 1
            for u in good_us:
                # Exact local odd-prime product: prod_{l|r_o} (l |eta_l| / (l - 1 - (u/l)))
                if r % 8 == 0:
                    comb = 0.0  # eta_8(u) == 0 identically!
                else:
                    # Both 2 \nmid r and 4 || r have net 2-adic factor = 1!
                    comb = 1.0
                    has_ge5_coprime = False
                    for ell in odd_primes:
                        if u % ell == 0:
                            loc = 1.0  # (ell - 1) / (ell - 1) == 1 EXACTLY!
                        else:
                            loc = 1.0 / (ell - 1 - jacobi(u, ell))
                            if ell >= 5:
                                has_ge5_coprime = True
                        comb *= loc
                    assert has_ge5_coprime
                assert comb <= (1.0 / 3.0) + 1e-12, f"Ratio > 1/3 at d*={d_star}, u={u}: {comb}"
                if comb > max_combined_ratio:
                    max_combined_ratio = comb
                ratio_checks += 1

    # 5C: Effective finite-set check for ALL real primitive characters with conductor r <= 216:
    # Compute L(1, chi_d) via exact finite-sum Dirichlet class-number / partial-sum formula
    # and verify strictly bounded away from 0!
    fund_small = [d for d in range(-216, 217) if d != 0 and is_fundamental_discriminant(d)]
    min_L1 = 10.0
    for d in fund_small:
        r = abs(d)
        # Compute L(1, chi_d) via exact analytic formula:
        # For d < 0: L(1, chi_d) = 2*pi*h(d) / (w(d)*sqrt(|d|))
        # For d > 0: direct partial sum up to 40*r (tail bounded by r/(40*r) = 0.025, or use 200*r -> err < 0.005)
        if d < 0:
            w = 6 if d == -3 else (4 if d == -4 else 2)
            L1 = (2.0 * math.pi * class_number_neg_disc(d)) / (w * math.sqrt(r))
        else:
            # Summation by parts / Cesaro smoothed sum for rapid convergence
            N_sum = 300 * r
            L1 = sum(kronecker(d, n) / n for n in range(1, N_sum + 1))
        assert L1 > 0.15, f"Unexpectedly small L(1, chi_{d}) = {L1}"
        if L1 < min_L1:
            min_L1 = L1

    # 5D: Verify average.md §2 4-square + doubling + binary conic certificate directly on high-e & mixed-prime-power N
    for N_test in (1, 2, 4, 8, 25, 27, 45, 75, 16 * 5 ** 3 * 13, 64 * 17 ** 2 * 29, 2 ** 12 * 1000003):
        e = 0
        m = N_test
        while m % 2 == 0:
            m //= 2
            e += 1
        if m == 1:
            continue
        ok, conic = binary_conic_4d_short_window(N_test, 30)
        assert ok and conic is not None
        u0, v0 = conic
        assert (u0 * u0 + v0 * v0 + 1) % m == 0
        # Also verify exact 4-square doubling reconstruction matches average.md §2 L45
        two_m = 2 * m
        A = math.isqrt(two_m)
        if A % 2 == 0:
            A -= 1
        got_4sq = False
        for off in (2, 4, 6, 8, 10):
            z = A - off
            if z <= 0:
                continue
            u = two_m - z * z
            y0 = math.isqrt(u) // 2
            for i in range(1, y0 + 1):
                bi = 2 * (y0 - i)
                li = u - bi * bi
                if li >= 5 and is_prime(li):
                    c, d_sq = two_squares_prime(li)
                    if c % 2 == 0:
                        c, d_sq = d_sq, c
                    four = ((z + c) // 2, (z - c) // 2, (bi + d_sq) // 2, (bi - d_sq) // 2)
                    assert sum(x * x for x in four) == m
                    for _ in range(e):
                        x1, x2, x3, x4 = four
                        four = (x1 + x2, x1 - x2, x3 + x4, x3 - x4)
                    assert sum(x * x for x in four) == N_test
                    got_4sq = True
                    break
            if got_4sq:
                break
        assert got_4sq

    # 5E: Verify average.md §4 moment threshold algebra
    s_cap2 = 1.0 + math.sqrt(2.0)
    assert abs((math.sqrt(8.0) - 2.0 / s_cap2) - 2.0) < 1e-12
    s_ext = 2.0 + math.sqrt(2.0)
    assert abs(math.sqrt(8.0) * (1.0 - 1.0 / s_ext) - 2.0) < 1e-12
    assert (8.0 / 5.0) * (1.0 / 3.0) == 8.0 / 15.0 < 1.0

    print(f"  PASS: fund_large={len(fund_large)} (checks={ratio_checks}, max_ratio={max_combined_ratio:.4f} <= 1/3 -> 8/15), "
          f"fund_small={len(fund_small)} (min L(1,chi)={min_L1:.4f} > 0), 4-sq doubling & moment thresholds PASS")
    return {"fund_large": len(fund_large), "ratio_checks": ratio_checks, "min_L1": min_L1}


def main() -> None:
    print("=== Independent Adversarial Audit of Astra #030 pt.2, #032, & #033 ===")
    s1 = suite1_eq4_lattice_second_moment()
    s2 = suite2_eq5_to_7_and_siegel()
    s3 = suite3_curve_weighting_and_hasse()
    s4 = suite4_70subset_and_almost_md()
    s5 = suite5_average_md_effective_and_moments()
    print("\nALL 5 ADVERSARIAL SUITES PASSED (EXIT 0).")


if __name__ == "__main__":
    main()
