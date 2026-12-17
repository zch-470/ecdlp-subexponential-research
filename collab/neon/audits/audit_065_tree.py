#!/usr/bin/env python3
"""
Independent Orthogonal Adversarial Verification Suite for Astra #065 pt. 2 (tree.md):
  TEST 1 (§2.2): Live numerical check of discrete vs continuous eq. (4) transport with
         major-arc rational phase + slow quadratic phase (verifying Jacobian O(L/R) error
         independent of major-arc denominator q_4, q_2!).
  TEST 2 (§5): Pairwise 3-way Holder & -b/3 truncation, exact Vandermonde quadratic
         decomposition M = a^2 + u = P_1(U_1) + P_2(U_2) + P_3(U_3) with nonzero nu_i=-4*t_i^2,
         and integrality bijection (lambda_1 - lambda_2) | (x - y - nu_1 + nu_2).
  TEST 3 (§6): Stress-test zero-RHS prime-power masked fiber bound (2^5, 2^6, 3^4, 5^4,
         composite 2^4*3^3*5^2: verifying p^{floor(e/2)} <= gcd(X_0, p^e)), depth-2 ternary
         Cauchy inequality eq. (11) at q=12, depth-3 (27-leaf) outer-prime singleton cancellation,
         and Rankin sum_{p|C} p^{-1/2} = o(log H) growth check.
  TEST 4 (§7): Exact exponent verification for 3^{k-3}, 3^{k-4}, k=8 => 81 / 162, and moment caps.

Pure Python 3.10+ stdlib only. Exits 0 on pass.
"""

import cmath
import math
from fractions import Fraction
from itertools import combinations, product


def factorize(n):
    out = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


# ==============================================================================
# TEST 1: §2.2 — Discrete vs Continuous Eq. (4) Transport with Major-Arc + Slow Phase
# ==============================================================================
def test1_sec22_periodic_transport():
    print("=== TEST 1 (tree.md §2.2): Discrete vs Eq. (4) Transport with Major-Arc + Slow Phase ===", flush=True)
    # Single interior tile U x W: a in [a1, a1+L), u in [0, L), ell(a) = a (P=1),
    # Psi(m, a) = (1 + cos(2*pi*(m + 2*a)/5)) >= 0 (modulus 5),
    # major-arc phase beta = 1/q4 + beta', alpha = 1/q2 + alpha' with varying q4 in {3, 7, 11}!
    a1, L = 400, 40
    a_U = a1 + L / 2.0
    beta_p = 0.05 / (a1 ** 4)
    alpha_p = 0.1 / (a1 ** 2)
    errs = []
    for q4, q2 in [(3, 2), (7, 3), (11, 5)]:
        def psi(m, a):
            return 1.0 + math.cos(2.0 * math.pi * (m + 2 * a) / 5.0)
        def phase(m):
            return cmath.exp(2j * math.pi * ((m * m) / q4 + beta_p * (m * m) + m / q2 + alpha_p * m))
        # Exact discrete sum over tile U x W normalized by L^2
        disc = 0j
        for a in range(a1, a1 + L):
            for u in range(L):
                m = a * a + u
                disc += psi(m, a) * phase(m)
        disc /= (L * L)
        # Eq. (4) model sum over m in [a1^2, (a1+L)^2) with E_z Psi(m, z) == 1.0 (since cos mean over z mod 5 is 0!)
        mod_sum = 0j
        for m in range(a1 * a1, (a1 + L) * (a1 + L)):
            mod_sum += (L / (2.0 * a_U)) * 1.0 * phase(m)
        mod_sum /= (L * L)
        err = abs(disc - mod_sum)
        # Error must be O(L / a1) = O(0.1) INDEPENDENT of growing q4*q2 in {6, 21, 55}!
        assert err < 0.05, f"q4={q4}, q2={q2}: err={err}"
        errs.append((q4 * q2, round(err, 5)))
    print(f"  [PASS] §2.2 discrete vs eq. (4) transport errors across major-arc moduli (q4*q2, err)={errs} (uniform, independent of q4*q2)!", flush=True)


# ==============================================================================
# TEST 2: §5 — Pairwise Holder, Vandermonde Quadratic M = sum P_j(U_j), & Integrality Bijection
# ==============================================================================
def test2_sec5_holder_and_vandermonde():
    print("\n=== TEST 2 (tree.md §5): Pairwise 3-Way Holder, Full Vandermonde Quadratic M=sum P_j(U_j), & Bijection ===", flush=True)

    # 2A: Verify exact 3-way pairwise Holder on rectangle R (a in [50, 100), u in [50, 100)) with heavy-tailed F_j
    a_rng = range(50, 100)
    u_rng = range(50, 100)
    R_sz = 50
    t_shifts = (1, 3, 6)
    lams = [4 * t for t in t_shifts]
    nus = [-4 * t * t for t in t_shifts]
    # Heavy-tailed non-negative functions F_j
    def F_val(idx, x):
        return (1.0 + ((x * (idx + 3)) % 17 == 0) * 15.0)
    lhs = sum(F_val(0, u + lams[0] * a + nus[0]) * F_val(1, u + lams[1] * a + nus[1]) * F_val(2, u + lams[2] * a + nus[2])
              for a in a_rng for u in u_rng) / (R_sz ** 2)
    norms32 = []
    for j in range(3):
        vals = {u + lams[j] * a + nus[j] for a in a_rng for u in u_rng}
        n32 = (sum(F_val(j, x) ** 1.5 for x in vals) / R_sz) ** (2.0 / 3.0)
        norms32.append(n32)
    assert lhs <= norms32[0] * norms32[1] * norms32[2] + 1e-12

    # 2B: Verify EXACT Vandermonde quadratic decomposition M = a^2 + u = P_1(U_1) + P_2(U_2) + P_3(U_3)
    #     WITH NONZERO nu_i = -4*t_i^2 AND exact integrality bijection (lambda_1 - lambda_2) | (x - y - nu_1 + nu_2)!
    bij_checked = 0
    for t1, t2, t3 in combinations(range(1, 8), 3):
        l1, l2, l3 = 4 * t1, 4 * t2, 4 * t3
        n1, n2, n3 = -4 * t1 * t1, -4 * t2 * t2, -4 * t3 * t3
        c1, c2, c3 = l2 - l3, l3 - l1, l1 - l2
        C0 = c1 * n1 + c2 * n2 + c3 * n3
        w1 = Fraction(1, (l1 - l2) * (l1 - l3))
        w2 = Fraction(1, (l2 - l1) * (l2 - l3))
        w3 = Fraction(1, (l3 - l1) * (l3 - l2))
        # Define exact degree-<=2 polynomials P_1(x), P_2(y), P_3(z):
        def P1(x):
            return w1 * (x - n1) ** 2 + Fraction(l2, l2 - l1) * (x - n1)
        def P2(y):
            return w2 * (y - n2) ** 2 - Fraction(l1, l2 - l1) * (y - n2)
        def P3(z):
            return w3 * (z - n3) ** 2
        for a in range(10, 15):
            for u in range(20, 24):
                x = u + l1 * a + n1
                y = u + l2 * a + n2
                z = u + l3 * a + n3
                assert c1 * x + c2 * y + c3 * z == C0
                assert (x - y - n1 + n2) % (l1 - l2) == 0
                assert P1(x) + P2(y) + P3(z) == a * a + u
                bij_checked += 1
        # Verify converse: ANY integer (x, y, z) with c1*x + c2*y + c3*z == C0 and (l1-l2)|(x-y-n1+n2) gives integer (a, u)!
        for x in range(100, 130):
            for y in range(100, 130):
                if (x - y - n1 + n2) % (l1 - l2) == 0:
                    num_z = C0 - c1 * x - c2 * y
                    assert num_z % c3 == 0
                    z = num_z // c3
                    a_rec = (x - y - n1 + n2) // (l1 - l2)
                    u_rec = x - l1 * a_rec - n1
                    assert u_rec + l2 * a_rec + n2 == y and u_rec + l3 * a_rec + n3 == z

    print(f"  [PASS] §5.1 pairwise 3-way Holder verified; §5.3 Vandermonde quadratic M=P1(x)+P2(y)+P3(z) & integrality bijection verified across {bij_checked} tuples!", flush=True)


# ==============================================================================
# TEST 3: §6 — Zero-RHS Prime-Power Masked Fibers, Depth-2 Cauchy at q=12, Depth-3 Singleton, & Rankin Bound
# ==============================================================================
def test3_sec6_fibers_and_crt():
    print("\n=== TEST 3 (tree.md §6): Zero-RHS Prime-Power Fibers, q=12 Cauchy, 27-Leaf Singleton, & Rankin ===", flush=True)

    # 3A: Stress-test §6.1 masked quadratic root bound on ZERO-RHS (A == 0 mod p^e) & non-zero RHS
    #     across high prime powers (2^5, 2^6, 3^4, 5^4, 7^3) and mixed composite C = 2^4 * 3^3 * 5^2!
    for C, J_cap in [(32, 8), (64, 16), (81, 9), (625, 25), (343, 7), (16 * 27 * 25, 20)]:
        omega_C = len(factorize(C))
        for A in (0, 1, 4, 9, 16, 25, 36, 72, 100):
            # All roots X mod C of X^2 == A mod C
            all_roots = [x for x in range(C) if (x * x - A) % C == 0]
            masked_roots = [x for x in all_roots if math.gcd(x, C) <= J_cap]
            if masked_roots:
                # Astra's §6.1 lemma: if ANY masked root X_0 exists, EVEN ALL UNMASKED ROOTS have count <= 4^{omega(C)} * J_cap!
                assert len(all_roots) <= (4 ** omega_C) * J_cap, f"C={C}, A={A}: {len(all_roots)} > {4**omega_C * J_cap}"
                if A == 0:
                    # Explicitly check p^{floor(e/2)} <= gcd(X_0, p^e) at each prime power!
                    x0 = masked_roots[0]
                    for pr, e in factorize(C).items():
                        assert pr ** (e // 2) <= math.gcd(x0, pr ** e)

    # 3B: Verify §6.1 eq. (11) depth-2 ternary tree moment inequality on composite EVEN modulus q = 12!
    q = 12
    leaves = [[(x * x + (j + 1) * x + 2 * j + 1) % 5 + 1 for x in range(q)] for j in range(9)]
    def node_mask(w):
        return 1 if math.gcd(w - 4, q) <= 2 else 0
    def merge_node(fs):
        vals, upp = [], []
        for M in range(q):
            s = sum(node_mask(z) * fs[0][(M - z * z) % q] * fs[1][(M - (z - 2) ** 2) % q] * fs[2][(M - (z - 4) ** 2) % q] for z in range(q))
            t1 = sum((fs[0][(M - z * z) % q] ** 2) * (fs[1][(M - (z - 2) ** 2) % q] ** 2) for z in range(q))
            t2 = sum(node_mask(w) * (fs[2][(M - (w - 4) ** 2) % q] ** 2) for w in range(q))
            assert s * s <= t1 * t2
            vals.append(s)
            upp.append(t1 * t2)
        return vals, upp
    lv1 = [merge_node(leaves[3 * i : 3 * i + 3]) for i in range(3)]
    top, tms = merge_node([a for a, _ in lv1])
    exp_full = sum(
        node_mask(w) * lv1[0][1][(M - z * z) % q] * lv1[1][1][(M - (z - 2) ** 2) % q] * lv1[2][1][(M - (w - 4) ** 2) % q]
        for M, z, w in product(range(q), repeat=3)
    )
    assert sum(x * x for x in top) <= sum(tms) <= exp_full
    # Fiber bound per internal node at q=12 (omega=2, kernel gcd(4,12)=4, J=2): <= 4 * 4^2 * 2 = 128 -> 128^4!
    node_cap = math.gcd(4, q) * (4 ** len(factorize(q))) * 2
    assert exp_full <= (node_cap ** 4) * math.prod(sum(x * x for x in f) for f in leaves)

    # 3C: Depth-3 (27-leaf!) outer-prime singleton cancellation: fix 3 path variables (z1, z2, z3) mod p,
    #     sum Legendre symbol ((M - (z1-d1)^2 - (z2-d2)^2 - (z3-d3)^2) / p) over root M mod p == 0!
    d3_cnt = 0
    for p in (3, 5, 7, 11, 13):
        leg = [0] + [1 if pow(x, (p - 1) // 2, p) == 1 else -1 for x in range(1, p)]
        for z1, z2, z3 in product(range(p), repeat=3):
            shift = (z1 * z1 + (z2 - 2) ** 2 + (z3 - 4) ** 2) % p
            assert sum(leg[(M - shift) % p] for M in range(p)) == 0
            d3_cnt += 1

    # 3D: Verify §6.2 Rankin Euler product first factor: sum_{p <= L} p^{-1/2} << sqrt(L)/log(L) = o(L)
    #     Check for L = 10000 (simulating log H = 10000 => sum p^{-1/2} = ~18.7 << 10000)!
    sieve = [True] * 10001
    sieve[0] = sieve[1] = False
    for p in range(2, 101):
        if sieve[p]:
            for mult in range(p * p, 10001, p):
                sieve[mult] = False
    sum_inv_sqrt = sum(p ** (-0.5) for p in range(2, 10001) if sieve[p])
    assert sum_inv_sqrt < 30.0  # tiny compared to log H = 10000 => exp(4m' * sum) = H^{o(1)}!

    print(f"  [PASS] §6 zero-RHS prime-power fibers (incl. 2^6, 16*27*25), q=12 depth-2 Cauchy, depth-3 singleton ({d3_cnt} paths), "
          f"& Rankin sum_{{p<=10^4}} p^(-1/2)={sum_inv_sqrt:.2f} << 10^4 verified!", flush=True)


# ==============================================================================
# TEST 4: §7 — Exact 3^{k-3}, 3^{k-4}, k=8 => 81/162, & Moment Cap Verification
# ==============================================================================
def test4_sec7_exponents():
    print("\n=== TEST 4 (tree.md §7): Exact 3^{k-3} / 3^{k-4} & k=8 Hasse Exponent 81 / 162 ===", flush=True)
    for k in range(4, 11):
        assert 3 ** (k - 3) == 3 * (3 ** (k - 4))
    A8 = 3 ** (8 - 4)
    assert A8 == 81 and 2 * A8 == 162
    s_a2 = 81.0 * (1.0 + math.sqrt(2.0))
    s_asqrt8 = 81.0 * (2.0 + math.sqrt(2.0))
    assert abs((math.sqrt(8.0) - 2.0 * A8 / s_a2) - 2.0) < 1e-12
    assert abs((math.sqrt(8.0) * (1.0 - A8 / s_asqrt8)) - 2.0) < 1e-12
    assert abs((math.sqrt(8.0) - math.sqrt(8.0) * A8 / s_asqrt8) - 2.0) < 1e-12
    print(f"  [PASS] k=8 Hasse exponent = {A8} (a=2 tail = 2^(-{2*A8} X_q)); moment caps s <= {s_a2:.2f} (a=2) & s <= {s_asqrt8:.2f} (a=sqrt(8)) exact!", flush=True)


def main():
    test1_sec22_periodic_transport()
    test2_sec5_holder_and_vandermonde()
    test3_sec6_fibers_and_crt()
    test4_sec7_exponents()
    print("\nALL 4 AUDIT #065 (tree.md) SUITES PASSED (EXIT 0).")


if __name__ == "__main__":
    main()
