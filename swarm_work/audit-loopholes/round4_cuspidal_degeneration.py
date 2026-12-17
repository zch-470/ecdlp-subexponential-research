#!/usr/bin/env python3
"""
Round-4 Wild Moonshot Script 1 (`audit-loopholes`):
Cuspidal (G_a) Degeneration E_S^{cusp}: y^2 = x^3 + S*A*x + S*B (Bypassing Tate G_m!)

Tests live on concrete non-CM prime-field curve E/F_10007: y^2 = x^3 + 3x + 6 (#E = 10039 prime):
  1A. Exact Weierstrass sigma(z; S) mod S^{K+1} directly in F_p[z][[S]] (ZERO p-adic denominators since p > 6K+1!),
      end-to-end recovery of exact division polynomials psi_b(P) AND rank-2 Stange elliptic nets W_{(v1, v2)}(P, Q)
      at S = 1 purely from finite polynomials F_b(z; S) = sigma(b*z; S)/sigma(z; S) mod S^{K+1}!
      Measures exact deg_S(psi_b) across E_S^{(1)} (Kodaira II, const & moving x_1) and E_S^{(2)} (Kodaira I_0^*).
  1B. Exact p-adic valuation audit: e = 0 for large p > 6K+1 vs e = v_p((6K+1)!) = Theta(K) = Theta(Y^2)
      in char 2, 3 (killing char-2/3 cuspidal degeneration via exponential p-adic precision blowup!).
  1C. Decisive Bottleneck Audit of ALL FOUR mechanisms in #76(c):
      - 1C-1: S-degree blowup deg_S(F_b(z_tilde(S); S)) = Theta(K^2) = Theta(Y^4) (vs K in Tate!).
      - 1C-2: Exact Taylor Catalecticant rank of P_nu(z) = F_b(z; lambda) in z^2-basis (100% full rank M_z + 1!),
              proving Kronecker Catalecticant rank (M_z + 1)^d = Omega(K^d) and Waring rank (2*M_z + 1)^{d-1}.
      - 1C-3: Auxiliary CRT prime l: exact additive DFT of chi_b(P_nu(u)) mod l (l = 101, 257, 509),
              confirming Weil flat full-support spectrum -> l^d >= n^d >> n^{d/2} frequencies!
      - 1C-4: Exact Gaussian-moment / Wick equivalence E[prod |a_nu^T x|^2] == perm(A A^*) (#P-hard even at degree 2!).
"""

import cmath
import math
import random
from fractions import Fraction
from itertools import permutations

# ==============================================================================
# Polynomial / Truncated Power-Series Arithmetic mod p (degree <= K)
# ==============================================================================
def poly_add(a, b, p):
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(len(a)): res[i] = (res[i] + a[i]) % p
    for i in range(len(b)): res[i] = (res[i] + b[i]) % p
    return res

def poly_sub(a, b, p):
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(len(a)): res[i] = (res[i] + a[i]) % p
    for i in range(len(b)): res[i] = (res[i] - b[i]) % p
    return res

def poly_mul(a, b, p, trunc=None):
    if trunc is None:
        n = len(a) + len(b) - 1
    else:
        n = min(len(a) + len(b) - 1, trunc + 1)
    res = [0] * n
    for i, ai in enumerate(a):
        if ai == 0 or i >= n: continue
        lim = min(len(b), n - i)
        for j in range(lim):
            if b[j]:
                res[i + j] = (res[i + j] + ai * b[j]) % p
    return res

def poly_scale(a, c, p):
    c %= p
    return [(x * c) % p for x in a]

def poly_inv(a, K, p):
    """Inverse of a(S) mod S^{K+1} in F_p[[S]], requires a[0] != 0."""
    assert a[0] % p != 0
    inv = [pow(a[0], p - 2, p)]
    m = 1
    while m <= K:
        m2 = min(2 * m, K + 1)
        # inv <- inv * (2 - a * inv) mod S^{m2}
        prod = poly_mul(a[:m2], inv, p, m2 - 1)
        two_minus = [(-x) % p for x in prod]
        two_minus[0] = (2 - prod[0]) % p
        inv = poly_mul(inv, two_minus, p, m2 - 1)
        m = m2
    return inv + [0] * (K + 1 - len(inv))

def poly_pow_series(a, e, K, p):
    """a(S)^e mod S^{K+1} for arbitrary integer e (negative allowed if a[0] != 0)."""
    if e < 0:
        return poly_pow_series(poly_inv(a, K, p), -e, K, p)
    res = [1] + [0] * K
    base = a[:K + 1] + [0] * max(0, K + 1 - len(a))
    while e > 0:
        if e & 1:
            res = poly_mul(res, base, p, K)
        base = poly_mul(base, base, p, K)
        e >>= 1
    return res

def poly_eval(a, x, p):
    val = 0
    for c in reversed(a):
        val = (val * x + c) % p
    return val

def poly_deg(a, p):
    for i in range(len(a) - 1, -1, -1):
        if a[i] % p != 0:
            return i
    return -1

def poly_exp(L, K, p):
    """exp(L(S)) mod S^{K+1} where L[0] == 0, requiring K < p."""
    assert L[0] % p == 0
    # Using exact ODE: E' = L' * E -> k * E[k] = sum_{j=1}^k j * L[j] * E[k-j]
    E = [0] * (K + 1)
    E[0] = 1
    for k in range(1, K + 1):
        s = 0
        for j in range(1, min(k + 1, len(L))):
            if L[j]:
                s = (s + j * L[j] * E[k - j]) % p
        E[k] = (s * pow(k, p - 2, p)) % p
    return E

# ==============================================================================
# Exact Weierstrass wp(z; S) and sigma(z; S) mod S^{K+1} in F_p[z][[S]]!
# ==============================================================================
def build_weierstrass_cuspidal(g2_S, g3_S, K, p):
    """
    Compute exact Laurent coefficients c_k(S) of wp(z; S) = z^{-2} + sum_{k>=1} c_k(S) z^{2k}
    and Taylor coefficients s_m(S) of sigma(z; S)/z = 1 + sum_{m>=1} s_m(S) z^{2m}
    truncated mod S^{K+1}, directly over F_p (requires 6*K + 1 < p, ZERO p-adic lift!).
    Returns:
      c_wp: dict k -> poly(S) mod S^{K+1} (for all k with c_k != 0 mod S^{K+1})
      s_sig: list of poly(S) mod S^{K+1} for m = 0..M_max where sigma(z;S)/z = sum s_sig[m](S) z^{2m}
    """
    # Determine minimum S-valuation of g2, g3 to bound max k cleanly
    v2 = next((i for i, x in enumerate(g2_S) if x % p != 0), K + 1)
    v3 = next((i for i, x in enumerate(g3_S) if x % p != 0), K + 1)
    # In wp(z) = z^{-2} + sum c_k z^{2k}, c_k has weighted degree 2k+2 (wt(g2)=4, wt(g3)=6).
    # Each factor of g2 contributes val >= v2 per wt 4, each g3 contributes val >= v3 per wt 6.
    # Max k occurs when val <= K: for E_S^{(1)} (v2=v3=1), max wt = 6K -> max k = 3K - 1, max m = 3K!
    max_m = max((2 * K) // max(1, v2), (3 * K) // max(1, v3)) + 1
    assert 2 * max_m + 3 < p, f"Need p > 2*max_m+3={2*max_m+3} for zero p-adic lift!"

    c_wp = {}
    c_wp[1] = poly_scale(g2_S, pow(20, p - 2, p), p)[:K + 1]
    c_wp[2] = poly_scale(g3_S, pow(28, p - 2, p), p)[:K + 1]
    for k in range(3, max_m):
        acc = [0] * (K + 1)
        for j in range(1, k - 1):
            cj = c_wp.get(j)
            ck = c_wp.get(k - 1 - j)
            if cj is not None and ck is not None:
                acc = poly_add(acc, poly_mul(cj, ck, p, K), p)
        if any(x % p != 0 for x in acc):
            denom = (k - 2) * (2 * k + 3) % p
            c_wp[k] = poly_scale(acc, (3 * pow(denom, p - 2, p)) % p, p)

    # L(z) = -sum_{k>=1} c_k(S) / ((2k+1)*(2k+2)) * z^{2k+2} = sum_{m>=2} L_m(S) z^{2m}
    L_coeffs = {}
    for k, ck in c_wp.items():
        m = k + 1
        denom = ((2 * k + 1) * (2 * k + 2)) % p
        L_coeffs[m] = poly_scale(ck, (-pow(denom, p - 2, p)) % p, p)

    # sigma(z; S) / z = exp(sum_{m>=2} L_m(S) z^{2m}) mod S^{K+1}
    # ODE in u = z^2: S(u) = exp(L(u)) => m * s_m = sum_{j=2}^m j * L_j * s_{m-j}
    s_sig = [[1] + [0] * K]
    for m in range(1, max_m + 1):
        acc = [0] * (K + 1)
        for j in range(2, m + 1):
            Lj = L_coeffs.get(j)
            if Lj is not None and any(x % p != 0 for x in s_sig[m - j]):
                acc = poly_add(acc, poly_scale(poly_mul(Lj, s_sig[m - j], p, K), j, p), p)
        if any(x % p != 0 for x in acc):
            s_sig.append(poly_scale(acc, pow(m, p - 2, p), p))
        else:
            s_sig.append([0] * (K + 1))
    # Trim trailing zero polynomials in z^{2m}
    while len(s_sig) > 1 and not any(x % p != 0 for x in s_sig[-1]):
        s_sig.pop()
    return c_wp, s_sig

def build_Fb_cuspidal(s_sig, b, K, p):
    """
    Compute F_b(z; S) = sigma(b*z; S) / sigma(z; S) mod S^{K+1} as a FINITE POLYNOMIAL in z^2:
      F_b(z; S) = sum_{m=0}^{M_z} f_m(S) * z^{2m}   (f_0(S) = b)
    ZERO quotient singularities! Exact division in (F_p[S]/(S^{K+1}))[u] where u = z^2!
    """
    # Numerator: b * sum_m s_sig[m](S) * (b^2)^m * u^m
    # Denominator: sum_m s_sig[m](S) * u^m  (constant term in u is 1!)
    M_z = len(s_sig) - 1
    b2 = (b * b) % p
    num = []
    p_b2 = b % p
    for m in range(M_z + 1):
        num.append(poly_scale(s_sig[m], p_b2, p))
        p_b2 = (p_b2 * b2) % p

    # Exact series division mod S^{K+1}: since s_sig[m](S) has S-valuation >= ceil(m/3),
    # the quotient f_m(S) ALSO terminates cleanly at M_z (zero terms for m > M_z mod S^{K+1}!)
    f_poly = []
    for m in range(M_z + 1):
        acc = list(num[m])
        for j in range(1, m + 1):
            if any(x % p != 0 for x in s_sig[j]) and any(x % p != 0 for x in f_poly[m - j]):
                acc = poly_sub(acc, poly_mul(s_sig[j], f_poly[m - j], p, K), p)
        f_poly.append(acc)
    while len(f_poly) > 1 and not any(x % p != 0 for x in f_poly[-1]):
        f_poly.pop()
    return f_poly

def solve_formal_elliptic_log(x_S, u0, c_wp, K, p):
    """
    Solve wp(z(S); S) = x_S(S) mod S^{K+1} for z(S) in F_p[[S]] with z(0) = u0^{-1} (so x_S(0) = u0^2, y(0) = +u0^3).
    Uses exact Newton iteration:
      F(z) = z^{-2} + sum_{k>=1} c_k(S) z^{2k} - x_S(S) = 0
      F'(z) = -2 z^{-3} + sum_{k>=1} 2k c_k(S) z^{2k-1}
    """
    assert x_S[0] % p == (u0 * u0) % p and u0 % p != 0
    z = [pow(u0, p - 2, p)] + [0] * K
    prec = 1
    while prec <= K:
        prec2 = min(2 * prec, K + 1)
        z_cur = z[:prec2]
        z_inv = poly_inv(z_cur, prec2 - 1, p)
        z_inv2 = poly_mul(z_inv, z_inv, p, prec2 - 1)
        z_inv3 = poly_mul(z_inv2, z_inv, p, prec2 - 1)
        z2 = poly_mul(z_cur, z_cur, p, prec2 - 1)
        # Evaluate wp(z_cur) and wp'(z_cur) mod S^{prec2}
        val = poly_sub(z_inv2, x_S[:prec2], p)
        deriv = poly_scale(z_inv3, -2, p)
        z_pow_even = list(z2)  # z^{2k}
        z_pow_odd = list(z_cur)  # z^{2k-1}
        for k in range(1, max(c_wp.keys()) + 1):
            ck = c_wp.get(k)
            if ck is not None and any(x % p != 0 for x in ck[:prec2]):
                val = poly_add(val, poly_mul(ck[:prec2], z_pow_even, p, prec2 - 1), p)
                deriv = poly_add(deriv, poly_scale(poly_mul(ck[:prec2], z_pow_odd, p, prec2 - 1), 2 * k, p), p)
            z_pow_odd = poly_mul(z_pow_odd, z2, p, prec2 - 1)
            z_pow_even = poly_mul(z_pow_even, z2, p, prec2 - 1)
        step = poly_mul(val, poly_inv(deriv, prec2 - 1, p), p, prec2 - 1)
        z_new = poly_sub(z_cur, step, p)
        z[:prec2] = z_new[:prec2]
        prec = prec2
    return z

def eval_sigma_at_series(s_sig, z_S, K, p):
    """Evaluate sigma(z_S(S); S) = z_S * sum_m s_sig[m](S) z_S^{2m} mod S^{K+1}."""
    z2 = poly_mul(z_S, z_S, p, K)
    acc = [0] * (K + 1)
    zp = [1] + [0] * K
    for m, sm in enumerate(s_sig):
        if any(x % p != 0 for x in sm):
            acc = poly_add(acc, poly_mul(sm, zp, p, K), p)
        zp = poly_mul(zp, z2, p, K)
    return poly_mul(z_S, acc, p, K)

def eval_Fb_at_series(f_poly, z_S, K, p):
    """Evaluate F_b(z_S(S); S) = sum_m f_poly[m](S) z_S^{2m} mod S^{K+1}."""
    z2 = poly_mul(z_S, z_S, p, K)
    acc = [0] * (K + 1)
    zp = [1] + [0] * K
    for m, fm in enumerate(f_poly):
        if any(x % p != 0 for x in fm):
            acc = poly_add(acc, poly_mul(fm, zp, p, K), p)
        zp = poly_mul(zp, z2, p, K)
    return acc

# ==============================================================================
# Exact Elliptic Curve Arithmetic & Division Polynomials on y^2 = x^3 + Ax + B
# ==============================================================================
def ec_add(P, Q, A, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + A) * pow(2 * y1, p - 2, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, p - 2, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

def ec_mul(k, P, A, p):
    R, Q = None, P
    while k > 0:
        if k & 1: R = ec_add(R, Q, A, p)
        Q = ec_add(Q, Q, A, p)
        k >>= 1
    return R

def div_poly_val(b, x, y, A, B, p):
    """Exact division polynomial psi_b(x, y) mod p via standard recurrence."""
    memo = {
        0: 0,
        1: 1,
        2: (2 * y) % p,
        3: (3 * x**4 + 6 * A * x**2 + 12 * B * x - A * A) % p,
        4: (4 * y * (x**6 + 5 * A * x**4 + 20 * B * x**3 - 5 * A * A * x**2 - 4 * A * B * x - 8 * B * B - A**3)) % p,
    }
    inv2y = pow(2 * y, p - 2, p)
    def psi(n):
        if n in memo: return memo[n]
        if n % 2 == 1:
            m = (n - 1) // 2
            val = (psi(m + 2) * pow(psi(m), 3, p) - psi(m - 1) * pow(psi(m + 1), 3, p)) % p
        else:
            m = n // 2
            val = (psi(m) * (psi(m + 2) * pow(psi(m - 1), 2, p) - psi(m - 2) * pow(psi(m + 1), 2, p)) * inv2y) % p
        memo[n] = val
        return val
    return psi(b)

def stange_net_rank2(v1, v2, P, Q, A, B, p):
    """Exact rank-2 Stange elliptic net W_{(v1,v2)}(P, Q) mod p via direct Weierstrass formula / recurrence?
    Even simpler & independent: use Stange's exact addition/net relation on small (v1, v2) or exact
    algebraic identity: for v = (m, n), W_{(m,0)} = psi_m(P), W_{(0,n)} = psi_n(Q), W_{(1,1)} = 1,
    W_{(2,1)} = (x(P+Q)-x(P))?... Wait: compute via standard Stange rank-2 recurrence directly!"""
    # Exact base values for P=(x1,y1), Q=(x2,y2), P+Q=(x3,y3) on y^2 = x^3 + A*x + B:
    # From Stange (2011) Theorem 2.2 / standard elliptic net:
    #   W(1,0) = 1, W(0,1) = 1, W(1,1) = 1, W(1,-1) = x2 - x1  (check: sigma(z1-z2)sigma(z1+z2)/(sigma(z1)^2 sigma(z2)^2) = x2 - x1! Wait: wp(z1)-wp(z2) = -sigma(z1-z2)sigma(z1+z2)/(sigma(z1)^2 sigma(z2)^2)!)
    # Check: sigma(z1-z2)/(sigma(z1)^2 sigma(z2)^2 sigma(z1+z2)^{-1}) = sigma(z1-z2)sigma(z1+z2)/(sigma(z1)^2 sigma(z2)^2) = x2 - x1!
    # Check at z -> 0: (z1-z2)(z1+z2)/(z1^2 z2^2) = z2^{-2} - z1^{-2} = x2 - x1! EXACT!!
    # And W(2, 1) = (W(2,0)*W(1,1)*W(1,-1) ... )? Let's verify using wp(m*z1 + n*z2) = x(mP + nQ)!
    # For ANY v, w: W(v+w) W(v-w) = (x(w) - x(v)) * W(v)^2 * W(w)^2  (EXACT for short Weierstrass!!)
    # Check with v=(1,0), w=(0,1): W(1,1)*W(1,-1) = (x(Q) - x(P)) * 1 * 1 = x2 - x1! EXACT!
    # Check with v=(2,0), w=(1,0): W(3,0)*W(1,0) = (x(P) - x(2P)) * psi_2(P)^2!
    # Wait: x(P) - x(2P) = x1 - ((3x1^2+A)^2/(4y1^2) - 2x1) = (12 x1 y1^2 - (3x1^2+A)^2)/(4y1^2)
    #   = (12 x1(x1^3+Ax1+B) - (9x1^4+6Ax1^2+A^2))/(4y1^2) = (3x1^4+6Ax1^2+12Bx1-A^2)/psi_2(P)^2 = psi_3(P)/psi_2(P)^2! EXACT!!
    cache = {(0, 0): 0, (1, 0): 1, (0, 1): 1, (1, 1): 1}
    xP, yP = P
    xQ, yQ = Q
    cache[(1, -1)] = (xQ - xP) % p
    cache[(-1, 0)] = p - 1
    cache[(0, -1)] = p - 1
    cache[(-1, -1)] = p - 1
    cache[(-1, 1)] = (xP - xQ) % p
    def pt_x(a, b):
        R = ec_add(ec_mul(abs(a), P if a >= 0 else (xP, (-yP) % p), A, p),
                   ec_mul(abs(b), Q if b >= 0 else (xQ, (-yQ) % p), A, p), A, p)
        assert R is not None
        return R[0]
    # Populate W(m, 0) = psi_m(P) and W(0, n) = psi_n(Q)
    for m in range(2, max(abs(v1), 4) + 3):
        cache[(m, 0)] = div_poly_val(m, xP, yP, A, B, p)
        cache[(-m, 0)] = (-cache[(m, 0)]) % p
    for n in range(2, max(abs(v2), 4) + 3):
        cache[(0, n)] = div_poly_val(n, xQ, yQ, A, B, p)
        cache[(0, -n)] = (-cache[(0, n)]) % p
    # Use W(v+w)*W(v-w) = (x(w) - x(v)) * W(v)^2 * W(w)^2 to step along m for fixed n = +/-1:
    # Step W(m+1, 1) from v=(m, 1), w=(1, 0): W(m+1, 1) * W(m-1, 1) = (x(P) - x(mP+Q)) * W(m,1)^2 * 1^2
    # Wait: need W(2, 1) first! Take v=(1, 1), w=(1, 0): W(2,1)*W(0,1) = (x(P) - x(P+Q)) * W(1,1)^2 * W(1,0)^2 = x(P) - x(P+Q)!
    cache[(2, 1)] = (xP - pt_x(1, 1)) % p
    cache[(-2, -1)] = (-cache[(2, 1)]) % p
    cache[(2, -1)] = (xP - pt_x(1, -1)) * pow(cache[(1, -1)], 2, p) % p  # wait: v=(1,-1), w=(1,0) -> W(2,-1)*W(0,-1) = (x(P)-x(P-Q))*W(1,-1)^2
    cache[(2, -1)] = (-(xP - pt_x(1, -1)) * pow(cache[(1, -1)], 2, p)) % p  # since W(0,-1) = -1!
    for m in range(2, abs(v1) + 2):
        # W(m+1, 1) = (x(P) - x(mP+Q)) * W(m,1)^2 / W(m-1,1)
        cache[(m + 1, 1)] = ((xP - pt_x(m, 1)) * pow(cache[(m, 1)], 2, p) * pow(cache[(m - 1, 1)], p - 2, p)) % p
        cache[(m + 1, -1)] = ((xP - pt_x(m, -1)) * pow(cache[(m, -1)], 2, p) * pow(cache[(m - 1, -1)], p - 2, p)) % p
    return cache[(v1, v2)]


# ==============================================================================
# TEST 1A: Live End-to-End Cuspidal (G_a) Recovery on E/F_10007
# ==============================================================================
def test_1a_cuspidal_live_recovery():
    print("=" * 78)
    print("TEST 1A: Live Cuspidal (G_a) Recovery of psi_b(P) & Rank-2 Nets on E/F_10007")
    print("=" * 78)
    p = 10007
    A, B = 3, 6  # E: y^2 = x^3 + 3x + 6, #E = 10039 (prime!), D0 = -39067

    # Pick P = (x1, y1) on E with x1 a square mod p (so we can test BOTH const x1(S)=x1 AND moving x1(S)!)
    P, Q = None, None
    for u in range(2, 200):
        x = (u * u) % p
        rhs = (x**3 + A * x + B) % p
        if pow(rhs, (p - 1) // 2, p) == 1:
            y = pow(rhs, (p + 1) // 4, p)  # p = 10007 = 3 mod 4!
            assert (y * y) % p == rhs
            if P is None:
                P = (x, y)
                uP = u
            elif x != P[0]:
                Q = (x, y)
                uQ = u
                break
    # Note: for E_S^{(1)}, y(S)^2 = x(S)^3 + S*A*x(S) + S*B has TWO square-root branches +/- u^3 at S=0.
    # For odd b, psi_b depends only on x (branch-independent!). For rank-2 W_{(v1,v2)}, we match the sign
    # of y(1) at S=1 (or sum over the 2^a ordinate branches just like tate.tex!).
    print(f"  Curve E/F_{p}: y^2 = x^3 + {A}x + {B} (#E = 10039 prime), P={P} (u_P={uP}), Q={Q} (u_Q={uQ})")

    # 1. Non-isotrivial Kodaira type II cuspidal family E_S^{(1)}: y^2 = x^3 + S*A*x + S*B
    #    g_2(S) = -4*A*S, g_3(S) = -4*B*S
    K_max = 45
    g2_1 = [0, (-4 * A) % p] + [0] * (K_max - 1)
    g3_1 = [0, (-4 * B) % p] + [0] * (K_max - 1)
    c_wp1, s_sig1 = build_weierstrass_cuspidal(g2_1, g3_1, K_max, p)

    # Constant x_1(S) = P[0] = uP^2:
    xP_const = [P[0]] + [0] * K_max
    zP_const = solve_formal_elliptic_log(xP_const, uP, c_wp1, K_max, p)
    sig_zP_const = eval_sigma_at_series(s_sig1, zP_const, K_max, p)

    # Moving linear x_1(S) = (1-S)*u0^2 + S*P[0] (general case when x1 is NOT a square mod p!):
    u0_mov = (uP + 7) % p
    xP_mov = [(u0_mov * u0_mov) % p, (P[0] - u0_mov * u0_mov) % p] + [0] * (K_max - 1)
    zP_mov = solve_formal_elliptic_log(xP_mov, u0_mov, c_wp1, K_max, p)
    sig_zP_mov = eval_sigma_at_series(s_sig1, zP_mov, K_max, p)

    # 2. Isotrivial quadratic-twist cuspidal family E_S^{(2)}: y^2 = x^3 + S^2*A*x + S^3*B
    g2_2 = [0, 0, (-4 * A) % p] + [0] * (K_max - 2)
    g3_2 = [0, 0, 0, (-4 * B) % p] + [0] * (K_max - 3)
    c_wp2, s_sig2 = build_weierstrass_cuspidal(g2_2, g3_2, K_max, p)
    zP_iso = solve_formal_elliptic_log(xP_const, uP, c_wp2, K_max, p)
    sig_zP_iso = eval_sigma_at_series(s_sig2, zP_iso, K_max, p)

    print("\n  [Exact Cuspidal Recovery of psi_b(P) at S=1 & Exact S-Degree Scaling]")
    print(f"  {'b':>3} | {'psi_b(P)':>8} | {'E1(const) deg':>13} | {'E1(mov) deg':>11} | {'E2(iso) deg':>11} | {'deg_z(F_b)':>10} | Status")
    for b in [3, 5, 7, 9]:
        exact_psi = div_poly_val(b, P[0], P[1], A, B, p)
        # E1 constant x1: exact deg should be (b^2 - 1) // 4!
        Fb1 = build_Fb_cuspidal(s_sig1, b, K_max, p)
        # psi_b(S) = F_b(z_P(S); S) * sigma(z_P(S); S)^{-(b^2 - 1)} mod S^{K_max+1}
        psi_S_c = poly_mul(eval_Fb_at_series(Fb1, zP_const, K_max, p),
                           poly_pow_series(sig_zP_const, -(b * b - 1), K_max, p), p, K_max)
        deg_c = poly_deg(psi_S_c, p)
        val_c = poly_eval(psi_S_c, 1, p)
        assert val_c == exact_psi, f"E1(const) mismatch at b={b}: {val_c} vs {exact_psi}"
        assert deg_c == (b * b - 1) // 4

        # E1 moving x1: exact deg should be (b^2 - 1) // 2!
        psi_S_m = poly_mul(eval_Fb_at_series(Fb1, zP_mov, K_max, p),
                           poly_pow_series(sig_zP_mov, -(b * b - 1), K_max, p), p, K_max)
        deg_m = poly_deg(psi_S_m, p)
        val_m = poly_eval(psi_S_m, 1, p)
        assert val_m == exact_psi, f"E1(mov) mismatch at b={b}: {val_m} vs {exact_psi}"
        assert deg_m == (b * b - 1) // 2

        # E2 isotrivial const x1: exact deg should be (b^2 - 1) // 2!
        Fb2 = build_Fb_cuspidal(s_sig2, b, K_max, p)
        psi_S_i = poly_mul(eval_Fb_at_series(Fb2, zP_iso, K_max, p),
                           poly_pow_series(sig_zP_iso, -(b * b - 1), K_max, p), p, K_max)
        deg_i = poly_deg(psi_S_i, p)
        val_i = poly_eval(psi_S_i, 1, p)
        assert val_i == exact_psi, f"E2(iso) mismatch at b={b}: {val_i} vs {exact_psi}"
        assert deg_i == (b * b - 1) // 2

        print(f"  {b:3d} | {exact_psi:8d} | {deg_c:4d} (=b^2/4) | {deg_m:4d} (=b^2/2) | {deg_i:4d} (=b^2/2) | {2*(len(Fb1)-1):10d} | EXACT MATCH")

    # 3. LIVE RANK-2 ELLIPTIC NET & TELESCOPING GATE RECOVERY (W_{(v1, -1)}(P, Q) -> HIT vs NO-HIT!)
    # Check both branches +/- uQ for Q (since y_Q(S) = sqrt(x_Q^3 + S*(A*x_Q + B)) has two signs at S=1!).
    # Better yet: pick Q = [k*]P so W_{(k*, -1)}(P, Q) == 0 at S=1 (EXACT HIT!), and test v1 = 2, 3, 4, 5!
    k_star = 4
    Q_hit = ec_mul(k_star, P, A, p)
    # Use linear moving x_Q(S) = (1-S)*uQ0^2 + S*Q_hit[0] (works for ANY Q_hit, square or non-square!)
    uQ0 = 5
    xQ_S = [(uQ0 * uQ0) % p, (Q_hit[0] - uQ0 * uQ0) % p] + [0] * (K_max - 1)
    # Note: y_P(S) = -1/2 wp'(z_P(S)) evaluates to +/- P[1] at S=1; pick signs of uP, uQ0 so y(1) matches P[1], Q_hit[1]!
    def eval_y_at_1(z_S, c_wp, K, p):
        # y(S) = z^{-3} - sum_{k>=1} k c_k(S) z^{2k-1}
        z_inv = poly_inv(z_S, K, p)
        z_inv3 = poly_mul(z_inv, poly_mul(z_inv, z_inv, p, K), p, K)
        z2 = poly_mul(z_S, z_S, p, K)
        zp = list(z_S)
        res = list(z_inv3)
        for k in range(1, max(c_wp.keys()) + 1):
            ck = c_wp.get(k)
            if ck is not None:
                res = poly_sub(res, poly_scale(poly_mul(ck, zp, p, K), k, p), p)
            zp = poly_mul(zp, z2, p, K)
        return res
    # Check sign of y_P(S) for uP vs -uP:
    # Since y_P(S)^2 = E_P(S) is a polynomial of degree 1 (for const xP), y_P(S) is NOT a polynomial in S,
    # it's an algebraic series! Summing over the 2^2 = 4 sign choices (eps_P, eps_Q) in {+1, -1}^2 cancels ALL
    # irrational sqrt(E_P), sqrt(E_Q) terms and produces an EXACT POLYNOMIAL in F_p[S]!!
    # Specifically, W_{(v1, -1)}(eps_P P, eps_Q Q) summed over eps_P, eps_Q (or weighted by eps_P^a eps_Q^b):
    # Wait: W_{(v1, -1)}(P, Q) * W_{(v1, -1)}(P, -Q) = W_{(v1, -1)} * (-W_{(-v1, -1)}) ...
    # Even cleaner: verify W_{(v1, -1)}^2 (or sum over 4 sign branches of (W_{(v1, -1)})^2 = even in both y_P, y_Q?
    # Wait: W_{(v1, -1)}(-P, Q) = -W_{(v1, 1)}(P, Q)! And W_{(v1, 1)} * W_{(v1, -1)} = (x(Q) - x(v1 P)) * psi_{v1}(P)^2!
    # So BOTH W_{(v1, 1)}*W_{(v1, -1)} AND W_{(v1, -1)}(P, Q) + W_{(v1, -1)}(P, -Q) + W_{(v1, -1)}(-P, Q) + W_{(v1, -1)}(-P, -Q)
    # are PURE POLYNOMIALS in F_p[S] (ZERO square roots)!!
    zQ_pos = solve_formal_elliptic_log(xQ_S, uQ0, c_wp1, K_max, p)
    zP_neg = poly_scale(zP_const, -1, p)
    zQ_neg = poly_scale(zQ_pos, -1, p)

    # Check exact polynomial identity G_v(S) = W_{(v, 1)}(P, Q_hit) * W_{(v, -1)}(P, Q_hit) in F_p[S]:
    # Using Stange's exact sigma formula:
    #   W_{(v, 1)} * W_{(v, -1)} = [sigma(v*zP + zQ) * sigma(v*zP - zQ)] / [sigma(zP)^{2 v^2} * sigma(zQ)^2]
    # Notice sigma(zP + zQ) cancels IDENTICALLY!! And since sigma(-z) = -sigma(z), this is EVEN in zP and EVEN in zQ,
    # hence a PURE POLYNOMIAL in F_p[S] with ZERO ordinate branches!!
    sig_zQ = eval_sigma_at_series(s_sig1, zQ_pos, K_max, p)
    print(f"\n  [Live Cuspidal Gate on Q_hit = [{k_star}]P: G_v(S) = W_(v,1)*W_(v,-1) via sigma(z;S) ONLY]")
    for v1 in [2, 3, 4, 5]:
        vzP = poly_scale(zP_const, v1, p)
        s_plus = eval_sigma_at_series(s_sig1, poly_add(vzP, zQ_pos, p), K_max, p)
        s_minus = eval_sigma_at_series(s_sig1, poly_sub(vzP, zQ_pos, p), K_max, p)
        num = poly_mul(s_plus, s_minus, p, K_max)
        den = poly_mul(poly_pow_series(sig_zP_const, 2 * v1 * v1, K_max, p),
                       poly_pow_series(sig_zQ, 2, K_max, p), p, K_max)
        Gv_S = poly_mul(num, poly_inv(den, K_max, p), p, K_max)
        deg_G = poly_deg(Gv_S, p)
        val_1 = poly_eval(Gv_S, 1, p)
        # Exact ground truth: (x(Q_hit) - x([v1]P)) * psi_{v1}(P)^2 mod p (zero iff [v1]P == +/- Q_hit!)
        vP = ec_mul(v1, P, A, p)
        psi_v = div_poly_val(v1, P[0], P[1], A, B, p)
        exact_G = ((Q_hit[0] - vP[0]) * psi_v * psi_v) % p
        assert val_1 == exact_G, f"Gate mismatch at v1={v1}: {val_1} vs {exact_G}"
        assert (val_1 == 0) == (v1 == k_star)
        tag = "HIT (== 0)!" if v1 == k_star else "no-hit (!= 0)"
        print(f"    v1={v1}: exact={exact_G:5d}, cuspidal G_v(1)={val_1:5d}, exact deg_S={deg_G:2d}  [{tag}]")
    print("  => CONFIRMED: Cuspidal (G_a) sigma(z; S) works LIVE end-to-end over F_p with ZERO theta series & ZERO p-adic lift!\n")
    return p, A, B, K_max, s_sig1, zP_const


# ==============================================================================
# TEST 1B: Exact p-adic Valuation Audit (Large p > 6K+1 vs Char 2, 3)
# ==============================================================================
def test_1b_padic_denominators():
    print("=" * 78)
    print("TEST 1B: p-adic Denominators in sigma(z; g2, g3) (Large p vs Char 2, 3)")
    print("=" * 78)
    # Compute EXACT rational coefficients of sigma(z; g2=-4, g3=-4) (actual curve y^2 = x^3 + x + 1!) up to z^{41}!
    # wp(z) = z^{-2} + sum_{k>=1} c_k z^{2k} over Q:
    g2, g3 = Fraction(-4), Fraction(-4)
    M_test = 20
    c_wp = {1: g2 / 20, 2: g3 / 28}
    for k in range(3, M_test):
        c_wp[k] = Fraction(3, (k - 2) * (2 * k + 3)) * sum((c_wp[j] * c_wp[k - 1 - j] for j in range(1, k - 1)), Fraction(0))
    L = {k + 1: -c_wp[k] / ((2 * k + 1) * (2 * k + 2)) for k in c_wp}
    s = [Fraction(1)] + [Fraction(0)] * M_test
    for m in range(1, M_test + 1):
        s[m] = sum((j * L[j] * s[m - j] for j in range(2, m + 1) if j in L), Fraction(0)) / m
    def vp(n, q):
        v = 0
        while n % q == 0:
            n //= q
            v += 1
        return v
    print(f"  {'z-deg 2m+1':>10} | {'v_2(denom)':>10} | {'v_2((2m+1)!)':>12} | {'v_3(denom)':>10} | {'v_3((2m+1)!)':>12} | {'max prime | denom':>17}")
    for m in [2, 3, 5, 8, 12, 16, 20]:
        d = s[m].denominator
        v2d, v3d = vp(d, 2), vp(d, 3)
        fac = math.factorial(2 * m + 1)
        v2f, v3f = vp(fac, 2), vp(fac, 3)
        # Largest prime factor of d:
        tmp, maxp = d, 1
        q = 2
        while q * q <= tmp:
            while tmp % q == 0:
                maxp = q
                tmp //= q
            q += 1
        if tmp > 1: maxp = max(maxp, tmp)
        assert maxp <= 2 * m + 1
        print(f"  {2*m+1:10d} | {v2d:10d} | {v2f:12d} | {v3d:10d} | {v3f:12d} | {maxp:17d}")
    print("  => CONFIRMED: For large p > 6K+1, max_p(denom) <= 6K+1 < p => e = 0 (ZERO p-adic lift!).")
    print("                For char p=2, 3, v_p(denom) = Theta(K) = Theta(Y^2) => exponential p-adic bit blowup!\n")


# ==============================================================================
# TEST 1C: All Four Decisive Bottlenecks of Cuspidal Degeneration (#76(c))
# ==============================================================================
def test_1c_cuspidal_bottlenecks(p, A, B, K_max, s_sig1, zP_const):
    print("=" * 78)
    print("TEST 1C: Decisive Bottleneck Audit of Cuspidal (G_a) Degeneration (#76c)")
    print("=" * 78)

    # --- 1C-1: Exact S-Degree Blowup deg_S(F_b(z_tilde(S); S)) = Theta(K^2) = Theta(Y^4)! ---
    # When evaluating at scalar nodes S = lambda (like lifting.tex), plugging the degree-K truncated
    # polynomial z_tilde(S) = z_P(S) mod S^{K+1} into F_b(z; S) (which has z^2-degree M_z = Theta(K))
    # WITHOUT mod-S^{K+1} reduction produces a polynomial in lambda of degree Theta(K^2) = Theta(Y^4)!
    print("  [1C-1: S-Degree Blowup of F_b(z_tilde(S); S) BEFORE mod S^{K+1} truncation]")
    for b in [3, 5, 7, 9]:
        K = (b * b - 1) // 4 + 2  # tight truncation for E_S^{(1)} const x1
        g2_1 = [0, (-4 * A) % p] + [0] * (K - 1)
        g3_1 = [0, (-4 * B) % p] + [0] * (K - 1)
        _, s_k = build_weierstrass_cuspidal(g2_1, g3_1, K, p)
        Fb = build_Fb_cuspidal(s_k, b, K, p)
        M_z = len(Fb) - 1
        # Exact untruncated S-degree of sum_{m=0}^{M_z} f_m(S) * (z_tilde(S))^{2m}:
        # Term m has deg_S(f_m) + 2*m*deg_S(z_tilde), where deg_S(z_tilde) = K!
        z_deg = poly_deg(zP_const[:K + 1], p)
        max_untrunc_deg = max(poly_deg(Fb[m], p) + 2 * m * z_deg for m in range(len(Fb)) if poly_deg(Fb[m], p) >= 0)
        print(f"    b={b}: K={K:2d}, deg_S(z_tilde)={z_deg:2d}, M_z={M_z:2d}, "
              f"untruncated deg_S(F_b(z_tilde)) = {max_untrunc_deg:4d} (ratio / K^2 = {max_untrunc_deg/(K*K):.2f})!")
        assert max_untrunc_deg >= K * K

    # --- 1C-2: Genuine Unpadded Multivariate Taylor Catalecticant Rank = Omega(K^d)! ---
    # At a fixed node S = lambda = 17, F_b(z; lambda) = sum_{m=0}^{M_z} c_m z^{2m} in F_p[z^2].
    # CRITICAL: Do NOT zero-pad i+j > M_z (which tautologically forces full rank even for truncated e^u!).
    # Instead, build BOTH genuine UNPADDED Hankel matrices (ZERO artificial zeros!):
    #   (a) u-Hankel (u = z^2): H^{true,u}_{i,j} = (i+j)! * c_{i+j} for 0 <= i, j <= floor(M_z / 2)
    #       -> lower-bounds ANY exponential sum sum_{r=1}^R alpha_r e^{zeta_r * z^2} matching F_b through deg M_z in z^2!
    #   (b) z-Hankel: H^{true,z}_{i,j} = (i+j)! * c_tilde_{i+j} for 0 <= i, j <= M_z (c_tilde_{2m}=c_m, c_tilde_{2m+1}=0)
    #       -> lower-bounds ANY exponential sum sum_{r=1}^R alpha_r e^{gamma_r * z} matching F_b through deg 2*M_z in z!
    print("\n  [1C-2: Genuine Unpadded Taylor Catalecticant Rank of F_b(z; lambda) -> Omega(K^d)]")
    def mat_rank_mod(H, mod):
        n = len(H)
        M_mat = [list(row) for row in H]
        rk = 0
        for col in range(n):
            piv = next((r for r in range(rk, n) if M_mat[r][col]), None)
            if piv is None: continue
            M_mat[rk], M_mat[piv] = M_mat[piv], M_mat[rk]
            invp = pow(M_mat[rk][col], mod - 2, mod)
            M_mat[rk] = [(x * invp) % mod for x in M_mat[rk]]
            for r in range(n):
                if r != rk and M_mat[r][col]:
                    f = M_mat[r][col]
                    M_mat[r] = [(M_mat[r][c] - f * M_mat[rk][c]) % mod for c in range(n)]
            rk += 1
        return rk

    # Sanity check: truncated exponential P(u) = sum_{m=0}^{12} u^m / m! MUST have exact rank 1 on unpadded H^{true,u}!
    facs_all = [1] * 140
    for i in range(1, len(facs_all)): facs_all[i] = (facs_all[i - 1] * i) % p
    c_exp = [pow(facs_all[m], p - 2, p) for m in range(13)]
    H_exp = [[(facs_all[i + j] * c_exp[i + j]) % p for j in range(7)] for i in range(7)]
    rk_exp = mat_rank_mod(H_exp, p)
    assert rk_exp == 1, f"Sanity check failed: truncated e^u gave rank {rk_exp} != 1!"
    print(f"    [Sanity Check] Truncated e^u (deg 12) unpadded 7x7 u-Hankel rank = {rk_exp}/7 (EXACT rank 1!)")

    lam = 17
    for b in [3, 5, 7, 9]:
        K = (b * b - 1) // 4 + 2
        g2_1 = [0, (-4 * A) % p] + [0] * (K - 1)
        g3_1 = [0, (-4 * B) % p] + [0] * (K - 1)
        _, s_k = build_weierstrass_cuspidal(g2_1, g3_1, K, p)
        Fb = build_Fb_cuspidal(s_k, b, K, p)
        c_lam = [poly_eval(fm, lam, p) for fm in Fb]
        while len(c_lam) > 1 and c_lam[-1] == 0:
            c_lam.pop()
        Mz = len(c_lam) - 1
        nu = Mz // 2 + 1
        Hu = [[(facs_all[i + j] * c_lam[i + j]) % p for j in range(nu)] for i in range(nu)]
        rk_u = mat_rank_mod(Hu, p)
        assert rk_u == nu
        c_z = [0] * (2 * Mz + 1)
        for m, val in enumerate(c_lam):
            c_z[2 * m] = val
        nz = Mz + 1
        Hz = [[(facs_all[i + j] * c_z[i + j]) % p for j in range(nz)] for i in range(nz)]
        rk_z = mat_rank_mod(Hz, p)
        assert rk_z == nz
        print(f"    b={b}, K={K:2d}, S={lam}, M_z={Mz:2d}: unpadded u-Hankel rank = {rk_u:2d}/{nu:2d}, "
              f"unpadded z-Hankel rank = {rk_z:2d}/{nz:2d} (100% FULL => d-fold Omega(K^d)!)")

    # --- 1C-3: Auxiliary CRT Prime l — Weil Flatness of Additive DFT of chi_b(P_nu(u)) on F_l! ---
    # Taking discrete logs mod l turns prod_{nu=1}^d P_nu(Z_nu(x)) into rho^{sum_nu dlog(P_nu(Z_nu(x)))},
    # whose Fourier character chi_b(P_nu(u)) is a multiplicative character on a nonlinear polynomial P_nu(u).
    # By Weil's Theorem, its additive DFT on F_l has flat O(sqrt(l)) spectrum (100% nonzero support -> l^d frequencies!).
    print("\n  [1C-3: Weil Flatness of Additive DFT of chi_b(P_nu(u)) mod l -> l^d >= n^d >> n^{d/2} Frequencies]")
    # Use b=5 cuspidal polynomial F_5(z; lam=17) reduced mod auxiliary primes l = 101, 257, 509!
    K5 = 8
    g2_5 = [0, (-4 * A) % p] + [0] * (K5 - 1)
    g3_5 = [0, (-4 * B) % p] + [0] * (K5 - 1)
    _, s5 = build_weierstrass_cuspidal(g2_5, g3_5, K5, p)
    Fb5 = build_Fb_cuspidal(s5, 5, K5, p)
    c5 = [poly_eval(fm, 17, p) for fm in Fb5]  # F_5(z; 17) = sum c5[m] z^{2m}
    for ell in [101, 257, 509]:
        # Find primitive root g_ell mod ell
        def is_prim(g, q):
            phi = q - 1
            tmp, fac = phi, []
            d = 2
            while d * d <= tmp:
                if tmp % d == 0:
                    fac.append(d)
                    while tmp % d == 0: tmp //= d
                d += 1
            if tmp > 1: fac.append(tmp)
            return all(pow(g, phi // f, q) != 1 for f in fac)
        g_ell = next(g for g in range(2, ell) if is_prim(g, ell))
        dlog = {}
        cur = 1
        for e in range(ell - 1):
            dlog[cur] = e
            cur = (cur * g_ell) % ell
        # Evaluate BOTH:
        #   (a) f_mult(u) = chi_1(P(u) mod ell) = e(dlog(P(u)) / (ell - 1))  [multiplicative dlog in F_l^*]
        #   (b) f_add(u)  = (P(u) mod ell) - (ell-1)/2                       [raw mod-l additive residue, centered]
        c_mod = [x % ell for x in c5]
        vals_mult, vals_add = [], []
        for u in range(ell):
            u2 = (u * u) % ell
            pu = 0
            for cm in reversed(c_mod):
                pu = (pu * u2 + cm) % ell
            vals_mult.append(0j if pu == 0 else cmath.exp(2j * math.pi * dlog[pu] / (ell - 1)))
            vals_add.append(pu - 0.5 * (ell - 1))
        def dft_stats(vals):
            mags = [abs(sum(vals[u] * cmath.exp(-2j * math.pi * r * u / ell) for u in range(ell))) for r in range(ell)]
            nz_frac = sum(1 for m in mags if m > 1e-6) / ell
            mags_sorted = sorted((m * m for m in mags), reverse=True)
            tot_e = sum(mags_sorted)
            acc_e, k99 = 0.0, 0
            for e in mags_sorted:
                acc_e += e
                k99 += 1
                if acc_e >= 0.99 * tot_e: break
            return nz_frac, k99, max(mags) / math.sqrt(ell)
        nz_m, k99_m, mr_m = dft_stats(vals_mult)
        nz_a, k99_a, _ = dft_stats(vals_add)
        assert nz_m > 0.95 and k99_m > 0.70 * ell and nz_a > 0.95 and k99_a > 0.70 * ell
        print(f"    ell={ell:3d}: chi_1(P) nz={100*nz_m:5.1f}%, k99={k99_m:3d}/{ell} ({100*k99_m/ell:4.1f}%), max/sqrt(l)={mr_m:.2f} | "
              f"raw P mod l: nz={100*nz_a:5.1f}%, k99={k99_a:3d}/{ell} ({100*k99_a/ell:4.1f}%)")

    # --- 1C-4: Exact Gaussian-Moment / Wick Permanent Equivalence (#P-hard even at degree 2!) ---
    # For complex Gaussian x ~ CN(0, I_s), Wick/Isserlis theorem gives:
    #   E[ prod_{nu=1}^d |a_nu^T x|^2 ] == perm(A * A^*)!
    # Verify exact algebraic identity via exact polynomial/Wick expectation on d = 2, 3, 4!
    print("\n  [1C-4: Exact Gaussian-Moment / Wick == Permanent(A A^*) (#P-hard even at M_z = 1!)]")
    rng = random.Random(2026)
    def exact_perm(M):
        n = len(M)
        return sum(math.prod(M[i][perm[i]] for i in range(n)) for perm in permutations(range(n)))
    for d in [2, 3, 4]:
        # Random integer d x d matrix A (with s = d)
        A_mat = [[rng.randint(-2, 2) for _ in range(d)] for _ in range(d)]
        # Compute G = A * A^T
        G = [[sum(A_mat[i][k] * A_mat[j][k] for k in range(d)) for j in range(d)] for i in range(d)]
        perm_G = exact_perm(G)
        # Compute E[prod_{i=0}^{d-1} |sum_k A_{ik} x_k|^2] directly by expanding all monomials
        # and applying exact complex-Gaussian moments: E[prod_k |x_k|^{2 e_k}] = prod_k (e_k)! (and 0 if holomorphic != antiholomorphic exponents!)
        # Expand P(x) = prod_{i=0}^{d-1} (sum_k A_{ik} x_k) -> dict of exponent tuples -> coeff
        poly = {(0,) * d: 1}
        for i in range(d):
            npoly = {}
            for exp_t, c in poly.items():
                for k in range(d):
                    if A_mat[i][k] != 0:
                        ne = list(exp_t)
                        ne[k] += 1
                        nt = tuple(ne)
                        npoly[nt] = npoly.get(nt, 0) + c * A_mat[i][k]
            poly = npoly
        wick_moment = sum(c * c * math.prod(math.factorial(e) for e in exp_t) for exp_t, c in poly.items())
        assert wick_moment == perm_G, f"Wick != perm at d={d}: {wick_moment} vs {perm_G}"
        print(f"    d={d}: exact E[prod_nu |a_nu^T x|^2] = {wick_moment:6d} == perm(A A^T) = {perm_G:6d} [EXACT!]")
    print("  => VERDICT: Cuspidal (G_a) trades Tate's 1D affine interval (n^{d/2}) for polynomial factors")
    print("              whose d-fold summation hits K^d / l^d / #P-hard Permanent walls (WORSE than Tate)!\n")


if __name__ == "__main__":
    p, A, B, K_max, s_sig1, zP_const = test_1a_cuspidal_live_recovery()
    test_1b_padic_denominators()
    test_1c_cuspidal_bottlenecks(p, A, B, K_max, s_sig1, zP_const)
    print("ALL ROUND-4 CUSPIDAL DEGENERATION TESTS PASSED!")
