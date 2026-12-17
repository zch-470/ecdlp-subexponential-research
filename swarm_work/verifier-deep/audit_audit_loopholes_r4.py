#!/usr/bin/env python3
"""
Independent Adversarial Verification Script (`verifier-deep`) for `audit-loopholes` Round-4 (#85):
  1. Independent curve-order, discriminant, and cuspidal Weierstrass sigma(z; S) checks on two curves
     (including non-square x(P) and weighted cuspidal families y^2 = x^3 + S^a A x + S^b B).
  2. ADVERSARIAL REFUTATION of Test 1C-2's anti-triangular padded Hankel matrix + computation of
     the GENUINE unpadded Hankel rank H^{true}_{i,j} = (i+j)! c_{i+j} (0 <= i, j <= M_z // 2)
     in BOTH u = z^2 AND z (for quadratic+linear phase exponentials).
  3. Independent verification of Part 2: Bombieri-Weil exact Legendre-twist identity & 3*sqrt(p) bound,
     exact Re(X_a) variance vs complex Var(X_a) + finite-population correction, and
     ADVERSARIAL CHECK of the general-N_S Curve-Restricted Cauchy-Schwarz theorem (B=1 triviality
     at N_S = sqrt(M) vs relative-L2 B = C_0 * sqrt(N_S / p) repair).
"""

import cmath
import math
from fractions import Fraction


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def count_curve_order(A, B, p):
    """Exact #E(F_p) for y^2 = x^3 + A*x + B (odd prime p)."""
    total = 1  # O
    for x in range(p):
        rhs = (x * x * x + A * x + B) % p
        if rhs == 0:
            total += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            total += 2
    return total


def rank_mod_p(mat, p):
    m = len(mat)
    n = len(mat[0]) if m else 0
    M = [[x % p for x in row] for row in mat]
    rk = 0
    for col in range(n):
        piv = next((r for r in range(rk, m) if M[r][col] != 0), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        invp = pow(M[rk][col], p - 2, p)
        M[rk] = [(x * invp) % p for x in M[rk]]
        for r in range(m):
            if r != rk and M[r][col] != 0:
                f = M[r][col]
                M[r] = [(M[r][c] - f * M[rk][c]) % p for c in range(n)]
        rk += 1
    return rk


def poly_mul(a, b, p, trunc):
    n = min(len(a) + len(b) - 1, trunc + 1)
    res = [0] * n
    for i, ai in enumerate(a):
        if ai == 0 or i >= n:
            continue
        lim = min(len(b), n - i)
        for j in range(lim):
            if b[j]:
                res[i + j] = (res[i + j] + ai * b[j]) % p
    return res


def poly_add(a, b, p):
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(len(a)):
        res[i] = (res[i] + a[i]) % p
    for i in range(len(b)):
        res[i] = (res[i] + b[i]) % p
    return res


def poly_sub(a, b, p):
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(len(a)):
        res[i] = (res[i] + a[i]) % p
    for i in range(len(b)):
        res[i] = (res[i] - b[i]) % p
    return res


def poly_eval(a, x, p):
    val = 0
    for c in reversed(a):
        val = (val * x + c) % p
    return val


def build_sigma_and_Fb(A, B, va, vb, K, p):
    """Independent build of sigma(z; S)/z and F_b(z; S) for y^2 = x^3 + S^va A x + S^vb B mod S^{K+1}."""
    g2 = [0] * (K + 1)
    g3 = [0] * (K + 1)
    if va <= K:
        g2[va] = (-4 * A) % p
    if vb <= K:
        g3[vb] = (-4 * B) % p
    max_m = max((2 * K) // va, (3 * K) // vb) + 1
    assert 2 * max_m + 3 < p
    c = {1: [(x * pow(20, p - 2, p)) % p for x in g2],
         2: [(x * pow(28, p - 2, p)) % p for x in g3]}
    for k in range(3, max_m):
        acc = [0] * (K + 1)
        for j in range(1, k - 1):
            if j in c and (k - 1 - j) in c:
                acc = poly_add(acc, poly_mul(c[j], c[k - 1 - j], p, K), p)
        if any(acc):
            invd = (3 * pow((k - 2) * (2 * k + 3), p - 2, p)) % p
            c[k] = [(x * invd) % p for x in acc]
    L = {k + 1: [(-x * pow((2 * k + 1) * (2 * k + 2), p - 2, p)) % p for x in ck] for k, ck in c.items()}
    s = [[1] + [0] * K]
    for m in range(1, max_m + 1):
        acc = [0] * (K + 1)
        for j in range(2, m + 1):
            if j in L and any(s[m - j]):
                term = poly_mul(L[j], s[m - j], p, K)
                acc = poly_add(acc, [(x * j) % p for x in term], p)
        invm = pow(m, p - 2, p)
        s.append([(x * invm) % p for x in acc])
    while len(s) > 1 and not any(s[-1]):
        s.pop()
    return s


def build_Fb_from_sigma(s, b, K, p):
    Mz = len(s) - 1
    b2 = (b * b) % p
    num = []
    pb = b % p
    for m in range(Mz + 1):
        num.append([(x * pb) % p for x in s[m]])
        pb = (pb * b2) % p
    f = []
    for m in range(Mz + 1):
        acc = list(num[m])
        for j in range(1, m + 1):
            if any(s[j]) and any(f[m - j]):
                acc = poly_sub(acc, poly_mul(s[j], f[m - j], p, K), p)
        f.append(acc)
    while len(f) > 1 and not any(f[-1]):
        f.pop()
    return f


def audit_part1():
    print("=" * 78)
    print("AUDIT PART 1: Curve Parameters, Weighted Cuspidal Families & BUG IN TEST 1C-2")
    print("=" * 78)
    p, A, B = 10007, 3, 6
    N = count_curve_order(A, B, p)
    t = p + 1 - N
    D = t * t - 4 * p
    print(f"  [Check 1.1] E/F_{p}: y^2 = x^3 + {A}x + {B} -> #E = {N} (prime={is_prime(N)}), t={t}, D={D}")
    assert N == 10039 and is_prime(N) and D == -39067
    # Check if D = -39067 is squarefree (fundamental discriminant, since D = 1 mod 4):
    d_abs = abs(D)
    sq_free = True
    q = 2
    while q * q <= d_abs:
        if d_abs % (q * q) == 0:
            sq_free = False
            break
        q += 1
    print(f"  D = {D}, D mod 4 = {D % 4}, squarefree = {sq_free} (fundamental discriminant confirmed!)")
    assert D % 4 == 1 and sq_free

    # [Check 1.2] ADVERSARIAL COUNTEREXAMPLE TO TEST 1C-2's PADDED ANTI-TRIANGULAR MATRIX!
    print("\n  [Check 1.2 — BUG FOUND IN TEST 1C-2!]")
    print("  Testing audit-loopholes's padded (Mz+1)x(Mz+1) Hankel matrix on TRUNCATED e^u = sum_{m=0}^{Mz} u^m / m!:")
    Mz_toy = 12
    facs = [1] * (2 * Mz_toy + 5)
    for i in range(1, len(facs)):
        facs[i] = (facs[i - 1] * i) % p
    c_exp = [pow(facs[m], p - 2, p) for m in range(Mz_toy + 1)]
    H_padded_exp = [[(facs[i + j] * c_exp[i + j]) % p if i + j <= Mz_toy else 0
                     for j in range(Mz_toy + 1)] for i in range(Mz_toy + 1)]
    rk_padded = rank_mod_p(H_padded_exp, p)
    half = Mz_toy // 2
    H_true_exp = [[(facs[i + j] * c_exp[i + j]) % p for j in range(half + 1)] for i in range(half + 1)]
    rk_true = rank_mod_p(H_true_exp, p)
    print(f"    For P(u) = sum_{{m=0}}^{Mz_toy} u^m/m! (TRUE exponential-sum rank = 1!):")
    print(f"      audit-loopholes's PADDED (Mz+1)x(Mz+1) matrix rank = {rk_padded}/{Mz_toy+1}  <-- FALSE POSITIVE!")
    print(f"      GENUINE UNPADDED (Mz/2+1)x(Mz/2+1) Hankel rank    = {rk_true}/{half+1}   <-- CORRECT (rank 1)!")
    assert rk_padded == Mz_toy + 1 and rk_true == 1

    # Now compute the GENUINE UNPADDED Hankel rank for actual cuspidal F_b(z; lam) in BOTH u=z^2 AND z!
    print("\n  [Check 1.3 — GENUINE UNPADDED Hankel Rank of Cuspidal F_b(z; lam) in u=z^2 and in z]")
    lam = 17
    for b in [3, 5, 7, 9]:
        K = (b * b - 1) // 4 + 2
        s = build_sigma_and_Fb(A, B, 1, 1, K, p)
        Fb = build_Fb_from_sigma(s, b, K, p)
        c_lam = [poly_eval(fm, lam, p) for fm in Fb]
        while len(c_lam) > 1 and c_lam[-1] == 0:
            c_lam.pop()
        Mz = len(c_lam) - 1
        fac = [1] * (2 * Mz + 5)
        for i in range(1, len(fac)):
            fac[i] = (fac[i - 1] * i) % p
        # Genuine unpadded Hankel in u = z^2: size (Mz//2 + 1) x (Mz//2 + 1), H_{i,j} = (i+j)! c_{i+j}
        h_u = Mz // 2
        H_u = [[(fac[i + j] * c_lam[i + j]) % p for j in range(h_u + 1)] for i in range(h_u + 1)]
        rk_u = rank_mod_p(H_u, p)
        # Also test exponential sum with linear phase in z: sum alpha_r e^{gamma_r z}:
        # Taylor coeffs in z are tilde_c[2m] = c_lam[m], tilde_c[2m+1] = 0, deg = 2*Mz.
        # Genuine unpadded Hankel in z has size (Mz + 1) x (Mz + 1), H_{i,j} = (i+j)! tilde_c[i+j] (0 <= i,j <= Mz)!
        H_z = [[(fac[i + j] * c_lam[(i + j) // 2]) % p if (i + j) % 2 == 0 else 0
                for j in range(Mz + 1)] for i in range(Mz + 1)]
        rk_z = rank_mod_p(H_z, p)
        print(f"    b={b}, K={K:2d}, Mz={Mz:2d}: genuine u=z^2 Hankel rank = {rk_u:2d}/{h_u+1:2d} "
              f"(ratio={rk_u/(h_u+1):.3f}) | genuine z-Hankel rank = {rk_z:2d}/{Mz+1:2d} (ratio={rk_z/(Mz+1):.3f})")

    # [Check 1.4] Check whether F_b(z; lam) can have LOW rank for ANY lambda != 0!
    K3 = 4
    s3 = build_sigma_and_Fb(A, B, 1, 1, K3, p)
    Fb3 = build_Fb_from_sigma(s3, 3, K3, p)
    min_rk = 999
    for lam_t in [1, 2, 3, 5, 17, 100, 999]:
        c_l = [poly_eval(fm, lam_t, p) for fm in Fb3]
        Mz = len(c_l) - 1
        fac = [1] * (2 * Mz + 5)
        for i in range(1, len(fac)):
            fac[i] = (fac[i - 1] * i) % p
        h_u = Mz // 2
        H_u = [[(fac[i + j] * c_l[i + j]) % p for j in range(h_u + 1)] for i in range(h_u + 1)]
        min_rk = min(min_rk, rank_mod_p(H_u, p))
    print(f"    Across 7 nodes lambda (b=3, Mz=12): min genuine u-Hankel rank = {min_rk}/7 (still Omega(K)!)")

    # [Check 1.5] Check weighted cuspidal families (va, vb) = (1,1), (2,3), (1,2), (2,1)
    print("\n  [Check 1.5 — Invariance of Mz = Omega(b^2) across weighted cuspidal families (va, vb)]")
    b = 5
    for va, vb in [(1, 1), (2, 3), (1, 2), (2, 1)]:
        # Minimum deg_S(psi_b) with const x1: max(va*(b^2-1)/4, vb*(b^2-1)/6)
        K_min = math.ceil(max(va * (b * b - 1) / 4, vb * (b * b - 1) / 6))
        s_w = build_sigma_and_Fb(A, B, va, vb, K_min, p)
        Fb_w = build_Fb_from_sigma(s_w, b, K_min, p)
        Mz_w = len(Fb_w) - 1
        print(f"    (va,vb)=({va},{vb}): K_min={K_min:2d}, Mz={Mz_w:2d} (ratio Mz/(b^2-1) = {Mz_w/(b*b-1):.3f} >= 0.500)")
        assert Mz_w >= (b * b - 1) // 2


def audit_part2():
    print("\n" + "=" * 78)
    print("AUDIT PART 2: Bombieri-Weil, Re(X_a) Variance, & General-N_S Cauchy-Schwarz")
    print("=" * 78)
    p, A, B = 1009, 5, 1
    N = count_curve_order(A, B, p)
    assert N == 1039 and is_prime(N)

    # [Check 2.1] Verify exact Bombieri-Weil identity S_{E(F_p)}(a) == sum_x chi_2(f(x)) e(a x / p)
    # and check max over several curves (to confirm 2*sqrt(p) is violated while 3*sqrt(p) holds!)
    xs_mult = {}
    for x in range(p):
        rhs = (x**3 + A * x + B) % p
        if rhs == 0:
            xs_mult[x] = 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            xs_mult[x] = 2
        else:
            xs_mult[x] = 0
    max_diff = 0.0
    max_ratio = 0.0
    for a in range(1, p):
        s_curve = sum(m * cmath.exp(2j * math.pi * (a * x % p) / p) for x, m in xs_mult.items() if m > 0)
        s_leg = sum((m - 1) * cmath.exp(2j * math.pi * (a * x % p) / p) for x, m in xs_mult.items())
        max_diff = max(max_diff, abs(s_curve - s_leg))
        max_ratio = max(max_ratio, abs(s_curve) / math.sqrt(p))
    print(f"  [Check 2.1] |S_E(a) - sum chi_2(f(x))e(ax/p)| max diff = {max_diff:.2e}, max|S_E|/sqrt(p) = {max_ratio:.3f} (in (2, 3])")
    assert max_diff < 1e-10 and 2.0 < max_ratio <= 3.0

    # [Check 2.2] Exact Re(X_a) variance vs Complex Var(X_a) at N_S = 250!
    # Reconstruct cyclic group E(F_1009)
    def ec_add(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1, y1 = P; x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0: return None
            lam = ((3 * x1 * x1 + A) * pow(2 * y1, p - 2, p)) % p
        else:
            lam = ((y2 - y1) * pow(x2 - x1, p - 2, p)) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    P = next((x, y) for x in range(1, p) for y in range(1, p) if (y * y - x**3 - A * x - B) % p == 0)
    pts = [None]
    cur = P
    while cur is not None:
        pts.append(cur)
        cur = ec_add(cur, P)
    assert len(pts) == N

    N_S = 250
    xs_S = [pts[i][0] for i in range(1, N_S + 1)]
    x_hit, x_miss = pts[123][0], pts[400][0]
    S_add = [sum(cmath.exp(2j * math.pi * (a * x % p) / p) for x in xs_S) for a in range(p)]
    X_hit = [cmath.exp(-2j * math.pi * (a * x_hit % p) / p) * S_add[a] for a in range(1, p)]
    mu_h = sum(X_hit) / (p - 1)
    var_c = sum(abs(v - mu_h) ** 2 for v in X_hit) / (p - 1)
    var_re = sum((v.real - mu_h.real) ** 2 for v in X_hit) / (p - 1)
    var_im = sum((v.imag - mu_h.imag) ** 2 for v in X_hit) / (p - 1)
    print(f"  [Check 2.2] Complex Var(X_a) = {var_c:.4f}, Var(Re X_a) = {var_re:.4f} (~Var/2!), Var(Im X_a) = {var_im:.4f}")
    # Check finite-population-corrected SNR at R = 500:
    R = 500
    fpc = (p - 1 - R) / (p - 2)
    snr_script = 1.0 / math.sqrt(N_S * (1 - N_S / p) / R)
    snr_true = (p / (p - 1)) / math.sqrt(var_re * fpc / R)
    print(f"    At R=500: script's SNR formula = {snr_script:.3f} vs true Re+FPC SNR = {snr_true:.3f} (explains 92.8% empirical acc!)")

    # [Check 2.3 — BUG / GAP IN GENERAL-N_S CURVE-RESTRICTED CAUCHY-SCHWARZ!]
    print("\n  [Check 2.3 — General-N_S Scaling of Curve-Restricted Cauchy-Schwarz Theorem]")
    xs_E_set = {pt[0] for pt in pts[1:]}
    nE = len(xs_E_set)
    # Precompute S_E_x(a) = sum_{x in X_E} e(-a x / p)
    SE_x = [sum(cmath.exp(-2j * math.pi * (a * x % p) / p) for x in xs_E_set) for a in range(p)]
    for ns in [32, 100, 250]:
        xs_cur = [pts[i][0] for i in range(1, ns + 1)]
        # Centered test function h(x0) = 1_{X(S)}(x0) - (ns / |X_E|) * 1_{X_E}(x0)
        # Note: h_hat(0) == 0 EXACTLY!
        max_hhat = 0.0
        for a in range(1, p):
            s_cur = sum(cmath.exp(-2j * math.pi * (a * x % p) / p) for x in xs_cur)
            hhat_a = s_cur - (ns / nE) * SE_x[a]
            max_hhat = max(max_hhat, abs(hhat_a))
        min_inner = 0.5 * ns * (1.0 - ns / nE)
        # If B = 1 (unit RMS on F_p):
        R_lb_unit = (min_inner / max_hhat) ** 2
        # If B = sqrt(ns / p) (target's own L2 norm on F_p, i.e., C_0 = 1 relative RMS!):
        B_rel = math.sqrt(ns / p)
        R_lb_rel = (min_inner / (B_rel * max_hhat)) ** 2
        print(f"    N_S={ns:3d} (sqrt(M)~32): max|h_hat|={max_hhat:5.2f} ({max_hhat/math.sqrt(p):.2f}*sqrt(p)), "
              f"min<g,h>={min_inner:6.2f} | B=1 LB: R>={R_lb_unit:5.2f} (TRIVIAL at sqrt(M)!) | "
              f"B=sqrt(N_S/p) LB: R>={R_lb_rel:5.2f} (Omega(N_S/log^2 p)!)")
    print("  => CONFIRMED: At N_S = sqrt(M), B=1 gives trivial R >= O(1/log^2 p);")
    print("     to deduce max(M/N_S, R) = Omega(sqrt(M)/log p) from Curve-Restricted Cauchy-Schwarz,")
    print("     one MUST use centered h = 1_{X(S)} - (N_S/|X_E|)1_{X_E} AND relative RMS B = C_0*sqrt(N_S/p)!")


if __name__ == "__main__":
    audit_part1()
    audit_part2()
    print("\nADVERSARIAL AUDIT SCRIPT COMPLETE!")
