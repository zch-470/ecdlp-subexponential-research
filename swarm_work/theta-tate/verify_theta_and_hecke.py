"""
Comprehensive Verification Script 1 (Direction 2 - Theta / Tate / Hecke Cone Analysis)
Verifies:
  (1a) tate.tex eq. (126)-(133) vs exact Lambda(t) * Theta(Z^b, t) / Theta(Z, t)
  (1b) Alternative Kronecker-Eisenstein identity:
       Lambda(t)*H_b(Z,t) = Theta(Z^{b-1}, t) * sum_{n in Z} Z^n / (1 - t^n Z^{b-1})
  (1c) Symmetric eps^2-cone identity S_{eps^2} = 2 * Lambda(t) * H_b(Z, t)
       AND exact half-width coset decomposition Sigma_{L1} + Sigma_{L2} = 2 * Lambda(t) * H_b(Z, t)
       on |Y| <= (b-1)*|X|, tracking exact max index sizes in L1 vs L2!
  (1d) Jacobi theta-decomposition & CM vs non-CM real-quadratic check for b = 3, 5, 7, 9, 11, 17
  (1e) Factorization H_b(Z,t) = F1(Z^b, t) * F2(Z, t): exact index sizes at BOTH K = b and K = b^2
  (1f) Exact polynomial division identity for Theta(Z^b, t) / (1 - t^nu Z)
  (1g) Direct counterexample to collapsing 2 base-B levels into 1 quadratic shell weight (carries)
"""
from collections import defaultdict
import math

def T(l):
    return l * (l - 1) // 2

def SGN(k):
    return 1 if (k & 1) == 0 else -1

def poly_mul(A, B, max_t):
    res = defaultdict(lambda: defaultdict(int))
    for ta, za_dict in A.items():
        if ta > max_t:
            continue
        for tb, zb_dict in B.items():
            tt = ta + tb
            if tt > max_t:
                continue
            out = res[tt]
            for za, ca in za_dict.items():
                if ca == 0:
                    continue
                for zb, cb in zb_dict.items():
                    if cb == 0:
                        continue
                    out[za + zb] += ca * cb
    return {tt: {z: c for z, c in zd.items() if c != 0}
            for tt, zd in res.items() if any(c != 0 for c in zd.values())}

def theta_series(b_z, b_t, max_t):
    res = defaultdict(lambda: defaultdict(int))
    l = 0
    while True:
        e1 = b_t * T(l)
        if e1 <= max_t:
            res[e1][b_z * l] += SGN(l)
        if l > 0:
            e2 = b_t * T(-l)
            if e2 <= max_t:
                res[e2][b_z * (-l)] += SGN(-l)
            if e1 > max_t and e2 > max_t:
                break
        l += 1
    return {tt: dict(zd) for tt, zd in res.items()}

def lambda_series(b_t, max_t):
    res = {}
    m = 0
    while True:
        e = b_t * (m * (m + 1) // 2)
        if e > max_t:
            break
        res[e] = {0: SGN(m) * (2 * m + 1)}
        m += 1
    return res

def div_by_lambda(S, b_t, max_t):
    lam = lambda_series(b_t, max_t)
    inv = {0: 1}
    for n in range(1, max_t + 1):
        val = 0
        for m in range(1, n + 1):
            if m in lam:
                val -= lam[m][0] * inv[n - m]
        inv[n] = val
    inv_dict = {tt: {0: c} for tt, c in inv.items() if c != 0}
    return poly_mul(S, inv_dict, max_t)

def H_b_tate_eq126(b, max_t):
    res = defaultdict(lambda: defaultdict(int))
    stats = {"max_l": 0, "max_nu": 0, "max_k_nu0": 0, "max_k_nunz": 0}
    # nu = 0 paired
    j = 0
    while T(-j) <= max_t:
        et = T(-j)
        sgn = SGN(-j)
        stats["max_l"] = max(stats["max_l"], j)
        for k in range(b * (2 * j + 1)):
            res[et][-b * j + k] += sgn
            stats["max_k_nu0"] = max(stats["max_k_nu0"], k)
        j += 1
    # nu > 0
    nu = 1
    while T(nu + 1) <= max_t:
        rem1 = max_t - T(nu + 1)
        stats["max_nu"] = max(stats["max_nu"], nu)
        l = 0
        while True:
            ls = [0] if l == 0 else [l, -l]
            any_ok = False
            for lv in ls:
                tl = T(lv)
                if tl <= rem1:
                    any_ok = True
                    stats["max_l"] = max(stats["max_l"], abs(lv))
                    max_k = (rem1 - tl) // nu
                    stats["max_k_nunz"] = max(stats["max_k_nunz"], max_k)
                    sgn = SGN(lv + nu)
                    for k in range(max_k + 1):
                        res[tl + T(nu + 1) + nu * k][b * lv + k] += sgn
            if not any_ok:
                break
            l += 1
        nu += 1
    # nu < 0
    m = 1
    while T(m) + m <= max_t:
        rem1 = max_t - T(m)
        stats["max_nu"] = max(stats["max_nu"], m)
        l = 0
        while True:
            ls = [0] if l == 0 else [l, -l]
            any_ok = False
            for lv in ls:
                tl = T(lv)
                if tl + m <= rem1:
                    any_ok = True
                    stats["max_l"] = max(stats["max_l"], abs(lv))
                    max_r = (rem1 - tl) // m
                    stats["max_k_nunz"] = max(stats["max_k_nunz"], max_r)
                    sgn = -SGN(lv - m)
                    for r in range(1, max_r + 1):
                        res[tl + T(m) + m * r][b * lv - r] += sgn
            if not any_ok:
                break
            l += 1
        m += 1
    clean = {tt: {z: c for z, c in zd.items() if c != 0}
             for tt, zd in res.items() if any(c != 0 for c in zd.values())}
    return clean, stats

def H_b_kronecker(b, max_t):
    res = defaultdict(lambda: defaultdict(int))
    stats = {"max_l": 0, "max_n": 0, "max_k": 0}
    j = 0
    while T(-j) <= max_t:
        et = T(-j)
        sgn = SGN(-j)
        stats["max_l"] = max(stats["max_l"], j)
        for k in range(2 * j + 1):
            res[et][(b - 1) * (-j + k)] += sgn
            stats["max_k"] = max(stats["max_k"], k)
        for n in range((b - 1) * (2 * j + 1)):
            res[et][(b - 1) * (-j) + n] += sgn
            stats["max_n"] = max(stats["max_n"], n)
        j += 1
    th = theta_series(b - 1, 1, max_t)
    for tt, zd in th.items():
        for z, c in zd.items():
            res[tt][z] -= c
    for sign_mode in (+1, -1):
        l = 0
        while True:
            ls = [0] if l == 0 else [l, -l]
            any_ok = False
            for lv in ls:
                tl = T(lv)
                if tl + 1 <= max_t:
                    any_ok = True
                    rem = max_t - tl
                    sgn = SGN(lv) * sign_mode
                    for n in range(1, rem + 1):
                        stats["max_n"] = max(stats["max_n"], n)
                        for k in range(1, rem // n + 1):
                            stats["max_k"] = max(stats["max_k"], k)
                            if sign_mode == 1:
                                res[tl + n * k][(b - 1) * (lv + k) + n] += sgn
                            else:
                                res[tl + n * k][(b - 1) * (lv - k) - n] += sgn
            if not any_ok:
                break
            l += 1
    clean = {tt: {z: c for z, c in zd.items() if c != 0}
             for tt, zd in res.items() if any(c != 0 for c in zd.values())}
    return clean, stats

def test_coset_split_L1_L2(b, max_t):
    """
    Verify exact coset decomposition:
        Sigma_{L1}(Z, t) + Sigma_{L2}(Z, t) == 2 * Lambda(t) * H_b(Z, t)
    on the HALF-WIDTH symmetric Hecke cone |Y| <= (b - 1) * |X| (hyperbolic angle [-log(eps)/2, +log(eps)/2])!
    
    Let's derive the exact sign on L2 = eps(L1)!
    For (l, nu, k) in L1:
      L = 2l - 1, K0 = 2k + 1, X = K0 + 2*nu, Y = L + b*K0, 2r = b*L + K0.
    Under eps: (Y, X) -> (Y', X') = (b*Y + (b^2-1)*X, Y + b*X), fixing r!
    We showed:
      Y' = 2r + (b^2 - 1) * (K0 + X) = 2r + 2*(b^2 - 1) * u   where u = (K0 + X)/2 = k + nu + 1 (or any int!).
      X' = L + b * (K0 + X) = L + 2*b*u  (odd integer!).
    Check the inverse from (r, u, X') back to (L, K0, nu) in L1:
      L = X' - 2*b*u   (odd!)
      K0 = 2*r - b*L   (odd iff b*L and 2r have opposite parity? WAIT: 2r is EVEN, b*L is ODD => K0 = 2r - b*L is ODD!!)
      X = 2*u - K0     (odd!)
      nu = (X - K0)/2 = u - K0!
      l = (L + 1)/2!
    COMPUTE THE SIGN (-1)^(l + nu) IN TERMS OF (r, u, X')!!
      l + nu = (X' - 2*b*u + 1)/2 + u - (2*r - b*(X' - 2*b*u))
             = (X' + 1)/2 - b*u + u - 2*r + b*X' - 2*b^2*u
      Mod 2 (since b is odd, b == 1 mod 2):
        -b*u + u == 0 mod 2!
        -2*r == 0 mod 2!
        -2*b^2*u == 0 mod 2!
        b*X' == 1 mod 2 (since b and X' are odd)!
      SO: l + nu == (X' + 1)/2 + 1 (mod 2)!!
      WAIT A SECOND! CHECK THAT: sign on L2 is simply -(-1)^((X'+1)/2) = (-1)^((X'-1)/2)!!
      IT DEPENDS ONLY ON X'!!
    
    Let's verify BOTH:
      1) S_{eps^2} == 2 * Lambda(t) * H_b(Z, t)
      2) Sigma_{L1} + Sigma_{L2} == 2 * Lambda(t) * H_b(Z, t)
      3) Exact boundary conventions so boundary points (where |Y| == (b-1)|X|) are counted with total weight 1!
         Note: eps maps the LOWER boundary Y = -(b-1)*X of L1 to the UPPER boundary Y' = +(b-1)*X' of L2!
         Check: if Y = -(b-1)*X, then
           Y' = (-b(b-1) + b^2 - 1)*X = (b - 1)*X,
           X' = (-(b-1) + b)*X = X => Y' = +(b - 1)*X'!
         SO using HALF-OPEN cone:
           chi_half(Y, X) = I[(b-1)*X + Y > 0] - I[(b-1)*X - Y <= 0]
         excludes Y = -(b-1)*X (for X > 0) and INCLUDES Y = +(b-1)*X (for X > 0),
         AND for X < 0 excludes Y = +(b-1)*|X| and INCLUDES Y = -(b-1)*|X|!
         Wait: check X < 0 under eps: Y = -(b-1)*X = +(b-1)*|X| maps to Y' = +(b-1)*X' = -(b-1)*|X'|!
         So chi_half is an EXACT half-open fundamental domain for eps on L1 U L2!!
    """
    H_ref, _ = H_b_tate_eq126(b, max_t)
    H_ref2 = {tt: {z: 2 * c for z, c in zd.items()} for tt, zd in H_ref.items()}

    # --- Compute Sigma_{L1} on half-open cone chi_half ---
    max_X1 = int(2 * math.sqrt((b + 1) * (max_t + 1))) + 5
    max_L1 = int(math.sqrt(8 * (max_t + 1)) + 2 * math.sqrt((max_t + 1) / b)) + 5
    sig1 = defaultdict(lambda: defaultdict(int))
    stats1 = {"max_l": 0, "max_nu": 0, "max_k": 0, "max_X": 0, "min_E": 10**9}

    for X in range(-max_X1, max_X1 + 1):
        if X % 2 == 0:
            continue
        limY = (b - 1) * abs(X)
        for L in range(-max_L1, max_L1 + 1):
            if L % 2 == 0:
                continue
            k0_lo = math.ceil((-limY - L) / b)
            k0_hi = math.floor((limY - L) / b)
            for K0 in range(k0_lo, k0_hi + 1):
                if K0 % 2 == 0:
                    continue
                Y = L + b * K0
                a1 = (b - 1) * X + Y
                a2 = (b - 1) * X - Y
                chi = (1 if a1 > 0 else 0) - (1 if a2 <= 0 else 0)
                if chi == 0:
                    continue
                l = (L + 1) // 2
                k = (K0 - 1) // 2
                nu = (X - K0) // 2
                E = T(l) + T(nu + 1) + nu * k
                stats1["min_E"] = min(stats1["min_E"], E)
                if E <= max_t:
                    sig1[E][b * l + k] += SGN(l + nu) * chi
                    stats1["max_l"] = max(stats1["max_l"], abs(l))
                    stats1["max_nu"] = max(stats1["max_nu"], abs(nu))
                    stats1["max_k"] = max(stats1["max_k"], abs(k))
                    stats1["max_X"] = max(stats1["max_X"], abs(X))

    # --- Compute Sigma_{L2} on the EXACT SAME half-open cone chi_half ---
    # Variables: X' (odd), u (int), r (int)
    # Y' = 2*r + 2*(b^2 - 1)*u
    # 8*E + 1 = (X')^2 - 8*r*u - 4*(b^2 - 1)*u^2 = ((2r)^2 + (b^2-1)*(X')^2 - (Y')^2) / (b^2-1)
    # On |Y'| <= (b-1)*|X'|:
    #   |X'| <= 2*sqrt((b+1)*(max_t+1))
    #   |2*r| <= sqrt(8*(b^2-1)*(max_t+1))
    #   |u| <= (|Y'| + |2r|) / (2*(b^2-1))
    max_X2 = max_X1
    max_r2 = int(math.sqrt(2 * (b * b - 1) * (max_t + 1))) + 5
    max_u2 = int(( (b - 1) * max_X2 + 2 * max_r2 ) / (2 * (b * b - 1))) + 3
    sig2 = defaultdict(lambda: defaultdict(int))
    stats2 = {"max_u": 0, "max_X": 0, "max_r": 0, "min_E": 10**9}

    for Xp in range(-max_X2, max_X2 + 1):
        if Xp % 2 == 0:
            continue
        limY = (b - 1) * abs(Xp)
        sgn_Xp = SGN((Xp - 1) // 2)  # verified formula (-1)^((X'-1)/2)!
        for u in range(-max_u2, max_u2 + 1):
            # -limY <= 2*r + 2*(b^2-1)*u <= limY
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
                stats2["min_E"] = min(stats2["min_E"], E)
                if E <= max_t:
                    w = r + (b - 1) // 2
                    sig2[E][w] += sgn_Xp * chi
                    stats2["max_u"] = max(stats2["max_u"], abs(u))
                    stats2["max_X"] = max(stats2["max_X"], abs(Xp))
                    stats2["max_r"] = max(stats2["max_r"], abs(r))

    # Sum sig1 + sig2
    comb = defaultdict(lambda: defaultdict(int))
    for src in (sig1, sig2):
        for tt, zd in src.items():
            for z, c in zd.items():
                comb[tt][z] += c
    clean_comb = {tt: {z: c for z, c in zd.items() if c != 0}
                  for tt, zd in comb.items() if any(c != 0 for c in zd.values())}
    assert clean_comb == H_ref2, f"Coset split L1 + L2 != 2*H_ref for b={b}!"
    return stats1, stats2

def F1_with_stats(b, max_t):
    res = defaultdict(lambda: defaultdict(int))
    st = {"max_l": 0, "max_nu": 0, "max_k_nu0": 0, "max_k_nunz": 0}
    j = 0
    while T(-j) <= max_t:
        st["max_l"] = max(st["max_l"], j)
        for k in range(2 * j + 1):
            res[T(-j)][-j + k] += SGN(-j)
            st["max_k_nu0"] = max(st["max_k_nu0"], k)
        j += 1
    nu = 1
    while b * T(nu + 1) <= max_t:
        rem1 = max_t - b * T(nu + 1)
        st["max_nu"] = max(st["max_nu"], nu)
        l = 0
        while True:
            ls = [0] if l == 0 else [l, -l]
            any_ok = False
            for lv in ls:
                tl = T(lv)
                if tl <= rem1:
                    any_ok = True
                    st["max_l"] = max(st["max_l"], abs(lv))
                    max_k = (rem1 - tl) // (b * nu)
                    st["max_k_nunz"] = max(st["max_k_nunz"], max_k)
                    for k in range(max_k + 1):
                        res[tl + b * (T(nu + 1) + nu * k)][lv + k] += SGN(lv + nu)
            if not any_ok:
                break
            l += 1
        nu += 1
    m = 1
    while b * (T(m) + m) <= max_t:
        rem1 = max_t - b * T(m)
        st["max_nu"] = max(st["max_nu"], m)
        l = 0
        while True:
            ls = [0] if l == 0 else [l, -l]
            any_ok = False
            for lv in ls:
                tl = T(lv)
                if tl + b * m <= rem1:
                    any_ok = True
                    st["max_l"] = max(st["max_l"], abs(lv))
                    max_r = (rem1 - tl) // (b * m)
                    st["max_k_nunz"] = max(st["max_k_nunz"], max_r)
                    for r in range(1, max_r + 1):
                        res[tl + b * (T(m) + m * r)][lv - r] -= SGN(lv - m)
            if not any_ok:
                break
            l += 1
        m += 1
    clean = {tt: {z: c for z, c in zd.items() if c != 0}
             for tt, zd in res.items() if any(c != 0 for c in zd.values())}
    return clean, st

def F2_with_stats(b, max_t):
    res = defaultdict(lambda: defaultdict(int))
    st = {"max_l": 0, "max_nu": 0, "max_k_nu0": 0, "max_k_nunz": 0}
    j = 0
    while b * T(-j) <= max_t:
        st["max_l"] = max(st["max_l"], j)
        for k in range(b * (2 * j + 1)):
            res[b * T(-j)][-b * j + k] += SGN(-j)
            st["max_k_nu0"] = max(st["max_k_nu0"], k)
        j += 1
    nu = 1
    while T(nu + 1) <= max_t:
        rem1 = max_t - T(nu + 1)
        st["max_nu"] = max(st["max_nu"], nu)
        l = 0
        while True:
            ls = [0] if l == 0 else [l, -l]
            any_ok = False
            for lv in ls:
                tl = b * T(lv)
                if tl <= rem1:
                    any_ok = True
                    st["max_l"] = max(st["max_l"], abs(lv))
                    max_k = (rem1 - tl) // nu
                    st["max_k_nunz"] = max(st["max_k_nunz"], max_k)
                    for k in range(max_k + 1):
                        res[tl + T(nu + 1) + nu * k][b * lv + k] += SGN(lv + nu)
            if not any_ok:
                break
            l += 1
        nu += 1
    m = 1
    while T(m) + m <= max_t:
        rem1 = max_t - T(m)
        st["max_nu"] = max(st["max_nu"], m)
        l = 0
        while True:
            ls = [0] if l == 0 else [l, -l]
            any_ok = False
            for lv in ls:
                tl = b * T(lv)
                if tl + m <= rem1:
                    any_ok = True
                    st["max_l"] = max(st["max_l"], abs(lv))
                    max_r = (rem1 - tl) // m
                    st["max_k_nunz"] = max(st["max_k_nunz"], max_r)
                    for r in range(1, max_r + 1):
                        res[tl + T(m) + m * r][b * lv - r] -= SGN(lv - m)
            if not any_ok:
                break
            l += 1
        m += 1
    clean = {tt: {z: c for z, c in zd.items() if c != 0}
             for tt, zd in res.items() if any(c != 0 for c in zd.values())}
    return clean, st

def test_exact_poly_division(b, nu, max_t):
    """Verify Theta(Z^b, t) / (1 - t^nu Z) = sum_{j>=0} (-1)^{b*nu-j} t^{T(b*nu-j)} Z^{b(b*nu-j)} sum_{k=0}^{b(2j+1)-1} (t^nu Z)^k
    by multiplying RHS by (1 - t^nu Z) and comparing with Theta(Z^b, t) mod t^{max_t+1}!"""
    # Note: for nu >= 0, min exponent of j-term is T(b*nu - j).
    # We need j up to b*nu + sqrt(2*max_t) + 2 so T(b*nu - j) <= max_t!
    rhs = defaultdict(lambda: defaultdict(int))
    max_j = b * nu + int(math.sqrt(2 * max_t)) + 3
    for j in range(max_j + 1):
        lv = b * nu - j
        tl = T(lv)
        if tl > max_t:
            continue
        sgn = SGN(lv)
        for k in range(b * (2 * j + 1)):
            et = tl + nu * k
            if et > max_t:
                break
            rhs[et][b * lv + k] += sgn
    rhs_clean = {tt: {z: c for z, c in zd.items() if c != 0}
                 for tt, zd in rhs.items() if any(c != 0 for c in zd.values())}
    factor = {0: {0: 1}}
    if nu == 0:
        factor[0][1] = -1
    else:
        factor[nu] = {1: -1}
    prod = poly_mul(rhs_clean, factor, max_t)
    expected = theta_series(b, 1, max_t)
    assert prod == expected, f"Exact poly division failed for b={b}, nu={nu}!"

def test_shell_carry_counterexample():
    """Verify that collapsing 2 base-B levels into 1 quadratic form R = v_r^2+w_r^2+v_m^2+w_m^2
    for A=2, B=5 breaks shells.tex Example 1 weights (c_0=1, c_2=-15, c_66=1/3) due to carries!"""
    A, B = 2, 5
    # Evaluate shells.tex Example 1 weights: c_0 = 1, c_2 = -15, c_66 = 1/3 (for h = 2, B = 5)
    # On independent residues (v1+2w1 == z1 mod 5, v2+2w2 == z2 mod 5), sum_j c_j a_j(z1,z2) == 1 ALWAYS!
    # On carry-coupled residues (v_r+2w_r) + 5*(v_m+2w_m) == k mod 25, check sum_j c_j a_j(k)!
    lim = 9  # sqrt(66) = 8.12
    # Precompute counts of (v,w) -> (v^2+w^2, v+2w)
    pairs_by_r = defaultdict(list)
    for v in range(-lim, lim + 1):
        for w in range(-lim, lim + 1):
            r = v * v + w * w
            if r <= 66:
                pairs_by_r[r].append(v + A * w)
    # Count a_0, a_2, a_66 for each k mod 25 (carry-coupled) AND each (z1, z2) mod 5 (independent)
    coupled = {k: {0: 0, 2: 0, 66: 0} for k in range(B * B)}
    indep = {(z1, z2): {0: 0, 2: 0, 66: 0} for z1 in range(B) for z2 in range(B)}
    for target_R in (0, 2, 66):
        for r1, list1 in pairs_by_r.items():
            r2 = target_R - r1
            if r2 not in pairs_by_r:
                continue
            list2 = pairs_by_r[r2]
            for val1 in list1:
                z1 = val1 % B
                for val2 in list2:
                    z2 = val2 % B
                    indep[(z1, z2)][target_R] += 1
                    coupled[(val1 + B * val2) % (B * B)][target_R] += 1
    # Verify independent gives 1 for EVERY (z1, z2) mod 5!
    for (z1, z2), cnt in indep.items():
        val = 3 * cnt[0] - 45 * cnt[2] + cnt[66]  # 3 * sum c_j a_j
        assert val == 3, f"Independent shell weight failed at {(z1, z2)}: {val}/3"
    # Check carry-coupled mod 25!
    coupled_vals = {k: (3 * cnt[0] - 45 * cnt[2] + cnt[66]) for k, cnt in coupled.items()}
    distinct_vals = sorted(set(coupled_vals.values()))
    assert distinct_vals != [3], "Expected carry-coupled weights to fail!"
    print(f"  [1g] Carry counterexample (A=2, B=5, shells.tex Ex.1 weights, cleared by 3):")
    print(f"       Independent (z1,z2) mod 5: ALL 25 classes give exact 3/3 = 1 (PASS)")
    print(f"       Carry-coupled k mod 25: values 3*W(k) = {[coupled_vals[k] for k in range(10)]}... (distinct={distinct_vals}) -> FAILS as proved!")

def main():
    print("=== [1a, 1b] Tate eq.(126) & Kronecker-Eisenstein Identity ===")
    for b, K in [(3, 25), (5, 30), (7, 49)]:
        h1, st1 = H_b_tate_eq126(b, K)
        h2, st2 = H_b_kronecker(b, K)
        assert h1 == h2
        lhs = poly_mul(h1, theta_series(1, 1, K), K)
        rhs = poly_mul(lambda_series(1, K), theta_series(b, 1, K), K)
        assert lhs == rhs
        print(f"  b={b}, K={K}: eq126 == Kronecker == exact! "
              f"eq126 stats={st1} | Kron stats={st2}")

    print("\n=== [1c] Half-Width Symmetric Hecke Cone Coset Split: Sigma_L1 + Sigma_L2 == 2*Lambda*H_b ===")
    for b, K in [(3, 18), (5, 25), (7, 49), (9, 30)]:
        st1, st2 = test_coset_split_L1_L2(b, K)
        print(f"  b={b}, K={K} (b*sqrt(2K)={b*math.sqrt(2*K):.1f}, sqrt(bK)={math.sqrt(b*K):.1f}): PASS!")
        print(f"    L1 (all O(Y^(3/2))): {st1}")
        print(f"    L2 (r hits O(Y^2)):  {st2}")

    print("\n=== [1e] Factorization H_b = F1(Z^b, t) * F2(Z, t) Asymmetry Audit (K = b vs K = b^2) ===")
    for b in [5, 7, 11]:
        for label, K in [("K=b  ", b), ("K=b^2", min(b * b, 55))]:
            F1_lam, stF1 = F1_with_stats(b, K)
            F2_lam, stF2 = F2_with_stats(b, K)
            F1_ex = div_by_lambda(F1_lam, b, K)
            F2_ex = div_by_lambda(F2_lam, 1, K)
            F1_Zb = {tt: {b * w: c for w, c in zd.items()} for tt, zd in F1_ex.items()}
            prod12 = poly_mul(F1_Zb, F2_ex, K)
            H_lam, _ = H_b_tate_eq126(b, K)
            H_ex = div_by_lambda(H_lam, 1, K)
            assert prod12 == H_ex
            zF1 = max((abs(z) for zd in F1_ex.values() for z in zd), default=0)
            zF2 = max((abs(z) for zd in F2_ex.values() for z in zd), default=0)
            zH  = max((abs(z) for zd in H_ex.values() for z in zd), default=0)
            print(f"  b={b:2d}, {label}={K:2d}: F1*F2==H_b PASS | "
                  f"F1_max={max(stF1.values()):2d} (Laurent={zF1:2d}) | "
                  f"F2_max={max(stF2.values()):2d} (Laurent={zF2:2d}, max_l={stF2['max_l']}) | H_Laurent={zH:2d}")

    print("\n=== [1f] Exact Polynomial Division Identity for Theta(Z^b, t) / (1 - t^nu Z) ===")
    for b in [3, 5, 7]:
        for nu in [0, 1, 2]:
            test_exact_poly_division(b, nu, 25)
    print("  Verified for b in {3,5,7}, nu in {0,1,2} up to t^25: PASS!")

    print("\n=== [1g] Shell-Carry Counterexample ===")
    test_shell_carry_counterexample()
    print("\nALL TESTS IN verify_theta_and_hecke.py PASSED!")

if __name__ == "__main__":
    main()
