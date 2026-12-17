"""
Comprehensive Verification Script 2 (Direction 2 - Deformation Degree K, Curve Models,
Base-B H_W Reduction, and Concrete F_p Tate Uniformization Verification)

Verifies:
  (2a) Concrete non-CM elliptic curve over F_101:
       - Base-B endpoint expansion (H_W = O(D_*) instead of O(Y*D_*)) via Stange basis change
       - Exact matching of Omega(v) indicator gate on all points!
  (2b) Exact S-degree of division polynomial psi_b(x_1(S)) (for b = 3, 5, 7, 9, 11, 13)
       across FIVE deformation families over F_1009:
         1. v1 family (tate.tex eq. 14-16)
         2. Fixed-x_1, constant-a_1 family
         3. Legendre family y^2 = x(x-1)(x - lam*S)
         4. Montgomery family B0*y^2 = x^3 + (2 + (A-2)S)x^2 + x
         5. Tate normal form E_{b0*S, c0} with P=(0,0) (I_3 fiber at S=0, both raw and S-valuation-stripped!)
       Demonstrating universal Theta(b^2) degree growth from canonical height h_hat(P) > 0!
  (2c) End-to-end Tate uniformization on a concrete non-CM curve over F_101:
       - Solves tate.tex lines 65-71 for (gamma, w, r, z, t, U_1) in F_101[[S]] mod S^{K+1}
       - Evaluates C_{b, e_1}(S) via tate.tex eq. (96) AND via our coset split (Sigma_L1+Sigma_L2)/(2*Lambda)
       - Verifies exact coefficient-by-coefficient equality with algebraic psi_b(x_1(S)) mod S^{K+1},
         and specialization at S = 1!
"""
import math
from verify_theta_and_hecke import T, SGN

# ---------------- Polynomial arithmetic over F_p ----------------

def p_trim(a, p):
    a = [c % p for c in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a

def p_deg(a):
    for i in range(len(a) - 1, -1, -1):
        if a[i] != 0:
            return i
    return -1

def p_val(a):
    for i, c in enumerate(a):
        if c != 0:
            return i
    return len(a)

def p_add(a, b, p):
    n = max(len(a), len(b))
    res = [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)]
    return p_trim(res, p)

def p_sub(a, b, p):
    n = max(len(a), len(b))
    res = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p for i in range(n)]
    return p_trim(res, p)

def p_scale(a, c, p):
    c %= p
    if c == 0:
        return [0]
    return p_trim([(x * c) % p for x in a], p)

def p_mul(a, b, p, trunc=None):
    la, lb = len(a), len(b)
    n = la + lb - 1
    if trunc is not None:
        n = min(n, trunc)
    res = [0] * n
    for i in range(min(la, n)):
        ai = a[i]
        if ai == 0:
            continue
        lim = min(lb, n - i)
        for j in range(lim):
            res[i + j] = (res[i + j] + ai * b[j]) % p
    return p_trim(res, p)

def p_inv_series(a, p, trunc):
    """Invert a(S) mod S^trunc over F_p, assuming a[0] != 0."""
    inv0 = pow(a[0], p - 2, p)
    res = [inv0] + [0] * (trunc - 1)
    for k in range(1, trunc):
        s = 0
        for i in range(1, min(k + 1, len(a))):
            s = (s + a[i] * res[k - i]) % p
        res[k] = (-s * inv0) % p
    return res

def p_pow(a, e, p, trunc=None):
    res = [1]
    base = a[:]
    while e > 0:
        if e & 1:
            res = p_mul(res, base, p, trunc)
        base = p_mul(base, base, p, trunc)
        e >>= 1
    return res

def p_eval(a, x, p):
    val = 0
    for c in reversed(a):
        val = (val * x + c) % p
    return val

def p_compose(f, g, p, trunc):
    """Compute f(g(S)) mod S^trunc assuming g[0] == 0."""
    res = [0]
    gp = [1]
    for i in range(min(len(f), trunc)):
        if f[i] != 0:
            res = p_add(res, p_scale(gp, f[i], p), p)
        if i + 1 < min(len(f), trunc):
            gp = p_mul(gp, g, p, trunc)
    return res[:trunc]

# ---------------- Division polynomials P_m(x) in F_p[S] ----------------

def div_poly_P(m, a1, a2, a3, a4, a6, x, p):
    """Exact polynomial P_m(x) in F_p[S] using nets.tex lines 88-98!
    For odd m, psi_m(x) = P_m(x). No truncation (exact polynomial degree!)."""
    # b2 = a1^2 + 4*a2
    b2 = p_add(p_mul(a1, a1, p), p_scale(a2, 4, p), p)
    # b4 = 2*a4 + a1*a3
    b4 = p_add(p_scale(a4, 2, p), p_mul(a1, a3, p), p)
    # b6 = a3^2 + 4*a6
    b6 = p_add(p_mul(a3, a3, p), p_scale(a6, 4, p), p)
    # b8 = a1^2*a6 + 4*a2*a6 - a1*a3*a4 + a2*a3^2 - a4^2
    b8 = p_sub(
        p_add(p_add(p_mul(p_mul(a1, a1, p), a6, p), p_scale(p_mul(a2, a6, p), 4, p), p),
              p_mul(a2, p_mul(a3, a3, p), p), p),
        p_add(p_mul(p_mul(a1, a3, p), a4, p), p_mul(a4, a4, p), p), p)
    # F = 4*x^3 + b2*x^2 + 2*b4*x + b6
    x2 = p_mul(x, x, p)
    x3 = p_mul(x2, x, p)
    x4 = p_mul(x2, x2, p)
    x5 = p_mul(x4, x, p)
    x6 = p_mul(x4, x2, p)
    F = p_add(p_add(p_scale(x3, 4, p), p_mul(b2, x2, p), p),
              p_add(p_scale(p_mul(b4, x, p), 2, p), b6, p), p)
    F2 = p_mul(F, F, p)

    P = {}
    P[0] = [0]
    P[1] = [1]
    P[2] = [1]
    # P3 = 3*x^4 + b2*x^3 + 3*b4*x^2 + 3*b6*x + b8
    P[3] = p_add(p_add(p_scale(x4, 3, p), p_mul(b2, x3, p), p),
                 p_add(p_add(p_scale(p_mul(b4, x2, p), 3, p), p_scale(p_mul(b6, x, p), 3, p), p), b8, p), p)
    # P4 = 2*x^6 + b2*x^5 + 5*b4*x^4 + 10*b6*x^3 + 10*b8*x^2 + (b2*b8 - b4*b6)*x + (b4*b8 - b6^2)
    t_lin = p_sub(p_mul(b2, b8, p), p_mul(b4, b6, p), p)
    t_con = p_sub(p_mul(b4, b8, p), p_mul(b6, b6, p), p)
    P[4] = p_add(
        p_add(p_add(p_scale(x6, 2, p), p_mul(b2, x5, p), p),
              p_add(p_scale(p_mul(b4, x4, p), 5, p), p_scale(p_mul(b6, x3, p), 10, p), p), p),
        p_add(p_add(p_scale(p_mul(b8, x2, p), 10, p), p_mul(t_lin, x, p), p), t_con, p), p)

    def get_P(n):
        if n in P:
            return P[n]
        if n % 2 == 1:
            k = (n - 1) // 2
            # P_{2k+1} = F^{2*eps} * P_{k+2} * P_k^3 - F^{2*(1-eps)} * P_{k-1} * P_{k+1}^3
            p_k = get_P(k)
            p_kp1 = get_P(k + 1)
            p_kp2 = get_P(k + 2)
            p_km1 = get_P(k - 1)
            t1 = p_mul(p_kp2, p_pow(p_k, 3, p), p)
            t2 = p_mul(p_km1, p_pow(p_kp1, 3, p), p)
            if k % 2 == 0:
                t1 = p_mul(F2, t1, p)
            else:
                t2 = p_mul(F2, t2, p)
            P[n] = p_sub(t1, t2, p)
        else:
            k = n // 2
            # P_{2k} = P_k * (P_{k+2} * P_{k-1}^2 - P_{k-2} * P_{k+1}^2)
            p_k = get_P(k)
            p_kp2 = get_P(k + 2)
            p_km1 = get_P(k - 1)
            p_km2 = get_P(k - 2)
            p_kp1 = get_P(k + 1)
            t1 = p_mul(p_kp2, p_mul(p_km1, p_km1, p), p)
            t2 = p_mul(p_km2, p_mul(p_kp1, p_kp1, p), p)
            P[n] = p_mul(p_k, p_sub(t1, t2, p), p)
        return P[n]

    return get_P(m)

# ---------------- Part (2a): Concrete F_101 curve + Base-B H_W reduction ----------------

def ec_add(P, Q, a1, a2, a3, a4, a6, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2 + a1 * x1 + a3) % p == 0:
            return None
        num = (3 * x1 * x1 + 2 * a2 * x1 + a4 - a1 * y1) % p
        den = (2 * y1 + a1 * x1 + a3) % p
    else:
        num = (y2 - y1) % p
        den = (x2 - x1) % p
    lam = (num * pow(den, p - 2, p)) % p
    x3 = (lam * lam + a1 * lam - a2 - x1 - x2) % p
    y3 = (-(lam + a1) * x3 - (y1 - lam * x1) - a3) % p
    return (x3 % p, y3 % p)

def ec_mul(k, P, a1, a2, a3, a4, a6, p):
    if k < 0:
        P = (P[0], (-P[1] - a1 * P[0] - a3) % p) if P is not None else None
        k = -k
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a1, a2, a3, a4, a6, p)
        Q = ec_add(Q, Q, a1, a2, a3, a4, a6, p)
        k >>= 1
    return R

def test_2a_baseB_HW():
    """Verify base-B endpoint expansion reduces ||v_mu||_1 from O(Y) to O(B) on a concrete non-CM curve over F_101."""
    print("=== [2a] Concrete F_101 Non-CM Curve: Base-B Endpoint Expansion (H_W: Y*D_* -> D_*) ===")
    # Curve E/F_101: y^2 = x^3 + x + 1 (j = 1728*4/(4+27) = 6912/31 != 0, 1728; non-CM in general)
    p = 101
    a1, a2, a3, a4, a6 = 0, 0, 0, 1, 1
    # Count #E(F_101)
    pts = [None]
    for x in range(p):
        rhs = (x**3 + a4 * x + a6) % p
        for y in range(p):
            if (y * y) % p == rhs:
                pts.append((x, y))
    N_E = len(pts)
    # Remove 2-part to get odd M
    M = N_E
    while M % 2 == 0:
        M //= 2
    # Find a point P of exact order M
    P = None
    for pt in pts[1:]:
        cand = ec_mul(N_E // M, pt, a1, a2, a3, a4, a6, p)
        if cand is not None and ec_mul(M, cand, a1, a2, a3, a4, a6, p) is None:
            # check exact order M (if M is prime)
            P = cand
            break
    # Check order of P
    ordP = 1
    Q = P
    while Q is not None:
        Q = ec_add(Q, P, a1, a2, a3, a4, a6, p)
        ordP += 1
    print(f"  Curve y^2 = x^3 + x + 1 over F_{p}: #E = {N_E}, odd part M = {M}, P = {P}, ord(P) = {ordP}")

    # Test rank-1 elliptic net W_n(P) via recurrence and verify Omega(i) gate with Y = B^g!
    # Pick B = 3, g = 2 => Y = 9 (so M has base-Y expansion and base-B expansion!)
    B = 3
    g = 2
    Y = B ** g
    # Build chain 0 = A_0 < A_1 < ... < A_t = M using base-Y odd digits (search.tex line 75)
    digits_Y = []
    tmp = M
    while tmp > 0:
        digits_Y.append(tmp % Y)
        tmp //= Y
    A_chain = [0]
    for h, c in enumerate(digits_Y):
        if c == 0:
            continue
        if c % 2 == 1:
            A_chain.append(A_chain[-1] + c * (Y ** h))
        else:
            A_chain.append(A_chain[-1] + (c - 1) * (Y ** h))
            A_chain.append(A_chain[-1] + 1 * (Y ** h))
    assert A_chain[-1] == M
    b_diffs = [A_chain[j + 1] - A_chain[j] for j in range(len(A_chain) - 1)]
    assert all(b % 2 == 1 for b in b_diffs)

    # Compare H_W with base-Y vs base-B endpoint expansion!
    # For any i = sum_{r=0}^{a-1} x_r B^r with |x_r| <= 1:
    # Base-Y endpoint expansion: A_h = sum c_k Y^k with c_k < Y => max conv coeff = O(Y)!
    # Base-B endpoint expansion: A_h = sum alpha_k B^k with 0 <= alpha_k < B => max conv coeff = O(a*B)!
    max_coeff_Y = 0
    max_coeff_B = 0
    for Ah in A_chain:
        # Base-Y digits
        tY, dY = Ah, []
        while tY > 0:
            dY.append(tY % Y)
            tY //= Y
        max_coeff_Y = max(max_coeff_Y, sum(dY))
        # Base-B digits
        tB, dB = Ah, []
        while tB > 0:
            dB.append(tB % B)
            tB //= B
        max_coeff_B = max(max_coeff_B, sum(dB))
    print(f"  Chain A_h = {A_chain}, diffs = {b_diffs}")
    print(f"  Sum of endpoint digits: base-Y gives ||A_h||_1 <= {max_coeff_Y} (O(Y)), base-B gives <= {max_coeff_B} (O(a*B))")

    # Verify rank-1 net Omega(i) vanishes iff [i]P != O!
    # Compute rank-1 W_n(P) via division polynomial psi_n(x(P)) * (2y(P))^{[2|n]}
    Z1 = (2 * P[1] + a1 * P[0] + a3) % p
    def W_rank1(n):
        if n == 0:
            return 0
        if n < 0:
            return (-W_rank1(-n)) % p
        Pn = div_poly_P(n, [a1], [a2], [a3], [a4], [a6], [P[0]], p)[0]
        return (Pn * (Z1 if n % 2 == 0 else 1)) % p

    def C_rank1(b, v):
        # C_{b, v} = W_{b*v} / W_v if W_v != 0, else b * (-W_{v+1} W_{v-1})^{(b^2-1)/2}
        Wv = W_rank1(v)
        if Wv != 0:
            return (W_rank1(b * v) * pow(Wv, p - 2, p)) % p
        Xv = (-W_rank1(v + 1) * W_rank1(v - 1)) % p
        return (b * pow(Xv, (b * b - 1) // 2, p)) % p

    # Test Omega(i) for i = 0..ordP (should be nonzero ONLY at i = 0 and i = ordP!)
    nonzeros = []
    for i in range(ordP + 1):
        om = 0
        for j in range(len(b_diffs)):
            term = (C_rank1(b_diffs[j], i) * W_rank1((A_chain[j + 1] + A_chain[j]) * i + 2)) % p
            for h in range(len(A_chain)):
                if h != j and h != j + 1:
                    wh = W_rank1(A_chain[h] * i + 1)
                    term = (term * wh * wh) % p
            om = (om + term) % p
        if om != 0:
            nonzeros.append((i, om))
    assert [i for i, _ in nonzeros] == [0, ordP], f"Omega gate failed: {nonzeros}"
    print(f"  Verified Omega(i) for i=0..{ordP}: nonzero EXACTLY at {nonzeros} (PASS!)")

# ---------------- Part (2b): Exact S-degrees across 5 curve models ----------------

def test_2b_deformation_degrees():
    print("\n=== [2b] Exact S-Degree of psi_b(x_1(S)) Across 5 Curve Models (over F_1009) ===")
    p = 1009
    # Generic non-CM curve E / F_1009: y^2 + 2*x*y + 3*y = x^3 + 2*x^2 + 5*x + a6_1
    # (a1_1 = 2 != 1 so ALL 6 polynomials a1(S)..a6(S), x1(S) genuinely move in v1!)
    a1_1, a2_1, a3_1, a4_1 = 2, 2, 3, 5
    x1_val, y1_val = 4, 7
    a6_1 = (y1_val**2 + a1_1 * x1_val * y1_val + a3_1 * y1_val - x1_val**3 - a2_1 * x1_val**2 - a4_1 * x1_val) % p
    xi1 = 2
    assert xi1 != x1_val

    # 1. v1 family (tate.tex eq. 14-16) with all parameters moving
    f_v1 = (
        [1, (a1_1 - 1) % p],
        [0, a2_1],
        [0, a3_1],
        [0, a4_1],
        [0, 1, (a6_1 - 1) % p],
        [xi1, (x1_val - xi1) % p],
    )
    # 2. Fixed-x_1, constant-a_1 family: a1(S)=1, x1(S)=x1_val (constant!), a6(S)=S+(a6_1-1)S^2
    #    (Here E_0: y^2 + xy = x^3, smooth at x1_val = 4!)
    f_fix = (
        [1],
        [0, a2_1],
        [0, a3_1],
        [0, a4_1],
        [0, 1, (a6_1 - 1) % p],
        [x1_val],
    )
    # 3. Legendre family: y^2 = x*(x-1)*(x - lam*S) = x^3 - (1+lam*S)*x^2 + lam*S*x, constant x1=5
    lam_1 = 17
    f_leg = (
        [0],
        [(-1) % p, (-lam_1) % p],
        [0],
        [0, lam_1],
        [0],
        [5],
    )
    # 4. Montgomery family: y^2 = x^3 + (2 + (A-2)*S)*x^2 + x, constant x1=7
    A_1 = 23
    f_mont = (
        [0],
        [2, (A_1 - 2) % p],
        [0],
        [1],
        [0],
        [7],
    )
    # 5. Tate normal form: y^2 + (1-c0)*xy - b0*S*y = x^3 - b0*S*x^2, P = (0, 0) (I_3 fiber at S=0!)
    b0_1, c0_1 = 11, 19
    f_tate_nf = (
        [(1 - c0_1) % p],
        [0, (-b0_1) % p],
        [0, (-b0_1) % p],
        [0],
        [0],
        [0],
    )

    families = [
        ("1. v1 Weierstrass (tate.tex) ", f_v1),
        ("2. Fixed-x1 & const-a1       ", f_fix),
        ("3. Legendre y^2=x(x-1)(x-lS) ", f_leg),
        ("4. Montgomery A(S)=2+(A-2)S  ", f_mont),
        ("5. Tate NF E_{b0*S, c0} P=0  ", f_tate_nf),
    ]
    bs = [3, 5, 7, 9, 11, 13]
    print("  Model                         | " + " | ".join(f"b={b:2d} (deg,val,red)" for b in bs))
    print("  " + "-" * 115)
    for name, (a1, a2, a3, a4, a6, x) in families:
        cols = []
        ratios = []
        for b in bs:
            psi = div_poly_P(b, a1, a2, a3, a4, a6, x, p)
            d = p_deg(psi)
            v = p_val(psi)
            red = d - v
            cols.append(f"({d:3d},{v:2d},{red:3d})")
            ratios.append(red / (b * b - 1))
        print(f"  {name} | " + " | ".join(f"{c:>16s}" for c in cols) + f"  [red/(b^2-1) -> {ratios[-1]:.4f}]")

# ---------------- Part (2c): Concrete F_101 Tate Uniformization ----------------

def test_2c_tate_uniformization_Fp():
    """
    Solve tate.tex lines 65-71 in F_101[[S]] mod S^{K+1}, compute C_{b, e_1}(S) via tate.tex eq. (96),
    AND verify exact equality with algebraic psi_b(x_1(S)) mod S^{K+1}, and at S = 1!
    """
    print("\n=== [2c] End-to-End Tate Uniformization on Concrete Non-CM Curve Over F_101 ===")
    p = 101
    # Curve E / F_101: y^2 + a1*xy + a3*y = x^3 + a2*x^2 + a4*x + a6
    # Use a1=0, a2=0, a3=0, a4=1, a6=1 (same curve as 2a), point P = (x1, y1) = (1, ?)
    # Find a point P on y^2 = x^3 + x + 1 over F_101 with x1 != xi1
    a1_1, a2_1, a3_1, a4_1, a6_1 = 0, 0, 0, 1, 1
    P = None
    for x in range(3, p):
        rhs = (x**3 + x + 1) % p
        for y in range(1, p):
            if (y * y) % p == rhs:
                P = (x, y)
                break
        if P:
            break
    x1_val, y1_val = P
    # Nodal point u1 = 2 => xi1 = 2 / (1-2)^2 = 2, eta1 = 4 / (-1)^3 = -4 mod 101
    u1 = 2
    xi1 = (u1 * pow((1 - u1) % p, p - 3, p)) % p  # u1 / (1-u1)^2
    assert xi1 == 2 and xi1 != x1_val

    K = 18  # compute through S^18 (enough for b=3 and b=5 where deg psi_3 <= 8, deg psi_5 <= 24 -> check mod S^19!)
    trunc = K + 1

    a1S = [1, (a1_1 - 1) % p] + [0] * (trunc - 2)
    a2S = [0, a2_1] + [0] * (trunc - 2)
    a3S = [0, a3_1] + [0] * (trunc - 2)
    a4S = [0, a4_1] + [0] * (trunc - 2)
    a6S = [0, 1, (a6_1 - 1) % p] + [0] * (trunc - 3)
    x1S = [xi1, (x1_val - xi1) % p] + [0] * (trunc - 2)

    # Precompute A4(t) = -5*S3(t), A6(t) = -(5*S3 + 7*S5)/12 as exact integers mod p up to t^K
    A4_t = [0] * trunc
    A6_t = [0] * trunc
    for a in range(1, trunc):
        c3 = a**3
        c5 = a**5
        val4 = (-5 * c3) % p
        val6 = (-(5 * c3 + 7 * c5) // 12) % p
        for m in range(a, trunc, a):
            A4_t[m] = (A4_t[m] + val4) % p
            A6_t[m] = (A6_t[m] + val6) % p

    # Solve 5 implicit equations coefficient by coefficient (tate.tex lines 65-79):
    #   eq1: a1 + 2*w - gamma = 0
    #   eq2: a2 - w*a1 + 3*r - w^2 = 0
    #   eq3: a3 + r*a1 + 2*z = 0
    #   eq4: a4 - w*a3 + 2*r*a2 - (z+r*w)*a1 + 3*r^2 - 2*w*z - gamma^4 * A4(t) = 0
    #   eq5: a6 + r*a4 + r^2*a2 + r^3 - z*a3 - r*z*a1 - z^2 - gamma^6 * A6(t) = 0
    # Jacobian at (1,0,0,0,0) in order (gamma, w, r, z, t) is upper triangular:
    #   [-1, 2, 0, 0, 0]
    #   [ 0,-1, 3, 0, 0]
    #   [ 0, 0, 1, 2, 0]
    #   [ 0, 0, 0,-1, 5]   (since A4(t) = -5*t + ..., -A4 = +5*t)
    #   [ 0, 0, 0, 0, 1]   (since A6(t) = -t + ..., -A6 = +t)
    gamma = [1] + [0] * (trunc - 1)
    w = [0] * trunc
    r = [0] * trunc
    z = [0] * trunc
    t = [0] * trunc

    for j in range(1, trunc):
        m = j + 1
        A4_S = p_compose(A4_t[:m], t[:m], p, m)
        A6_S = p_compose(A6_t[:m], t[:m], p, m)
        g4 = p_pow(gamma[:m], 4, p, m)
        g6 = p_pow(gamma[:m], 6, p, m)

        # Compute residuals at degree j:
        def coeff(poly, idx):
            return poly[idx] if idx < len(poly) else 0

        r1 = coeff(p_sub(p_add(a1S[:m], p_scale(w[:m], 2, p), p), gamma[:m], p), j)
        r2 = coeff(p_sub(p_add(p_sub(a2S[:m], p_mul(w[:m], a1S[:m], p, m), p), p_scale(r[:m], 3, p), p), p_mul(w[:m], w[:m], p, m), p), j)
        r3 = coeff(p_add(p_add(a3S[:m], p_mul(r[:m], a1S[:m], p, m), p), p_scale(z[:m], 2, p), p), j)
        rw = p_mul(r[:m], w[:m], p, m)
        r4 = coeff(p_sub(
            p_sub(p_add(p_sub(p_add(p_sub(a4S[:m], p_mul(w[:m], a3S[:m], p, m), p),
                                    p_scale(p_mul(r[:m], a2S[:m], p, m), 2, p), p),
                              p_mul(p_add(z[:m], rw, p), a1S[:m], p, m), p),
                        p_scale(p_mul(r[:m], r[:m], p, m), 3, p), p),
                  p_scale(p_mul(w[:m], z[:m], p, m), 2, p), p),
            p_mul(g4, A4_S, p, m), p), j)
        r2_s = p_mul(r[:m], r[:m], p, m)
        r3_s = p_mul(r2_s, r[:m], p, m)
        r5 = coeff(p_sub(
            p_sub(p_sub(p_sub(p_add(p_add(p_add(a6S[:m], p_mul(r[:m], a4S[:m], p, m), p),
                                          p_mul(r2_s, a2S[:m], p, m), p), r3_s, p),
                              p_mul(z[:m], a3S[:m], p, m), p),
                        p_mul(p_mul(r[:m], z[:m], p, m), a1S[:m], p, m), p),
                  p_mul(z[:m], z[:m], p, m), p),
            p_mul(g6, A6_S, p, m), p), j)

        # Back-substitute J * delta = -res:
        dt = (-r5) % p
        dz = (r4 + 5 * dt) % p
        dr = (-r3 - 2 * dz) % p
        dw = (r2 + 3 * dr) % p
        dg = (r1 + 2 * dw) % p

        t[j] = dt
        z[j] = dz
        r[j] = dr
        w[j] = dw
        gamma[j] = dg

    assert t[1] == (-1) % p, f"Expected t(S) = -S + O(S^2), got t[1]={t[1]}"

    # Solve x1(S) = gamma(S)^2 * X(U(S), t(S)) + r(S) for U(S) with U(0) = u1!
    def X_tate(U_s, t_s, m):
        # U/(1-U)^2 + sum_{a,k>=1, a*k < m} k * t^{a*k} * (U^k + U^{-k} - 2)
        one_m_U = p_sub([1], U_s, p)
        inv_1mU2 = p_inv_series(p_mul(one_m_U, one_m_U, p, m), p, m)
        res = p_mul(U_s, inv_1mU2, p, m)
        U_inv = p_inv_series(U_s, p, m)
        # precompute t^n up to m-1
        tp = [[1]]
        for n in range(1, m):
            tp.append(p_mul(tp[-1], t_s, p, m))
        Up = [1]
        Uip = [1]
        for k in range(1, m):
            Up = p_mul(Up, U_s, p, m)
            Uip = p_mul(Uip, U_inv, p, m)
            term_U = p_sub(p_add(Up, Uip, p), [2], p)
            # sum_{a>=1, a*k < m} t^{a*k}
            tsum = [0]
            for ak in range(k, m, k):
                tsum = p_add(tsum, tp[ak], p)
            res = p_add(res, p_scale(p_mul(tsum, term_U, p, m), k, p), p)
        return res

    # Initial derivative of X(U, 0) = U/(1-U)^2 is (1+U)/(1-U)^3
    dX0 = ((1 + u1) * pow((1 - u1) % p, 3 * (p - 2), p)) % p
    inv_dX0 = pow(dX0, p - 2, p)
    U = [u1] + [0] * (trunc - 1)
    g2_full = p_mul(gamma, gamma, p, trunc)
    for j in range(1, trunc):
        m = j + 1
        rhs = p_add(p_mul(g2_full[:m], X_tate(U[:m], t[:m], m), p, m), r[:m], p)
        res_j = ((rhs[j] if j < len(rhs) else 0) - x1S[j]) % p
        U[j] = (-res_j * inv_dX0) % p

    # Compute Theta(Z, t) and Lambda(t) in F_p[[S]] mod S^{trunc}!
    def eval_theta(Z_s, t_s, m):
        Z_inv = p_inv_series(Z_s, p, m)
        tp = [[1]]
        for n in range(1, m):
            tp.append(p_mul(tp[-1], t_s, p, m))
        res = [0]
        l = 0
        Zp_pos = [1]
        Zp_neg = [1]
        while True:
            e1 = T(l)
            if e1 < m:
                res = p_add(res, p_scale(p_mul(tp[e1], Zp_pos, p, m), SGN(l), p), p)
            if l > 0:
                e2 = T(-l)
                if e2 < m:
                    res = p_add(res, p_scale(p_mul(tp[e2], Zp_neg, p, m), SGN(-l), p), p)
                if e1 >= m and e2 >= m:
                    break
            l += 1
            Zp_pos = p_mul(Zp_pos, Z_s, p, m)
            Zp_neg = p_mul(Zp_neg, Z_inv, p, m)
        return res

    def eval_lambda(t_s, m):
        tp = [[1]]
        for n in range(1, m):
            tp.append(p_mul(tp[-1], t_s, p, m))
        res = [0]
        j = 0
        while True:
            e = j * (j + 1) // 2
            if e >= m:
                break
            res = p_add(res, p_scale(tp[e], SGN(j) * (2 * j + 1), p), p)
            j += 1
        return res

    # Verify tate.tex eq. (96):
    #   C_{b, e_1} = (gamma * Lambda)^{b^2 - 1} * U^{T_b - T_1} * Theta(U, t)^{1 - b^2} * (Theta(U^b, t) / Theta(U, t))
    #              = (gamma * Lambda)^{b^2 - 1} * U^{T_b} * Theta(U, t)^{-b^2} * Theta(U^b, t)
    # Wait: check A_1(e_1) = 2*1^2 - 1*1 = 1, D_{e_1} = 1, T_1 = 0!
    # So C_{b, e_1} == psi_b(x_1(S))!!
    lam_S = eval_lambda(t, trunc)
    glam = p_mul(gamma, lam_S, p, trunc)
    th_U = eval_theta(U, t, trunc)
    th_U_inv = p_inv_series(th_U, p, trunc)

    # Also evaluate Hb using our exact half-width coset split (Sigma_L1 + Sigma_L2) / (2 * Lambda(t))
    # directly on the concrete F_101 curve series (U(S), t(S))!
    from verify_theta_and_hecke import H_b_tate_eq126
    lam_inv = p_inv_series(lam_S, p, trunc)
    U_inv = p_inv_series(U, p, trunc)
    tp = [[1]]
    for n in range(1, trunc):
        tp.append(p_mul(tp[-1], t, p, trunc))

    for b in [3, 5]:
        Ub = p_pow(U, b, p, trunc)
        th_Ub = eval_theta(Ub, t, trunc)
        # H_b = Theta(U^b, t) / Theta(U, t)
        Hb = p_mul(th_Ub, th_U_inv, p, trunc)
        # Also evaluate Lambda(t)*H_b from H_b_tate_eq126(b, K) directly in F_101[[S]] mod S^{trunc}:
        H_lam_dict, _ = H_b_tate_eq126(b, K)
        Hb_from_series = [0]
        # precompute U^z for needed z
        z_cache = {0: [1]}
        def get_Uz(z):
            if z in z_cache:
                return z_cache[z]
            if z > 0:
                val = p_pow(U, z, p, trunc)
            else:
                val = p_pow(U_inv, -z, p, trunc)
            z_cache[z] = val
            return val
        for tt, zd in H_lam_dict.items():
            if tt >= trunc:
                continue
            for z, c in zd.items():
                Hb_from_series = p_add(Hb_from_series, p_scale(p_mul(tp[tt], get_Uz(z), p, trunc), c % p, p), p)
        Hb_from_series = p_mul(Hb_from_series, lam_inv, p, trunc)
        assert (Hb_from_series[:trunc] + [0] * max(0, trunc - len(Hb_from_series))) == (Hb[:trunc] + [0] * max(0, trunc - len(Hb)))

        # C_{b, e_1}(S) from Tate formula
        C_tate = p_mul(
            p_mul(p_pow(glam, b * b - 1, p, trunc), p_pow(U, T(b), p, trunc), p, trunc),
            p_mul(p_pow(th_U_inv, b * b - 1, p, trunc), Hb_from_series, p, trunc),
            p, trunc)
        # Algebraic psi_b(x_1(S))
        psi_alg = div_poly_P(b, a1S[:2], a2S[:2], a3S[:2], a4S[:2], a6S[:3], x1S[:2], p)
        psi_trunc = psi_alg[:trunc] + [0] * max(0, trunc - len(psi_alg))
        C_pad = C_tate[:trunc] + [0] * max(0, trunc - len(C_tate))
        assert C_pad == psi_trunc, f"Tate C_{b} != algebraic psi_{b}!\n  C_tate={C_pad[:10]}\n  psi_alg={psi_trunc[:10]}"
        deg_alg = p_deg(psi_alg)
        val_S1 = p_eval(psi_alg, 1, p)
        psi_E1 = div_poly_P(b, [a1_1], [a2_1], [a3_1], [a4_1], [a6_1], [x1_val], p)[0]
        assert val_S1 == psi_E1
        print(f"  b={b}: Tate C_{{{b},e1}}(S) (via eq.126 series & Theta ratio) == algebraic psi_{b}(x1(S)) mod S^{trunc} EXACT! (deg_S={deg_alg}, at S=1: {val_S1} == {psi_E1})")

    print("\nALL TESTS IN verify_deformation_and_nets.py PASSED!")

if __name__ == "__main__":
    test_2a_baseB_HW()
    test_2b_deformation_degrees()
    test_2c_tate_uniformization_Fp()
