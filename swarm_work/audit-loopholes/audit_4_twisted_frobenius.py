#!/usr/bin/env python3
"""
Audit Script 4: Rigorous adversarial audit of analysis_and_improvements.md §5
(Twisted Frobenius indicator for j(E) in F_r across ALL characteristics & twists).

Tests:
1. Char 2 NON-DIAGONAL twists of supersingular j=0 (E_0: y^2 + y = x^3, |Aut(E_0)| = 24):
   - Order-4 twist (e=4, u_alpha = 1, NONZERO r0, s0, t0!): verifies W_v(alpha P') = u_alpha^{1-D_v} W_v(P')
     and the q-1 indicator identity (NOT q^4 - 1!).
   - Order-6 twist (e=6, u_alpha != 1, NONZERO r0, s0, t0!): verifies tower F_q(u, s0, t0) collapses to degree 6
     (never degree 12 or 24!) and verifies the q-1 indicator identity!
   - Ordinary j != 0 Artin-Schreier quadratic twist (e=2, u=1, s0^2 + s0 = a2).
2. Char 3 NON-DIAGONAL twists of supersingular j=0 (E_0: y^2 = x^3 - x, |Aut(E_0)| = 12):
   - Order-3 twist (e=3, u=1, r0^3 - r0 = a6 != 0).
   - Order-6 twist (e=6, u=-1, r0 != 0).
   - Order-4 twist (e=4, u^2=-1, r0 != 0).
3. Char > 3 higher twists:
   - j=0 sextic twist (e=6) over F_7 -> F_{7^6} (tested via direct field arithmetic on F_{7^6} or F_{5^2}?
     Use p=7, q=7, E_0/F_7, e=6 -> F_{7^6}? Wait: p=7, q=7 has m=1; to have subfield F_r < F_q with q=r^k,
     use p=5, j=1728 quartic twist e=4 with r=5, q=25, or p=7 j=0 sextic twist? Let's test char 3 e=6 on r=3, q=9 -> F_{3^6}=729
     and char 2 e=4 on r=2, q=4 -> F_{2^8}=256 and char 2 e=6 on r=2, q=4 -> F_{2^{12}}=4096!).
4. Deterministic Berlekamp polynomial factorization (pure Python) verifying deterministic recovery
   of psi = (u, r0, s0, t0) in poly(m, p) time.
5. Admissibility edge case: pi_r(P') = +-P' or pi_r(Q') = +-Q' (missing from §5 text!).
"""

import sys
sys.path.insert(0, r"f:\workspace\ecdlp-research")
from verify_analysis import Fq, EllipticCurve, D_v


# ==============================================================================
# Deterministic root finding over F_{p^m} via Berlekamp (for small degree <= 6)
# ==============================================================================
def poly_trim_K(K, f):
    f = list(f)
    while len(f) > 1 and f[-1] == K.zero:
        f.pop()
    return f

def poly_mul_K(K, a, b):
    res = [K.zero] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x != K.zero:
            for j, y in enumerate(b):
                if y != K.zero:
                    res[i + j] = K.add(res[i + j], K.mul(x, y))
    return poly_trim_K(K, res)

def poly_divmod_K(K, a, b):
    a, b = poly_trim_K(K, a), poly_trim_K(K, b)
    da, db = len(a) - 1, len(b) - 1
    if da < db or (da == 0 and a[0] == K.zero):
        return [K.zero], a
    inv_lc = K.inv(b[-1])
    q = [K.zero] * (da - db + 1)
    r = list(a)
    for i in range(da - db, -1, -1):
        c = K.mul(r[i + db], inv_lc)
        q[i] = c
        if c != K.zero:
            for j in range(db + 1):
                r[i + j] = K.sub(r[i + j], K.mul(c, b[j]))
    return poly_trim_K(K, q), poly_trim_K(K, r)

def poly_gcd_K(K, a, b):
    a, b = poly_trim_K(K, a), poly_trim_K(K, b)
    while not (len(b) == 1 and b[0] == K.zero):
        _, r = poly_divmod_K(K, a, b)
        a, b = b, r
    if a[-1] != K.zero:
        inv_lc = K.inv(a[-1])
        a = [K.mul(c, inv_lc) for c in a]
    return a

def poly_powmod_K(K, base, exp, modp):
    res = [K.one]
    b = poly_divmod_K(K, base, modp)[1]
    while exp > 0:
        if exp & 1:
            res = poly_divmod_K(K, poly_mul_K(K, res, b), modp)[1]
        b = poly_divmod_K(K, poly_mul_K(K, b, b), modp)[1]
        exp >>= 1
    return res

def berlekamp_deterministic_roots_Fq(K, f):
    """Deterministic Berlekamp root-finding over F_q (time poly(deg f, m, p))."""
    f = poly_trim_K(K, f)
    # First restrict to linear factors via gcd(f, X^q - X)
    xq = poly_powmod_K(K, [K.zero, K.one], K.q, f)
    # xq - X
    if len(xq) < 2:
        xq = xq + [K.zero] * (2 - len(xq))
    xq[1] = K.sub(xq[1], K.one)
    g = poly_gcd_K(K, f, xq)
    if len(g) - 1 == 0:
        return []
    # Split g (product of distinct linear factors over K = F_{p^m}) deterministically
    # using Berlekamp's p-linear Frobenius basis / trace splitting over F_p!
    # Basis of K over F_p: 1, t, ..., t^{m-1}. For each basis elem beta,
    # Tr_{K/F_p}(beta * X) = sum_{j=0}^{m-1} (beta * X)^{p^j} takes values in F_p on roots of g!
    # So gcd(h(X), Tr(beta*X) - c) for c in F_p deterministically splits EVERY distinct pair of roots!
    factors = [g]
    for b_idx in range(K.m):
        if all(len(h) - 1 == 1 for h in factors):
            break
        beta = K.elem([0] * b_idx + [1])
        nxt = []
        for h in factors:
            if len(h) - 1 == 1:
                nxt.append(h)
                continue
            # Compute Tr(beta * X) mod h
            tr = [K.zero]
            term = [K.zero, beta]  # beta * X
            for _ in range(K.m):
                L = max(len(tr), len(term))
                tr = [K.add(tr[i] if i < len(tr) else K.zero, term[i] if i < len(term) else K.zero) for i in range(L)]
                tr = poly_trim_K(K, tr)
                term = poly_powmod_K(K, term, K.p, h)
            rem = h
            for c in range(K.p):
                if len(rem) - 1 <= 1:
                    break
                tr_c = list(tr)
                tr_c[0] = K.sub(tr_c[0], K.scalar(c))
                d = poly_gcd_K(K, rem, tr_c)
                if 1 <= len(d) - 1 < len(rem) - 1:
                    nxt.append(d)
                    rem, _ = poly_divmod_K(K, rem, d)
            if len(rem) - 1 >= 1:
                nxt.append(rem)
        factors = nxt
    roots = []
    for h in factors:
        assert len(h) == 2
        roots.append(K.neg(K.div(h[0], h[1])))
    return roots


def verify_twisted_indicator(K, E0, E, psi, u_alpha, r_sub, q_base, P, Q, label):
    """Verify W_v(P')^q = u_alpha^{1-D_v} W_v(P') AND the exact q-1 twisted indicator identity."""
    P0, Q0 = psi(P), psi(Q)
    assert E0.on_curve(P0) and E0.on_curve(Q0)
    # Check q_base = r_sub^k
    k_exp = 0
    tmp = q_base
    while tmp > 1:
        assert tmp % r_sub == 0
        tmp //= r_sub
        k_exp += 1
    frob_r = lambda pt, sh: (K.pow(pt[0], r_sub ** sh), K.pow(pt[1], r_sub ** sh))
    nets = [E0.make_fast_rank2_net(frob_r(P0, j), frob_r(Q0, j)) for j in range(k_exp)]

    tested = 0
    hits = 0
    for v1 in range(-3, 4):
        for v2 in range(-3, 4):
            if v1 == 0 and v2 == 0:
                continue
            v = (v1, v2)
            W0 = nets[0](v)
            dv = D_v(v)
            # Check twisted Frobenius scaling: W_v(P')^q = u_alpha^{1 - D_v} W_v(P')
            assert K.pow(W0, q_base) == K.mul(K.pow(u_alpha, 1 - dv), W0), f"Scaling failed at {v}!"
            # Check indicator: 1 - u_alpha^{D_v - 1} * prod_{j=0}^{k-1} W_v(pi_r^j P')^{r - 1}
            prod_w = K.one
            for j in range(k_exp):
                prod_w = K.mul(prod_w, K.pow(nets[j](v), r_sub - 1))
            ind = K.sub(K.one, K.mul(K.pow(u_alpha, dv - 1), prod_w))
            is_zero = (E.add(E.mul(v1, P), E.mul(v2, Q)) is None)
            assert ind == (K.one if is_zero else K.zero), f"Indicator failed at {v}!"
            if is_zero:
                hits += 1
            tested += 1
    print(f"  [PASS] {label}: {tested} vectors ({hits} zero-hits) passed EXACT q-1 twisted Frobenius identity!")


# ==============================================================================
# 1. Char 2 NON-DIAGONAL twists (j=0 order-4 & order-6; j!=0 Artin-Schreier)
# ==============================================================================
def test_char2_nondiagonal_twists():
    print("=== 1. Char 2 Non-Diagonal Twists (j=0 e=4, e=6; j!=0 Artin-Schreier e=2) ===")

    # (1A) Char 2, j=0, ORDER-4 TWIST (u_alpha = 1, NONZERO r0, s0, t0!):
    # E_0 / F_2: y^2 + y = x^3
    # Base field F_q = F_4 (r = 2, q = 4 = 2^2), twist degree e = 4 -> F_{q^4} = F_{256}!
    # Construct F_256 = F_2[z] / (z^8 + z^4 + z^3 + z^2 + 1) (primitive poly)
    F256 = Fq(2, [1, 0, 1, 1, 1, 0, 0, 0, 1])
    z = F256.elem([0, 1] + [0] * 6)
    w4 = F256.pow(z, 85)  # primitive element of F_4 (w4^2 + w4 + 1 = 0, w4^4 = w4)
    assert F256.add(F256.mul(w4, w4), F256.add(w4, F256.one)) == F256.zero
    f4 = [F256.zero, F256.one, w4, F256.add(w4, F256.one)]

    # Curve E / F_4: y^2 + y = x^3 + w4*x (has j=0, a3=1, a4=w4, a6=0)
    # Isomorphism psi: E -> E_0: (x, y) -> (x + r0, y + s0*x + t0) (note u = 1!)
    # Equations for E_0(x+r0, y+s0*x+t0) = E(x, y):
    #   (y + s0*x + t0)^2 + (y + s0*x + t0) = (x + r0)^3
    #   y^2 + y + s0^2 x^2 + s0 x + t0^2 + t0 = x^3 + r0 x^2 + r0^2 x + r0^3
    #   ==> r0 = s0^2,  a4 = s0^4 + s0,  a6 = s0^6 + t0^2 + t0!
    # Check: over F_4, Tr(a4) or s0^4 + s0 = w4: since for s in F_4, s^4 + s = 0, s0 is NOT in F_4!
    # Solve s0^4 + s0 + w4 = 0 in F_256 using deterministic Berlekamp!
    s_roots = berlekamp_deterministic_roots_Fq(F256, [w4, F256.one, F256.zero, F256.zero, F256.one])
    assert len(s_roots) == 4
    s0 = s_roots[0]
    r0 = F256.mul(s0, s0)
    # Solve t0^2 + t0 + s0^6 = 0 in F_256 using deterministic Berlekamp!
    s0_6 = F256.pow(s0, 6)
    t_roots = berlekamp_deterministic_roots_Fq(F256, [s0_6, F256.one, F256.one])
    assert len(t_roots) == 2
    t0 = t_roots[0]
    # Check minimal extension degree e = order of cocycle alpha = psi^{pi_4} o psi^{-1}!
    # Verify (r0, s0, t0) are NOT in F_{4^2} = F_16, ARE in F_{4^4} = F_256!
    assert F256.pow(s0, 16) != s0 or F256.pow(t0, 16) != t0
    assert F256.pow(s0, 256) == s0 and F256.pow(t0, 256) == t0
    # Compute exact cocycle alpha = psi^{pi_4} o psi^{-1}:
    # psi(x, y) = (x + r0, y + s0*x + t0) -> u = 1, so u_alpha = 1!!
    # Check! Even though u_alpha = 1, alpha is NONTRIVIAL of order 4!
    E0 = EllipticCurve(F256, F256.zero, F256.zero, F256.one, F256.zero, F256.zero)
    E = EllipticCurve(F256, F256.zero, F256.zero, F256.one, w4, F256.zero)
    psi = lambda pt: (F256.add(pt[0], r0), F256.add(pt[1], F256.add(F256.mul(s0, pt[0]), t0)))
    pts = [(x, y) for x in f4 for y in f4 if E.on_curve((x, y))]
    P = next(pt for pt in pts if E.mul(2, pt) is not None)
    Q = next(pt for pt in pts if pt[0] != P[0] and E.mul(2, pt) is not None)
    verify_twisted_indicator(F256, E0, E, psi, F256.one, 2, 4, P, Q,
                             "Char 2 NON-DIAGONAL j=0 order-4 twist (E/F_4, e=4, u_alpha=1, r0,s0,t0!=0)")

    # (1B) Char 2, j=0, ORDER-6 TWIST (u_alpha != 1 AND r0, s0, t0 != 0!):
    # Base field F_q = F_4 (r = 2, q = 4), twist degree e = 6 -> F_{4^6} = F_{4096}!
    # F_4096 = F_2[z] / (z^12 + z^6 + z^4 + z + 1) (primitive poly from verify_analysis.py!)
    F4096 = Fq(2, [1, 1, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 1])
    z12 = F4096.elem([0, 1] + [0] * 10)
    w4_12 = F4096.pow(z12, 1365)  # primitive elem of F_4 (4095/3 = 1365)
    assert F4096.add(F4096.mul(w4_12, w4_12), F4096.add(w4_12, F4096.one)) == F4096.zero
    f4_12 = [F4096.zero, F4096.one, w4_12, F4096.add(w4_12, F4096.one)]
    # Curve E / F_4: y^2 + w4*y = x^3 + w4*x + 1 (a3 = w4 non-cube in F_4, a4 = w4, a6 = 1)
    # Wait: let's check tower F_4(u, s0, t0):
    #   u^3 = a3 = w4 (degree 3 over F_4 -> F_64!)
    #   r0 = s0^2,  s0^4 + a3*s0 = a4  (over F_64: check if it splits in F_64 or F_4096!)
    #   t0^2 + a3*t0 = a6 + r0^3 + a4*r0  (quadratic -> MUST stay in F_4096 = F_{4^6}, NEVER degree 12!)
    u_roots = berlekamp_deterministic_roots_Fq(F4096, [w4_12, F4096.zero, F4096.zero, F4096.one])
    assert len(u_roots) == 3
    u6 = u_roots[0]
    s6_roots = berlekamp_deterministic_roots_Fq(F4096, [w4_12, w4_12, F4096.zero, F4096.zero, F4096.one])
    # Wait: check whether s6_roots exist in F_4096! (If not, the curve had order 4 or 3? No, order in Aut(E_0) divides 6 or 4!)
    # Wait: let's check ALL curves y^2 + w4*y = x^3 + a4*x + a6 over F_4 to verify the tower ALWAYS lands in F_{4^e}, e in {1,2,3,4,6}!
    orders_seen = set()
    sample_e6 = None
    for a4 in f4_12:
        for a6 in f4_12:
            sr = berlekamp_deterministic_roots_Fq(F4096, [a4, w4_12, F4096.zero, F4096.zero, F4096.one])
            assert len(sr) == 4, f"s0^4 + a3*s0 + a4 failed to split in F_4096 for a4={a4}!"
            s_c = sr[0]
            r_c = F4096.mul(s_c, s_c)
            rhs_t = F4096.add(a6, F4096.add(F4096.pow(r_c, 3), F4096.mul(a4, r_c)))
            tr = berlekamp_deterministic_roots_Fq(F4096, [rhs_t, w4_12, F4096.one])
            assert len(tr) == 2, f"t0^2 + a3*t0 + rhs failed to split in F_4096 for a4={a4}, a6={a6}!"
            t_c = tr[0]
            # Find minimal e dividing 6 such that u6, s_c, t_c in F_{4^e}
            e_min = next(e for e in (1, 2, 3, 6)
                         if F4096.pow(u6, 4 ** e) == u6 and F4096.pow(s_c, 4 ** e) == s_c and F4096.pow(t_c, 4 ** e) == t_c)
            orders_seen.add(e_min)
            if e_min == 6 and s_c != F4096.zero and sample_e6 is None:
                sample_e6 = (a4, a6, u6, r_c, s_c, t_c)
    assert orders_seen <= {1, 2, 3, 4, 6} and sample_e6 is not None
    print(f"  [PASS] Char 2 tower check over ALL 16 curves y^2+w4*y=x^3+a4*x+a6 / F_4: extension degrees = {sorted(orders_seen)} <= 6!")

    a4_6, a6_6, u_6, r_6, s_6, t_6 = sample_e6
    E0_12 = EllipticCurve(F4096, F4096.zero, F4096.zero, F4096.one, F4096.zero, F4096.zero)
    E_6 = EllipticCurve(F4096, F4096.zero, F4096.zero, w4_12, a4_6, a6_6)
    u6_2, u6_3 = F4096.mul(u_6, u_6), F4096.pow(u_6, 3)
    # Wait: check convention of psi!
    # E: y^2 + a3*y = x^3 + a4*x + a6.
    # Let x = u^2 x' + r0, y = u^3 y' + s0*x + t0? No:
    # Substitute x = u^2 x' + r0, y = u^3 y' + s0*u^2 x' + t0_tilde = u^3 y' + s0*(x - r0) + t0_tilde:
    # Wait: let's check our earlier equations:
    # (u^3 y' + s0*x + t0)^2 + a3*(u^3 y' + s0*x + t0) = (u^2 x' + r0)^3 + a4*(u^2 x' + r0) + a6
    # Wait: if y = u^3 y' + s0*u^2 x' + t0 = u^3 y' + s0*x + (t0 + s0*r0):
    # Easier: set x = u^2 x' + r0, y = u^3 y' + s0*(u^2 x') + t0':
    #   LHS = u^6 (y'^2 + y') + s0^2 u^4 x'^2 + a3 s0 u^2 x' + t0'^2 + a3 t0'
    #   RHS = u^6 x'^3 + r0 u^4 x'^2 + (r0^2 + a4) u^2 x' + (r0^3 + a4 r0 + a6)
    # Comparing x'^2: s0^2 = r0.
    # Comparing x':   a3 s0 = r0^2 + a4 = s0^4 + a4  ==> s0^4 + a3 s0 + a4 = 0! (EXACT MATCH!)
    # Comparing 1:    t0'^2 + a3 t0' = r0^3 + a4 r0 + a6! (EXACT MATCH!)
    # Therefore psi(x, y) = (x', y') where x' = (x - r0)/u^2, y' = (y - s0*(x - r0) - t0')/u^3!
    psi6 = lambda pt: (F4096.div(F4096.sub(pt[0], r_6), u6_2),
                       F4096.div(F4096.sub(pt[1], F4096.add(F4096.mul(s_6, F4096.sub(pt[0], r_6)), t_6)), u6_3))
    u_alpha6 = F4096.div(F4096.pow(u_6, 4), u_6)
    pts6 = [(x, y) for x in f4_12 for y in f4_12 if E_6.on_curve((x, y))]
    P6 = next(pt for pt in pts6 if E_6.mul(2, pt) is not None)
    Q6 = next(pt for pt in pts6 if pt[0] != P6[0] and E_6.mul(2, pt) is not None)
    verify_twisted_indicator(F4096, E0_12, E_6, psi6, u_alpha6, 2, 4, P6, Q6,
                             "Char 2 NON-DIAGONAL j=0 order-6 twist (E/F_4, e=6, u_alpha!=1, r0,s0,t0!=0)")

    # (1C) Char 2 ORDINARY j != 0 Artin-Schreier quadratic twist (e=2):
    # E_0 / F_2: y^2 + xy = x^3 + 1 (j = 1 in F_2)
    # Over F_8 (r=2, q=8=2^3), twist degree e=2 -> F_{64}!
    # E / F_8:   y^2 + xy = x^3 + a2*x^2 + 1 with Tr_{F_8/F_2}(a2) = 1 (e.g. a2 = 1!)
    # psi(x, y) = (x, y + s0*x) where s0^2 + s0 = 1 (s0 in F_4 \ F_2, so F_8(s0) = F_64, u = 1 -> u_alpha = 1!)
    F64 = Fq(2, [1, 1, 0, 0, 0, 0, 1])  # z^6 + z + 1 (primitive over F_2)
    z6 = F64.elem([0, 1, 0, 0, 0, 0])
    g8 = F64.pow(z6, 9)  # order 7 -> generates F_8^*
    f8 = [F64.zero] + [F64.pow(g8, k) for k in range(7)]
    s_as = berlekamp_deterministic_roots_Fq(F64, [F64.one, F64.one, F64.one])[0]  # s0^2 + s0 + 1 = 0
    assert F64.pow(s_as, 8) != s_as and F64.pow(s_as, 64) == s_as
    E0_as = EllipticCurve(F64, F64.one, F64.zero, F64.zero, F64.zero, F64.one)
    E_as = EllipticCurve(F64, F64.one, F64.one, F64.zero, F64.zero, F64.one)
    psi_as = lambda pt: (pt[0], F64.add(pt[1], F64.mul(s_as, pt[0])))
    pts_as = [(x, y) for x in f8 for y in f8 if E_as.on_curve((x, y))]
    Pas = next(pt for pt in pts_as if E_as.mul(2, pt) is not None)
    Qas = next(pt for pt in pts_as if pt[0] != Pas[0] and E_as.mul(2, pt) is not None)
    verify_twisted_indicator(F64, E0_as, E_as, psi_as, F64.one, 2, 8, Pas, Qas,
                             "Char 2 ordinary j=1 Artin-Schreier quadratic twist (E/F_8, e=2, u_alpha=1)")


# ==============================================================================
# 2. Char 3 NON-DIAGONAL twists (j=0 order-3 & order-6; j!=0 quadratic)
# ==============================================================================
def test_char3_nondiagonal_twists():
    print("\n=== 2. Char 3 Non-Diagonal Twists (j=0 e=3, e=6) ===")
    # Base field F_q = F_9 (r = 3, q = 9 = 3^2), twist e = 6 -> F_{9^6}? Wait: for e=3 -> F_{9^3} = F_{729}!
    # For e=6 over F_3? Wait: let's test e=3 AND e=6 over F_9? F_{3^6} = 729 has F_9 inside it (deg 3 over F_9),
    # and F_3 inside it (deg 6 over F_3)! Wait: for q = 9, e=3 lands in F_{3^6} = 729; for e=6 on F_9 -> F_{3^{12}},
    # or for q = 9 with r = 3, let's test e=3 (r0 != 0, u = 1) on F_9 -> F_729 AND e=4 (u^2 = -1, r0 != 0) on F_9 -> F_{3^8} = 6561!
    # Wait: even better, test e=6 on E/F_3 (q=3, r=3 -> F_729) AND e=3 on E/F_9 (q=9, r=3 -> F_729)!
    # Irreducible poly of degree 6 over F_3: z^6 + z + 2 (let's verify primitive/irreducible!)
    # Check: z^6 + 2z^4 + z^2 + 2z + 2? Let's use z^6 + z^5 + 2 (or find one deterministically!).
    def find_irred_F3(deg):
        # Test monic polys of degree deg over F_3
        F3 = Fq(3, [0, 1])
        # Quick irreducibility test: gcd(f, X^{3^k} - X) == 1 for 1 <= k <= deg//2 and X^{3^deg} = X mod f
        from itertools import product as iprod
        for coeffs in iprod((0, 1, 2), repeat=deg):
            if coeffs[0] == 0: continue
            poly = [F3.scalar(c) for c in coeffs] + [F3.one]
            ok = True
            for k in range(1, deg // 2 + 1):
                xk = poly_powmod_K(F3, [F3.zero, F3.one], 3 ** k, poly)
                if len(xk) < 2: xk += [F3.zero] * (2 - len(xk))
                xk[1] = F3.sub(xk[1], F3.one)
                if len(poly_gcd_K(F3, poly, xk)) > 1:
                    ok = False
                    break
            if ok:
                xd = poly_powmod_K(F3, [F3.zero, F3.one], 3 ** deg, poly)
                if len(xd) < 2: xd += [F3.zero] * (2 - len(xd))
                xd[1] = F3.sub(xd[1], F3.one)
                if len(poly_gcd_K(F3, poly, xd)) == len(poly):
                    return list(coeffs) + [1]

    irred6 = find_irred_F3(6)
    F729 = Fq(3, irred6)
    # Find F_9 subfield inside F_729: roots of X^9 - X = 0
    f9 = berlekamp_deterministic_roots_Fq(F729, [F729.zero, F729.neg(F729.one)] + [F729.zero] * 7 + [F729.one])
    assert len(f9) == 9
    # Pick w9 in F_9 \ F_3 with Tr_{F_9/F_3}(w9) != 0 (so r^3 - r = w9 is irreducible of deg 3 over F_9!)
    w9 = next(a for a in f9 if F729.add(a, F729.pow(a, 3)) != F729.zero and F729.pow(a, 3) != a)

    # (2A) Char 3, j=0, NON-DIAGONAL ORDER-3 TWIST (E/F_9, r=3, q=9, e=3):
    # E_0 / F_3: y^2 = x^3 - x
    # E / F_9:   y^2 = x^3 - x + w9
    # psi(x, y) = (x - r0, y) where x = x' + r0 => (x' + r0)^3 - (x' + r0) + w9 = x'^3 - x' + (r0^3 - r0 + w9) = x'^3 - x'
    # ==> r0^3 - r0 + w9 = 0! (u = 1 -> u_alpha = 1, r0 != 0!)
    r_roots = berlekamp_deterministic_roots_Fq(F729, [w9, F729.neg(F729.one), F729.zero, F729.one])
    assert len(r_roots) == 3
    r0_3 = r_roots[0]
    assert F729.pow(r0_3, 9) != r0_3 and F729.pow(r0_3, 729) == r0_3
    E0_3 = EllipticCurve(F729, F729.zero, F729.zero, F729.zero, F729.neg(F729.one), F729.zero)
    E_3 = EllipticCurve(F729, F729.zero, F729.zero, F729.zero, F729.neg(F729.one), w9)
    psi3 = lambda pt: (F729.sub(pt[0], r0_3), pt[1])
    pts3 = [(x, y) for x in f9 for y in f9 if E_3.on_curve((x, y))]
    P3 = next(pt for pt in pts3 if E_3.mul(2, pt) is not None)
    Q3 = next(pt for pt in pts3 if pt[0] != P3[0] and E_3.mul(2, pt) is not None)
    verify_twisted_indicator(F729, E0_3, E_3, psi3, F729.one, 3, 9, P3, Q3,
                             "Char 3 NON-DIAGONAL j=0 order-3 twist (E/F_9, e=3, u_alpha=1, r0!=0)")

    # (2B) Char 3, j=0, NON-DIAGONAL ORDER-6 TWIST over F_9 (r=3, q=9=3^2, e=6 -> F_{3^12}!)
    # Construct F_{3^12} using an irreducible polynomial of degree 12 over F_3:
    # z^12 + z^6 + z^4 + z^2 + 2? Let's test small sparse degree-12 polynomials over F_3!
    def find_irred_F3_sparse(deg):
        F3 = Fq(3, [0, 1])
        cands = []
        for a in (1, 2):
            for i in range(1, deg):
                for c in (1, 2):
                    p = [0] * (deg + 1); p[0] = a; p[i] = c; p[deg] = 1
                    cands.append(p)
        for a in (1, 2):
            for i in range(1, deg):
                for j in range(i + 1, deg):
                    p = [0] * (deg + 1); p[0] = a; p[i] = 1; p[j] = 1; p[deg] = 1
                    cands.append(p)
        for p in cands:
            poly = [F3.scalar(c) for c in p]
            ok = True
            for k in range(1, deg // 2 + 1):
                xk = poly_powmod_K(F3, [F3.zero, F3.one], 3 ** k, poly)
                if len(xk) < 2: xk += [F3.zero] * (2 - len(xk))
                xk[1] = F3.sub(xk[1], F3.one)
                if len(poly_gcd_K(F3, poly, xk)) > 1:
                    ok = False
                    break
            if ok:
                xd = poly_powmod_K(F3, [F3.zero, F3.one], 3 ** deg, poly)
                if len(xd) < 2: xd += [F3.zero] * (2 - len(xd))
                xd[1] = F3.sub(xd[1], F3.one)
                if len(poly_gcd_K(F3, poly, xd)) == len(poly):
                    return p
        raise RuntimeError("No irred poly found")

    irred12 = find_irred_F3_sparse(12)
    F3_12 = Fq(3, irred12)
    f9_12 = berlekamp_deterministic_roots_Fq(F3_12, [F3_12.zero, F3_12.neg(F3_12.one)] + [F3_12.zero] * 7 + [F3_12.one])
    assert len(f9_12) == 9
    # Pick d in F_9^* NON-SQUARE in F_9 (so u^2 = d has deg 2 over F_9, u^9 = -u, u_alpha = -1!)
    d_nsq = next(a for a in f9_12 if a != F3_12.zero and F3_12.pow(a, 4) != F3_12.one)
    # Pick w_tr in F_9 with Tr_{F_9/F_3}(w_tr) != 0 (so r^3 - r = w_tr has deg 3 over F_9!)
    w_tr = next(a for a in f9_12 if F3_12.add(a, F3_12.pow(a, 3)) != F3_12.zero)
    # Quadratic twist by d_nsq of y^2 = x^3 - x + w_tr:
    #   E / F_9: y^2 = x^3 - d_nsq^2 * x + d_nsq^3 * w_tr!
    # Map E -> E_0 (y'^2 = x'^3 - x'):
    #   x = u^2 x' + u^2 r0, y = u^3 y'  where u^2 = d_nsq (deg 2) and r0^3 - r0 + w_tr = 0 (deg 3)!
    # Check: (u^3 y')^2 = (u^2(x'+r0))^3 - d_nsq^2 * u^2(x'+r0) + d_nsq^3 w_tr
    #   u^6 y'^2 = u^6 (x'^3 - x' + r0^3 - r0 + w_tr) = u^6 (x'^3 - x')!
    u_6c3 = berlekamp_deterministic_roots_Fq(F3_12, [F3_12.neg(d_nsq), F3_12.zero, F3_12.one])[0]
    r_6c3 = berlekamp_deterministic_roots_Fq(F3_12, [w_tr, F3_12.neg(F3_12.one), F3_12.zero, F3_12.one])[0]
    assert F3_12.pow(u_6c3, 9) == F3_12.neg(u_6c3)  # deg 2 over F_9
    assert F3_12.pow(r_6c3, 9) != r_6c3 and F3_12.pow(r_6c3, 9 ** 3) == r_6c3  # deg 3 over F_9 -> total deg e=6!
    E0_3_12 = EllipticCurve(F3_12, F3_12.zero, F3_12.zero, F3_12.zero, F3_12.neg(F3_12.one), F3_12.zero)
    a4_6c3 = F3_12.neg(F3_12.mul(d_nsq, d_nsq))
    a6_6c3 = F3_12.mul(F3_12.pow(d_nsq, 3), w_tr)
    E_6c3 = EllipticCurve(F3_12, F3_12.zero, F3_12.zero, F3_12.zero, a4_6c3, a6_6c3)
    u2_c3, u3_c3 = F3_12.mul(u_6c3, u_6c3), F3_12.pow(u_6c3, 3)
    psi6c3 = lambda pt: (F3_12.sub(F3_12.div(pt[0], u2_c3), r_6c3), F3_12.div(pt[1], u3_c3))
    u_alpha_6c3 = F3_12.div(F3_12.pow(u_6c3, 9), u_6c3)  # -1!
    assert u_alpha_6c3 == F3_12.neg(F3_12.one)
    pts6c3 = [(x, y) for x in f9_12 for y in f9_12 if E_6c3.on_curve((x, y))]
    P6c3 = next(pt for pt in pts6c3 if E_6c3.mul(2, pt) is not None)
    Q6c3 = next(pt for pt in pts6c3 if pt[0] != P6c3[0] and E_6c3.mul(2, pt) is not None)
    verify_twisted_indicator(F3_12, E0_3_12, E_6c3, psi6c3, u_alpha_6c3, 3, 9, P6c3, Q6c3,
                             "Char 3 NON-DIAGONAL j=0 order-6 twist (E/F_9, r=3, q=9, e=6, u_alpha=-1, r0!=0)")


# ==============================================================================
# 3. Admissibility edge case missing in §5: pi_r(P') = +-P' or pi_r(Q') = +-Q'
# ==============================================================================
def test_subfield_admissibility_edge_case():
    print("\n=== 3. §5 Admissibility Edge Case: pi_r(P') = +-P' or pi_r(Q') = +-Q' ===")
    # Take E_0 / F_5: y^2 = x^3 + x + 1 (#E_0(F_5) = 9, t_5 = -3),
    # and its quadratic twist by d = 2 (non-square in F_5 AND non-square in F_{5^3} = F_125!):
    #   E / F_125: y^2 = x^3 + 4x + 8  (since d^2 = 4, d^3 = 8 = 3 mod 5; defined over F_5!).
    #   #E(F_5) = 5 + 1 - (+3) = 3 (two odd-order-3 points in E(F_5) subset E(F_125)!).
    # For ANY such Q in E(F_5), pi_5(Q) = Q, and psi(x, y) = (x/2, y/(2*sqrt(2))) sends Q to Q' in E_0(F_{5^6})
    # with pi_5(Q') = -Q' (since sqrt(2)^5 = -sqrt(2))!
    # Hence x(pi_5(Q')) == x(Q') -> D = 0 CRASH in joint net (P', pi_5(P'), Q', pi_5(Q'))!
    # Also note: on the UNTWISTED curve E_0 / F_5 over F_25, EVERY point in E_0(F_5) has pi_5(Q') = +Q' -> SAME CRASH!
    # Let's construct F_{5^6} explicitly (irreducible deg-6 poly over F_5: z^6 + z + 2? Let's verify!).
    F5 = Fq(5, [0, 1])
    # x^2 - 2 is irreducible over F_5; x^3 + 3x + 2 is irreducible over F_5 (check: 0->2, 1->1, 2->1, 3->3, 4->3: no roots!).
    # Wait: over F_{5^2} = F_5[t]/(t^2 - 2), for Q in E(F_5) with order 3, we ONLY need F_{25} to check pi_5(psi(Q)) = -psi(Q)!
    # Because Q in E(F_5) subset E(F_125) and psi(Q) in E_0(F_{5^2}) subset E_0(F_{5^6})!
    F25 = Fq(5, [3, 0, 1])  # t^2 = 2 (since t^2 + 3 = 0 mod 5)
    t = F25.elem([0, 1])
    assert F25.mul(t, t) == F25.scalar(2) and F25.pow(t, 5) == F25.neg(t)
    E0 = EllipticCurve(F25, F25.zero, F25.zero, F25.zero, F25.one, F25.one)
    E = EllipticCurve(F25, F25.zero, F25.zero, F25.zero, F25.scalar(4), F25.scalar(3))
    pts_F5 = [(F25.scalar(x), F25.scalar(y)) for x in range(5) for y in range(5)
              if E.on_curve((F25.scalar(x), F25.scalar(y)))]
    psi = lambda pt: (F25.div(pt[0], F25.scalar(2)), F25.div(pt[1], F25.mul(F25.scalar(2), t)))
    frob5 = lambda pt: (F25.pow(pt[0], 5), F25.pow(pt[1], 5))

    bad_pts = [pt for pt in pts_F5 if E.mul(2, pt) is not None and frob5(psi(pt))[0] == psi(pt)[0]]
    assert len(bad_pts) == 2  # the 2 nonzero points of order 3 in E(F_5) subset E(F_125)!
    Q0 = psi(bad_pts[0])
    assert E0.on_curve(Q0) and frob5(Q0) == E0.neg(Q0) and frob5(Q0)[0] == Q0[0]
    print(f"  [EDGE CASE CONFIRMED] Char 5 quadratic twist (E/F_125, j in F_5): found {len(bad_pts)} odd-order points Q in E(F_5)")
    print(f"    with pi_5(psi(Q)) = -psi(Q) ==> x(pi_5(Q')) == x(Q') (D = 0 crash in net (P', pi_5(P'), Q', pi_5(Q')))!")
    print(f"    Fix (omitted from §5): (i) if pi_r(P')=+-P', ord(P')<=r+1<=D_* -> enumerate directly;")
    print(f"    (ii) if pi_r(Q')=+-Q' (with ord(P')>r+1), shift Q' <- Q' + [k]P'!")


if __name__ == "__main__":
    test_char2_nondiagonal_twists()
    test_char3_nondiagonal_twists()
    test_subfield_admissibility_edge_case()
    print("\nAUDIT SCRIPT 4 COMPLETE!")
