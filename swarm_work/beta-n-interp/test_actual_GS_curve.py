#!/usr/bin/env python3
"""
Test 2 (complete & fast): Exact algebraic computation of:
  2A. C_{b,1}(S) on tate.tex E_S (both moving x_1(S) and constant x_1) and on Legendre family E_S,
      measuring exact deg_S, density, and Berlekamp-Massey (Hankel) linear complexity.
  2B. Full telescoping gate G(S) on E/F_2003 (order M=5) in Case 0 (no hit -> G(1)=0)
      vs Case 1 (hit -> G(1)!=0), in both S-basis and (S-1)-basis.
  2C. Actual Tate series t(S), S(t), W_eps(S), and target linear functional
      phi_u = [W_eps(S) * t(S)^u mod S^{K+1}]_{S=1} on E_S over F_1009,
      measuring its Berlekamp-Massey rank r_H(phi) and explicitly constructing
      adversarial kernel polynomials Z(t) proving the query lower bound M >= max(N-K, r_H(phi)).
"""

import time

# ==============================================================================
# Fast O(n^2) polynomial arithmetic & Newton interpolation over F_p
# ==============================================================================
def poly_trim(a, p):
    res = [c % p for c in a]
    while res and res[-1] == 0:
        res.pop()
    return res

def poly_add(a, b, p):
    n = max(len(a), len(b))
    res = [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)]
    return poly_trim(res, p)

def poly_sub(a, b, p):
    n = max(len(a), len(b))
    res = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p for i in range(n)]
    return poly_trim(res, p)

def poly_mul(a, b, p):
    if not a or not b:
        return []
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    res[i + j] = (res[i + j] + x * y) % p
    return poly_trim(res, p)

def poly_mul_trunc(a, b, L, p):
    res = [0] * L
    la = min(len(a), L)
    lb = min(len(b), L)
    for i in range(la):
        x = a[i]
        if x:
            lim = min(lb, L - i)
            for j in range(lim):
                y = b[j]
                if y:
                    res[i + j] = (res[i + j] + x * y) % p
    return res

def poly_inv_trunc(a, L, p):
    inv0 = pow(a[0], p - 2, p)
    res = [0] * L
    res[0] = inv0
    for j in range(1, L):
        s = 0
        for i in range(1, min(j + 1, len(a))):
            if a[i] and res[j - i]:
                s = (s + a[i] * res[j - i]) % p
        res[j] = (-s * inv0) % p
    return res

def poly_eval(a, x, p):
    res = 0
    for c in reversed(a):
        res = (res * x + c) % p
    return res

def poly_divexact_linear(a, r, p):
    """Exact division of a(S) by (S - r) over F_p in O(n) time."""
    n = len(a)
    q = [0] * (n - 1)
    acc = 0
    for i in range(n - 1, 0, -1):
        acc = (a[i] + acc * r) % p
        q[i - 1] = acc
    rem = (a[0] + acc * r) % p
    assert rem == 0, f"Not divisible by (S - {r}), rem={rem}"
    return poly_trim(q, p)

def poly_interp_newton_fp(xs, ys, p):
    """O(n^2) Newton divided-difference interpolation over F_p."""
    n = len(xs)
    dd = [y % p for y in ys]
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            dd[i] = ((dd[i] - dd[i - 1]) * pow((xs[i] - xs[i - j]) % p, p - 2, p)) % p
    # Convert Newton form to monomial basis in O(n^2)
    poly = [dd[n - 1]]
    for i in range(n - 2, -1, -1):
        # poly = poly * (S - xs[i]) + dd[i]
        xi = xs[i]
        nxt = [0] * (len(poly) + 1)
        for k, c in enumerate(poly):
            nxt[k + 1] = (nxt[k + 1] + c) % p
            nxt[k] = (nxt[k] - c * xi) % p
        nxt[0] = (nxt[0] + dd[i]) % p
        poly = nxt
    return poly_trim(poly, p)

def berlekamp_massey_fp(seq, p):
    """Exact shortest linear recurrence length (Hankel rank) over F_p."""
    C = [1]
    B = [1]
    L = 0
    m = 1
    b = 1
    for n in range(len(seq)):
        d = seq[n] % p
        for i in range(1, L + 1):
            d = (d + C[i] * seq[n - i]) % p
        if d == 0:
            m += 1
        else:
            T = list(C)
            coef = (d * pow(b, p - 2, p)) % p
            if len(C) < len(B) + m:
                C.extend([0] * (len(B) + m - len(C)))
            for i in range(len(B)):
                C[i + m] = (C[i + m] - coef * B[i]) % p
            if 2 * L <= n:
                L = n + 1 - L
                B = T
                b = d
                m = 1
            else:
                m += 1
    return L

# ==============================================================================
# Division polynomial & rank-1 elliptic net
# ==============================================================================
def eval_W_rank1_fp(a1, a2, a3, a4, a6, x, y, v, p):
    if v == 0:
        return 0
    if v < 0:
        return (-eval_W_rank1_fp(a1, a2, a3, a4, a6, x, y, -v, p)) % p
    Z = (2 * y + a1 * x + a3) % p
    b2 = (a1 * a1 + 4 * a2) % p
    b4 = (2 * a4 + a1 * a3) % p
    b6 = (a3 * a3 + 4 * a6) % p
    b8 = (a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4) % p
    L = (a1 * x + a3) % p
    N = (pow(x, 3, p) + a2 * x * x + a4 * x + a6) % p
    F = (L * L + 4 * N) % p
    P = {0: 0, 1: 1, 2: 1}
    P[3] = (3 * pow(x, 4, p) + b2 * pow(x, 3, p) + 3 * b4 * x * x + 3 * b6 * x + b8) % p
    P[4] = (2 * pow(x, 6, p) + b2 * pow(x, 5, p) + 5 * b4 * pow(x, 4, p) + 10 * b6 * pow(x, 3, p)
            + 10 * b8 * x * x + (b2 * b8 - b4 * b6) * x + b4 * b8 - b6 * b6) % p
    def getP(j):
        if j in P:
            return P[j]
        if j % 2 == 1:
            k = (j - 1) // 2
            eps = 1 if k % 2 == 0 else 0
            t1 = (pow(F, 2 * eps, p) * getP(k + 2) * pow(getP(k), 3, p)) % p
            t2 = (pow(F, 2 * (1 - eps), p) * getP(k - 1) * pow(getP(k + 1), 3, p)) % p
            P[j] = (t1 - t2) % p
        else:
            k = j // 2
            t1 = (getP(k + 2) * pow(getP(k - 1), 2, p)) % p
            t2 = (getP(k - 2) * pow(getP(k + 1), 2, p)) % p
            P[j] = (getP(k) * (t1 - t2)) % p
        return P[j]
    val = getP(v)
    return (val * Z) % p if v % 2 == 0 else val

def eval_division_poly_fp(a1, a2, a3, a4, a6, x, b, p):
    assert b % 2 == 1
    return eval_W_rank1_fp(a1, a2, a3, a4, a6, x, 0, b, p)

def eval_C_rank1_fp(a1, a2, a3, a4, a6, x, y, b, v, p):
    assert b % 2 == 1 and b >= 1
    if b == 1:
        return 1
    Wv = eval_W_rank1_fp(a1, a2, a3, a4, a6, x, y, v, p)
    if Wv != 0:
        Wbv = eval_W_rank1_fp(a1, a2, a3, a4, a6, x, y, b * v, p)
        return (Wbv * pow(Wv, p - 2, p)) % p
    if v == 0:
        Xv = 1
    else:
        Xv = (-eval_W_rank1_fp(a1, a2, a3, a4, a6, x, y, v + 1, p)
              * eval_W_rank1_fp(a1, a2, a3, a4, a6, x, y, v - 1, p)) % p
    return (b * pow(Xv, (b * b - 1) // 2, p)) % p

# ==============================================================================
# Test 2A: C_{b,1}(S) on E_S (moving x_1, constant x_1, and Legendre family)
# ==============================================================================
def test_2A():
    print("=== Test 2A: deg_S, density & BM rank of C_{b,1}(S) across curve families ===")
    p = 1009
    a1, a2, a3, a4, a6 = 0, 0, 0, 3, 7
    x1 = 2  # on y^2 = x^3 + 3x + 7 over F_1009 (y=358)
    u1 = 3  # u1=2 gave xi1=2==x1; u1=3 gives xi1=253 != x1 so x_1(S) genuinely moves!
    xi1 = (u1 * pow((1 - u1) % p, p - 3, p)) % p
    assert xi1 != x1, f"Degenerate xi1==x1=={x1}!"
    print(f"  Setup: E/F_{p}: y^2=x^3+3x+7, x1={x1}, u1={u1} -> xi1={xi1} != x1")

    families = [
        ("tate.tex E_S (moving x_1)", lambda S: (
            (1 + (a1 - 1) * S) % p, 0, 0, (a4 * S) % p, (S + (a6 - 1) * S * S) % p,
            (xi1 + (x1 - xi1) * S) % p
        )),
        ("tate.tex E_S (FIXED x_1)", lambda S: (
            (1 + (a1 - 1) * S) % p, 0, 0, (a4 * S) % p, (S + (a6 - 1) * S * S) % p,
            x1
        )),
        ("Legendre y^2=x(x-1)(x-S) (FIXED x=5)", lambda S: (
            0, (-1 - S) % p, 0, S % p, 0, 5
        )),
    ]
    for name, fam in families:
        print(f"\nFamily: {name}")
        for b in [3, 5, 7, 9, 11, 13]:
            N_pts = 2 * b * b + 3
            xs = list(range(N_pts))
            ys = [eval_division_poly_fp(*fam(S), b, p) for S in xs]
            poly = poly_interp_newton_fp(xs, ys, p)
            deg = len(poly) - 1
            nnz = sum(1 for c in poly if c != 0)
            bm = berlekamp_massey_fp(poly, p)
            print(f"  b={b:2d}: deg={deg:3d} (deg/b^2={deg/(b*b):.3f}), "
                  f"nnz={nnz:3d}/{deg+1:3d}, BM_rank={bm:3d} (max={(deg+2)//2})")

# ==============================================================================
# Test 2B: Full telescoping gate G(S) — Case 0 (no hit) vs Case 1 (hit)
# ==============================================================================
def test_2B():
    print("\n=== Test 2B: Full gate G(S) on E/F_2003 (M=5) — Case 0 vs Case 1 ===")
    p = 2003
    a1, a2, a3, a4, a6 = 0, 0, 0, 1, 5
    x1, y1, M = 438, 526, 5
    assert (y1 * y1) % p == (x1**3 + a4 * x1 + a6) % p
    assert eval_division_poly_fp(a1, a2, a3, a4, a6, x1, M, p) == 0
    A = [0, 1, 2, 5]
    bs = [A[j+1] - A[j] for j in range(len(A) - 1)]

    def eval_Omega(a1s, a2s, a3s, a4s, a6s, xs, ys, v):
        tot = 0
        p_vals = [pow(eval_W_rank1_fp(a1s, a2s, a3s, a4s, a6s, xs, ys, Ah * v + 1, p), 2, p) for Ah in A]
        for j, bj in enumerate(bs):
            c_term = eval_C_rank1_fp(a1s, a2s, a3s, a4s, a6s, xs, ys, bj, v, p)
            w_sum = eval_W_rank1_fp(a1s, a2s, a3s, a4s, a6s, xs, ys, (A[j+1] + A[j]) * v + 2, p)
            prod_p = 1
            for h in range(len(A)):
                if h != j and h != j + 1:
                    prod_p = (prod_p * p_vals[h]) % p
            tot = (tot + c_term * w_sum * prod_p) % p
        return tot

    u1 = 2
    xi1 = (u1 * pow((1 - u1) % p, p - 3, p)) % p
    assert xi1 != x1, f"Degenerate xi1==x1=={x1}!"
    sq = {}
    for r in range(1, (p + 1) // 2):
        sq[(r * r) % p] = r
    inv2 = (p + 1) // 2

    # Precompute QR S values
    S_data = []
    for S in range(p):
        a1S = (1 + (a1 - 1) * S) % p
        a4S = (a4 * S) % p
        a6S = (S + (a6 - 1) * S * S) % p
        x1S = (xi1 + (x1 - xi1) * S) % p
        LS = (a1S * x1S) % p
        NS = (pow(x1S, 3, p) + a4S * x1S + a6S) % p
        disc = (LS * LS + 4 * NS) % p
        if disc not in sq:
            continue
        Z = sq[disc]
        yp = ((Z - LS) * inv2) % p
        ym = ((-Z - LS) * inv2) % p
        if yp != ym:
            S_data.append((S, a1S, a4S, a6S, x1S, yp, ym))

    def analyze_GS(v_set, label):
        xs_eval, ys_eval = [], []
        for S, a1S, a4S, a6S, x1S, yp, ym in S_data:
            Hp = sum(eval_Omega(a1S, 0, 0, a4S, a6S, x1S, yp, v) for v in v_set) % p
            Hm = sum(eval_Omega(a1S, 0, 0, a4S, a6S, x1S, ym, v) for v in v_set) % p
            num = ((y1 - ym) * Hp + (yp - y1) * Hm) % p
            den = (yp - ym) % p
            xs_eval.append(S)
            ys_eval.append((num * pow(den, p - 2, p)) % p)
        # Interpolate with all points (O(n^2) ~ 0.1s) and verify degree < len(xs_eval) - 5
        # Wait: interpolate on first 800 points, check against remaining ~200!
        n_fit = min(800, len(xs_eval) - 50)
        poly = poly_interp_newton_fp(xs_eval[:n_fit], ys_eval[:n_fit], p)
        deg = len(poly) - 1
        assert deg < n_fit - 2, f"Degree >= {n_fit-2}"
        assert all(poly_eval(poly, xs_eval[k], p) == ys_eval[k] for k in range(n_fit, len(xs_eval)))
        g1 = poly_eval(poly, 1, p)
        nnz = sum(1 for c in poly if c != 0)
        bm = berlekamp_massey_fp(poly, p)
        roots_fp = sum(1 for S in range(p) if poly_eval(poly, S, p) == 0)
        mult_1 = 0
        tmp = list(poly)
        while tmp and poly_eval(tmp, 1, p) == 0:
            tmp = poly_divexact_linear(tmp, 1, p)
            mult_1 += 1
        # Check (S-1) basis density
        shift_c = []
        cur = list(poly)
        while cur:
            val = poly_eval(cur, 1, p)
            shift_c.append(val)
            cur = poly_divexact_linear(poly_sub(cur, [val], p), 1, p) if len(cur) > 1 else []
        nnz_shift = sum(1 for c in shift_c if c != 0)
        print(f"  {label}:")
        print(f"    deg={deg}, G(1)={g1}, mult_at_1={mult_1}, #roots_in_Fp={roots_fp}/{p}")
        print(f"    S-basis nnz={nnz}/{deg+1}, (S-1)-basis nnz={nnz_shift}/{deg+1}, BM_rank={bm} (max={(deg+2)//2})")

    analyze_GS([1, 2, 3], "Case 0 (no hit, v={1,2,3})")
    analyze_GS([2, 3, 4], "Case 0b (no hit, v={2,3,4})")
    analyze_GS([0, 1, 2, 3], "Case 1 (unique hit at v=0, v={0,1,2,3})")
    analyze_GS([0, 2, 3, 4], "Case 1b (unique hit at v=0, v={0,2,3,4})")

# ==============================================================================
# Test 2C: Exact Tate series t(S), target functional phi_u, Hankel rank, and
#          explicit kernel-polynomial proof of the linear query lower bound!
# ==============================================================================
def test_2C():
    print("\n=== Test 2C: Target functional phi_u from actual Tate series t(S) & query lower bound ===")
    p = 1009
    a1, a2, a3, a4, a6 = 0, 0, 0, 3, 7
    K = 60  # test up to order K=60
    L = K + 1

    # Compute A4(t) = -5 S_3(t), A6(t) = -(5 S_3(t) + 7 S_5(t))/12 mod t^L
    # where S_j(t) = sum_{a>=1} a^j t^a / (1 - t^a) = sum_{m>=1} sigma_j(m) t^m
    A4_t = [0] * L
    A6_t = [0] * L
    for m in range(1, L):
        s3 = sum(d**3 for d in range(1, m + 1) if m % d == 0)
        s5 = sum(d**5 for d in range(1, m + 1) if m % d == 0)
        assert (5 * s3 + 7 * s5) % 12 == 0
        A4_t[m] = (-5 * s3) % p
        A6_t[m] = (-((5 * s3 + 7 * s5) // 12)) % p

    # Solve the 5 implicit equations of tate.tex lines 65-71 for gamma, w, r, z, t in F_p[[S]]/(S^L)
    # a_1(S) = 1 + (a1-1)S, a_2(S)=a2*S, a_3(S)=a3*S, a_4(S)=a4*S, a_6(S)=S + (a6-1)S^2
    a1S = [1, (a1 - 1) % p] + [0] * (L - 2)
    a2S = [0, a2 % p] + [0] * (L - 2)
    a3S = [0, a3 % p] + [0] * (L - 2)
    a4S = [0, a4 % p] + [0] * (L - 2)
    a6S = [0, 1, (a6 - 1) % p] + [0] * (L - 3)

    gamma = [1] + [0] * (L - 1)
    w = [0] * L
    r = [0] * L
    z = [0] * L
    t_ser = [0] * L

    def compose_trunc(F, g, deg_lim):
        """F(g(S)) mod S^deg_lim with g[0]=0."""
        res = [0] * deg_lim
        gp = [1] + [0] * (deg_lim - 1)
        for k in range(deg_lim):
            c = F[k]
            if c:
                for i in range(deg_lim):
                    res[i] = (res[i] + c * gp[i]) % p
            if k + 1 < deg_lim:
                gp = poly_mul_trunc(gp, g, deg_lim, p)
        return res

    # Coefficient-by-coefficient recursion using constant unimodular Jacobian (tate.tex lines 74-79)
    # J = [[-1,2,0,0,0],[0,-1,3,0,0],[0,0,1,2,0],[0,0,0,-1,5],[0,0,0,0,1]]
    # Equations f_1..f_5 = 0, so delta = -J^{-1} * residual!
    for j in range(1, L):
        m = j + 1
        # Evaluate residuals at degree j
        # Eq 1: a1 + 2w - gamma = 0
        f1 = (a1S[j] + 2 * w[j] - gamma[j]) % p
        # Eq 2: a2 - w*a1 + 3r - w^2 = 0
        wa1 = poly_mul_trunc(w, a1S, m, p)[j]
        w2 = poly_mul_trunc(w, w, m, p)[j]
        f2 = (a2S[j] - wa1 + 3 * r[j] - w2) % p
        # Eq 3: a3 + r*a1 + 2z = 0
        ra1 = poly_mul_trunc(r, a1S, m, p)[j]
        f3 = (a3S[j] + ra1 + 2 * z[j]) % p
        # Eq 4: a4 - w*a3 + 2r*a2 - (z+rw)a1 + 3r^2 - 2wz - gamma^4 A4(t) = 0
        wa3 = poly_mul_trunc(w, a3S, m, p)[j]
        ra2 = poly_mul_trunc(r, a2S, m, p)[j]
        rw = poly_mul_trunc(r, w, m, p)
        z_rw = [(z[i] + rw[i]) % p for i in range(m)]
        z_rw_a1 = poly_mul_trunc(z_rw, a1S, m, p)[j]
        r2 = poly_mul_trunc(r, r, m, p)[j]
        wz = poly_mul_trunc(w, z, m, p)[j]
        g2 = poly_mul_trunc(gamma, gamma, m, p)
        g4 = poly_mul_trunc(g2, g2, m, p)
        A4tS = compose_trunc(A4_t, t_ser, m)
        g4A4 = poly_mul_trunc(g4, A4tS, m, p)[j]
        f4 = (a4S[j] - wa3 + 2 * ra2 - z_rw_a1 + 3 * r2 - 2 * wz - g4A4) % p
        # Eq 5: a6 + r*a4 + r^2*a2 + r^3 - z*a3 - r*z*a1 - z^2 - gamma^6 A6(t) = 0
        ra4 = poly_mul_trunc(r, a4S, m, p)[j]
        r2_ser = poly_mul_trunc(r, r, m, p)
        r2a2 = poly_mul_trunc(r2_ser, a2S, m, p)[j]
        r3 = poly_mul_trunc(r2_ser, r, m, p)[j]
        za3 = poly_mul_trunc(z, a3S, m, p)[j]
        rz = poly_mul_trunc(r, z, m, p)
        rza1 = poly_mul_trunc(rz, a1S, m, p)[j]
        z2 = poly_mul_trunc(z, z, m, p)[j]
        g6 = poly_mul_trunc(g4, g2, m, p)
        A6tS = compose_trunc(A6_t, t_ser, m)
        g6A6 = poly_mul_trunc(g6, A6tS, m, p)[j]
        f5 = (a6S[j] + ra4 + r2a2 + r3 - za3 - rza1 - z2 - g6A6) % p

        # Solve J * delta = -(f1, f2, f3, f4, f5) by back substitution:
        # 1*dt = -f5
        dt = (-f5) % p
        # -dz + 5*dt = -f4 -> dz = f4 + 5*dt
        dz = (f4 + 5 * dt) % p
        # dr + 2*dz = -f3 -> dr = -f3 - 2*dz
        dr = (-f3 - 2 * dz) % p
        # -dw + 3*dr = -f2 -> dw = f2 + 3*dr
        dw = (f2 + 3 * dr) % p
        # -dgamma + 2*dw = -f1 -> dgamma = f1 + 2*dw
        dg = (f1 + 2 * dw) % p

        t_ser[j] = dt
        z[j] = dz
        r[j] = dr
        w[j] = dw
        gamma[j] = dg

    assert t_ser[0] == 0 and t_ser[1] == (-1) % p
    print(f"  Computed Tate series t(S) mod S^{L} on E_S/F_{p}: first 8 coeffs = {t_ser[:8]}")

    # Compute target functional phi_u = [W(S) * t(S)^u mod S^{K+1}]_{S=1}
    # Take W(S) = 1 (even simplest case!) and also W(S) = (1 + 7S)^5 (generic branch weight)
    for w_label, W_ser in [
        ("W(S) = 1", [1] + [0] * K),
        ("W(S) = (1+7S)^5/(1+3S)", poly_mul_trunc(poly_inv_trunc([1, 3] + [0]*(K-1), L, p), [1, 35, 490, 3430%p, 12005%p, 16807%p] + [0]*(K-5), L, p)),
    ]:
        phi = []
        tp = list(W_ser)
        for u in range(L):
            phi.append(sum(tp) % p)
            tp = poly_mul_trunc(tp, t_ser, L, p)
        bm_phi = berlekamp_massey_fp(phi, p)
        nnz_phi = sum(1 for c in phi if c != 0)
        print(f"  Functional phi_u ({w_label}, K={K}): nnz={nnz_phi}/{L}, BM_rank r_H(phi)={bm_phi} (max={(L+1)//2})")

        # Explicitly verify our Linear Query Lower Bound Theorem!
        # Let N = 3*K (representing deg H_hat < N with tail of length 2*K).
        # Case I: Take ANY M = N - K - 1 distinct nonzero nodes lambda_1..lambda_M.
        # Construct explicit kernel polynomial Z(t) = t^K * prod_{i=1}^M (t - lambda_i) of deg < N!
        N = 3 * K
        M = N - K - 1  # = 2K - 1
        lams = [i + 1 for i in range(M)]
        # Build P(t) = prod (t - lam)
        P = [1]
        for lam in lams:
            nxt = [0] * (len(P) + 1)
            for idx, c in enumerate(P):
                nxt[idx + 1] = (nxt[idx + 1] + c) % p
                nxt[idx] = (nxt[idx] - c * lam) % p
            P = nxt
        Z = [0] * K + P  # deg Z = K + M = N - 1 < N!
        assert len(Z) == N
        # Verify Z(lambda_i) == 0 for ALL i = 1..M!
        assert all(poly_eval(Z, lam, p) == 0 for lam in lams)
        # Verify L_target(Z) = sum_{u=0}^K phi[u] * Z[u] = phi[K] * P[0] != 0!
        L_Z = sum(phi[u] * Z[u] for u in range(L)) % p
        expected_LZ = (phi[K] * P[0]) % p
        assert L_Z == expected_LZ and L_Z != 0
        print(f"    [VERIFIED] Tail adversary (N={N}, M={M}=N-K-1 nodes): Z(lam_i)=0 for all i, yet L_target(Z)={L_Z} != 0!")

        # Case II: Even with ZERO tail (N = K + 1, deg H_hat <= K), take M = bm_phi - 1 nodes!
        # Verify v_target = phi is NOT in rowspan of Vandermonde V_M (by finding kernel Z of deg <= K)!
        M2 = bm_phi - 1
        lams2 = [i + 1 for i in range(M2)]
        # Build M2 x (K+1) Vandermonde matrix and check if phi is in its rowspan via Gaussian elimination
        # Equivalently, check that there exists Z of deg <= K with Z(lam_i) = 0 and <phi, Z> != 0!
        P2 = [1]
        for lam in lams2:
            nxt = [0] * (len(P2) + 1)
            for idx, c in enumerate(P2):
                nxt[idx + 1] = (nxt[idx + 1] + c) % p
                nxt[idx] = (nxt[idx] - c * lam) % p
            P2 = nxt
        # Shifts t^j * P2(t) for 0 <= j <= K - M2 all vanish at lams2; at least one must have <phi, t^j P2> != 0!
        nonzero_shift = None
        for j in range(K - M2 + 1):
            val = sum(phi[j + r] * P2[r] for r in range(len(P2))) % p
            if val != 0:
                nonzero_shift = (j, val)
                break
        assert nonzero_shift is not None
        print(f"    [VERIFIED] Zero-tail adversary (N=K+1={L}, M={M2}=r_H-1 nodes): "
              f"Z=t^{nonzero_shift[0]}*prod(t-lam_i) vanishes at all nodes, yet L_target(Z)={nonzero_shift[1]} != 0!")

if __name__ == "__main__":
    t0 = time.time()
    test_2A()
    test_2B()
    test_2C()
    print(f"\nCompleted all Test 2 checks in {time.time()-t0:.2f}s.")
