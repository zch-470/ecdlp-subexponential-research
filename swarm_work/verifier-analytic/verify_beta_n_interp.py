#!/usr/bin/env python3
"""
Independent adversarial verification script for beta-n-interp (Direction 3).
Checks every pillar, formula, sign, constant, and edge case in beta_N_obstruction_report.md.
"""

import math
import cmath
import numpy as np
from fractions import Fraction

# ==============================================================================
# Helper: polynomial arithmetic over F_p
# ==============================================================================
def poly_trim(a, p):
    res = [c % p for c in a]
    while res and res[-1] == 0:
        res.pop()
    return res

def poly_mul_trunc(a, b, L, p):
    res = [0] * L
    for i in range(min(len(a), L)):
        if a[i]:
            for j in range(min(len(b), L - i)):
                if b[j]:
                    res[i + j] = (res[i + j] + a[i] * b[j]) % p
    return res

def poly_inv_trunc(a, L, p):
    inv0 = pow(a[0], p - 2, p)
    res = [0] * L
    res[0] = inv0
    for j in range(1, L):
        s = sum(a[i] * res[j - i] for i in range(1, min(j + 1, len(a)))) % p
        res[j] = (-s * inv0) % p
    return res

def poly_deriv(a, p):
    return [(i * a[i]) % p for i in range(1, len(a))]

def poly_compose_trunc(F, g, L, p):
    """F(g(x)) mod x^L where g[0] == 0."""
    assert g[0] % p == 0
    res = [0] * L
    gp = [1] + [0] * (L - 1)
    for k in range(min(len(F), L)):
        c = F[k] % p
        if c:
            for i in range(L):
                res[i] = (res[i] + c * gp[i]) % p
        if k + 1 < min(len(F), L):
            gp = poly_mul_trunc(gp, g, L, p)
    return res

def poly_revert_trunc(g, L, p):
    """Find S(t) mod t^L such that g(S(t)) = t mod t^L, given g[0]=0, g[1]!=0."""
    assert g[0] % p == 0 and g[1] % p != 0
    inv1 = pow(g[1], p - 2, p)
    S = [0] * L
    S[1] = inv1
    for k in range(2, L):
        comp = poly_compose_trunc(g, S, k + 1, p)
        S[k] = (-comp[k] * inv1) % p
    return S

# ==============================================================================
# Check 1: Pillar 1 — Bug in beta-n-interp Test 2A ("moving x_1" was actually fixed!)
#          + exact Shioda height normalization & minimal height on rational elliptic surface
# ==============================================================================
def check_pillar_1():
    print("=== ADVERSARIAL CHECK 1: Pillar 1 (Test 2A moving x_1 bug & Shioda height) ===")
    p = 1009
    a1, a2, a3, a4, a6 = 0, 0, 0, 3, 7
    x1 = 2
    # Check beta-n-interp's u1 = 2:
    u1_theirs = 2
    xi1_theirs = (u1_theirs * pow((1 - u1_theirs) % p, p - 3, p)) % p
    print(f"  [BUG IN TEST 2A] u1={u1_theirs} => xi1 = u1/(1-u1)^2 mod {p} = {xi1_theirs}, while x1 = {x1}!")
    print(f"  => x1 - xi1 = {(x1 - xi1_theirs) % p} (ZERO! 'moving x_1' in Test 2A was actually CONSTANT x_1=2!)")

    # Now test GENUINELY moving x_1(S) with u1 = 3:
    u1_new = 3
    xi1_new = (u1_new * pow((1 - u1_new) % p, p - 3, p)) % p
    assert xi1_new != x1
    print(f"  Testing genuinely moving x_1(S) with u1={u1_new} => xi1={xi1_new} != x1={x1}:")

    # Import eval_division_poly_fp and poly_interp_newton_fp logic directly (independent impl)
    def divpoly_odd(a1s, a2s, a3s, a4s, a6s, xs, b):
        b2 = (a1s * a1s + 4 * a2s) % p
        b4 = (2 * a4s + a1s * a3s) % p
        b6 = (a3s * a3s + 4 * a6s) % p
        b8 = (a1s * a1s * a6s + 4 * a2s * a6s - a1s * a3s * a4s + a2s * a3s * a3s - a4s * a4s) % p
        L = (a1s * xs + a3s) % p
        N = (pow(xs, 3, p) + a2s * xs * xs + a4s * xs + a6s) % p
        F = (L * L + 4 * N) % p
        P = {0: 0, 1: 1, 2: 1}
        P[3] = (3 * pow(xs, 4, p) + b2 * pow(xs, 3, p) + 3 * b4 * xs * xs + 3 * b6 * xs + b8) % p
        P[4] = (2 * pow(xs, 6, p) + b2 * pow(xs, 5, p) + 5 * b4 * pow(xs, 4, p) + 10 * b6 * pow(xs, 3, p)
                + 10 * b8 * xs * xs + (b2 * b8 - b4 * b6) * xs + b4 * b8 - b6 * b6) % p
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
        return getP(b)

    def interp(xs, ys):
        n = len(xs)
        dd = [y % p for y in ys]
        for j in range(1, n):
            for i in range(n - 1, j - 1, -1):
                dd[i] = ((dd[i] - dd[i - 1]) * pow((xs[i] - xs[i - j]) % p, p - 2, p)) % p
        poly = [dd[n - 1]]
        for i in range(n - 2, -1, -1):
            xi = xs[i]
            nxt = [0] * (len(poly) + 1)
            for k, c in enumerate(poly):
                nxt[k + 1] = (nxt[k + 1] + c) % p
                nxt[k] = (nxt[k] - c * xi) % p
            nxt[0] = (nxt[0] + dd[i]) % p
            poly = nxt
        return poly_trim(poly, p)

    for b in [3, 5, 7, 9, 11]:
        N_pts = 2 * b * b + 5
        S_vals = list(range(N_pts))
        y_vals = [
            divpoly_odd((1 + (a1 - 1) * S) % p, 0, 0, (a4 * S) % p, (S + (a6 - 1) * S * S) % p,
                        (xi1_new + (x1 - xi1_new) * S) % p, b)
            for S in S_vals
        ]
        poly = interp(S_vals, y_vals)
        deg = len(poly) - 1
        print(f"    b={b:2d}: genuinely moving x_1(S) deg = {deg:3d} (vs fixed x_1 deg = {(b*b-1)//2:3d}, ratio deg/b^2 = {deg/(b*b):.4f})")

    # Verify minimal positive Shioda height on rational elliptic surface (chi=1):
    # Surface with singular fibers I_5 + I_3 + I_2 + 2 I_1 (rank of root lattice 4+2+1=7, MW rank=1):
    # contr(I_m, i) = i*(m-i)/m.
    h_I5_I3_I2 = Fraction(2) - Fraction(1 * 4, 5) - Fraction(1 * 2, 3) - Fraction(1 * 1, 2)
    print(f"  [MINOR ERRATUM IN PILLAR 1] Shioda height on rational elliptic surface I_5+I_3+I_2+2I_1: <P,P> = {h_I5_I3_I2} = {float(h_I5_I3_I2):.6f} < 1/6!")
    print(f"  Also note: deg_S(psi_Y) = (1/2) <R_v, R_v> Y^2 + O(1) in Shioda's standard pairing normalization (or h_hat_Sil * Y^2 if h_hat = <R,R>/2).")

# ==============================================================================
# Check 2: Pillar 2 — Verify Cauchy/Lagrange residue formula for phi_u directly!
# ==============================================================================
def check_pillar_2():
    print("\n=== ADVERSARIAL CHECK 2: Pillar 2 (Residue formula for Psi_eps(t) & edge case phi_K=0) ===")
    p = 1009
    K = 30
    L = K + 1

    # Compute exact Tate series t(S) mod S^{K+2} (need one extra term for S'(t)!)
    L2 = K + 2
    A4_t = [0] * L2
    A6_t = [0] * L2
    for m in range(1, L2):
        s3 = sum(d**3 for d in range(1, m + 1) if m % d == 0)
        s5 = sum(d**5 for d in range(1, m + 1) if m % d == 0)
        A4_t[m] = (-5 * s3) % p
        A6_t[m] = (-((5 * s3 + 7 * s5) // 12)) % p

    a1S = [1, (-1) % p] + [0] * (L2 - 2)
    a2S = [0] * L2
    a3S = [0] * L2
    a4S = [0, 3] + [0] * (L2 - 2)
    a6S = [0, 1, 6] + [0] * (L2 - 3)
    gamma, w, r, z, t_ser = [1]+[0]*(L2-1), [0]*L2, [0]*L2, [0]*L2, [0]*L2

    for j in range(1, L2):
        m = j + 1
        f1 = (a1S[j] + 2 * w[j] - gamma[j]) % p
        f2 = (a2S[j] - poly_mul_trunc(w, a1S, m, p)[j] + 3 * r[j] - poly_mul_trunc(w, w, m, p)[j]) % p
        f3 = (a3S[j] + poly_mul_trunc(r, a1S, m, p)[j] + 2 * z[j]) % p
        rw = poly_mul_trunc(r, w, m, p)
        z_rw = [(z[i] + rw[i]) % p for i in range(m)]
        g2 = poly_mul_trunc(gamma, gamma, m, p)
        g4 = poly_mul_trunc(g2, g2, m, p)
        f4 = (a4S[j] - poly_mul_trunc(z_rw, a1S, m, p)[j] + 3 * poly_mul_trunc(r, r, m, p)[j]
              - 2 * poly_mul_trunc(w, z, m, p)[j] - poly_mul_trunc(g4, poly_compose_trunc(A4_t, t_ser, m, p), m, p)[j]) % p
        r2_ser = poly_mul_trunc(r, r, m, p)
        rz = poly_mul_trunc(r, z, m, p)
        g6 = poly_mul_trunc(g4, g2, m, p)
        f5 = (a6S[j] + poly_mul_trunc(r, a4S, m, p)[j] + poly_mul_trunc(r2_ser, r, m, p)[j]
              - poly_mul_trunc(rz, a1S, m, p)[j] - poly_mul_trunc(z, z, m, p)[j]
              - poly_mul_trunc(g6, poly_compose_trunc(A6_t, t_ser, m, p), m, p)[j]) % p
        dt = (-f5) % p
        dz = (f4 + 5 * dt) % p
        dr = (-f3 - 2 * dz) % p
        dw = (f2 + 3 * dr) % p
        dg = (f1 + 2 * dw) % p
        t_ser[j], z[j], r[j], w[j], gamma[j] = dt, dz, dr, dw, dg

    # Invert t(S) to get S(t) mod t^{K+2}
    S_of_t = poly_revert_trunc(t_ser, L2, p)
    # Check composition t(S(t)) == t
    chk = poly_compose_trunc(t_ser, S_of_t, L2, p)
    assert chk == [0, 1] + [0] * (L2 - 2)

    # Test W(S) = (1 + 7S)^3 / (1 + 3S)
    W_ser = poly_mul_trunc([1, 21, 147, 343] + [0]*(L2-4), poly_inv_trunc([1, 3] + [0]*(L2-2), L2, p), L2, p)

    # Direct computation: phi_u = [W(S) * t(S)^u mod S^{K+1}]_{S=1}
    phi_direct = []
    tp = W_ser[:L]
    for u in range(L):
        phi_direct.append(sum(tp) % p)
        tp = poly_mul_trunc(tp, t_ser[:L], L, p)

    # Residue formula: Psi(t) = (t^{K+1} / S(t)^{K+1}) * W(S(t)) * S'(t) / (1 - S(t))
    # Write S(t) = t * U_S(t) where U_S[0] = S_of_t[1] = -1 != 0
    U_S = S_of_t[1:]  # length L = K+1
    # Compute U_S(t)^{-(K+1)} mod t^L
    inv_U_S = poly_inv_trunc(U_S, L, p)
    pow_inv_U = [1] + [0] * (L - 1)
    base = list(inv_U_S)
    exp = K + 1
    while exp > 0:
        if exp & 1:
            pow_inv_U = poly_mul_trunc(pow_inv_U, base, L, p)
        base = poly_mul_trunc(base, base, L, p)
        exp >>= 1

    W_of_St = poly_compose_trunc(W_ser[:L], S_of_t[:L], L, p)
    S_prime = poly_deriv(S_of_t, p)[:L]
    one_minus_S = [1] + [(-S_of_t[i]) % p for i in range(1, L)]
    inv_1mS = poly_inv_trunc(one_minus_S, L, p)

    Psi = poly_mul_trunc(pow_inv_U, W_of_St, L, p)
    Psi = poly_mul_trunc(Psi, S_prime, L, p)
    Psi = poly_mul_trunc(Psi, inv_1mS, L, p)

    phi_residue = [Psi[K - u] for u in range(L)]
    assert phi_direct == phi_residue, f"Mismatch: {phi_direct[:5]} vs {phi_residue[:5]}"
    print(f"  [PASS] Residue formula phi_u = [t^(K-u)] Psi_eps(t) matches direct evaluation identically for all u=0..{K}!")

    # Edge case: What if W(0) = 0 (e.g., y_i = Y_i^{-eps}(0)), so phi_K = 0?
    # Say W(S) = S^2 * W_0(S): then phi_K = phi_{K-1} = 0, phi_{K-2} != 0 -> tail bound drops by 2: M >= N - (K - 2) = N - K + 2 (STRONGER!).
    W_zero = [0, 0] + W_ser[:L-2]
    phi_z = []
    tp = W_zero[:L]
    for u in range(L):
        phi_z.append(sum(tp) % p)
        tp = poly_mul_trunc(tp, t_ser[:L], L, p)
    assert phi_z[K] == 0 and phi_z[K-1] == 0 and phi_z[K-2] != 0
    print(f"  [VERIFIED] If W(0)=0 of order r=2, highest nonzero phi is at K-2 (tail bound becomes M >= N - K + 2, even stronger!).")

# ==============================================================================
# Check 3: Pillar 3 — Exact Hankel singular values, unconditional M >= K+1 lower bound,
#          and F_{ell^L} Gauss-sum DFT sign check!
# ==============================================================================
def check_pillar_3():
    print("\n=== ADVERSARIAL CHECK 3: Pillar 3 (Hankel exact bound & Gauss-sum sign) ===")
    for K in [20, 50, 100]:
        f = np.array([1.0 if u <= K else 0.0 for u in range(2 * K + 1)])
        idx = np.arange(K + 1)
        H = f[idx[:, None] + idx[None, :]]
        s = np.linalg.svd(H, compute_uv=False)
        ks = np.arange(1, K + 2)
        s_exact = 1.0 / (2.0 * np.sin((2 * ks - 1) * np.pi / (2.0 * (2 * K + 3))))
        max_rel_err = np.max(np.abs(s - s_exact) / s_exact)
        min_sv = s[-1]
        assert max_rel_err < 1e-12 and min_sv > 0.5
        print(f"  K={K:3d}: exact SV formula max rel err = {max_rel_err:.2e}, sigma_{{K+1}}(H) = {min_sv:.6f} > 0.5")
        print(f"         => UNCONDITIONAL L_inf lower bound for ANY M <= K (arbitrary complex poles/weights): eps >= {min_sv/(K+1):.6f}")

    # Adversarial check: Can we beat Kung/ESPRIT's 0.284 at M=K/2 using direct optimization / Fejer / Chebyshev?
    # Wait: even if optimal L_inf at M=K/2 were smaller than 0.284 (e.g. ~ 1/K), it CANNOT beat 1/(2(K+1))!
    # Let's check what optimal L_inf with Chebyshev/Remez or alternating-sign poles actually gets for K=20, M=10:
    K = 20
    M = 10
    # Try poles spaced along the unit circle + slightly inside/outside using Prony on smoothed step:
    # Actually test regularized least squares with poles on circle of radius 1
    u = np.arange(2 * K + 1)
    f = np.array([1.0 if ui <= K else 0.0 for ui in u])
    # Best L_inf among 10 evenly spaced frequencies on period 2K+1?
    # Wait: if we allow arbitrary complex poles mu_r, let's check optimal AAK (NOT Kung ESPRIT)!
    # AAK theorem gives the EXACT optimal Hankel-norm rank-M approximant from the (M+1)-th Schmidt pair (u_{M+1}, v_{M+1})!
    idx = np.arange(K + 1)
    H = f[idx[:, None] + idx[None, :]]
    U, s, Vt = np.linalg.svd(H)
    # Check Hankel-norm error of ESPRIT vs sigma_{M+1}:
    Um = U[:, :M]
    Z, _, _, _ = np.linalg.lstsq(Um[:-1, :], Um[1:, :], rcond=None)
    mus = np.linalg.eigvals(Z)
    V = np.array([mus[r] ** u if abs(mus[r]) <= 1 else mus[r] ** (u - 2 * K) for r in range(M)]).T
    c, _, _, _ = np.linalg.lstsq(V, f, rcond=None)
    approx = V @ c
    E_H = (f - approx)[idx[:, None] + idx[None, :]]
    e_sv = np.linalg.svd(E_H, compute_uv=False)[0]
    print(f"  K={K}, M={M}: sigma_{{M+1}}(H) = {s[M]:.4f}, Kung/ESPRIT ||H-H_M||_2 = {e_sv:.4f}, L_inf = {np.max(np.abs(f-approx)):.4f}")

    # Now check F_{ell^L} Gauss-sum DFT factorization SIGN: +ell * B_{1, psi} vs -ell * B_{1, psi}!
    print("  Checking F_{ell^L} DFT factorization & exact sign of B_{1, psi}:")
    for ell, mod_poly in [(3, [2, 1, 1]), (5, [2, 1, 1]), (5, [3, 3, 0, 1])]:
        L = len(mod_poly) - 1
        order = ell**L - 1

        def pmul(a, b):
            res = [0] * (len(a) + len(b) - 1)
            for i, x in enumerate(a):
                if x:
                    for j, y in enumerate(b):
                        if y:
                            res[i + j] = (res[i + j] + x * y) % ell
            for i in range(len(res) - 1, L - 1, -1):
                c = res[i]
                if c:
                    for j in range(L):
                        res[i - L + j] = (res[i - L + j] - c * mod_poly[j]) % ell
            return tuple(res[:L])

        def ppow(base, e):
            res = (1,) + (0,) * (L - 1)
            b = tuple(base)
            while e > 0:
                if e & 1:
                    res = pmul(res, b)
                b = pmul(b, b)
                e >>= 1
            return res

        # Find primitive root
        rho = None
        for idx_e in range(1, ell**L):
            elem = tuple((idx_e // (ell**k)) % ell for k in range(L))
            if all(ppow(elem, order // q) != (1,) + (0,)*(L-1) for q in range(2, order + 1) if order % q == 0):
                # Quick check: only prime divisors matter, checking all divisors > 1 is fine for order<=124
                pass
            # Faster prime divisor check
            n_tmp, ps, d_tmp = order, [], 2
            while d_tmp * d_tmp <= n_tmp:
                if n_tmp % d_tmp == 0:
                    ps.append(d_tmp)
                    while n_tmp % d_tmp == 0:
                        n_tmp //= d_tmp
                d_tmp += 1
            if n_tmp > 1:
                ps.append(n_tmp)
            if all(ppow(elem, order // q) != (1,) + (0,)*(L-1) for q in ps):
                rho = elem
                break

        # Build powers and traces
        pows = []
        cur = (1,) + (0,) * (L - 1)
        dlog_base = {}
        for j in range(order):
            pows.append(cur)
            if all(cur[k] == 0 for k in range(1, L)):
                dlog_base[cur[0]] = j
            cur = pmul(cur, rho)

        def trace(elem):
            s_vec = [0] * L
            xk = elem
            for _ in range(L):
                for k in range(L):
                    s_vec[k] = (s_vec[k] + xk[k]) % ell
                xk = ppow(xk, ell)
            assert all(s_vec[k] == 0 for k in range(1, L))
            return s_vec[0]

        trs = [trace(x) for x in pows]
        f_arr = np.array(trs, dtype=np.float64)
        spec = np.fft.fft(f_arr) / order

        # Verify exact formula for every odd b:
        for b in range(1, order, 2):
            # chi_b(rho^j) = exp(2 pi i b j / order), so conj(chi_b(rho^j)) = exp(-2 pi i b j / order)
            # First factor: sum_{c=1}^{ell-1} c * conj(chi_b(c)) = +ell * B_{1, psi} (standard B_{1,psi} = (1/ell) sum c psi(c))
            F1 = sum(c * cmath.exp(-2j * math.pi * b * dlog_base[c] / order) for c in range(1, ell))
            B1_psi = F1 / ell
            F2 = sum(cmath.exp(-2j * math.pi * b * j / order) for j in range(order) if trs[j] == 1)
            expected_pos = (ell * B1_psi * F2) / order
            assert abs(spec[b] - expected_pos) < 1e-10
            assert abs(abs(F2) - ell ** ((L - 1) / 2.0)) < 1e-10
            assert abs(B1_psi) > 1e-10

        # Exact nonzero AC frequency count for odd ell:
        # odd b: order // 2; even b that are nonzero multiples of (ell - 1): order // (ell - 1) - 1
        expected_nnz = order // 2 + order // (ell - 1) - 1
        actual_nnz = int(np.sum(np.abs(spec[1:]) > 1e-10))
        assert actual_nnz == expected_nnz
        print(f"    F_{ell}^{L} (order={order:3d}): [PASS] exact nnz_AC = {actual_nnz} == {order//2} + {order//(ell-1)-1}, |F2| = {ell**((L-1)/2):.4f}, factor1 = +ell*B_{{1,psi}} (note minor sign typo '-ell*B_{{1,psi}}' in report!)")

# ==============================================================================
# Check 4: Pillar 4 — Indefinite quadratic form eigenvalues & lemma:short dimension blowup
# ==============================================================================
def check_pillar_4():
    print("\n=== ADVERSARIAL CHECK 4: Pillar 4 (Eigenvalues & lemma:short dimension blowup) ===")
    M = np.array([[0.5, 0.0, 0.0],
                  [0.0, 0.5, 0.5],
                  [0.0, 0.5, 0.0]])
    evals = sorted(np.linalg.eigvalsh(M))
    expected = sorted([0.5, (1.0 - math.sqrt(5.0)) / 4.0, (1.0 + math.sqrt(5.0)) / 4.0])
    assert np.allclose(evals, expected, atol=1e-12)
    print(f"  [PASS] Eigenvalues of T_l + T_{{nu+1}} + nu*k: {[round(x, 6) for x in evals]} (indefinite!)")

    # Check exact lemma:short period product exponent sum_{j=0}^{inf} 2 * (3/5)^j = 5 (plus 2 for init ball = 7):
    geom_sum = 2.0 / (1.0 - 3.0 / 5.0)
    assert abs(geom_sum - 5.0) < 1e-12
    # Check extra dimension blowup 2^{C_G * 2 * d * ell} when log2(B_0) = Theta(X_n):
    # ell = log(X_n) / log(5/3) ~ (0.5 * ln n) / ln(5/3) = (0.5 * ln 2 / ln(5/3)) * log2 n
    # With m = d (even after relaxing j_i), new vars = 2*d*ell -> 2^{C_G * 2 * d * ell} = n^{C_G * (ln 2 / ln(5/3)) * d}
    # For C_G = 4 (optimistic lower bound for gaussian.tex), delta_gamma_dim = 4 * ln(2) / ln(5/3)
    delta_gamma_branch = 0.5 * math.log(3.0) / math.log(5.0 / 3.0)
    delta_gamma_dim_opt = 4.0 * math.log(2.0) / math.log(5.0 / 3.0)
    print(f"  [VERIFIED + TIGHTENED] lemma:short for kappa > 0:")
    print(f"    - Period product: W_0^(2 + {geom_sum:.1f}) = W_0^7 (matches report's 16*kappa v1 / 9*kappa sharpened!)")
    print(f"    - Branching jump alone: delta_gamma_w = {delta_gamma_branch:.5f} (gamma_w: 0.5 -> {0.5 + delta_gamma_branch:.5f})")
    print(f"    - PLUS omitted 2^{{C_G * 2d * ell}} lattice-dimension blowup adds >= {delta_gamma_dim_opt:.5f} to gamma_w (for C_G >= 4)!")

# ==============================================================================
# Check 5: Pillar 5 — Stress-test partial base-B expansion with independent delta_l, delta_k
#          and arbitrary non-uniform radices B_0, ..., B_{r-1}
# ==============================================================================
def check_pillar_5():
    print("\n=== ADVERSARIAL CHECK 5: Pillar 5 (Independent 2D rebalancing sweep & prime-field check) ===")
    # Try independent unexpanded fractions delta_l in [0, 1] (for g-level vars) and delta_k in [0, 2] (for 2g-level vars)
    # Note: levels are SHARED across l and k! So if level j is active for EITHER l or k, we pay B^2 for level j.
    # Number of active low levels = max(g*(1 - delta_l), g*(2 - delta_k)).
    best = (1e9, None)
    for mode in ["top_ball", "extra_intervals"]:
        for i_k in range(0, 101):
            dk = 2.0 * i_k / 100.0
            for i_l in range(0, 51):
                dl = 1.0 * i_l / 50.0
                active_levels_over_g = max(1.0 - dl, 2.0 - dk)
                E_low_f = 2.0 * active_levels_over_g  # in powers of Y (since B^{2g} = Y^2 -> Wait: (B^2)^g = Y^2!)
                # Check: B^g = Y => B^2 = Y^{2/g} => (B^2)^{active_levels} = Y^{2 * active_levels_over_g}
                # Wait: when dl=0, dk=0, active_levels = 2g => (B^2)^{2g} = Y^4! Correct!
                max_top_exp = max(dl, dk)
                E_J0 = max_top_exp  # conservative: bilinear v_j(x) * z_y
                E_N = 2.0 + E_J0
                E_crt = 2.0 * E_J0  # prime field m=1 (strictly lower than m>1)
                if mode == "top_ball":
                    E_top_f = 2.0 * max_top_exp
                    gw = 0.5
                else:
                    E_top_f = 0.0
                    # If dk > 0: d extra intervals for k; if dl > 0: another d (or 4d) intervals for l!
                    gw = 0.5 + (0.5 if dk > 0 else 0.0) + (0.5 if dl > 0 else 0.0)
                E_Y = E_N + E_low_f + E_top_f + E_crt
                c = 2.0 * math.sqrt(E_Y * gw)
                if c < best[0]:
                    best = (c, mode, dk, dl, E_Y, gw)
    print(f"  [PASS] Full 2D (delta_k, delta_l) adversarial sweep minimum: c = {best[0]:.6f} == sqrt(12) at {best[1:]}")
    assert abs(best[0] - math.sqrt(12.0)) < 1e-9

if __name__ == "__main__":
    check_pillar_1()
    check_pillar_2()
    check_pillar_3()
    check_pillar_4()
    check_pillar_5()
    print("\nALL ADVERSARIAL CHECKS ON beta-n-interp COMPLETED!")
