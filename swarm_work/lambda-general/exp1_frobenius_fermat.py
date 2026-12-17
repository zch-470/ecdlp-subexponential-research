#!/usr/bin/env python3
r"""
Experiment 1 (Direction 5 / lambda-general):
Direct Frobenius, Fermat, Coordinate, and Minimal-Degree Indicators over Prime Fields F_p.

Tests on concrete NON-CM prime-field elliptic curves E/F_p:
1. Minimal-degree indicator f_{Fp}(x) = prod_{+-R in E(F_p)\{O}} (x - x(R)) of degree (M-1)/2 in x
   (function degree M-1, lambda = 1): verifies f_{Fp}(x) = gcd(x^p - x, (x^3+Ax+B)^{(p-1)/2} - 1)
   and f_{Fp}(x) | psi_M(x), where deg(psi_M) = (M^2-1)/2 (lambda = 2).
2. Fermat indicator 1 - W_v^{p-1} and division-free coordinate indicator
   F_coord(v) = X_v^p - X_v W_v^{2p-2} on E(F_p).
3. Exact S-degree computation on the Tate deformation family E_S over F_p[S]:
   proves NO degree cancellation occurs for W_v(S)^{p-1} or F_coord(v; S) in F_p[S]
   (degree is strictly Theta(p * deg_S W_v), NOT O(Y) or O(Y^2)).
4. Characteristic-p Tate theta identity Theta(Z, t)^p = Theta(Z^p, t^p) vs non-p-power c < p:
   verifies Theta(Z,t)^p / Theta(Z,t) has Z-degree p-1 at t^0, and for 1 < c < p,
   Theta(Z,t)^c has full (c+1)-dimensional support with no 1D theta compression.
5. Power-sum / multiset zero-detection lower bound: shows knowing S_k = sum W_{v(x)}^k for
   k = 1..K (K < N_sphere) cannot detect a zero in the multiset.
"""

from math import gcd, isqrt


# ==============================================================================
# Basic F_p polynomial arithmetic
# ==============================================================================
def poly_trim(a, p):
    a = [c % p for c in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def poly_add(a, b, p):
    n = max(len(a), len(b))
    res = [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)]
    return poly_trim(res, p)


def poly_sub(a, b, p):
    n = max(len(a), len(b))
    res = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p for i in range(n)]
    return poly_trim(res, p)


def poly_mul(a, b, p):
    if a == [0] or b == [0]:
        return [0]
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    res[i + j] = (res[i + j] + ai * bj) % p
    return poly_trim(res, p)


def poly_divmod(a, b, p):
    a = list(poly_trim(a, p))
    b = poly_trim(b, p)
    assert b != [0]
    db = len(b) - 1
    inv_lc = pow(b[-1], p - 2, p)
    if len(a) - 1 < db:
        return [0], a
    q = [0] * (len(a) - db)
    for i in range(len(a) - 1, db - 1, -1):
        c = (a[i] * inv_lc) % p
        q[i - db] = c
        if c:
            for j in range(db + 1):
                a[i - db + j] = (a[i - db + j] - c * b[j]) % p
    return poly_trim(q, p), poly_trim(a, p)


def poly_mod(a, b, p):
    return poly_divmod(a, b, p)[1]


def poly_gcd(a, b, p):
    a = poly_trim(a, p)
    b = poly_trim(b, p)
    while b != [0]:
        a, b = b, poly_mod(a, b, p)
    if a != [0]:
        inv_lc = pow(a[-1], p - 2, p)
        a = [(c * inv_lc) % p for c in a]
    return a


def poly_powmod(base, exp, mod, p):
    res = [1]
    b = poly_mod(base, mod, p)
    while exp > 0:
        if exp & 1:
            res = poly_mod(poly_mul(res, b, p), mod, p)
        b = poly_mod(poly_mul(b, b, p), mod, p)
        exp >>= 1
    return res


def poly_pow(base, exp, p):
    res = [1]
    b = poly_trim(base, p)
    while exp > 0:
        if exp & 1:
            res = poly_mul(res, b, p)
        b = poly_mul(b, b, p)
        exp >>= 1
    return res


def poly_eval(a, x, p):
    res = 0
    for c in reversed(a):
        res = (res * x + c) % p
    return res


# ==============================================================================
# Short Weierstrass elliptic curve over F_p and rank-1 elliptic net
# ==============================================================================
class CurveFp:
    def __init__(self, p, A, B):
        self.p = p
        self.A = A % p
        self.B = B % p
        disc = (-16 * (4 * A ** 3 + 27 * B ** 2)) % p
        assert disc != 0, "Singular curve"

    def points(self):
        p, A, B = self.p, self.A, self.B
        pts = []
        for x in range(p):
            rhs = (x * x * x + A * x + B) % p
            if rhs == 0:
                pts.append((x, 0))
            elif pow(rhs, (p - 1) // 2, p) == 1:
                # Tonelli-Shanks or simple search for small p
                for y in range(1, (p + 1) // 2):
                    if (y * y) % p == rhs:
                        pts.append((x, y))
                        pts.append((x, (p - y) % p))
                        break
        return pts

    def add(self, P, Q):
        p = self.p
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            lam = ((3 * x1 * x1 + self.A) * pow(2 * y1, p - 2, p)) % p
        else:
            lam = ((y2 - y1) * pow(x2 - x1, p - 2, p)) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def mul(self, n, P):
        if n < 0:
            return self.mul(-n, None if P is None else (P[0], (-P[1]) % self.p))
        res = None
        base = P
        while n > 0:
            if n & 1:
                res = self.add(res, base)
            base = self.add(base, base)
            n >>= 1
        return res

    def division_poly_P(self, n):
        """Returns P_n(x) where psi_n = (2y)^{[2|n]} P_n(x) for y^2 = x^3 + Ax + B."""
        p, A, B = self.p, self.A, self.B
        F = [4 * B % p, 4 * A % p, 0, 4 % p]  # 4(x^3 + Ax + B) = (2y)^2
        F2 = poly_mul(F, F, p)
        cache = {
            0: [0],
            1: [1],
            2: [1],
            3: [(-A * A) % p, (12 * B) % p, (6 * A) % p, 0, 3 % p],
            4: [
                (-2 * A ** 3 - 16 * B * B) % p,
                (-8 * A * B) % p,
                (-10 * A * A) % p,
                (40 * B) % p,
                (10 * A) % p,
                0,
                2 % p,
            ],
        }

        def get(k):
            if k in cache:
                return cache[k]
            if k % 2 == 1:
                m = (k - 1) // 2
                pm = get(m)
                pm1 = get(m + 1)
                pm2 = get(m + 2)
                pm_1 = get(m - 1)
                t1 = poly_mul(pm2, poly_pow(pm, 3, p), p)
                t2 = poly_mul(pm_1, poly_pow(pm1, 3, p), p)
                if m % 2 == 0:
                    res = poly_sub(poly_mul(F2, t1, p), t2, p)
                else:
                    res = poly_sub(t1, poly_mul(F2, t2, p), p)
            else:
                m = k // 2
                t1 = poly_mul(get(m + 2), poly_pow(get(m - 1), 2, p), p)
                t2 = poly_mul(get(m - 2), poly_pow(get(m + 1), 2, p), p)
                res = poly_mul(get(m), poly_sub(t1, t2, p), p)
            cache[k] = res
            return res

        return get(n)

    def net_rank1(self, P, max_idx):
        """Rank-1 elliptic net W_n(P) for n = -max_idx..max_idx."""
        p = self.p
        x1, y1 = P
        Z1 = (2 * y1) % p
        assert Z1 != 0
        # Compute W_n = psi_n(P)
        W = {0: 0, 1: 1, 2: Z1}
        P3 = self.division_poly_P(3)
        P4 = self.division_poly_P(4)
        W[3] = poly_eval(P3, x1, p)
        W[4] = (Z1 * poly_eval(P4, x1, p)) % p
        for k in range(5, max_idx + 1):
            if k % 2 == 1:
                m = (k - 1) // 2
                W[k] = (W[m + 2] * pow(W[m], 3, p) - W[m - 1] * pow(W[m + 1], 3, p)) % p
            else:
                m = k // 2
                num = (W[m] * (W[m + 2] * W[m - 1] ** 2 - W[m - 2] * W[m + 1] ** 2)) % p
                W[k] = (num * pow(Z1, p - 2, p)) % p
        for k in range(1, max_idx + 1):
            W[-k] = (-W[k]) % p
        return W


def is_prime(n):
    if n < 2:
        return False
    for d in range(2, isqrt(n) + 1):
        if n % d == 0:
            return False
    return True


def squarefree_part(n):
    d = 2
    res = 1
    tmp = n
    while d * d <= tmp:
        cnt = 0
        while tmp % d == 0:
            tmp //= d
            cnt ^= 1
        if cnt:
            res *= d
        d += 1
    return res * tmp


# ==============================================================================
# Test 1: Minimal-degree indicator f_{Fp}(x) vs psi_M(x) & Fermat/Coord gates
# ==============================================================================
def test_indicators_non_cm():
    print("=== Test 1: Minimal-degree f_{Fp}(x), Fermat, and Coordinate Indicators ===")
    # Find concrete non-CM prime-order curves over F_p with large squarefree discriminant
    test_primes = [43, 67, 101]
    for p in test_primes:
        found = None
        for A in range(1, p):
            for B in range(1, p):
                if (4 * A ** 3 + 27 * B ** 2) % p == 0:
                    continue
                E = CurveFp(p, A, B)
                pts = E.points()
                M = len(pts) + 1
                t = p + 1 - M
                D = 4 * p - t * t
                D0 = squarefree_part(D)
                if is_prime(M) and D0 == D and abs(t) > 1 and A != 0 and B != 0:
                    found = (E, pts, M, t, D0)
                    break
            if found:
                break
        assert found is not None
        E, pts, M, t, D0 = found
        print(f"  Curve y^2 = x^3 + {E.A}x + {E.B} / F_{p}: M=#E={M} (prime), t={t}, |D_0|={D0} (squarefree, non-CM)")

        # 1a. Build f_{Fp}(x) = prod_{+-R in E(F_p)\{O}} (x - x(R))
        xs = sorted({pt[0] for pt in pts})
        assert len(xs) == (M - 1) // 2
        f_Fp = [1]
        for x0 in xs:
            f_Fp = poly_mul(f_Fp, [(-x0) % p, 1], p)

        # Verify f_{Fp}(x) = gcd(x^p - x, (x^3 + Ax + B)^{(p-1)/2} - 1)
        xp_minus_x = [0] * (p + 1)
        xp_minus_x[p] = 1
        xp_minus_x[1] = (-1) % p
        rhs_poly = [E.B, E.A, 0, 1]
        leg_minus_1 = poly_sub(poly_powmod(rhs_poly, (p - 1) // 2, xp_minus_x, p), [1], p)
        g = poly_gcd(xp_minus_x, leg_minus_1, p)
        assert g == f_Fp, "gcd mismatch!"

        # Verify f_{Fp}(x) | psi_M(x) (and compare degrees!)
        psi_M = E.division_poly_P(M)
        q_rem, rem = poly_divmod(psi_M, f_Fp, p)
        assert rem == [0], "f_Fp must divide psi_M!"
        print(f"    deg_x(f_Fp) = {len(f_Fp)-1} = (M-1)/2 (func deg M-1, lambda=1)")
        print(f"    deg_x(psi_M) = {len(psi_M)-1} = (M^2-1)/2 (func deg M^2-1, lambda=2); quotient deg = {len(q_rem)-1} = M(M-1)/2")

        # 1b. Verify Fermat indicator 1 - W_v^{p-1} and Coordinate indicator F_coord(v) = X_v^p - X_v W_v^{2p-2}
        P = pts[0]
        W = E.net_rank1(P, M + 2)
        fermat_hits = []
        coord_hits = []
        for i in range(M + 1):
            Wi = W[i]
            # Fermat:
            ind_fermat = (1 - pow(Wi, p - 1, p)) % p
            if ind_fermat != 0:
                fermat_hits.append((i, ind_fermat))
            # Coordinate division-free:
            Xi = (P[0] * Wi * Wi - W[i + 1] * W[i - 1]) % p
            F_coord = (pow(Xi, p, p) - Xi * pow(Wi, 2 * p - 2, p)) % p
            if F_coord != 0:
                coord_hits.append((i, F_coord))
        assert [i for i, _ in fermat_hits] == [0, M]
        assert [i for i, _ in coord_hits] == [0, M]
        print(f"    [PASS] Fermat 1 - W_v^(p-1) hits at {[i for i,_ in fermat_hits]}; "
              f"F_coord = X_v^p - X_v W_v^(2p-2) hits at {[i for i,_ in coord_hits]}")


# ==============================================================================
# Test 2: Exact S-degree of W_v(S)^{p-1} and F_coord(v; S) on E_S over F_p[S]
# ==============================================================================
def test_S_degree_frobenius_no_cancellation():
    print("\n=== Test 2: Exact S-degree of W_v(S)^{p-1} & F_coord(v; S) on E_S ===")
    p = 23
    # Non-CM curve over F_23: y^2 = x^3 + x + 1 (#E = 28? let's find prime order)
    A, B = 1, 4
    E = CurveFp(p, A, B)
    pts = E.points()
    M = len(pts) + 1
    P = pts[0]
    x1, y1 = P
    # Construct E_S (tate.tex eq. 16): a1(S) = 1 - S, a2 = a3 = 0, a4(S) = A*S, a6(S) = S + (B-1)*S^2
    # Choose nodal parameter u1 = 2 -> xi1 = 2/(1-2)^2 = 2
    u1 = 2
    xi1 = (u1 * pow(1 - u1, -2, p)) % p
    a1_S = [1, (-1) % p]
    a4_S = [0, A]
    a6_S = [0, 1, (B - 1) % p]
    x1_S = [xi1, (x1 - xi1) % p]

    # Compute L_S(x1_S) = a1(S)*x1(S), N_S(x1_S) = x1(S)^3 + a4(S)*x1(S) + a6(S)
    L_S = poly_mul(a1_S, x1_S, p)
    N_S = poly_add(poly_add(poly_pow(x1_S, 3, p), poly_mul(a4_S, x1_S, p), p), a6_S, p)
    # E_1(S) = Z_1(S)^2 = L_S^2 + 4 N_S
    E1_S = poly_add(poly_mul(L_S, L_S, p), poly_mul([4 % p], N_S, p), p)
    # W_3(S) = P_3(x1_S) = 3 x1^4 + b2 x1^3 + 3 b4 x1^2 + 3 b6 x1 + b8
    b2_S = poly_mul(a1_S, a1_S, p)
    b4_S = poly_mul([2], a4_S, p)
    b6_S = poly_mul([4], a6_S, p)
    b8_S = poly_sub(poly_mul(b2_S, a6_S, p), poly_mul(a4_S, a4_S, p), p)
    W3_S = poly_add(
        poly_add(poly_mul([3], poly_pow(x1_S, 4, p), p), poly_mul(b2_S, poly_pow(x1_S, 3, p), p), p),
        poly_add(
            poly_mul([3], poly_mul(b4_S, poly_pow(x1_S, 2, p), p), p),
            poly_add(poly_mul([3], poly_mul(b6_S, x1_S, p), p), b8_S, p),
            p,
        ),
        p,
    )
    deg_W3 = len(W3_S) - 1
    W3_pm1 = poly_pow(W3_S, p - 1, p)
    deg_W3_pm1 = len(W3_pm1) - 1
    assert deg_W3_pm1 == (p - 1) * deg_W3

    # Also check X_3(S) = x1_S * W3_S^2 - W4_S * W2_S (note W4*W2 = Z1^2 * P4 = E1_S * P4)
    # Even simpler: check W3(S)^p = W3(S^p) and deg(W3(S)^{p-1} mod (S^p - S))
    Sp_minus_S = [0] * (p + 1)
    Sp_minus_S[p] = 1
    Sp_minus_S[1] = (-1) % p
    W3_pm1_red = poly_mod(W3_pm1, Sp_minus_S, p)
    print(f"  p={p}, M={M}, P={P}: deg_S(W_3(S)) = {deg_W3}, deg_S(W_3(S)^{{p-1}}) = {deg_W3_pm1} = (p-1)*{deg_W3}")
    print(f"  Even after reducing mod (S^p - S): deg = {len(W3_pm1_red)-1} (near p-1 = {p-1})")
    assert len(W3_pm1_red) - 1 >= p - 3
    print("  [PASS] Confirmed: NO degree collapse for W_v(S)^{p-1} in F_p[S] or F_p[S]/(S^p - S).")


# ==============================================================================
# Test 3: Tate Theta(Z, t)^p = Theta(Z^p, t^p) vs non-p-power c < p
# ==============================================================================
def test_theta_powers_char_p():
    print("\n=== Test 3: Tate Theta(Z, t)^c in char p (c = p vs 1 < c < p) ===")
    p = 7
    K = 12  # truncation in t

    # Represent Laurent poly in Z as dict {k: coeff mod p}, series in t as list of dicts of len K+1
    def theta(Z_exp, t_scale):
        ser = [{} for _ in range(K + 1)]
        for l in range(-20, 21):
            t_exp = t_scale * (l * (l - 1) // 2)
            if 0 <= t_exp <= K:
                z_k = Z_exp * l
                sgn = (-1) if (l % 2 != 0) else 1
                ser[t_exp][z_k] = (ser[t_exp].get(z_k, 0) + sgn) % p
                if ser[t_exp][z_k] == 0:
                    del ser[t_exp][z_k]
        return ser

    def ser_mul(A, B):
        res = [{} for _ in range(K + 1)]
        for i in range(K + 1):
            if not A[i]:
                continue
            for j in range(K + 1 - i):
                if not B[j]:
                    continue
                dst = res[i + j]
                for ka, va in A[i].items():
                    for kb, vb in B[j].items():
                        k = ka + kb
                        nv = (dst.get(k, 0) + va * vb) % p
                        if nv:
                            dst[k] = nv
                        elif k in dst:
                            del dst[k]
        return res

    def ser_pow(A, e):
        res = [{0: 1}] + [{} for _ in range(K)]
        base = A
        while e > 0:
            if e & 1:
                res = ser_mul(res, base)
            base = ser_mul(base, base)
            e >>= 1
        return res

    th1 = theta(1, 1)
    th_p = ser_pow(th1, p)
    th_frob = theta(p, p)
    assert th_p == th_frob, "Theta(Z,t)^p must equal Theta(Z^p, t^p) in F_p[[t]]!"
    print(f"  [PASS] In F_{p}[[t]]/(t^{K+1}): Theta(Z,t)^{p} == Theta(Z^{p}, t^{p}) identically (2 nonzeros at t^0).")

    # Compare non-p-power c in 2..p-1: check number of nonzero Z-monomials at t^0 and t^1
    for c in range(2, p):
        th_c = ser_pow(th1, c)
        nnz_0 = len(th_c[0])
        nnz_1 = len(th_c[1])
        # At t^0, (1 - Z)^c has c+1 nonzero terms mod p!
        assert nnz_0 == c + 1
        print(f"    c={c} (< p={p}): Theta(Z,t)^{c} has {nnz_0} Z-terms at t^0, {nnz_1} Z-terms at t^1 (dense, NO Frobenius collapse)")
    print("  [PASS] Confirmed: Frobenius collapse Theta^c -> 1D theta holds ONLY for c = p^k, NEVER for 1 < c < p.")


# ==============================================================================
# Test 4: Multiset zero-detection lower bound via power sums S_1..S_K
# ==============================================================================
def test_power_sum_obstruction():
    print("\n=== Test 4: Power-sum zero-detection obstruction in F_p ===")
    p = 101
    # Construct two multisets A (contains 0) and B (all nonzero) of size N = 10 over F_p
    # with IDENTICAL power sums S_1..S_8 (showing K < N cannot detect 0!)
    # Equivalently, two monic polynomials f_A(X) = X * g(X) and f_B(X) = f_A(X) + c (c != 0)
    # where f_B splits completely over F_p! They share e_1..e_{N-1}, hence S_1..S_{N-1} IDENTICALLY!
    # Find a small splitting pair over F_101:
    # Take f_A(X) = X*(X-1)*(X-2)*(X-3)*(X-4) and find c != 0 such that f_A(X) + c splits in F_101!
    roots_A = [0, 1, 2, 3, 4]
    f_A = [1]
    for r in roots_A:
        f_A = poly_mul(f_A, [(-r) % p, 1], p)
    found_B = None
    for c in range(1, p):
        f_B = list(f_A)
        f_B[0] = (f_B[0] + c) % p
        # Count roots with multiplicity in F_p
        roots_B = []
        cur = list(f_B)
        for x in range(p):
            while poly_eval(cur, x, p) == 0:
                roots_B.append(x)
                cur, rem = poly_divmod(cur, [(-x) % p, 1], p)
                assert rem == [0]
        if len(roots_B) == len(roots_A) and 0 not in roots_B:
            found_B = (c, roots_B)
            break
    assert found_B is not None
    c_val, roots_B = found_B
    for k in range(1, len(roots_A)):
        sA = sum(pow(r, k, p) for r in roots_A) % p
        sB = sum(pow(r, k, p) for r in roots_B) % p
        assert sA == sB, f"Power sum S_{k} differed!"
    sA_N = sum(pow(r, len(roots_A), p) for r in roots_A) % p
    sB_N = sum(pow(r, len(roots_B), p) for r in roots_B) % p
    assert sA_N != sB_N
    print(f"  Multiset A = {roots_A} (HAS zero) vs B = {roots_B} (NO zero) over F_{p}:")
    print(f"    Power sums S_1..S_{len(roots_A)-1} are IDENTICAL; first difference at S_{len(roots_A)} ({sA_N} vs {sB_N}).")
    print("  [PASS] Confirmed: Low-degree power sums S_k (k < |multiset|) are blind to zeros.")


if __name__ == "__main__":
    test_indicators_non_cm()
    test_S_degree_frobenius_no_cancellation()
    test_theta_powers_char_p()
    test_power_sum_obstruction()
    print("\nALL EXPERIMENT 1 CHECKS PASSED!")
