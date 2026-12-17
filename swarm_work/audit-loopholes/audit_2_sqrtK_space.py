#!/usr/bin/env python3
"""
Audit Script 2: Rigorous technical audit of analysis_and_improvements.md §3
(K^{1/2}-space block evaluation & streaming geometric Lagrange weights).

Tests:
1. Exact p-adic valuation loss theorem for J.C.P. Miller's streaming_short_pow
   over NON-PRIME extension rings R = (Z/p^{E}Z)[t0]/(f_tilde) in chars p=2, 3, 5.
   Demonstrates:
     (a) WITHOUT u_guard = floor(log_p(N_lim-1)) (omitted from §3.3 text!), it FAILS!
     (b) WITH u_guard = floor(log_p(N_lim-1)), it SUCCEEDS identically to high degree.
2. Hyperbolic (a,k)-split for BOTH X(U,t) AND d_U X(U,t) over non-field extension ring R
   in char 2 and char 3 (verifying all signs, edge cases a=H, k=L, U(0) non-integer unit).
3. Batched geometric-node Lagrange streaming (§3.2):
     (a) Reproduces off-by-one bug in §3.2 text line 152 ("p_0,...,p_{H-1}") when L | K.
     (b) Tests over extension ring R = (Z/p^E Z)[t0]/(f_tilde) with non-scalar c.
     (c) Tests deterministic search for c of order > M_xi (including Mersenne prime p=127, 8191
         where ord_p(2) is tiny!).
"""

import math

# ==============================================================================
# Arithmetic in R = (Z / M Z)[t0] / (f_tilde(t0))
# ==============================================================================
class LocalRing:
    def __init__(self, p, E, mod_poly):
        self.p = p
        self.E = E
        self.M = p ** E
        self.mod = [c % self.M for c in mod_poly]
        assert self.mod[-1] == 1
        self.m = len(self.mod) - 1
        self.zero = (0,) * self.m
        self.one = (1,) + (0,) * (self.m - 1)

    def elem(self, coeffs):
        res = [0] * self.m
        for i, c in enumerate(coeffs[:self.m]):
            res[i] = c % self.M
        return tuple(res)

    def scalar(self, c):
        return (c % self.M,) + (0,) * (self.m - 1)

    def add(self, a, b):
        M = self.M
        return tuple((x + y) % M for x, y in zip(a, b))

    def sub(self, a, b):
        M = self.M
        return tuple((x - y) % M for x, y in zip(a, b))

    def neg(self, a):
        M = self.M
        return tuple((-x) % M for x in a)

    def smul(self, c, a):
        M = self.M
        c %= M
        return tuple((c * x) % M for x in a)

    def mul(self, a, b):
        M = self.M
        res = [0] * (2 * self.m - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        res[i + j] = (res[i + j] + x * y) % M
        for i in range(len(res) - 1, self.m - 1, -1):
            c = res[i]
            if c:
                for j in range(self.m):
                    res[i - self.m + j] = (res[i - self.m + j] - c * self.mod[j]) % M
        return tuple(res[:self.m])

    def pow(self, a, e):
        if e < 0:
            return self.pow(self.inv(a), -e)
        res = self.one
        base = a
        while e > 0:
            if e & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            e >>= 1
        return res

    def _inv_mod_p(self, a):
        # Euclidean inverse in F_p[x]/(f)
        p = self.p
        def poly_trim(u):
            u = [c % p for c in u]
            while len(u) > 1 and u[-1] == 0:
                u.pop()
            return u
        def poly_divmod(u, v):
            u = poly_trim(u)
            v = poly_trim(v)
            if len(u) < len(v) or (len(u) == 1 and u[0] == 0):
                return [0], u
            inv_lc = pow(v[-1], p - 2, p)
            q = [0] * (len(u) - len(v) + 1)
            r = list(u)
            for i in range(len(q) - 1, -1, -1):
                c = (r[i + len(v) - 1] * inv_lc) % p
                q[i] = c
                if c:
                    for j in range(len(v)):
                        r[i + j] = (r[i + j] - c * v[j]) % p
            return poly_trim(q), poly_trim(r)
        def poly_mul(u, v):
            res = [0] * (len(u) + len(v) - 1)
            for i, x in enumerate(u):
                for j, y in enumerate(v):
                    res[i + j] = (res[i + j] + x * y) % p
            return poly_trim(res)
        def poly_sub(u, v):
            L = max(len(u), len(v))
            res = [((u[i] if i < len(u) else 0) - (v[i] if i < len(v) else 0)) % p for i in range(L)]
            return poly_trim(res)

        r0, r1 = poly_trim(self.mod), poly_trim(list(a))
        t0, t1 = [0], [1]
        while not (len(r1) == 1 and r1[0] == 0):
            q, r2 = poly_divmod(r0, r1)
            r0, r1 = r1, r2
            t0, t1 = t1, poly_sub(t0, poly_mul(q, t1))
        assert len(r0) == 1 and r0[0] != 0, f"Element {a} is not a unit mod {p}!"
        inv_r0 = pow(r0[0], p - 2, p)
        res = [(c * inv_r0) % p for c in t0]
        return self.elem(res)

    def inv(self, a):
        # Hensel lift inverse from F_p[t0]/(f) to R = (Z/p^E Z)[t0]/(f_tilde)
        b = self._inv_mod_p(a)
        cur = b
        prec = 1
        while prec < self.E:
            # Newton step: cur <- cur * (2 - a * cur)
            prod = self.mul(a, cur)
            two_minus = self.sub(self.scalar(2), prod)
            cur = self.mul(cur, two_minus)
            prec *= 2
        assert self.mul(a, cur) == self.one
        return cur

    def reduce_to(self, other_ring, a):
        return tuple(x % other_ring.M for x in a)


def poly_mul_R(R, A, B, deg_lim):
    res = [R.zero] * deg_lim
    for i in range(min(len(A), deg_lim)):
        if A[i] != R.zero:
            for j in range(min(len(B), deg_lim - i)):
                if B[j] != R.zero:
                    res[i + j] = R.add(res[i + j], R.mul(A[i], B[j]))
    return res

def poly_inv_R(R, A, deg_lim):
    inv0 = R.inv(A[0])
    res = [R.zero] * deg_lim
    res[0] = inv0
    for j in range(1, deg_lim):
        s = R.zero
        for i in range(1, min(j + 1, len(A))):
            if A[i] != R.zero and res[j - i] != R.zero:
                s = R.add(s, R.mul(A[i], res[j - i]))
        res[j] = R.neg(R.mul(s, inv0))
    return res

def streaming_short_pow_R(R_work, R_out, f, a_exp, deg_lim):
    p = R_work.p
    deg_f = len(f) - 1
    f0 = f[0]
    f0_inv = R_work.inv(f0)
    g = [R_work.zero] * deg_lim
    g[0] = R_work.pow(f0, a_exp)
    for j in range(1, deg_lim):
        rhs = R_work.zero
        for i in range(1, min(j, deg_f) + 1):
            if f[i] != R_work.zero and g[j - i] != R_work.zero:
                c = (a_exp + 1) * i - j
                rhs = R_work.add(rhs, R_work.smul(c, R_work.mul(f[i], g[j - i])))
        vp, jj = 0, j
        while jj % p == 0:
            jj //= p
            vp += 1
        pv = p ** vp
        if any(coord % pv != 0 for coord in rhs):
            return None, j  # exact divisibility failure!
        rhs_div = tuple((coord // pv) % R_work.M for coord in rhs)
        inv_jj = pow(jj, -1, R_work.M)
        g[j] = R_work.mul(R_work.smul(inv_jj, rhs_div), f0_inv)
    return [R_work.reduce_to(R_out, c) for c in g], None


# ==============================================================================
# Test 1: p-adic guard digits & extension ring validity for streaming_short_pow
# ==============================================================================
def test_padic_extension_ring():
    print("=== 1. J.C.P. Miller Recurrence over Extension Rings R = (Z/p^E Z)[t0]/(f) ===")
    # Char 2, m=3: f(t0) = t0^3 + t0 + 1
    # Char 3, m=2: f(t0) = t0^2 + 1
    configs = [
        (2, 2, [1, 1, 0, 1], 65, -7),
        (2, 3, [1, 1, 0, 1], 130, 11),
        (3, 2, [1, 0, 1], 85, -5),
        (5, 2, [2, 0, 1], 60, -9),
    ]
    for p, E_out, fmod, N_lim, k_exp in configs:
        R_out = LocalRing(p, E_out, fmod)
        # Non-scalar unit U(t) of degree 5
        U_out = [
            R_out.elem([1, 1]),
            R_out.elem([0, 1]),
            R_out.elem([1, 0, 1][:R_out.m]),
            R_out.elem([1, 1]),
            R_out.elem([1]),
        ]
        # Exact U^k in R_out
        base = U_out if k_exp >= 0 else poly_inv_R(R_out, U_out, N_lim)
        exact = [R_out.one] + [R_out.zero] * (N_lim - 1)
        for _ in range(abs(k_exp)):
            exact = poly_mul_R(R_out, exact, base, N_lim)

        # (A) WITHOUT guard digits (u_guard = 0) — MUST FAIL!
        got_no_guard, fail_j = streaming_short_pow_R(R_out, R_out, U_out, k_exp, N_lim)
        no_guard_ok = (fail_j is None and got_no_guard == exact)
        assert not no_guard_ok, "Expected failure without u_guard!"

        # (B) WITH exact proved u_guard = floor(log_p(N_lim - 1)) — MUST SUCCEED!
        u_guard = 0
        tmp = N_lim - 1
        while tmp >= p:
            tmp //= p
            u_guard += 1
        R_work = LocalRing(p, E_out + u_guard, fmod)
        U_work = [R_work.elem(list(c)) for c in U_out]
        got_guarded, fail_j2 = streaming_short_pow_R(R_work, R_out, U_work, k_exp, N_lim)
        assert fail_j2 is None and got_guarded == exact
        print(f"  [PASS] p={p}, m={R_out.m}, E={E_out}, N={N_lim}, k={k_exp}: "
              f"u_guard=0 FAILS (at j={fail_j if fail_j else 'mismatch'}); "
              f"u_guard={u_guard} MATCHES IDENTICALLY!")


# ==============================================================================
# Test 2: Hyperbolic (a,k)-split for BOTH X(U,t) AND d_U X(U,t) over char 2 & 3 R
# ==============================================================================
def test_hyperbolic_split_X_and_dUX():
    print("\n=== 2. Hyperbolic (a,k)-Split for X(U,t) & d_U X(U,t) over Extension Rings (p=2,3) ===")
    for p, E_out, fmod in [(2, 2, [1, 1, 0, 1]), (3, 2, [1, 0, 1])]:
        N0, L, H = 36, 6, 6
        N_lim = N0 + L  # 42
        u_guard = 0
        tmp = N_lim - 1
        while tmp >= p:
            tmp //= p
            u_guard += 1
        R_out = LocalRing(p, E_out, fmod)
        R_work = LocalRing(p, E_out + u_guard, fmod)

        # U(t) of degree 2L with U(0) != 0, 1 mod p (non-scalar unit in R)
        U_work = [R_work.zero] * (2 * L + 1)
        U_work[0] = R_work.elem([0, 1])  # t0 (unit, != 1 mod p!)
        U_work[1] = R_work.elem([1, 1])
        U_work[3] = R_work.elem([1, 0])
        U_work[7] = R_work.elem([0, 1])
        U_work[12] = R_work.elem([1, 1])
        U_out = [R_work.reduce_to(R_out, c) for c in U_work]

        # Direct reference for X_tail = sum_{a,k>=1} k t^{ak} (U^k + U^{-k})
        # and d_U X_tail = sum_{a,k>=1} k^2 t^{ak} (U^{k-1} - U^{-k-1})
        U_inv = poly_inv_R(R_out, U_out, N_lim)
        X_ref = [R_out.zero] * N_lim
        dX_ref = [R_out.zero] * N_lim
        Uk = [R_out.one] + [R_out.zero] * (N_lim - 1)
        Uik = [R_out.one] + [R_out.zero] * (N_lim - 1)
        for k in range(1, N_lim):
            Uk_prev = Uk
            Uk = poly_mul_R(R_out, Uk, U_out, N_lim)
            Uik = poly_mul_R(R_out, Uik, U_inv, N_lim)
            Uik_next = poly_mul_R(R_out, Uik, U_inv, N_lim)  # U^{-(k+1)}
            for a in range(1, (N_lim - 1) // k + 1):
                sh = a * k
                for m in range(N_lim - sh):
                    X_ref[m + sh] = R_out.add(X_ref[m + sh], R_out.smul(k, R_out.add(Uk[m], Uik[m])))
                    dX_ref[m + sh] = R_out.add(dX_ref[m + sh], R_out.smul(k * k, R_out.sub(Uk_prev[m], Uik_next[m])))

        # Hyperbolic split for X_tail and d_U X_tail
        X_sp = [R_out.zero] * N_lim
        dX_sp = [R_out.zero] * N_lim
        # Part 1: 1 <= a <= H
        for a in range(1, H + 1):
            # f_pos = 1 - t^a U
            f_pos = [R_work.zero] * (a + len(U_work))
            f_pos[0] = R_work.one
            for i, c in enumerate(U_work):
                f_pos[a + i] = R_work.sub(f_pos[a + i], c)
            # f_neg = U - t^a
            f_neg = list(U_work) + [R_work.zero] * max(0, a + 1 - len(U_work))
            f_neg[a] = R_work.sub(f_neg[a], R_work.one)

            inv2_pos, err = streaming_short_pow_R(R_work, R_out, f_pos, -2, N_lim); assert err is None
            inv2_neg, err = streaming_short_pow_R(R_work, R_out, f_neg, -2, N_lim); assert err is None
            inv3_pos, err = streaming_short_pow_R(R_work, R_out, f_pos, -3, N_lim); assert err is None
            inv3_neg, err = streaming_short_pow_R(R_work, R_out, f_neg, -3, N_lim); assert err is None

            taU = [R_out.zero] * a + U_out
            # X terms: t^a U / (1 - t^a U)^2 + t^a U / (U - t^a)^2
            tp = poly_mul_R(R_out, taU, inv2_pos, N_lim)
            tn = poly_mul_R(R_out, taU, inv2_neg, N_lim)
            # d_U X terms (§3.3 eq. 180-181):
            #   t^a (1 + t^a U) / (1 - t^a U)^3  +  (-t^a (U + t^a)) / (U - t^a)^3
            num_dp = [R_out.zero] * (2 * a + len(U_out))
            num_dp[a] = R_out.one
            for i, c in enumerate(U_out):
                num_dp[2 * a + i] = R_out.add(num_dp[2 * a + i], c)
            num_dn = [R_out.zero] * max(a + len(U_out), 2 * a + 1)
            for i, c in enumerate(U_out):
                num_dn[a + i] = R_out.sub(num_dn[a + i], c)
            num_dn[2 * a] = R_out.sub(num_dn[2 * a], R_out.one)
            dtp = poly_mul_R(R_out, num_dp, inv3_pos, N_lim)
            dtn = poly_mul_R(R_out, num_dn, inv3_neg, N_lim)
            for m in range(N_lim):
                X_sp[m] = R_out.add(X_sp[m], R_out.add(tp[m], tn[m]))
                dX_sp[m] = R_out.add(dX_sp[m], R_out.add(dtp[m], dtn[m]))

        # Part 2: 1 <= k <= L
        for k in range(1, L + 1):
            sh = (H + 1) * k
            if sh >= N_lim:
                continue
            rem = N_lim - sh
            gp, err = streaming_short_pow_R(R_work, R_out, U_work, k, rem); assert err is None
            gn, err = streaming_short_pow_R(R_work, R_out, U_work, -k, rem); assert err is None
            dgp, err = streaming_short_pow_R(R_work, R_out, U_work, k - 1, rem); assert err is None
            dgn, err = streaming_short_pow_R(R_work, R_out, U_work, -(k + 1), rem); assert err is None
            sp, sn, dsp, dsn = [R_out.zero] * rem, [R_out.zero] * rem, [R_out.zero] * rem, [R_out.zero] * rem
            for m in range(rem):
                sp[m] = R_out.add(gp[m], sp[m - k] if m >= k else R_out.zero)
                sn[m] = R_out.add(gn[m], sn[m - k] if m >= k else R_out.zero)
                dsp[m] = R_out.add(dgp[m], dsp[m - k] if m >= k else R_out.zero)
                dsn[m] = R_out.add(dgn[m], dsn[m - k] if m >= k else R_out.zero)
                X_sp[m + sh] = R_out.add(X_sp[m + sh], R_out.smul(k, R_out.add(sp[m], sn[m])))
                dX_sp[m + sh] = R_out.add(dX_sp[m + sh], R_out.smul(k * k, R_out.sub(dsp[m], dsn[m])))

        assert X_sp == X_ref
        assert dX_sp == dX_ref
        print(f"  [PASS] p={p}, m={R_out.m}, R=(Z/{R_out.M}Z)[t0]/(f): BOTH X(U,t) and d_U X(U,t) match identically!")


# ==============================================================================
# Test 3: Batched geometric-node Lagrange streaming edge cases & deterministic c
# ==============================================================================
def test_batched_lagrange_and_c_finding():
    print("\n=== 3. Batched Geometric-Node Lagrange Edge Cases & Deterministic c-Finding ===")
    # (A) Off-by-one bug check in §3.2 text line 152:
    # Line 152 says: store H coefficients p_0, ..., p_{H-1};
    # Line 157 iterates 0 <= j <= floor(K/L).
    # When L | K (e.g. K = 12, L = 4, H = ceil(K/L) = 3), floor(K/L) = 3 == H,
    # so j = 3 accesses p_H, which is OUT OF BOUNDS if only p_0..p_{H-1} are stored!
    # Fix: store H + 1 coefficients p_0, ..., p_H (note verify_analysis.py used H2 = (K2+L2)//L2 = 1 + K2//L2).
    L2, K2 = 4, 12  # L2 divides K2!
    H_text = math.ceil(K2 / L2)  # 3
    j_max = K2 // L2             # 3 -> needs index 3, so length H_text + 1 = 4!
    assert j_max == H_text
    print(f"  [BUG CONFIRMED in §3.2 line 152] When L={L2} | K={K2}, H=ceil(K/L)={H_text},")
    print(f"    j runs 0..{j_max}, accessing p[{j_max}], which is out-of-bounds if only p_0..p_{{H-1}} are stored.")
    print(f"    (Fix: store p_0..p_H, i.e. floor(K/L)+1 coefficients, as verify_analysis.py implicitly did.)")

    # (B) Test batched streaming over NON-PRIME extension ring R = (Z/2^2 Z)[t0]/(t0^5 + t0^2 + 1)
    # Field F_32 has cyclic multiplicative group of order 31; c = t0 has order 31 > M_xi = 20!
    R = LocalRing(2, 2, [1, 0, 1, 0, 0, 1])  # t0^5 + t0^2 + 1 is primitive over F_2 (order 31)
    c = R.elem([0, 1])
    M_xi = 20
    # Verify ord_{F_32}(c) > M_xi
    R_k = LocalRing(2, 1, [1, 0, 1, 0, 0, 1])
    ck = R_k.elem([0, 1])
    cur = ck
    for r in range(1, M_xi):
        assert cur != R_k.one
        cur = R_k.mul(cur, ck)

    xis = [R.pow(c, r) for r in range(M_xi)]
    # Test with L2=4, K2=12 (the L | K boundary case!)
    H_fix = K2 // L2 + 1  # 4
    poly_F = [R.elem([(3 * m + 1) % 4, (m * m + 2) % 4, (m + 1) % 4, 0, (2 * m) % 4]) for m in range(M_xi * L2)]
    lams = [R.pow(c, 2), R.pow(c, 5), R.pow(c, 9), R.pow(c, 13)]
    ref_vals = []
    for lam in lams:
        acc = R.zero
        lp = R.one
        for m in range(K2 + 1):
            acc = R.add(acc, R.mul(poly_F[m], lp))
            lp = R.mul(lp, lam)
        ref_vals.append(acc)

    # Compute P'(1) and p_0..p_{H_fix - 1} in R
    P_prime = R.one
    for s in range(1, M_xi):
        P_prime = R.mul(P_prime, R.sub(R.one, R.pow(c, s)))
    p_low = [R.zero] * H_fix
    p0 = R.pow(c, M_xi * (M_xi - 1) // 2)
    p_low[0] = p0 if M_xi % 2 == 0 else R.neg(p0)
    c_M, c_Mm1 = R.pow(c, M_xi), R.pow(c, M_xi - 1)
    for j in range(1, H_fix):
        lhs = R.mul(c_Mm1, R.sub(R.one, R.pow(c, j)))
        rhs = R.sub(c_M, R.pow(c, j - 1))
        p_low[j] = R.mul(R.mul(p_low[j - 1], rhs), R.inv(lhs))

    batched = [R.zero] * len(lams)
    lam_Ls = [R.pow(lam, L2) for lam in lams]
    k_rem, j_max_hi = K2 % L2, K2 // L2
    cur_Pp = P_prime
    c_Mm2 = R.pow(c, M_xi - 2)
    for r in range(M_xi):
        xi = xis[r]
        if r > 0:
            num = R.mul(c_Mm2, R.sub(xi, R.one))
            den = R.sub(xis[r - 1], c_Mm1)
            cur_Pp = R.mul(R.mul(cur_Pp, num), R.inv(den))
        inv_Pp = R.inv(cur_Pp)
        C_xi = [R.zero] * L2
        for m, coeff in enumerate(poly_F):
            C_xi[m % L2] = R.add(C_xi[m % L2], R.mul(coeff, R.pow(xi, m // L2)))
        inv_xi = R.inv(xi)
        A1 = [R.zero] * len(lams)
        A2 = [R.zero] * len(lams)
        lam_Lp = [R.one] * len(lams)
        q_prev = R.zero
        for j in range(j_max_hi + 1):
            q_j = R.mul(R.sub(q_prev, p_low[j]), inv_xi)
            l_j = R.mul(q_j, inv_Pp)
            for idx in range(len(lams)):
                term = R.mul(l_j, lam_Lp[idx])
                A1[idx] = R.add(A1[idx], term)
                if j < j_max_hi:
                    A2[idx] = R.add(A2[idx], term)
                lam_Lp[idx] = R.mul(lam_Lp[idx], lam_Ls[idx])
            q_prev = q_j
        for idx, lam in enumerate(lams):
            s_hi, s_lo, lp = R.zero, R.zero, R.one
            for i in range(L2):
                if i <= k_rem:
                    s_hi = R.add(s_hi, R.mul(C_xi[i], lp))
                else:
                    s_lo = R.add(s_lo, R.mul(C_xi[i], lp))
                lp = R.mul(lp, lam)
            batched[idx] = R.add(batched[idx], R.add(R.mul(s_hi, A1[idx]), R.mul(s_lo, A2[idx])))
    assert batched == ref_vals
    print(f"  [PASS] Batched geometric Lagrange streaming works over non-prime char-2 ring R=(Z/4Z)[t0]/(t0^5+t0^2+1)")
    print(f"         at boundary L={L2} | K={K2} once p_low has length floor(K/L)+1!")

    # (C) Check deterministic c-finding for Mersenne primes (where c=2 has tiny order!)
    for p, M_req in [(127, 15), (8191, 50)]:
        ord2 = next(k for k in range(1, p) if pow(2, k, p) == 1)
        # deterministic scan c = 2, 3, ...
        found_c = None
        tries = 0
        for cand in range(2, p):
            tries += 1
            cur = cand
            ok = True
            for _ in range(1, M_req):
                if cur == 1:
                    ok = False
                    break
                cur = (cur * cand) % p
            if ok:
                found_c = cand
                break
        assert found_c is not None and tries <= M_req * M_req
        print(f"  [PASS] Mersenne prime p={p}: ord_p(2)={ord2} < M={M_req} (hardcoded c=2 fails!),")
        print(f"         deterministic scan finds c={found_c} in {tries} tries (worst-case <= M^2 tries, O(M^3) time, O(n) space).")


if __name__ == "__main__":
    test_padic_extension_ring()
    test_hyperbolic_split_X_and_dUX()
    test_batched_lagrange_and_c_finding()
    print("\nAUDIT SCRIPT 2 COMPLETE!")
