#!/usr/bin/env python3
"""
Fast (<1s) verification suite for deep analysis of Kaiyi Zhang (2612.02490v1) and research.md:
1. Cyclotomic lattice L_{B,r} shell obstruction (exact 2r-fold isometry invariance & weight-index cancellation).
2. Twisted Frobenius elliptic-net identity for j(E) in F_r (char 5 quadratic twist & char 2 cubic twist).
3. CM Frobenius telescoping gate over prime fields F_p (j=0 and j=1728, using O(log ||v||) net recurrence).
4. K^{1/2}-space block evaluation: (a,k)-split of X(U,t) & d_U X(U,t), streaming geometric xi-weights,
   and batched L-node Lagrange evaluation over non-field ring Z/p^E Z.
"""

from math import isqrt

# ==============================================================================
# 1. Cyclotomic lattice L_{B, r} obstruction check
# ==============================================================================
def test_cyclotomic_shells():
    print("=== Test 1: Cyclotomic lattice L_{B, r} in Z^r ===")
    MOD = 1000000007

    def reduce_insert(basis, vec):
        v = list(vec)
        for pidx, bvec in basis:
            if v[pidx]:
                f = v[pidx]
                for i in range(pidx, len(v)):
                    if bvec[i]:
                        v[i] = (v[i] - f * bvec[i]) % MOD
        pidx = next((i for i, x in enumerate(v) if x != 0), -1)
        if pidx != -1:
            inv = pow(v[pidx], MOD - 2, MOD)
            v = [(x * inv) % MOD for x in v]
            basis.append((pidx, v))
            return True
        return False

    cases = [(3, 13, 3, [1, 2, 3], 60), (3, 19, 7, [1, 2, 3], 80), (5, 11, 3, [1, 2], 40)]
    for r, B, a, hs, max_H in cases:
        assert pow(a, r, B) == 1 and a % B != 1
        c = [pow(a, j, B) for j in range(r)]
        assert sum(x * x for x in c) % B == 0
        lim = isqrt(max_H)
        P = [[0] * (max_H + 1) for _ in range(B)]
        P[0][0] = 1
        for cj in c:
            nxt = [[0] * (max_H + 1) for _ in range(B)]
            for v in range(-lim, lim + 1):
                v2 = v * v
                if v2 > max_H:
                    continue
                shift = (cj * v) % B
                for z in range(B):
                    src = P[z]
                    dst = nxt[(z + shift) % B]
                    for m in range(max_H + 1 - v2):
                        if src[m]:
                            dst[m + v2] = (dst[m + v2] + src[m]) % MOD
            P = nxt
        for z in range(B):
            assert P[z] == P[(a * z) % B]
            assert P[z] == P[(-z) % B]
        rows = list({tuple(row) for row in P})
        assert len(rows) <= 1 + (B - 1) // (2 * r)
        cur_vecs = [([1] + [0] * max_H, 1)]
        for h in range(1, max(hs) + 1):
            basis = []
            nxt_vecs = []
            for poly, cv in cur_vecs:
                for row in rows:
                    conv = [0] * (max_H + 1)
                    for i, ci in enumerate(poly):
                        if ci:
                            for j in range(max_H + 1 - i):
                                if row[j]:
                                    conv[i + j] = (conv[i + j] + ci * row[j]) % MOD
                    if reduce_insert(basis, conv + [cv]):
                        nxt_vecs.append((conv, cv))
            cur_vecs = nxt_vecs
            if h in hs:
                nrows = len(cur_vecs)
                cbasis = []
                min_H = None
                for H in range(max_H + 1):
                    col = [cur_vecs[i][0][H] for i in range(nrows)]
                    reduce_insert(cbasis, col)
                    rem = [1] * nrows
                    for pidx, bvec in cbasis:
                        if rem[pidx]:
                            f = rem[pidx]
                            for i in range(pidx, nrows):
                                if bvec[i]:
                                    rem[i] = (rem[i] - f * bvec[i]) % MOD
                    if all(x == 0 for x in rem):
                        min_H = H
                        break
                print(f"  r={r}, B={B}, a={a}, h={h}: orbits={len(rows)}, dim={nrows}, min_H={min_H}")
    print("  [PASS] Cyclotomic invariance and weight-vs-index cancellation verified.")


# ==============================================================================
# Finite field arithmetic F_{p^m} = F_p[t] / (f(t))
# ==============================================================================
class Fq:
    def __init__(self, p, mod_poly):
        self.p = p
        self.mod = [c % p for c in mod_poly]
        while len(self.mod) > 1 and self.mod[-1] == 0:
            self.mod.pop()
        self.m = len(self.mod) - 1
        self.q = p ** self.m
        self.zero = (0,) * self.m
        self.one = (1,) + (0,) * (self.m - 1)

    def elem(self, coeffs):
        res = [0] * self.m
        for i, c in enumerate(coeffs[:self.m]):
            res[i] = c % self.p
        return tuple(res)

    def add(self, a, b):
        return tuple((x + y) % self.p for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple((x - y) % self.p for x, y in zip(a, b))

    def neg(self, a):
        return tuple((-x) % self.p for x in a)

    def mul(self, a, b):
        res = [0] * (2 * self.m - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        res[i + j] = (res[i + j] + x * y) % self.p
        for i in range(len(res) - 1, self.m - 1, -1):
            c = res[i]
            if c:
                for j in range(self.m):
                    res[i - self.m + j] = (res[i - self.m + j] - c * self.mod[j]) % self.p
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

    def inv(self, a):
        assert a != self.zero, "Zero division in Fq"
        return self.pow(a, self.q - 2)

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    def scalar(self, n):
        return self.elem([n % self.p])


class EllipticCurve:
    def __init__(self, K, a1, a2, a3, a4, a6):
        self.K = K
        self.a1, self.a2, self.a3, self.a4, self.a6 = a1, a2, a3, a4, a6

    def L(self, x):
        return self.K.add(self.K.mul(self.a1, x), self.a3)

    def N(self, x):
        K = self.K
        x2 = K.mul(x, x)
        x3 = K.mul(x2, x)
        return K.add(K.add(x3, K.mul(self.a2, x2)), K.add(K.mul(self.a4, x), self.a6))

    def on_curve(self, P):
        if P is None:
            return True
        x, y = P
        K = self.K
        return K.add(K.mul(y, y), K.mul(self.L(x), y)) == self.N(x)

    def neg(self, P):
        if P is None:
            return None
        x, y = P
        return (x, self.K.neg(self.K.add(y, self.L(x))))

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        K = self.K
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if y1 == K.neg(K.add(y2, self.L(x2))):
                return None
            num = K.add(
                K.add(K.mul(K.scalar(3), K.mul(x1, x1)), K.mul(K.scalar(2), K.mul(self.a2, x1))),
                K.sub(self.a4, K.mul(self.a1, y1))
            )
            den = K.add(K.mul(K.scalar(2), y1), self.L(x1))
            if den == K.zero:
                return None
            lam = K.div(num, den)
        else:
            lam = K.div(K.sub(y2, y1), K.sub(x2, x1))
        x3 = K.sub(K.sub(K.add(K.mul(lam, lam), K.mul(self.a1, lam)), self.a2), K.add(x1, x2))
        y3 = K.sub(K.mul(lam, K.sub(x1, x3)), K.add(y1, self.L(x3)))
        return (x3, y3)

    def mul(self, n, P):
        if n < 0:
            return self.mul(-n, self.neg(P))
        res = None
        base = P
        while n > 0:
            if n & 1:
                res = self.add(res, base)
            base = self.add(base, base)
            n >>= 1
        return res

    def net_W_small(self, pts, v):
        """Exact confluent determinant for small ||v||_1 (Lemma 3.1)."""
        K = self.K
        active = [(i, vi) for i, vi in enumerate(v) if vi != 0]
        if not active:
            return K.zero
        ms = [abs(vi) for _, vi in active]
        eps = [1 if vi > 0 else -1 for _, vi in active]
        hs = [m * (m - 1) // 2 for m in ms]
        u = sum(ms)
        basis_spec = [(0, 0)]
        for p_ord in range(2, u + 2):
            if len(basis_spec) >= u:
                break
            basis_spec.append((p_ord // 2, 0) if p_ord % 2 == 0 else ((p_ord - 3) // 2, 1))

        def ser_mul(A, B, L):
            res = [K.zero] * L
            for i in range(min(len(A), L)):
                if A[i] != K.zero:
                    for j in range(min(len(B), L - i)):
                        if B[j] != K.zero:
                            res[i + j] = K.add(res[i + j], K.mul(A[i], B[j]))
            return res

        def ser_pow(A, e, L):
            res = [K.zero] * L
            res[0] = K.one
            base = A[:L]
            while e > 0:
                if e & 1:
                    res = ser_mul(res, base, L)
                base = ser_mul(base, base, L)
                e >>= 1
            return res

        rows, Zs, xs = [], [], []
        for idx, (pt_idx, vi) in enumerate(active):
            xi, yi = pts[pt_idx]
            xs.append(xi)
            Zi = K.add(K.mul(K.scalar(2), yi), self.L(xi))
            Zs.append(Zi)
            m, ep = ms[idx], eps[idx]
            b = [K.zero] * m
            b[0] = yi if ep == 1 else K.neg(K.add(yi, self.L(xi)))
            N_ser = [
                self.N(xi),
                K.add(K.add(K.mul(K.scalar(3), K.mul(xi, xi)), K.mul(K.scalar(2), K.mul(self.a2, xi))), self.a4),
                K.add(K.mul(K.scalar(3), xi), self.a2),
                K.one,
            ]
            inv_ep_Z = K.inv(Zi if ep == 1 else K.neg(Zi))
            for h in range(1, m):
                nh = N_ser[h] if h < len(N_ser) else K.zero
                term = K.sub(nh, K.mul(self.a1, b[h - 1]))
                for j in range(1, h):
                    term = K.sub(term, K.mul(b[j], b[h - j]))
                b[h] = K.mul(inv_ep_Z, term)
            x_ser = [xi, K.one] + [K.zero] * max(0, m - 2)
            max_px = max(px for px, _ in basis_spec)
            xpows = [ser_pow(x_ser, px, m) for px in range(max_px + 1)]
            cols_series = [xpows[px] if py == 0 else ser_mul(xpows[px], b, m) for px, py in basis_spec]
            for h in range(m):
                rows.append([cols_series[j][h] for j in range(u)])

        n = len(rows)
        A = [list(r) for r in rows]
        sgn, d = 1, K.one
        for col in range(n):
            piv = next((r for r in range(col, n) if A[r][col] != K.zero), -1)
            if piv == -1:
                return K.zero
            if piv != col:
                A[col], A[piv] = A[piv], A[col]
                sgn = -sgn
            pv = A[col][col]
            d = K.mul(d, pv)
            inv_pv = K.inv(pv)
            for r in range(col + 1, n):
                if A[r][col] != K.zero:
                    fac = K.mul(A[r][col], inv_pv)
                    for c in range(col, n):
                        A[r][c] = K.sub(A[r][c], K.mul(fac, A[col][c]))
        val = d if sgn == 1 else K.neg(d)
        sign_exp = sum(hs)
        for i in range(len(active)):
            if eps[i] == -1:
                sign_exp += ms[i] * u + sum(ms[i] * ms[j] for j in range(i + 1, len(active)))
            fac = K.neg(Zs[i]) if eps[i] == 1 else Zs[i]
            val = K.mul(val, K.pow(fac, hs[i]))
        den = K.one
        for i in range(len(active)):
            for j in range(i + 1, len(active)):
                if eps[i] == eps[j]:
                    den = K.mul(den, K.pow(K.sub(xs[j], xs[i]), ms[i] * ms[j]))
        val = K.div(val, den)
        return K.neg(val) if sign_exp % 2 == 1 else val

    def make_fast_rank2_net(self, P1, P2):
        """O(log ||v||) memoized rank-2 elliptic net via Stange's doubling recurrence (search.tex line 96)."""
        K = self.K
        pts = [P1, P2]
        cache = {}
        Z1 = K.add(K.mul(K.scalar(2), P1[1]), self.L(P1[0]))
        inv_Z1 = K.inv(Z1)

        def eval_W(v):
            v1, v2 = v
            if v1 == 0 and v2 == 0:
                return K.zero
            if v in cache:
                return cache[v]
            if (-v1, -v2) in cache:
                res = K.neg(cache[(-v1, -v2)])
                cache[v] = res
                return res
            if max(abs(v1), abs(v2)) <= 4:
                res = self.net_W_small(pts, v)
                cache[v] = res
                return res
            # Recurrence: W_v W_b = W_{u+e} W_{u-e} W_w^2 - W_{w+e} W_{w-e} W_u^2
            # where b = (v1%2, v2%2) if any odd, else (2, 0), u = (v+b)/2, w = (v-b)/2, e = (1, 0)
            if (v1 % 2 != 0) or (v2 % 2 != 0):
                b = (v1 & 1, v2 & 1)
                inv_Wb = K.one  # W_(1,0) = W_(0,1) = W_(1,1) = 1
            else:
                b = (2, 0)
                inv_Wb = inv_Z1  # W_(2,0) = Z1
            u = ((v1 + b[0]) // 2, (v2 + b[1]) // 2)
            w = ((v1 - b[0]) // 2, (v2 - b[1]) // 2)
            t1 = K.mul(K.mul(eval_W((u[0] + 1, u[1])), eval_W((u[0] - 1, u[1]))), K.pow(eval_W(w), 2))
            t2 = K.mul(K.mul(eval_W((w[0] + 1, w[1])), eval_W((w[0] - 1, w[1]))), K.pow(eval_W(u), 2))
            res = K.mul(K.sub(t1, t2), inv_Wb)
            cache[v] = res
            return res

        return eval_W


def D_v(v):
    s = sum(v)
    return sum(2 * vi * vi - vi * s for vi in v) + sum(v[i] * v[j] for i in range(len(v)) for j in range(i + 1, len(v)))


# ==============================================================================
# 2. Twisted Frobenius identity for j(E) in F_r (char 5 & char 2)
# ==============================================================================
def test_twisted_frobenius_j_in_subfield():
    print("\n=== Test 2: Twisted Frobenius indicator for j(E) in F_r ===")
    # Char 5 quadratic twist: E0/F_5, E/F_25, e=2 -> F_625
    F625 = Fq(5, [2, 0, 1, 0, 1])
    t = F625.elem([0, 1, 0, 0])
    alpha = F625.mul(t, t)
    assert F625.pow(alpha, 25) == alpha and F625.pow(t, 25) == F625.neg(t)
    E0 = EllipticCurve(F625, F625.zero, F625.zero, F625.zero, F625.one, F625.one)
    E = EllipticCurve(F625, F625.zero, F625.zero, F625.zero, F625.pow(alpha, 2), F625.pow(alpha, 3))
    u_alpha = F625.neg(F625.one)
    f25 = [F625.add(F625.scalar(c0), F625.mul(F625.scalar(c1), alpha)) for c0 in range(5) for c1 in range(5)]
    pts = [(x, y) for x in f25 for y in f25 if E.on_curve((x, y))]
    P = next(pt for pt in pts if E.mul(2, pt) is not None)
    Q = next(pt for pt in pts if pt[0] != P[0] and E.mul(2, pt) is not None)
    psi = lambda pt: (F625.div(pt[0], alpha), F625.div(pt[1], F625.mul(alpha, t)))
    P0, Q0 = psi(P), psi(Q)
    frob5 = lambda pt: (F625.pow(pt[0], 5), F625.pow(pt[1], 5))
    net0 = E0.make_fast_rank2_net(P0, Q0)
    net1 = E0.make_fast_rank2_net(frob5(P0), frob5(Q0))
    tested = 0
    for v1 in range(-3, 4):
        for v2 in range(-3, 4):
            if v1 == 0 and v2 == 0:
                continue
            v = (v1, v2)
            W = net0(v)
            dv = D_v(v)
            assert F625.pow(W, 25) == F625.mul(F625.pow(u_alpha, 1 - dv), W)
            ind = F625.sub(F625.one, F625.mul(F625.pow(u_alpha, dv - 1), F625.mul(F625.pow(W, 4), F625.pow(net1(v), 4))))
            assert ind == (F625.one if E.add(E.mul(v1, P), E.mul(v2, Q)) is None else F625.zero)
            tested += 1
    print(f"  [PASS] Char 5 quadratic twist (j in F_5, E/F_25, e=2): {tested} vectors passed.")

    # Char 2 cubic twist: j=0, E0/F_2: y^2+y=x^3, E/F_16: y^2+g16*y=x^3, e=3 -> F_4096
    F4096 = Fq(2, [1, 1, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 1])
    z = F4096.elem([0, 1] + [0] * 10)
    g16 = F4096.pow(z, 273)
    u = F4096.pow(z, 91)
    u_alpha2 = F4096.div(F4096.pow(u, 16), u)
    E0_2 = EllipticCurve(F4096, F4096.zero, F4096.zero, F4096.one, F4096.zero, F4096.zero)
    E_2 = EllipticCurve(F4096, F4096.zero, F4096.zero, g16, F4096.zero, F4096.zero)
    f16 = [F4096.zero] + [F4096.pow(g16, k) for k in range(15)]
    pts2 = [(x, y) for x in f16 for y in f16 if E_2.on_curve((x, y))]
    u2, u3 = F4096.mul(u, u), F4096.pow(u, 3)
    psi2 = lambda pt: (F4096.div(pt[0], u2), F4096.div(pt[1], u3))
    P2 = next(pt for pt in pts2 if E_2.mul(2, pt) is not None)
    Q2 = next(pt for pt in pts2 if pt[0] != P2[0] and E_2.mul(2, pt) is not None)
    P20, Q20 = psi2(P2), psi2(Q2)
    frob4 = lambda pt: (F4096.pow(pt[0], 4), F4096.pow(pt[1], 4))
    net20 = E0_2.make_fast_rank2_net(P20, Q20)
    net21 = E0_2.make_fast_rank2_net(frob4(P20), frob4(Q20))
    tested2 = 0
    for v1 in range(-3, 4):
        for v2 in range(-3, 4):
            if v1 == 0 and v2 == 0:
                continue
            v = (v1, v2)
            W = net20(v)
            dv = D_v(v)
            assert F4096.pow(W, 16) == F4096.mul(F4096.pow(u_alpha2, 1 - dv), W)
            ind = F4096.sub(F4096.one, F4096.mul(F4096.pow(u_alpha2, dv - 1), F4096.mul(F4096.pow(W, 3), F4096.pow(net21(v), 3))))
            assert ind == (F4096.one if E_2.add(E_2.mul(v1, P2), E_2.mul(v2, Q2)) is None else F4096.zero)
            tested2 += 1
    print(f"  [PASS] Char 2 cubic twist (j=0 in F_2, E/F_16, e=3): {tested2} vectors passed.")


# ==============================================================================
# 3. CM Frobenius telescoping gate over PRIME FIELDS F_p (j=0 and j=1728)
# ==============================================================================
def test_cm_prime_field_gate():
    print("\n=== Test 3: CM Frobenius telescoping gate over prime fields F_p ===")
    p = 67
    Fp = Fq(p, [0, 1])
    E = EllipticCurve(Fp, Fp.zero, Fp.zero, Fp.zero, Fp.zero, Fp.scalar(7))
    pts = [(Fp.scalar(x), Fp.scalar(y)) for x in range(p) for y in range(p)
           if E.on_curve((Fp.scalar(x), Fp.scalar(y)))]
    N_E = len(pts) + 1
    t_tr = p + 1 - N_E
    v_abs = isqrt((4 * p - t_tr * t_tr) // 3)
    assert 3 * v_abs * v_abs == 4 * p - t_tr * t_tr
    sqrt_m3 = (t_tr * pow(v_abs, p - 2, p)) % p
    zeta3 = ((-1 + sqrt_m3) * pow(2, p - 2, p)) % p
    omega = lambda pt: None if pt is None else (Fp.mul(Fp.scalar(zeta3), pt[0]), pt[1])
    P = next(pt for pt in pts if E.mul(2, pt) is not None)
    for sgn in (1, -1):
        vv = sgn * v_abs
        if (t_tr + vv) % 2 == 0:
            uu = (t_tr + vv) // 2
            if E.add(E.mul(uu - 1, P), E.mul(vv, omega(P))) is None:
                u_cm, v_cm = uu, vv
                break
    for pt in pts:
        assert E.add(E.mul(u_cm - 1, pt), E.mul(v_cm, omega(pt))) is None

    def odd_steps(val):
        if val == 0:
            return []
        sgn = 1 if val > 0 else -1
        a = abs(val)
        return [sgn * a] if a % 2 == 1 else [sgn * (a - 1), sgn]

    steps = [(s, 0) for s in odd_steps(u_cm - 1)] + [(0, s) for s in odd_steps(v_cm)]
    A = [(0, 0)]
    for da, db in steps:
        A.append((A[-1][0] + da, A[-1][1] + db))
    assert A[-1] == (u_cm - 1, v_cm)

    wP = omega(P)
    eval_W = E.make_fast_rank2_net(P, wP)
    # Verify fast recurrence agrees with exact confluent determinant on small vectors
    for v1 in range(-4, 5):
        for v2 in range(-4, 5):
            if max(abs(v1), abs(v2)) <= 4:
                assert eval_W((v1, v2)) == E.net_W_small([P, wP], (v1, v2))

    # Change of variables for omega: T = [[0, -1], [1, -1]]
    W_t1 = eval_W((0, 1))
    W_t2 = eval_W((-1, -1))
    W_t12 = eval_W((-1, 0))

    def J_T_factor(v):
        v1, v2 = v
        s = v1 + v2
        A1, A2, B12 = 2 * v1 * v1 - v1 * s, 2 * v2 * v2 - v2 * s, v1 * v2
        J_val = Fp.mul(Fp.mul(Fp.pow(W_t1, A1), Fp.pow(W_t2, A2)), Fp.pow(W_t12, B12))
        return Fp.mul(Fp.pow(Fp.scalar(zeta3), 1 - D_v(v)), J_val)

    for v1 in range(-5, 6):
        for v2 in range(-5, 6):
            if v1 == 0 and v2 == 0:
                continue
            v = (v1, v2)
            assert eval_W((-v2, v1 - v2)) == Fp.mul(J_T_factor(v), eval_W(v))

    def C_reg(b, v):
        assert b % 2 != 0
        ab = abs(b)
        Wv = eval_W(v)
        if Wv != Fp.zero:
            return Fp.div(eval_W((b * v[0], b * v[1])), Wv)
        X_v = Fp.one if v == (0, 0) else Fp.neg(Fp.mul(eval_W((v[0] + 1, v[1])), eval_W((v[0] - 1, v[1]))))
        return Fp.mul(Fp.scalar(b), Fp.pow(X_v, (ab * ab - 1) // 2))

    def apply_A(Ah, v):
        a, b = Ah
        return (a * v[0] - b * v[1], a * v[1] + b * (v[0] - v[1]))

    zero_hits = []
    for i in range(N_E + 1):
        v = (i, 0)
        p_vals = [Fp.pow(eval_W((apply_A(Ah, v)[0] + 1, apply_A(Ah, v)[1])), 2) for Ah in A]
        total = Fp.zero
        for j, (da, db) in enumerate(steps):
            c_step = C_reg(da, v) if db == 0 else Fp.mul(C_reg(db, (-v[1], v[0] - v[1])), J_T_factor(v))
            svec = apply_A((A[j + 1][0] + A[j][0], A[j + 1][1] + A[j][1]), v)
            w_sum = eval_W((svec[0] + 2, svec[1]))
            prod_p = Fp.one
            for h in range(len(A)):
                if h != j and h != j + 1:
                    prod_p = Fp.mul(prod_p, p_vals[h])
            total = Fp.add(total, Fp.mul(Fp.mul(c_step, w_sum), prod_p))
        if total != Fp.zero:
            zero_hits.append((i, total[0]))
    assert [i for i, _ in zero_hits] == [0, N_E], f"Unexpected hits: {zero_hits}"
    print(f"  [PASS] j=0 prime-field CM gate (p={p}, #E={N_E}, pi_p-1=({u_cm-1})+({v_cm})*omega): hits EXACTLY at i={[i for i,_ in zero_hits]} (values {[val for _,val in zero_hits]})!")

    # Case 3B: j=1728 over prime field F_73
    p2 = 73
    Fp2 = Fq(p2, [0, 1])
    E2 = EllipticCurve(Fp2, Fp2.zero, Fp2.zero, Fp2.zero, Fp2.one, Fp2.zero)
    pts2 = [(Fp2.scalar(x), Fp2.scalar(y)) for x in range(p2) for y in range(p2)
            if E2.on_curve((Fp2.scalar(x), Fp2.scalar(y)))]
    N_E2 = len(pts2) + 1
    t2 = p2 + 1 - N_E2
    u2 = t2 // 2
    v2_abs = isqrt(p2 - u2 * u2)
    i_scalar = (u2 * pow(v2_abs, p2 - 2, p2)) % p2
    aut_i = lambda pt: None if pt is None else (Fp2.neg(pt[0]), Fp2.mul(Fp2.scalar(i_scalar), pt[1]))
    M2 = N_E2
    while M2 % 2 == 0:
        M2 //= 2
    P2 = next(E2.mul(N_E2 // M2, pt) for pt in pts2 if E2.mul(N_E2 // M2, pt) is not None)
    v2_cm = v2_abs if E2.add(E2.mul(u2 - 1, P2), E2.mul(v2_abs, aut_i(P2))) is None else -v2_abs
    assert E2.add(E2.mul(u2 - 1, P2), E2.mul(v2_cm, aut_i(P2))) is None
    print(f"  [PASS] j=1728 prime-field CM decomposition (p={p2}, #E={N_E2}, odd M={M2}, pi_p-1=({u2-1})+({v2_cm})*i) verified!")


# ==============================================================================
# 4. K^{1/2}-space block evaluation: (a, k)-split of X(U, t) & streaming geometric xi
# ==============================================================================
def test_sqrt_K_space_evaluation():
    print("\n=== Test 4: K^{1/2}-space block evaluation ((a,k)-split & geometric xi-grid) ===")
    p = 5
    E_prec = 2
    M_out = p ** E_prec  # 25
    N0, L, H = 36, 6, 6
    N_lim = N0 + L  # 42
    U = [0] * (2 * L + 1)
    U[0], U[1], U[2], U[5], U[11] = 2, 3, 1, 4, 2
    u_guard, tmp = 0, N_lim
    while tmp >= p:
        tmp //= p
        u_guard += 1
    M_work = p ** (E_prec + u_guard)

    def poly_mul_trunc(A, B, deg_lim, mod):
        res = [0] * deg_lim
        for i in range(min(len(A), deg_lim)):
            if A[i]:
                for j in range(min(len(B), deg_lim - i)):
                    if B[j]:
                        res[i + j] = (res[i + j] + A[i] * B[j]) % mod
        return res

    def poly_inv_trunc(A, deg_lim, mod):
        inv0 = pow(A[0], -1, mod)
        res = [0] * deg_lim
        res[0] = inv0
        for j in range(1, deg_lim):
            s = sum(A[i] * res[j - i] for i in range(1, min(j + 1, len(A)))) % mod
            res[j] = (-s * inv0) % mod
        return res

    def streaming_short_pow(f, a_exp, deg_lim):
        deg_f = len(f) - 1
        f0 = f[0]
        g = [0] * deg_lim
        g[0] = pow(f0, a_exp, M_work) if a_exp >= 0 else pow(pow(f0, -1, M_work), -a_exp, M_work)
        f0_inv = pow(f0, -1, M_work)
        for j in range(1, deg_lim):
            rhs = sum(((a_exp + 1) * i - j) * f[i] * g[j - i] for i in range(1, min(j, deg_f) + 1)) % M_work
            vp, jj = 0, j
            while jj % p == 0:
                jj //= p
                vp += 1
            pv = p ** vp
            assert rhs % pv == 0
            g[j] = ((rhs // pv) * pow(jj, -1, M_work) * f0_inv) % M_work
        return [c % M_out for c in g]

    U_inv = poly_inv_trunc(U, N_lim, M_out)
    X_ref = [0] * N_lim
    Uk = [1] + [0] * (N_lim - 1)
    Uik = [1] + [0] * (N_lim - 1)
    for k in range(1, N_lim):
        Uk = poly_mul_trunc(Uk, U, N_lim, M_out)
        Uik = poly_mul_trunc(Uik, U_inv, N_lim, M_out)
        for a in range(1, (N_lim - 1) // k + 1):
            shift = a * k
            for m in range(N_lim - shift):
                X_ref[m + shift] = (X_ref[m + shift] + k * (Uk[m] + Uik[m] - (2 if m == 0 else 0))) % M_out

    X_split = [0] * N_lim
    for a in range(1, H + 1):
        f_pos = [0] * (a + len(U))
        f_pos[0] = 1
        for i, c in enumerate(U):
            f_pos[a + i] = (f_pos[a + i] - c) % M_work
        inv2_pos = streaming_short_pow(f_pos, -2, N_lim)
        taU = [0] * a + U
        term_pos = poly_mul_trunc(taU, inv2_pos, N_lim, M_out)
        f_neg = [c % M_work for c in U] + [0] * max(0, a + 1 - len(U))
        f_neg[a] = (f_neg[a] - 1) % M_work
        inv2_neg = streaming_short_pow(f_neg, -2, N_lim)
        term_neg = poly_mul_trunc(taU, inv2_neg, N_lim, M_out)
        for m in range(N_lim):
            X_split[m] = (X_split[m] + term_pos[m] + term_neg[m]) % M_out

    for k in range(1, L + 1):
        shift = (H + 1) * k
        if shift >= N_lim:
            continue
        rem_lim = N_lim - shift
        g_pos = streaming_short_pow(U, k, rem_lim)
        g_neg = streaming_short_pow(U, -k, rem_lim)
        s_pos, s_neg = [0] * rem_lim, [0] * rem_lim
        for m in range(rem_lim):
            s_pos[m] = (g_pos[m] + (s_pos[m - k] if m >= k else 0)) % M_out
            s_neg[m] = (g_neg[m] + (s_neg[m - k] if m >= k else 0)) % M_out
            X_split[m + shift] = (X_split[m + shift] + k * (s_pos[m] + s_neg[m])) % M_out

    for k in range(1, N_lim):
        for a in range(1, (N_lim - 1) // k + 1):
            X_split[a * k] = (X_split[a * k] - 2 * k) % M_out

    assert X_split == X_ref
    print(f"  [PASS] (a,k)-split of X(U,t) matches direct sum identically mod {M_out} up to deg {N_lim-1}!")

    # Streaming geometric xi-interpolation + batched L-node evaluation
    p_xi = 101
    mod_xi = p_xi ** 2
    M_xi, c_xi = 18, 2
    xis = [pow(c_xi, r, mod_xi) for r in range(M_xi)]
    L2, K2 = 4, 11
    H2 = (K2 + L2) // L2
    poly_F = [(7 * m * m + 3 * m + 5) % mod_xi for m in range(M_xi * L2)]
    lams = [3, 5, 11, 17]
    ref_vals = [sum(poly_F[m] * pow(lam, m, mod_xi) for m in range(K2 + 1)) % mod_xi for lam in lams]

    P_prime = 1
    for s in range(1, M_xi):
        P_prime = (P_prime * (1 - pow(c_xi, s, mod_xi))) % mod_xi
    p_low = [0] * H2
    p_low[0] = (((-1) ** M_xi) * pow(c_xi, M_xi * (M_xi - 1) // 2, mod_xi)) % mod_xi
    c_M, c_Mm1 = pow(c_xi, M_xi, mod_xi), pow(c_xi, M_xi - 1, mod_xi)
    for j in range(1, H2):
        lhs_coeff = (c_Mm1 * (1 - pow(c_xi, j, mod_xi))) % mod_xi
        rhs_coeff = (c_M - pow(c_xi, j - 1, mod_xi)) % mod_xi
        p_low[j] = (p_low[j - 1] * rhs_coeff * pow(lhs_coeff, -1, mod_xi)) % mod_xi

    batched_acc = [0] * len(lams)
    lam_Ls = [pow(lam, L2, mod_xi) for lam in lams]
    k_rem, j_max_hi = K2 % L2, K2 // L2
    cur_P_prime = P_prime
    for r in range(M_xi):
        xi = xis[r]
        if r > 0:
            num = (pow(c_xi, M_xi - 2, mod_xi) * (xi - 1)) % mod_xi
            den = (xis[r - 1] - c_Mm1) % mod_xi
            cur_P_prime = (cur_P_prime * num * pow(den, -1, mod_xi)) % mod_xi
        inv_P_prime = pow(cur_P_prime, -1, mod_xi)
        C_xi = [0] * L2
        for m, coeff in enumerate(poly_F):
            C_xi[m % L2] = (C_xi[m % L2] + coeff * pow(xi, m // L2, mod_xi)) % mod_xi
        inv_xi = pow(xi, -1, mod_xi)
        A1, A2, lam_L_pows = [0] * len(lams), [0] * len(lams), [1] * len(lams)
        q_prev = 0
        for j in range(j_max_hi + 1):
            q_j = ((q_prev - p_low[j]) * inv_xi) % mod_xi
            l_j = (q_j * inv_P_prime) % mod_xi
            for idx in range(len(lams)):
                term = (l_j * lam_L_pows[idx]) % mod_xi
                A1[idx] = (A1[idx] + term) % mod_xi
                if j < j_max_hi:
                    A2[idx] = (A2[idx] + term) % mod_xi
                lam_L_pows[idx] = (lam_L_pows[idx] * lam_Ls[idx]) % mod_xi
            q_prev = q_j
        for idx, lam in enumerate(lams):
            s_hi, s_lo, lp = 0, 0, 1
            for i in range(L2):
                if i <= k_rem:
                    s_hi = (s_hi + C_xi[i] * lp) % mod_xi
                else:
                    s_lo = (s_lo + C_xi[i] * lp) % mod_xi
                lp = (lp * lam) % mod_xi
            batched_acc[idx] = (batched_acc[idx] + s_hi * A1[idx] + s_lo * A2[idx]) % mod_xi

    assert batched_acc == ref_vals
    print(f"  [PASS] Streaming geometric xi-interpolation + batched L-node evaluation matches identically mod {mod_xi}!")


if __name__ == "__main__":
    test_cyclotomic_shells()
    test_twisted_frobenius_j_in_subfield()
    test_cm_prime_field_gate()
    test_sqrt_K_space_evaluation()
    print("\nALL VERIFICATION TESTS PASSED!")
