#!/usr/bin/env python3
"""
Round-3 Frontier B2 Verification Suite:
  Part I  (Loophole A): k=4, w>=2 Dyadic Elliptic ABPs Beyond Sharpened Theorem P2.3
  Part II (Loophole B): Structured Fast Evaluation / Compression of Kiltz's Y^2=(B^2)^g Frequency Tuples

Pure Python 3 standard library. Deterministic. Exits with code 0 iff all assertions pass.
"""

import cmath
import math
import random
from itertools import product


# =============================================================================
# SHARED LINEAR ALGEBRA & ELLIPTIC CURVE UTILITIES
# =============================================================================

def is_prime(n: int) -> bool:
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


def ec_add(P, Q, a: int, p: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def find_prime_order_curve(target_M: int):
    lo = max(7, target_M - int(2 * target_M ** 0.5) - 2)
    hi = target_M + int(2 * target_M ** 0.5) + 3
    for p in range(lo, hi):
        if not is_prime(p):
            continue
        for a in range(1, min(p, 30)):
            for b in range(1, min(p, 30)):
                if (4 * a * a * a + 27 * b * b) % p == 0:
                    continue
                pts = []
                for x in range(p):
                    rhs = (x * x * x + a * x + b) % p
                    if rhs == 0:
                        pts.append((x, 0))
                    elif pow(rhs, (p - 1) // 2, p) == 1:
                        for y in range(1, (p + 1) // 2):
                            if (y * y) % p == rhs:
                                pts.append((x, y))
                                pts.append((x, p - y))
                                break
                if len(pts) + 1 == target_M:
                    P = pts[0]
                    order_pts = [None] * target_M
                    cur = P
                    for k in range(1, target_M):
                        order_pts[k] = cur
                        cur = ec_add(cur, P, a, p)
                    assert cur is None
                    return p, a, b, P, order_pts
    raise RuntimeError(f"Could not find prime-order curve with M={target_M}")


def rank_mod_p(mat, p: int) -> int:
    if not mat or not mat[0]:
        return 0
    A = [[v % p for v in row] for row in mat]
    R, C = len(A), len(A[0])
    rk = 0
    for c in range(C):
        piv = -1
        for r in range(rk, R):
            if A[r][c] != 0:
                piv = r
                break
        if piv == -1:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        inv = pow(A[rk][c], -1, p)
        A[rk] = [(v * inv) % p for v in A[rk]]
        for r in range(rk + 1, R):
            f = A[r][c]
            if f:
                A[r] = [(A[r][j] - f * A[rk][j]) % p for j in range(C)]
        rk += 1
    return rk


def rank_and_nullspace_mod_p(mat, p: int):
    R, C = len(mat), len(mat[0])
    A = [[v % p for v in row] for row in mat]
    piv_cols = []
    rk = 0
    for c in range(C):
        piv = -1
        for r in range(rk, R):
            if A[r][c] != 0:
                piv = r
                break
        if piv == -1:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        inv = pow(A[rk][c], -1, p)
        A[rk] = [(v * inv) % p for v in A[rk]]
        for r in range(R):
            if r != rk and A[r][c]:
                f = A[r][c]
                A[r] = [(A[r][j] - f * A[rk][j]) % p for j in range(C)]
        piv_cols.append(c)
        rk += 1
    piv_set = set(piv_cols)
    basis = []
    for fc in range(C):
        if fc in piv_set:
            continue
        vec = [0] * C
        vec[fc] = 1
        for r, pc in enumerate(piv_cols):
            vec[pc] = (-A[r][fc]) % p
        basis.append(vec)
    return rk, basis


def solve_mod_p(A_in, b_in, p: int):
    R, C = len(A_in), len(A_in[0])
    A = [[A_in[r][c] % p for c in range(C)] + [b_in[r] % p] for r in range(R)]
    piv_cols = []
    rk = 0
    for c in range(C):
        piv = -1
        for r in range(rk, R):
            if A[r][c] != 0:
                piv = r
                break
        if piv == -1:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        inv = pow(A[rk][c], -1, p)
        A[rk] = [(v * inv) % p for v in A[rk]]
        for r in range(R):
            if r != rk and A[r][c]:
                f = A[r][c]
                A[r] = [(A[r][j] - f * A[rk][j]) % p for j in range(C + 1)]
        piv_cols.append(c)
        rk += 1
    for r in range(rk, R):
        if A[r][C] != 0:
            return None
    x = [0] * C
    for r, pc in enumerate(piv_cols):
        x[pc] = A[r][C] % p
    return x


def svd_singular_values_and_right_vecs(M, want_vecs: bool = False):
    """Exact thin SVD singular values (and optionally right singular vectors) via Hermitian Jacobi."""
    R = len(M)
    C = len(M[0])
    if R < C and not want_vecs:
        M = [[M[r][c] for r in range(R)] for c in range(C)]
        R, C = C, R
    Hr = [[0.0] * C for _ in range(C)]
    Hi = [[0.0] * C for _ in range(C)]
    for i in range(C):
        for j in range(i, C):
            s = 0j
            for r in range(R):
                s += M[r][i].conjugate() * M[r][j]
            Hr[i][j] = Hr[j][i] = s.real
            Hi[i][j] = s.imag
            Hi[j][i] = -s.imag
    N = 2 * C
    A = [[0.0] * N for _ in range(N)]
    for i in range(C):
        for j in range(C):
            A[i][j] = Hr[i][j]
            A[i][C + j] = -Hi[i][j]
            A[C + i][j] = Hi[i][j]
            A[C + i][C + j] = Hr[i][j]
    V = [[1.0 if i == j else 0.0 for j in range(N)] for i in range(N)] if want_vecs else None
    for _ in range(50):
        mx = 0.0
        for p in range(N):
            for q in range(p + 1, N):
                apq = A[p][q]
                if abs(apq) > mx:
                    mx = abs(apq)
                if abs(apq) < 1e-15:
                    continue
                app = A[p][p]
                aqq = A[q][q]
                tau = (aqq - app) / (2.0 * apq)
                t = (1.0 / (tau + math.sqrt(1.0 + tau * tau))) if tau >= 0 else (
                    -1.0 / (-tau + math.sqrt(1.0 + tau * tau))
                )
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                A[p][p] = app - t * apq
                A[q][q] = aqq + t * apq
                A[p][q] = A[q][p] = 0.0
                for k in range(N):
                    if k != p and k != q:
                        akp = A[k][p]
                        akq = A[k][q]
                        A[k][p] = A[p][k] = c * akp - s * akq
                        A[k][q] = A[q][k] = s * akp + c * akq
                if want_vecs:
                    for k in range(N):
                        vkp = V[k][p]
                        vkq = V[k][q]
                        V[k][p] = c * vkp - s * vkq
                        V[k][q] = s * vkp + c * vkq
        if mx < 1e-13:
            break
    if not want_vecs:
        eigs = sorted([max(0.0, A[i][i]) for i in range(N)], reverse=True)
        return [math.sqrt(eigs[2 * i]) for i in range(C)]
    idx_sorted = sorted(range(N), key=lambda i: A[i][i], reverse=True)
    vecs = []
    svs = []
    for idx in idx_sorted:
        if len(vecs) == C:
            break
        vc = [complex(V[k][idx], V[C + k][idx]) for k in range(C)]
        for u in vecs:
            proj = sum(u[k].conjugate() * vc[k] for k in range(C))
            vc = [vc[k] - proj * u[k] for k in range(C)]
        nrm = math.sqrt(sum(abs(x) ** 2 for x in vc))
        if nrm > 1e-6:
            vecs.append([x / nrm for x in vc])
            svs.append(math.sqrt(max(0.0, A[idx][idx])))
    return svs, vecs


# =============================================================================
# PART I: LOOPHOLE A — k=4, w>=2 DYADIC ELLIPTIC ABPs
# =============================================================================

def v4(pt, p: int):
    x, y = pt
    return (1, x, y, (x * x) % p)


def abp_eval_and_jac(feats, params, w: int, b: int, p: int):
    """Evaluate F_theta(Q) = r_top([2^{b-1}]Q) M_{b-2}([2^{b-2}]Q) ... M_1([2]Q) c_bot(Q) and exact Jacobian."""
    N = len(feats)
    off = 0
    r_top = params[off:off + 4 * w]
    off += 4 * w
    mids = []
    for _ in range(1, b - 1):
        mids.append(params[off:off + 4 * w * w])
        off += 4 * w * w
    c_bot = params[off:off + 4 * w]
    off += 4 * w
    n_par = off
    vals = [0] * N
    jac = [[0] * n_par for _ in range(N)]
    for idx in range(N):
        fl = feats[idx]
        f0 = fl[0]
        v_cur = [sum(c_bot[4 * i + t] * f0[t] for t in range(4)) % p for i in range(w)]
        right_vecs = [v_cur]
        mats = []
        for l_idx in range(b - 2):
            fl_cur = fl[l_idx + 1]
            mp = mids[l_idx]
            mv = [
                [sum(mp[4 * (r * w + c) + t] * fl_cur[t] for t in range(4)) % p for c in range(w)]
                for r in range(w)
            ]
            mats.append(mv)
            v_cur = [sum(mv[r][c] * v_cur[c] for c in range(w)) % p for r in range(w)]
            right_vecs.append(v_cur)
        ft = fl[b - 1]
        rt = [sum(r_top[4 * c + t] * ft[t] for t in range(4)) % p for c in range(w)]
        vals[idx] = sum(rt[c] * v_cur[c] for c in range(w)) % p
        left_vecs = [None] * (b - 1)
        left_vecs[b - 2] = rt
        for l_idx in range(b - 3, -1, -1):
            lv = left_vecs[l_idx + 1]
            mv = mats[l_idx]
            left_vecs[l_idx] = [sum(lv[r] * mv[r][c] for r in range(w)) % p for c in range(w)]
        row = jac[idx]
        rv_top = right_vecs[b - 2]
        for c in range(w):
            for t in range(4):
                row[4 * c + t] = (rv_top[c] * ft[t]) % p
        off_j = 4 * w
        for l_idx in range(b - 2):
            lv = left_vecs[l_idx + 1]
            rv = right_vecs[l_idx]
            fl_cur = fl[l_idx + 1]
            for r in range(w):
                for c in range(w):
                    coeff = (lv[r] * rv[c]) % p
                    base = off_j + 4 * (r * w + c)
                    for t in range(4):
                        row[base + t] = (coeff * fl_cur[t]) % p
            off_j += 4 * w * w
        lv0 = left_vecs[0]
        for i in range(w):
            for t in range(4):
                row[off_j + 4 * i + t] = (lv0[i] * f0[t]) % p
    return vals, jac


def run_loophole_a_tests():
    print("=" * 78)
    print("PART I (LOOPHOLE A): k=4, w>=2 DYADIC ELLIPTIC ABPs")
    print("=" * 78)
    rng = random.Random(20261217)
    Ms = [13, 19, 29, 31, 37, 53, 73, 109, 131]
    curves = {M: find_prime_order_curve(M) for M in Ms}
    for M in Ms:
        p, a, b_c, P, _ = curves[M]
        print(f"  Curve M={M:3d}: E/F_{p:3d}: y^2 = x^3 + {a}x + {b_c}, P={P}")

    # -------------------------------------------------------------------------
    # TEST A1: Exact Gauge Dimension P_gauge(4,w,b) = (3b-7)w^2 + 8w & Immersion
    # -------------------------------------------------------------------------
    print("\n[Test A1] Exact Gauge Dimension & Under-Parameterized Immersion on I^c")
    for M in [37, 53, 109]:
        p, _, _, _, pts = curves[M]
        for b in [2, 3, 4]:
            feats = [[v4(pts[(x * pow(2, l, M)) % M], p) for l in range(b)] for x in range(1, M)]
            for w in [1, 2, 3, 4]:
                if b == 4 and w >= 3 and M > 53:
                    continue
                p_gauge = (3 * b - 7) * w * w + 8 * w
                n_par = 8 * w + 4 * (b - 2) * w * w
                exp_rk = min(p_gauge, M - 1)
                # Ensure generic parameter draw (retry if tiny-field zero-factor collision happens)
                best_rk = 0
                for _ in range(5):
                    params = [rng.randrange(1, p) for _ in range(n_par)]
                    _, jac = abp_eval_and_jac(feats, params, w, b, p)
                    best_rk = max(best_rk, rank_mod_p(jac, p))
                    if best_rk == exp_rk:
                        break
                assert best_rk == exp_rk, f"M={M} b={b} w={w}: got {best_rk} != {exp_rk}"
                if M == 109 or (M == 53 and b == 3):
                    print(f"  M={M:3d}, b={b}, w={w}: rank(D Phi) = {best_rk:3d} == min(P_gauge={p_gauge:3d}, M-1={M-1:3d}) [OK]")

    # Under-parameterized immersion on I^c: P_gauge < |I^c| = (M-1)/2
    for M, b, w in [(53, 3, 2), (109, 4, 2)]:
        p, _, _, _, pts = curves[M]
        half = (M - 1) // 2
        Ic = list(range(half + 1, M))
        feats_ic = [[v4(pts[(x * pow(2, l, M)) % M], p) for l in range(b)] for x in Ic]
        p_gauge = (3 * b - 7) * w * w + 8 * w
        n_par = 8 * w + 4 * (b - 2) * w * w
        assert p_gauge < len(Ic)
        params = [rng.randrange(1, p) for _ in range(n_par)]
        _, jac_ic = abp_eval_and_jac(feats_ic, params, w, b, p)
        rk_ic = rank_mod_p(jac_ic, p)
        assert rk_ic == p_gauge, f"Immersion failed: {rk_ic} != {p_gauge}"
        print(f"  Immersion on I^c (M={M:3d}, b={b}, w={w}): rank(D Phi|_Ic) = {rk_ic} == P_gauge < |Ic|={len(Ic)} (codim={len(Ic)-rk_ic}) [OK]")

    # -------------------------------------------------------------------------
    # TEST A2: Exact Parity Split & Infinite-Width (w = oo) Depth Walls
    # -------------------------------------------------------------------------
    print("\n[Test A2] Parity-Split Exact-1_I Wall & Zero-Separation Full-Rank Depth Wall")
    for M, b in [(19, 2), (29, 2), (37, 2), (53, 2), (73, 3), (131, 3)]:
        p, _, _, _, pts = curves[M]
        half = (M - 1) // 2
        I = list(range(1, half + 1))
        tuples = list(product(range(4), repeat=b))
        even_tups = [t for t in tuples if sum(1 for v in t if v == 2) % 2 == 0]
        odd_tups = [t for t in tuples if sum(1 for v in t if v == 2) % 2 == 1]
        assert len(even_tups) == (4 ** b + 2 ** b) // 2
        assert len(odd_tups) == (4 ** b - 2 ** b) // 2
        mat_e, mat_o = [], []
        for x in I:
            fs = [v4(pts[(x * pow(2, l, M)) % M], p) for l in range(b)]
            row_e = []
            for tup in even_tups:
                v = 1
                for l, t in enumerate(tup):
                    v = (v * fs[l][t]) % p
                row_e.append(v)
            mat_e.append(row_e)
            row_o = []
            for tup in odd_tups:
                v = 1
                for l, t in enumerate(tup):
                    v = (v * fs[l][t]) % p
                row_o.append(v)
            mat_o.append(row_o)
        rk_e = rank_mod_p(mat_e, p)
        rk_o = rank_mod_p(mat_o, p)
        sol_exact_I = solve_mod_p(mat_o, [1] * half, p)
        assert sol_exact_I is None, f"Unexpected exact 1_I in P_{{4,{b}}} at M={M}"
        print(f"  M={M:3d} (|I|={half:2d}), b={b}: dim(P+)={len(even_tups):2d} (rk={rk_e:2d}), dim(P-)={len(odd_tups):2d} (rk={rk_o:2d}) -> exact 1_I impossible [OK]")

    # Full-space zero-separation depth wall: 4^b <= |I^c|
    for M, b in [(37, 2), (53, 2), (109, 2), (131, 3)]:
        p, _, _, _, pts = curves[M]
        half = (M - 1) // 2
        Ic = list(range(half + 1, M))
        mat = []
        for x in Ic:
            fs = [v4(pts[(x * pow(2, l, M)) % M], p) for l in range(b)]
            vec = [1]
            for f in fs:
                vec = [(u * t) % p for u in vec for t in f]
            mat.append(vec)
        rk = rank_mod_p(mat, p)
        assert rk == 4 ** b
        print(f"  Zero-sep depth wall M={M:3d} (|Ic|={len(Ic):2d}), b={b}: rank(P_{{4,{b}}}|_Ic) = {rk}/{4**b} (FULL -> no nonzero F vanishes on Ic) [OK]")

    # Verify M=73, b=3 separates exact-1_I (impossible) from zero-separation (possible at w=oo)!
    p73, _, _, _, pts73 = curves[73]
    Ic73 = list(range(37, 73))
    I73 = list(range(1, 37))
    mat73_ic, mat73_i = [], []
    for x in range(1, 73):
        fs = [v4(pts73[(x * pow(2, l, 73)) % 73], p73) for l in range(3)]
        vec = [1]
        for f in fs:
            vec = [(u * t) % p73 for u in vec for t in f]
        if x <= 36:
            mat73_i.append(vec)
        else:
            mat73_ic.append(vec)
    rk73_ic, basis73 = rank_and_nullspace_mod_p(mat73_ic, p73)
    assert rk73_ic == 36 and len(basis73) == 64 - 36 == 28
    # Find a nonzero combo vanishing on all Ic73 and nonvanishing on all I73
    found_73_sep = False
    for _ in range(30):
        coeffs = [rng.randrange(p73) for _ in range(len(basis73))]
        w_vec = [sum(coeffs[j] * basis73[j][k] for j in range(len(basis73))) % p73 for k in range(64)]
        if all(sum(mat73_i[r][k] * w_vec[k] for k in range(64)) % p73 != 0 for r in range(36)):
            found_73_sep = True
            break
    assert found_73_sep
    print(f"  Sharp dichotomy M=73, b=3: exact 1_I IMPOSSIBLE (dim P-=28 < 36), zero-separation POSSIBLE (dim P=64 > 36, null=28) [OK]")

    # -------------------------------------------------------------------------
    # TEST A3: Unconditional w=1 Bound (<= 4b zeros) & Explicit w=2, b=3, k=4 ABPs
    # -------------------------------------------------------------------------
    print("\n[Test A3] Unconditional w=1 Zero Bound (<=4b) & Explicit w=2, b=3, k=4 Constructions")
    for M in [37, 53]:
        p, _, _, _, pts = curves[M]
        max_z = 0
        for b in [2, 3, 4]:
            for _ in range(30):
                # random nonzero f_l in V_4
                fls = []
                for _ in range(b):
                    c = [rng.randrange(p) for _ in range(4)]
                    if all(v == 0 for v in c):
                        c[0] = 1
                    fls.append(c)
                zcnt = 0
                for x in range(1, M):
                    prod_val = 1
                    for l in range(b):
                        fv = v4(pts[(x * pow(2, l, M)) % M], p)
                        prod_val = (prod_val * sum(fls[l][t] * fv[t] for t in range(4))) % p
                    if prod_val == 0:
                        zcnt += 1
                assert zcnt <= 4 * b, f"w=1 exceeded 4b zeros: {zcnt} > {4*b}"
                if zcnt > max_z:
                    max_z = zcnt
        print(f"  M={M:2d} w=1 check (90 random products, b=2..4): max zeros = {max_z} <= 4b always [OK]")

    # Explicit w=2, b=3, k=4 constructions via exact linear solve on M_1 (16 linear vars)
    for M in [13, 19, 29]:
        p, _, _, _, pts = curves[M]
        half = (M - 1) // 2
        I = list(range(1, half + 1))
        Ic = list(range(half + 1, M))
        feats = [[v4(pts[(x * pow(2, l, M)) % M], p) for l in range(3)] for x in range(1, M)]
        found_sep = False
        found_exact = (M != 13)
        for _ in range(60):
            r_top = [rng.randrange(p) for _ in range(8)]
            c_bot = [rng.randrange(p) for _ in range(8)]
            A_all = []
            for idx in range(M - 1):
                f0, f1, f2 = feats[idx]
                rt = [sum(r_top[4 * r + t] * f2[t] for t in range(4)) % p for r in range(2)]
                cb = [sum(c_bot[4 * c + t] * f0[t] for t in range(4)) % p for c in range(2)]
                row = []
                for r in range(2):
                    for c in range(2):
                        rc = (rt[r] * cb[c]) % p
                        for t in range(4):
                            row.append((rc * f1[t]) % p)
                A_all.append(row)
            if not found_sep:
                A_ic = [A_all[x - 1] for x in Ic]
                _, basis = rank_and_nullspace_mod_p(A_ic, p)
                if basis:
                    for _ in range(40):
                        coeffs = [rng.randrange(p) for _ in range(len(basis))]
                        m1 = [sum(coeffs[j] * basis[j][k] for j in range(len(basis))) % p for k in range(16)]
                        params = r_top + m1 + c_bot
                        vals, _ = abp_eval_and_jac(feats, params, 2, 3, p)
                        if all(vals[x - 1] == 0 for x in Ic) and all(vals[x - 1] != 0 for x in I):
                            found_sep = True
                            print(f"  Explicit w=2,b=3,k=4 ZERO-SEPARATING ABP on M={M:2d} (p={p:2d}): verified on all {M-1} points [OK]")
                            break
            if not found_exact:
                sol_I = solve_mod_p(A_all, [1] * half + [0] * (M - 1 - half), p)
                sol_P = solve_mod_p(A_all, [1] + [0] * (M - 2), p)
                if sol_I is not None and sol_P is not None:
                    vI, _ = abp_eval_and_jac(feats, r_top + sol_I + c_bot, 2, 3, p)
                    vP, _ = abp_eval_and_jac(feats, r_top + sol_P + c_bot, 2, 3, p)
                    assert vI == [1] * half + [0] * (M - 1 - half)
                    assert vP == [1] + [0] * (M - 2)
                    found_exact = True
                    print(f"  Explicit w=2,b=3,k=4 EXACT 1_I AND EXACT 1_{{Q=P}} ABPs on M=13 (p=11): verified on all 12 points [OK]")
            if found_sep and found_exact:
                break
        assert found_sep and found_exact

    # -------------------------------------------------------------------------
    # TEST A4: Mersenne Vanishing Counterexample (M=31, b=5, w=2, k=2) & RBG Wall
    # -------------------------------------------------------------------------
    print("\n[Test A4] Mersenne Vanishing Witness (M=31) & RBG Zero-Pattern Wall")
    p31, _, _, _, pts31 = curves[31]
    assert pow(2, 5, 31) == 1
    # F(Q) = x([32]Q) - x(Q) realized as width-2, depth-6, k=2 dyadic ABP:
    #   [x([32]Q), 1] * I * I * I * I * [1, -x(Q)]^T
    for x in range(1, 31):
        val = (pts31[(x * 32) % 31][0] - pts31[x][0]) % p31
        assert val == 0
    lead_laurent = (pow(4, -5, p31) - 1) % p31
    assert lead_laurent != 0
    print(f"  M=31 (p={p31}): F(Q)=x([32]Q)-x(Q) (w=2, b=6, k=2) vanishes on all 30/30 pts, leading z^(-2) coeff = {lead_laurent} != 0 [OK]")
    # RBG zero-pattern quantitative check at 256-bit M = 2^255 - 19, b = 256, w = 256 (poly(n)):
    # log2(binom((M-1)b + D, D)) <= D * log2(e * (M*b + D) / D) << M - 1
    b_256 = 256
    w_256 = 256
    D_256 = 4 * (b_256 - 2) * w_256 * w_256 + 8 * w_256
    # log2(e * M * b / D) ~ 255 + 8 - log2(D) + 1.443 < 265
    log2_rbg_upper = D_256 * (255 + math.log2(math.e * b_256 / D_256))
    assert log2_rbg_upper < 2 ** 35  # ~1.59e10 bits << 2^255 - 20 bits needed to realize all subsets!
    print(f"  RBG bound at 256-bit M, b=w=256 (D={D_256}): log2(#zero-patterns) <= {log2_rbg_upper:.3e} << 2^255 - 20 [OK]")

    # -------------------------------------------------------------------------
    # TEST A5: Regression Checks for Astra #063 / audit056a.md Counterexamples
    #          (Single-target exact 1_I at dim(P-)<H, b<=log2(M)/2 zero-sep,
    #           sign-orbit matrix D_M rank, & universal pole bound 4(4^b-1)/3 > H)
    # -------------------------------------------------------------------------
    print("\n[Test A5] Astra #063 (audit056a.md) Counterexamples & Repaired Thm A1 Checks")
    # (1) E/F_47: y^2 = x^3 + x + 4, M = 59, P = (44, 31), b = 3 (H = 29, dim P- = 28 < 29)
    p59, a59, b59, M59, P59 = 47, 1, 4, 59, (44, 31)
    assert (4 * a59 ** 3 + 27 * b59 ** 2) % p59 != 0
    assert (P59[1] ** 2 - P59[0] ** 3 - a59 * P59[0] - b59) % p59 == 0
    pts59 = [None] * M59
    cur = P59
    for k in range(1, M59):
        pts59[k] = cur
        cur = ec_add(cur, P59, a59, p59)
    assert cur is None and len(set(pts59[1:])) == M59 - 1
    H59 = (M59 - 1) // 2  # 29
    odd_words3 = [t for t in product(range(4), repeat=3) if t.count(2) % 2 == 1]
    assert len(odd_words3) == 28
    feats59 = [[v4(pts59[(x * pow(2, l, M59)) % M59], p59) for l in range(3)] for x in range(1, M59)]
    W59 = []
    for x in range(1, H59 + 1):
        fl = feats59[x - 1]
        W59.append([(fl[0][t[0]] * fl[1][t[1]] * fl[2][t[2]]) % p59 for t in odd_words3])
    rk_W59 = rank_mod_p(W59, p59)
    rk_W59_aug = rank_mod_p([row + [1] for row in W59], p59)
    c59 = solve_mod_p(W59, [1] * H59, p59)
    assert rk_W59 == 28 and rk_W59_aug == 28 and c59 is not None
    # Verify explicit width-4, depth-3, k=4 dyadic ABP via our own abp_eval_and_jac
    inv2_47 = pow(2, -1, p59)
    r_top_id = [1 if r == t else 0 for r in range(4) for t in range(4)]
    c_bot_id = [1 if i == t else 0 for i in range(4) for t in range(4)]
    coeff_map59 = {w_tup: val for w_tup, val in zip(odd_words3, c59)}
    coeff_map59[(0, 0, 0)] = (coeff_map59.get((0, 0, 0), 0) + 1) % p59
    m1_59 = [0] * (4 * 4 * 4)
    for r in range(4):       # layer 2 index
        for c_col in range(4):  # layer 0 index
            for t in range(4):  # layer 1 index
                m1_59[4 * (r * 4 + c_col) + t] = (coeff_map59.get((c_col, t, r), 0) * inv2_47) % p59
    vals59, _ = abp_eval_and_jac(feats59, r_top_id + m1_59 + c_bot_id, 4, 3, p59)
    assert vals59 == [1] * H59 + [0] * H59
    # All-generator sign matrix D_59: rank_F47(D_59) == 29 > 28, only 1 of 29 generator sign rows solvable!
    D59 = [[1 if (i * j) % M59 <= H59 else (p59 - 1) for j in range(1, H59 + 1)] for i in range(1, H59 + 1)]
    rk_D59 = rank_mod_p(D59, p59)
    solvable_gens = [a_gen for a_gen, row in enumerate(D59, 1) if solve_mod_p(W59, row, p59) is not None]
    assert rk_D59 == H59 and solvable_gens == [1]
    print(f"  E/F_47, M=59, P=(44,31), b=3: rk(W)=rk([W|1])={rk_W59}<{H59}, explicit w=4 exact 1_I verified on 58/58 pts; rk(D_59)={rk_D59} (solvable gens={solvable_gens}) [OK]")

    # (2) E/F_11: y^2 = x^3 + 2x + 4, M = 17, P = (0, 9), b = 2 (4^2 = 16 < 17, yet 4(4^2-1)/3 = 20 > 8 = H!)
    p17, a17, b17, M17, P17 = 11, 2, 4, 17, (0, 9)
    assert (4 * a17 ** 3 + 27 * b17 ** 2) % p17 != 0
    assert (P17[1] ** 2 - P17[0] ** 3 - a17 * P17[0] - b17) % p17 == 0
    pts17 = [None] * M17
    cur = P17
    for k in range(1, M17):
        pts17[k] = cur
        cur = ec_add(cur, P17, a17, p17)
    assert cur is None and len(set(pts17[1:])) == M17 - 1
    H17 = (M17 - 1) // 2  # 8
    assert 4 ** 2 < M17 and (4 * (4 ** 2 - 1)) // 3 == 20 > H17
    # Principal divisor sum check: sum_{Q in -I} Q = [8^{-1} mod M]P != O
    neg_sum_idx = (-H17 * (H17 + 1) // 2) % M17
    assert neg_sum_idx == pow(8, -1, M17) and neg_sum_idx != 0
    even_words2 = [t for t in product(range(4), repeat=2) if t.count(2) % 2 == 0]
    feats17 = [[v4(pts17[(x * pow(2, l, M17)) % M17], p17) for l in range(2)] for x in range(1, M17)]
    E17 = [[(feats17[x - 1][0][t[0]] * feats17[x - 1][1][t[1]]) % p17 for t in even_words2] for x in range(1, H17 + 1)]
    # Solve G([x]P) = y([x]P) on I so G(-Q) + y(-Q) = G(Q) - y(Q) = 0 on -I and G(Q) + y(Q) = 2 y(Q) != 0 on I!
    y_I17 = [pts17[x][1] % p17 for x in range(1, H17 + 1)]
    c17_even = solve_mod_p(E17, y_I17, p17)
    assert c17_even is not None
    # Build explicit width-4, depth-2, k=4 dyadic ABP for G + y via abp_eval_and_jac
    cmap17 = {w_tup: val for w_tup, val in zip(even_words2, c17_even)}
    cmap17[(2, 0)] = (cmap17.get((2, 0), 0) + 1) % p17  # add +y(Q)
    r_top_17 = [cmap17.get((c_col, t), 0) for c_col in range(4) for t in range(4)]
    vals17, _ = abp_eval_and_jac(feats17, r_top_17 + c_bot_id, 4, 2, p17)
    assert all(v != 0 for v in vals17[:H17]) and all(v == 0 for v in vals17[H17:])
    assert vals17 == [7, 7, 4, 9, 1, 5, 3, 2, 0, 0, 0, 0, 0, 0, 0, 0]
    print(f"  E/F_11, M=17, P=(0,9), b=2 (4^b=16<17, pole deg=20>H=8): explicit w=4 zero-separator verified: {vals17} [OK]")


# =============================================================================
# PART II: LOOPHOLE B — STRUCTURED EVALUATION OF KILTZ'S Y^2=(B^2)^g FREQUENCIES
# =============================================================================

def build_shell_d2(A_rad: int, R2: int):
    lim = int(math.isqrt(R2))
    by_j1 = {}
    for v in range(-lim, lim + 1):
        for w in range(-lim, lim + 1):
            j = v * v + w * w
            if j <= R2:
                u = v + A_rad * w
                by_j1.setdefault(j, {})
                by_j1[j][u] = by_j1[j].get(u, 0) + 1
    shell = {}
    for ja, ca in by_j1.items():
        for jb, cb in by_j1.items():
            if ja + jb > R2:
                continue
            dm = shell.setdefault(ja + jb, {})
            for ua, ma in ca.items():
                for ub, mb in cb.items():
                    dm[(ua, ub)] = dm.get((ua, ub), 0) + ma * mb
    return shell


def run_loophole_b_tests():
    print("\n" + "=" * 78)
    print("PART II (LOOPHOLE B): KILTZ Y^2=(B^2)^g FREQUENCY TENSOR COMPRESSION WALLS")
    print("=" * 78)

    # -------------------------------------------------------------------------
    # TEST B1: Full Rank (C & exact F_q), Flat Spectrum, & Full-Rank Butterfly Blocks
    # -------------------------------------------------------------------------
    print("\n[Test B1] 2-Level Kiltz Multi-Mark Tensor (C rank, exact F_q rank, DFT Butterfly)")
    ell = 1009
    mod = ell - 1  # 1008 = 2^4 * 3^2 * 7
    assert is_prime(ell)
    # Primitive 1008-th root of unity in F_1009
    zeta = None
    for g_cand in range(2, ell):
        if all(pow(g_cand, mod // pf, ell) != 1 for pf in (2, 3, 7)):
            zeta = g_cand
            break
    assert zeta is not None
    z_tbl = [1] * mod
    for k in range(1, mod):
        z_tbl[k] = (z_tbl[k - 1] * zeta) % ell
    exp_tbl = [cmath.exp(2j * math.pi * r / mod) for r in range(mod)]

    for A_rad, R2 in [(2, 8), (3, 12), (4, 16)]:
        B = A_rad * A_rad + 1
        assert B == A_rad * A_rad + 1
        shell = build_shell_d2(A_rad, R2)
        js = sorted(shell.keys())
        m = len(js)
        sizes = [sum(shell[j].values()) for j in js]

        # Kiltz global quadratic phase Q(y1, y2) = 3 y1^2 + 5 y1 y2 + 7 y2^2, y = u0 + B u1
        nz0_c = [[(u1, u2, mult * exp_tbl[(3 * u1 * u1 + 5 * u1 * u2 + 7 * u2 * u2) % mod])
                  for (u1, u2), mult in shell[j].items()] for j in js]
        nz1_c = [[(u1, u2, mult * exp_tbl[(B * B * (3 * u1 * u1 + 5 * u1 * u2 + 7 * u2 * u2)) % mod])
                  for (u1, u2), mult in shell[j].items()] for j in js]
        nz0_q = [[(u1, u2, (mult * z_tbl[(3 * u1 * u1 + 5 * u1 * u2 + 7 * u2 * u2) % mod]) % ell)
                  for (u1, u2), mult in shell[j].items()] for j in js]
        nz1_q = [[(u1, u2, (mult * z_tbl[(B * B * (3 * u1 * u1 + 5 * u1 * u2 + 7 * u2 * u2)) % mod]) % ell)
                  for (u1, u2), mult in shell[j].items()] for j in js]

        T_c = [[0j] * m for _ in range(m)]
        T_q = [[0] * m for _ in range(m)]
        for r0 in range(m):
            for r1 in range(m):
                sc = 0j
                for a1, a2, w0 in nz0_c[r0]:
                    c1 = (B * (6 * a1 + 5 * a2)) % mod
                    c2 = (B * (5 * a1 + 14 * a2)) % mod
                    sub = 0j
                    for b1, b2, w1 in nz1_c[r1]:
                        sub += exp_tbl[(c1 * b1 + c2 * b2) % mod] * w1
                    sc += w0 * sub
                T_c[r0][r1] = sc

                sq = 0
                for a1, a2, w0 in nz0_q[r0]:
                    c1 = (B * (6 * a1 + 5 * a2)) % mod
                    c2 = (B * (5 * a1 + 14 * a2)) % mod
                    sub = 0
                    for b1, b2, w1 in nz1_q[r1]:
                        sub = (sub + z_tbl[(c1 * b1 + c2 * b2) % mod] * w1) % ell
                    sq = (sq + w0 * sub) % ell
                T_q[r0][r1] = sq

        sv_raw = svd_singular_values_and_right_vecs(T_c)
        rk_c = sum(1 for s in sv_raw if s > 1e-6 * sv_raw[0])
        rk_q = rank_mod_p(T_q, ell)
        assert rk_c == m and rk_q == m, f"Rank drop at B={B}: C={rk_c}, F_q={rk_q}, m={m}"

        T_norm = [[T_c[i][j] / math.sqrt(sizes[i] * sizes[j]) for j in range(m)] for i in range(m)]
        sv_norm = svd_singular_values_and_right_vecs(T_norm)
        cond_norm = sv_norm[0] / sv_norm[-1]

        # Frequency-domain unitary DFT matrix M_dft = U T_norm U^T -> check off-diagonal block rank
        U = [[cmath.exp(-2j * math.pi * b * j / m) / math.sqrt(m) for j in range(m)] for b in range(m)]
        UT = [[sum(U[b][k] * T_norm[k][j] for k in range(m)) for j in range(m)] for b in range(m)]
        M_dft = [[sum(UT[b0][k] * U[b1][k] for k in range(m)) for b1 in range(m)] for b0 in range(m)]
        h = m // 2
        off_UR = [[M_dft[r][c] for c in range(h, m)] for r in range(h)]
        sv_off = svd_singular_values_and_right_vecs(off_UR)
        rk_off = sum(1 for s in sv_off if s > 1e-5 * sv_off[0])
        assert rk_off == h and sv_off[-1] / sv_off[0] > 0.01
        print(
            f"  d=2, A={A_rad}, B=A^2+1={B:2d}, R2={R2:2d}, m={m:2d}: rk_C={rk_c}/{m}, rk_F_{ell}={rk_q}/{m}, "
            f"norm_cond={cond_norm:8.2f}, DFT_offdiag({h}x{m-h}) rk={rk_off}/{h} (sv_min/sv_max={sv_off[-1]/sv_off[0]:.4f}) [OK]"
        )

    # Exact Q_0=0 & d=1 scope qualifications (exact mod-p integer rank, zero float noise!)
    by_j_d1 = {}
    for v in range(-3, 4):
        for w in range(-3, 4):
            j = v * v + w * w
            if j <= 8:
                by_j_d1.setdefault(j, []).append(v + 2 * w)
    js_c = sorted(by_j_d1.keys())
    T_full_q = [[len(by_j_d1[j0]) * len(by_j_d1[j1]) for j1 in js_c] for j0 in js_c]
    T_box_q = [[sum(1 for u0 in by_j_d1[j0] for u1 in by_j_d1[j1] if 0 <= u0 + 5 * u1 < 12)
                for j1 in js_c] for j0 in js_c]
    rk_full = rank_mod_p(T_full_q, 1000003)
    rk_box = rank_mod_p(T_box_q, 1000003)
    assert rk_full == 1 and rk_box == 3
    print(f"  Scope check (d=1, B=5, Q_0=0): full-box exact rank = {rk_full}/6, carry-window exact rank = {rk_box}/6 [OK]")

    # d=1 Cauchy-Schwarz |u| rank cap at B=5, R2=16 (9 reachable norms vs <= 8 distinct |u| values, exact inc rank)
    by_j_16 = {}
    for v in range(-4, 5):
        for w in range(-4, 5):
            j = v * v + w * w
            if j <= 16:
                by_j_16.setdefault(j, []).append(abs(v + 2 * w))
    js_16 = sorted(by_j_16.keys())
    u_vals_16 = sorted(set(u for lst in by_j_16.values() for u in lst))
    inc_16 = [[lst.count(u) for u in u_vals_16] for j in js_16 for lst in [by_j_16[j]]]
    rk_inc_16 = rank_mod_p(inc_16, 1000003)
    assert len(js_16) == 10 and rk_inc_16 < len(js_16)
    print(f"  Scope check (d=1, B=5, R2=16): {len(js_16)} norms vs {len(u_vals_16)} distinct |u| -> exact incidence rank = {rk_inc_16}/{len(js_16)} (d=1 cap) [OK]")

    # -------------------------------------------------------------------------
    # TEST B2: 3-Level (g=3) Tensor-Train (TT) Unfolding Full-Rank Check
    # -------------------------------------------------------------------------
    print("\n[Test B2] 3-Level (g=3) Kiltz Tensor-Train Unfoldings (7x7x7, B=5, d=2)")
    B = 5
    R2_3 = 6
    sh3 = build_shell_d2(2, R2_3)
    js3 = sorted(sh3.keys())
    m3 = len(js3)
    assert m3 == 7
    sz3 = [sum(sh3[j].values()) for j in js3]
    T3 = [[[0j] * m3 for _ in range(m3)] for _ in range(m3)]
    for r0, j0 in enumerate(js3):
        for r1, j1 in enumerate(js3):
            acc = {}
            for (a1, a2), m0 in sh3[j0].items():
                for (b1, b2), m1 in sh3[j1].items():
                    s1 = a1 + B * b1
                    s2 = a2 + B * b2
                    q01 = (3 * s1 * s1 + 5 * s1 * s2 + 7 * s2 * s2) % mod
                    key = (s1, s2)
                    acc[key] = acc.get(key, 0j) + (m0 * m1) * exp_tbl[q01]
            for r2, j2 in enumerate(js3):
                tot = 0j
                for (c1, c2), m2 in sh3[j2].items():
                    q2 = ((B ** 4) * (3 * c1 * c1 + 5 * c1 * c2 + 7 * c2 * c2)) % mod
                    w2 = m2 * exp_tbl[q2]
                    k1 = (B * B * (6 * c1 + 5 * c2)) % mod
                    k2 = (B * B * (5 * c1 + 14 * c2)) % mod
                    sub = 0j
                    for (s1, s2), w01 in acc.items():
                        sub += w01 * exp_tbl[(k1 * s1 + k2 * s2) % mod]
                    tot += w2 * sub
                T3[r0][r1][r2] = tot
    M_0_12 = [[T3[r0][r1][r2] / math.sqrt(sz3[r0] * sz3[r1] * sz3[r2])
               for r1 in range(m3) for r2 in range(m3)] for r0 in range(m3)]
    M_01_2 = [[T3[r0][r1][r2] / math.sqrt(sz3[r0] * sz3[r1] * sz3[r2])
               for r2 in range(m3)] for r0 in range(m3) for r1 in range(m3)]
    sv_u1 = svd_singular_values_and_right_vecs(M_0_12)
    sv_u2 = svd_singular_values_and_right_vecs(M_01_2)
    rk_u1 = sum(1 for x in sv_u1 if x > 1e-6 * sv_u1[0])
    rk_u2 = sum(1 for x in sv_u2 if x > 1e-6 * sv_u2[0])
    cond_u1 = sv_u1[0] / sv_u1[-1]
    cond_u2 = sv_u2[0] / sv_u2[-1]
    assert rk_u1 == 7 and rk_u2 == 7 and cond_u1 < 25.0 and cond_u2 < 25.0
    print(f"  TT unfolding (0 | 1,2): rk={rk_u1}/7, cond={cond_u1:.2f}, sv={[round(x, 3) for x in sv_u1]} [OK]")
    print(f"  TT unfolding (0,1 | 2): rk={rk_u2}/7, cond={cond_u2:.2f}, sv={[round(x, 3) for x in sv_u2]} [OK]")

    # -------------------------------------------------------------------------
    # TEST B3: Damped-Matrix Fake-Low-Rank Trap (arithmetic.tex eq. 56)
    # -------------------------------------------------------------------------
    print("\n[Test B3] Damped-Matrix Fake-Low-Rank Trap (arithmetic.tex eq. 56, P_f=3.0)")
    m_d = 9
    sh_d = build_shell_d2(2, 8)
    js_d = sorted(sh_d.keys())
    ell_d = 101
    mod_d = ell_d - 1
    exp_d = [cmath.exp(2j * math.pi * r / mod_d) for r in range(mod_d)]
    T_d = [[0j] * m_d for _ in range(m_d)]
    for r0, j0 in enumerate(js_d):
        for r1, j1 in enumerate(js_d):
            s = 0j
            for (a1, a2), m0 in sh_d[j0].items():
                q0 = (3 * a1 * a1 + 5 * a1 * a2 + 7 * a2 * a2) % mod_d
                c1 = (11 * a1 + 17 * a2) % mod_d
                c2 = (13 * a1 + 19 * a2) % mod_d
                sub = 0j
                for (b1, b2), m1 in sh_d[j1].items():
                    q1 = (23 * b1 * b1 + 29 * b1 * b2 + 31 * b2 * b2) % mod_d
                    sub += m1 * exp_d[(q0 + c1 * b1 + c2 * b2 + q1) % mod_d]
                s += m0 * sub
            T_d[r0][r1] = s
    P_f = 3.0
    D_vec = [math.exp(-math.pi * P_f * j / (8 + 1)) for j in js_d]
    F_mat = [[cmath.exp(2j * math.pi * b * r / m_d) for r in range(m_d)] for b in range(m_d)]
    TD = [[D_vec[r0] * T_d[r0][r1] * D_vec[r1] for r1 in range(m_d)] for r0 in range(m_d)]
    FTD = [[sum(F_mat[b0][r0] * TD[r0][r1] for r0 in range(m_d)) for r1 in range(m_d)] for b0 in range(m_d)]
    W_mat = [[sum(FTD[b0][r1] * F_mat[b1][r1] for r1 in range(m_d)) for b1 in range(m_d)] for b0 in range(m_d)]
    sv_W, vecs_W = svd_singular_values_and_right_vecs(W_mat, want_vecs=True)
    a_vec = [1.0, -2.0, 3.0, -1.0, 2.0, -3.0, 1.0, 2.0, 1.0]
    w_hat = [sum(F_mat[b][r].conjugate() * (a_vec[r] / D_vec[r]) for r in range(m_d)) / m_d for b in range(m_d)]
    exact_val = sum(a_vec[r0] * T_d[r0][r1] * a_vec[r1] for r0 in range(m_d) for r1 in range(m_d))
    w_val = sum(w_hat[b0] * W_mat[b0][b1] * w_hat[b1] for b0 in range(m_d) for b1 in range(m_d))
    assert abs(w_val - exact_val) < 1e-6
    assert sv_W[-1] / sv_W[0] < 1e-4
    print(f"  Exact Parseval check: |w_hat^T W w_hat - a^T T a| = {abs(w_val - exact_val):.2e}")
    print(f"  Damped W raw sv_min/sv_max = {sv_W[-1]/sv_W[0]:.2e} (looks exponentially low-rank!)")
    for r_trunc in [2, 4, 6, 8, 9]:
        W_r = [[0j] * m_d for _ in range(m_d)]
        for k in range(r_trunc):
            vk = vecs_W[k]
            Wvk = [sum(W_mat[i][j] * vk[j] for j in range(m_d)) for i in range(m_d)]
            for i in range(m_d):
                for j in range(m_d):
                    W_r[i][j] += Wvk[i] * vk[j].conjugate()
        approx_val = sum(w_hat[b0] * W_r[b0][b1] * w_hat[b1] for b0 in range(m_d) for b1 in range(m_d))
        err = abs(approx_val - exact_val)
        sv_drop = sv_W[r_trunc] / sv_W[0] if r_trunc < m_d else 0.0
        if r_trunc < m_d:
            assert err > 10.0, f"Expected catastrophic error at rank {r_trunc}, got {err}"
        else:
            assert err < 1e-6
        print(f"    rank-{r_trunc} trunc of W: omitted_sv/sv0 = {sv_drop:.2e} -> actual error = {err:.2e} [OK]")

    # -------------------------------------------------------------------------
    # TEST B4: Single-Gaussian Poisson Non-Commutation Obstruction
    # -------------------------------------------------------------------------
    print("\n[Test B4] Single-Gaussian Poisson Non-Commutation Obstruction (y-only vs indep-mark)")
    B_g, A_g, ell_g, rho = 5, 2, 101, 2
    f_pow = lambda e: pow(rho, e % (ell_g - 1), ell_g)
    exact_y_sum = sum(f_pow(y * y) for y in range(20))
    eps = 1.0 / (10.0 * B_g)
    gauss_y_only = 0.0
    gauss_indep = 0.0
    norm_fac = B_g * eps
    for v in range(-45, 46):
        for w in range(-45, 46):
            wt = norm_fac * math.exp(-math.pi * eps * (v * v + w * w))
            if wt < 1e-16:
                continue
            u = v + A_g * w
            z_lo = math.ceil(-u / B_g)
            z_hi = math.floor((19 - u) / B_g)
            for z in range(z_lo, z_hi + 1):
                y = u + B_g * z
                gauss_y_only += wt * f_pow(y * y)
                # Independent-mark / truncated-node phase ([V^B]_K(lam) != [V]_K(lam)^B):
                gauss_indep += wt * f_pow((u + 7 * z) ** 2)
    err_y = abs(gauss_y_only - exact_y_sum)
    err_ind = abs(gauss_indep - exact_y_sum)
    assert err_y < 1e-9 and err_ind > 50.0
    print(f"  Exact sum = {exact_y_sum}; 1-Gaussian (y-only): {gauss_y_only:.8f} (err={err_y:.2e} -> WORKS)")
    print(f"  1-Gaussian (indep-mark / node): {gauss_indep:.8f} (err={err_ind:.2e} >> 1/4 -> FAILS) [OK]")

    # -------------------------------------------------------------------------
    # TEST B5: Gamma_0(4B) Symmetrization Conservation Law (B=17, 37, h=2)
    # -------------------------------------------------------------------------
    print("\n[Test B5] Gamma_0(4B) Symmetrization Conservation Law (h=2)")
    def compute_1d_all(A_val, max_j):
        B_val = A_val * A_val + 1
        lim = int(math.isqrt(max_j))
        tbl = [[0] * (max_j + 1) for _ in range(B_val)]
        for v in range(-lim, lim + 1):
            v2 = v * v
            for w in range(-lim, lim + 1):
                j = v2 + w * w
                if j <= max_j:
                    tbl[(v + A_val * w) % B_val][j] += 1
        return B_val, tbl

    def poly_mul(p1, p2, max_j):
        res = [0] * (max_j + 1)
        for i, a in enumerate(p1):
            if not a:
                continue
            for k in range(max_j + 1 - i):
                b = p2[k]
                if b:
                    res[i + k] += a * b
        return res

    def min_H_and_dim(rows, max_j, p_mod=1000003):
        R = len(rows)
        basis = []
        ones = [1] * R
        def red(vec):
            v = vec[:]
            for pr, bv in basis:
                f = v[pr]
                if f:
                    v = [(v[i] - f * bv[i]) % p_mod for i in range(R)]
            return v
        first_H = None
        for j in range(max_j + 1):
            v = red([rows[r][j] % p_mod for r in range(R)])
            piv = next((i for i in range(R) if v[i] != 0), -1)
            if piv != -1:
                inv = pow(v[piv], -1, p_mod)
                basis.append((piv, [(x * inv) % p_mod for x in v]))
            if first_H is None and all(x == 0 for x in red(ones)):
                first_H = j
        return first_H, len(basis)

    for A_val, exp_unavg, exp_sym in [(4, (10, 15), (5, 5)), (6, (40, 54), (6, 6))]:
        B_val, tbl = compute_1d_all(A_val, 120)
        # Unaveraged Gamma_1(4B) distinct Z[i]^* orbits
        orbs = []
        seen_1d = set()
        for z in range(B_val):
            o = tuple(sorted(set([(z * m) % B_val for m in (1, B_val - 1, A_val, B_val - A_val)])))
            if o not in seen_1d:
                seen_1d.add(o)
                orbs.append(o[0])
        unavg_rows = [poly_mul(tbl[orbs[i]], tbl[orbs[k]], 120)
                      for i in range(len(orbs)) for k in range(i, len(orbs))]
        H_un, D_un = min_H_and_dim(unavg_rows, 120)
        # Gamma_0(4B) averaged over a in (Z/B)^*
        sym_rows = [
            [(B_val - 1) * x for x in poly_mul(tbl[0], tbl[0], 120)],
            poly_mul(tbl[0], [sum(tbl[a][j] for a in range(1, B_val)) for j in range(121)], 120),
        ]
        seen_r = set()
        for r in range(1, B_val):
            inv_r = pow(r, -1, B_val)
            o = tuple(sorted(set(
                [(r * m) % B_val for m in (1, B_val - 1, A_val, B_val - A_val)] +
                [(inv_r * m) % B_val for m in (1, B_val - 1, A_val, B_val - A_val)]
            )))
            if o in seen_r:
                continue
            seen_r.add(o)
            row = [0] * 121
            for a in range(1, B_val):
                pr = poly_mul(tbl[a], tbl[(a * r) % B_val], 120)
                for j in range(121):
                    row[j] += pr[j]
            sym_rows.append(row)
        H_sym, D_sym = min_H_and_dim(sym_rows, 120)
        assert (H_un, D_un) == exp_unavg and (H_sym, D_sym) == exp_sym
        a_orbits = (B_val - 1) // 4
        assert a_orbits * H_sym >= H_un
        print(
            f"  B={B_val:2d} (h=2): Gamma_1(4B) (H={H_un:2d}, dim={D_un:2d}) -> "
            f"Gamma_0(4B) (H_sym={H_sym}, dim={D_sym}) x (phi(B)/4={a_orbits}) = {a_orbits*H_sym} >= {H_un} [OK]"
        )
    # Exact index identity: [SL_2(Z):Gamma_0(4B)] * (phi(B)/4) = (3/2) * J_2(B) = Theta(B^2), no log log B!
    for B_odd in [5, 17, 25, 37, 65]:
        # prime divisors of B_odd
        tmp = B_odd
        pfs = set()
        d_f = 2
        while d_f * d_f <= tmp:
            while tmp % d_f == 0:
                pfs.add(d_f)
                tmp //= d_f
            d_f += 1
        if tmp > 1:
            pfs.add(tmp)
        idx_gamma0_4B = 6 * B_odd
        phi_B = B_odd
        J2_B = B_odd * B_odd
        for pf in pfs:
            idx_gamma0_4B = (idx_gamma0_4B // pf) * (pf + 1)
            phi_B = (phi_B // pf) * (pf - 1)
            J2_B = (J2_B // (pf * pf)) * (pf * pf - 1)
        assert 4 * (3 * J2_B) == 2 * (idx_gamma0_4B * phi_B)
    print("  Exact modular index identity [SL2(Z):Gamma_0(4B)] * (phi(B)/4) == (3/2)*J_2(B) == Theta(B^2) verified [OK]")

    # -------------------------------------------------------------------------
    # TEST B6: Independent Verification of Astra #064/#065 Analytic Multilevel
    #          Rank Theorem (Y^{1-o(1)}) & Order-3 Active-Phase Rank<=d+1 Counterexample
    # -------------------------------------------------------------------------
    print("\n[Test B6] Astra #064/#065 Analytic Multilevel Rank Theorem & Order-3 Counterexample")

    def four_squares_rep(n_val: int):
        lim = int(math.isqrt(n_val))
        for a in range(lim + 1):
            for b in range(a, lim + 1):
                if a * a + b * b > n_val:
                    break
                for c in range(b, lim + 1):
                    rem = n_val - a * a - b * b - c * c
                    if rem < c * c:
                        break
                    d = int(math.isqrt(rem))
                    if d * d == rem:
                        return (a, b, c, d)
        raise RuntimeError(n_val)

    def one_level_states(A_val: int, J_val: int):
        R = int(math.isqrt(J_val))
        out = []
        for v in range(-R, R + 1):
            v2 = v * v
            for w in range(-R, R + 1):
                j = v2 + w * w
                if j <= J_val:
                    out.append((j, v + A_val * w))
        return out

    # (1) Proposition 1: unit-triangular (J+1)^k minor of C_j(y) for even A>=4, B=A^2+1, d=4, J<=B^2/64
    for A_val, J_val, k_val in [(4, 4, 1), (4, 4, 2), (4, 2, 3), (6, 12, 2)]:
        B_val = A_val * A_val + 1
        assert 64 * J_val <= B_val * B_val
        st = one_level_states(A_val, J_val)
        tbl_1d = {}
        for seq in product(st, repeat=k_val):
            y_val = sum(u * (B_val ** l) for l, (_, u) in enumerate(seq))
            js_tup = tuple(j for j, _ in seq)
            dm = tbl_1d.setdefault(y_val, {})
            dm[js_tup] = dm.get(js_tup, 0) + 1
        labels_k = sorted(product(range(J_val + 1), repeat=k_val), key=lambda z: z[::-1])
        seen_cols = set()
        for tgt in labels_k:
            ws = [four_squares_rep(j) for j in tgt]
            col_y = tuple(A_val * sum((B_val ** l) * ws[l][coord] for l in range(k_val)) for coord in range(4))
            assert col_y not in seen_cols
            seen_cols.add(col_y)
            # 4-coordinate convolution truncated at max(j_l) <= J_val
            acc = {(0,) * k_val: 1}
            for yc in col_y:
                nxt = {}
                for a_t, ca in acc.items():
                    for b_t, cb in tbl_1d[yc].items():
                        c_t = tuple(a_t[idx] + b_t[idx] for idx in range(k_val))
                        if max(c_t) <= J_val:
                            nxt[c_t] = nxt.get(c_t, 0) + ca * cb
                acc = nxt
            assert acc.get(tgt, 0) == 1
            assert all(j_t[::-1] >= tgt[::-1] for j_t in acc)
        assert len(seen_cols) == (J_val + 1) ** k_val
        print(f"  Prop 1 unit-triangular minor: A={A_val}, B={B_val:2d}, k={k_val}, J={J_val:2d} -> exact det=1 minor of size {len(seen_cols)} [OK]")

    # (2) Propositions 2-3 & Section 4: generic paired/global full rank (J+1)^k vs order-3 active phase rank <= d+1 = 5
    def build_multilevel_phase_mat(A_val: int, J_val: int, k_val: int, p_mod: int, z_base: int, paired: bool):
        B_val = A_val * A_val + 1
        assert 64 * J_val <= B_val * B_val
        st = one_level_states(A_val, J_val)
        L_box = B_val ** (2 * k_val + 1)
        c1 = {}
        for seq in product(st, repeat=2 * k_val):
            js_tup = tuple(j for j, _ in seq)
            us = tuple(u for _, u in seq)
            raw = sum(us[l] * (B_val ** l) for l in range(2 * k_val))
            assert abs(raw) < L_box
            expo = sum((us[i] + us[i + k_val]) ** 2 for i in range(k_val)) if paired else (raw * raw)
            c1[js_tup] = (c1.get(js_tup, 0) + pow(z_base, expo, p_mod)) % p_mod
        # Square twice in truncated norm-tuple ring -> d = 4 coordinates
        cur = c1
        for _ in range(2):
            nxt = {}
            for a_t, va in cur.items():
                if not va:
                    continue
                for b_t, vb in cur.items():
                    if not vb:
                        continue
                    c_t = tuple(a_t[idx] + b_t[idx] for idx in range(2 * k_val))
                    if max(c_t) <= J_val:
                        nxt[c_t] = (nxt.get(c_t, 0) + va * vb) % p_mod
            cur = nxt
        labels_k = list(product(range(J_val + 1), repeat=k_val))
        return [[cur.get(a_t + b_t, 0) for b_t in labels_k] for a_t in labels_k]

    omega3_1009 = next(x for x in range(2, ell) if pow(x, 3, ell) == 1)
    assert omega3_1009 != 1 and pow(omega3_1009, 3, ell) == 1
    for J_val, k_val, exp_rk_ord3 in [(4, 1, 5), (4, 2, 5), (1, 3, 4)]:
        r_full = (J_val + 1) ** k_val
        mat_glob = build_multilevel_phase_mat(4, J_val, k_val, ell, 11, paired=False)
        mat_pair = build_multilevel_phase_mat(4, J_val, k_val, ell, 11, paired=True)
        mat_ord3 = build_multilevel_phase_mat(4, J_val, k_val, ell, omega3_1009, paired=False)
        rk_g = rank_mod_p(mat_glob, ell)
        rk_p = rank_mod_p(mat_pair, ell)
        rk_3 = rank_mod_p(mat_ord3, ell)
        assert rk_g == r_full and rk_p == r_full and rk_3 == exp_rk_ord3 and rk_3 <= 5
        # Verify Kronecker factorization for paired short-exponent phase when k > 1
        if k_val > 1:
            t1 = build_multilevel_phase_mat(4, J_val, 1, ell, 11, paired=True)
            labs = list(product(range(J_val + 1), repeat=k_val))
            for ri, u_t in enumerate(labs):
                for ci, v_t in enumerate(labs):
                    prod_val = 1
                    for uu, vv in zip(u_t, v_t):
                        prod_val = (prod_val * t1[uu][vv]) % ell
                    assert mat_pair[ri][ci] == prod_val
        print(
            f"  Props 2-3 & Sec 4 (B=17, d=4, J={J_val}, k={k_val}, size={r_full:2d}): "
            f"rk_global={rk_g}/{r_full}, rk_paired={rk_p}/{r_full}, rk_ord3_active={rk_3} <= d+1=5 [OK]"
        )


if __name__ == "__main__":
    run_loophole_a_tests()
    run_loophole_b_tests()
    print("\nALL ROUND-3 FRONTIER B2 ASSERTIONS PASSED (EXIT 0).")
