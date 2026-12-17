"""
Exploration script 1: Exact verification of H_b(Z, t) = Theta(Z^b, t) / Theta(Z, t),
its factorizations F1 * F2, Kronecker expansions, and exact Laurent/t-degree supports.
"""
from collections import defaultdict
import math

def T(l):
    return l * (l - 1) // 2

def SGN(k):
    return 1 if (k & 1) == 0 else -1

def poly_mul(A, B, max_t):
    """Multiply Laurent polynomials in Z with power series coeffs in t up to t^max_t.
    Represented as dict: t_deg -> dict(z_deg -> int)."""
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
    clean = {}
    for tt, zd in res.items():
        d = {z: c for z, c in zd.items() if c != 0}
        if d:
            clean[tt] = d
    return clean

def theta_series(b_z, b_t, max_t):
    """Theta(Z^{b_z}, t^{b_t}) = sum_{l in Z} (-1)^l t^{b_t * T_l} Z^{b_z * l}."""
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
    """Lambda(t^{b_t}) = prod_{a>=1} (1 - t^{b_t * a})^3 as dict t_deg -> {0: coeff}."""
    res = {}
    m = 0
    while True:
        e = b_t * (m * (m + 1) // 2)
        if e > max_t:
            break
        res[e] = {0: SGN(m) * (2 * m + 1)}
        m += 1
    return res

def H_b_tate_eq126(b, max_t):
    """Compute Lambda(t) * H_b(Z, t) directly via tate.tex eq (126)-(133)."""
    res = defaultdict(lambda: defaultdict(int))
    # 1. nu = 0 paired remainder: l = -j (j >= 0), 0 <= k < b*(2j+1)
    j = 0
    while T(-j) <= max_t:
        et = T(-j)
        sgn = SGN(-j)
        for k in range(b * (2 * j + 1)):
            res[et][-b * j + k] += sgn
        j += 1
    # 2. nu > 0: k >= 0, T_l + T_{nu+1} + nu*k <= max_t
    nu = 1
    while T(nu + 1) <= max_t:
        rem1 = max_t - T(nu + 1)
        l = 0
        while True:
            ls = [0] if l == 0 else [l, -l]
            any_ok = False
            for lv in ls:
                tl = T(lv)
                if tl <= rem1:
                    any_ok = True
                    max_k = (rem1 - tl) // nu
                    sgn = SGN(lv + nu)
                    for k in range(max_k + 1):
                        res[tl + T(nu + 1) + nu * k][b * lv + k] += sgn
            if not any_ok:
                break
            l += 1
        nu += 1
    # 3. nu < 0: k < 0, chi = -1. Put nu = -m (m >= 1), k = -r (r >= 1)
    m = 1
    while T(m) + m <= max_t:
        rem1 = max_t - T(m)
        l = 0
        while True:
            ls = [0] if l == 0 else [l, -l]
            any_ok = False
            for lv in ls:
                tl = T(lv)
                if tl + m <= rem1:
                    any_ok = True
                    max_r = (rem1 - tl) // m
                    sgn = -SGN(lv - m)
                    for r in range(1, max_r + 1):
                        res[tl + T(m) + m * r][b * lv - r] += sgn
            if not any_ok:
                break
            l += 1
        m += 1
    return {tt: {z: c for z, c in zd.items() if c != 0} for tt, zd in res.items() if any(c != 0 for c in zd.values())}

def H_b_kronecker(b, max_t):
    """Alternative Kronecker expansion:
    Lambda(t) * H_b(Z, t) = sum_{l, n, k} (-1)^l chi(n, k) t^{T_l + n*k} Z^{(b-1)*(l+k) + n}."""
    res = defaultdict(lambda: defaultdict(int))
    j = 0
    while T(-j) <= max_t:
        et = T(-j)
        sgn = SGN(-j)
        for k in range(2 * j + 1):
            res[et][(b - 1) * (-j + k)] += sgn
        j += 1
    j = 0
    while T(-j) <= max_t:
        et = T(-j)
        sgn = SGN(-j)
        for n in range((b - 1) * (2 * j + 1)):
            res[et][(b - 1) * (-j) + n] += sgn
        j += 1
    th = theta_series(b - 1, 1, max_t)
    for tt, zd in th.items():
        for z, c in zd.items():
            res[tt][z] -= c
    l = 0
    while True:
        ls = [0] if l == 0 else [l, -l]
        any_ok = False
        for lv in ls:
            tl = T(lv)
            if tl + 1 <= max_t:
                any_ok = True
                rem = max_t - tl
                sgn = SGN(lv)
                for n in range(1, rem + 1):
                    for k in range(1, rem // n + 1):
                        res[tl + n * k][(b - 1) * (lv + k) + n] += sgn
        if not any_ok:
            break
        l += 1
    l = 0
    while True:
        ls = [0] if l == 0 else [l, -l]
        any_ok = False
        for lv in ls:
            tl = T(lv)
            if tl + 1 <= max_t:
                any_ok = True
                rem = max_t - tl
                sgn = -SGN(lv)
                for u in range(1, rem + 1):
                    for v in range(1, rem // u + 1):
                        res[tl + u * v][(b - 1) * (lv - v) - u] += sgn
        if not any_ok:
            break
        l += 1
    return {tt: {z: c for z, c in zd.items() if c != 0} for tt, zd in res.items() if any(c != 0 for c in zd.values())}

def F1_series(b, max_t):
    """Lambda(t^b) * Theta(W, t) / Theta(W, t^b) in variable W (b_z = 1)."""
    res = defaultdict(lambda: defaultdict(int))
    j = 0
    while T(-j) <= max_t:
        et = T(-j)
        sgn = SGN(-j)
        for k in range(2 * j + 1):
            res[et][-j + k] += sgn
        j += 1
    nu = 1
    while b * T(nu + 1) <= max_t:
        rem1 = max_t - b * T(nu + 1)
        l = 0
        while True:
            ls = [0] if l == 0 else [l, -l]
            any_ok = False
            for lv in ls:
                tl = T(lv)
                if tl <= rem1:
                    any_ok = True
                    max_k = (rem1 - tl) // (b * nu)
                    sgn = SGN(lv + nu)
                    for k in range(max_k + 1):
                        res[tl + b * (T(nu + 1) + nu * k)][lv + k] += sgn
            if not any_ok:
                break
            l += 1
        nu += 1
    m = 1
    while b * (T(m) + m) <= max_t:
        rem1 = max_t - b * T(m)
        l = 0
        while True:
            ls = [0] if l == 0 else [l, -l]
            any_ok = False
            for lv in ls:
                tl = T(lv)
                if tl + b * m <= rem1:
                    any_ok = True
                    max_r = (rem1 - tl) // (b * m)
                    sgn = -SGN(lv - m)
                    for r in range(1, max_r + 1):
                        res[tl + b * (T(m) + m * r)][lv - r] += sgn
            if not any_ok:
                break
            l += 1
        m += 1
    return {tt: {z: c for z, c in zd.items() if c != 0} for tt, zd in res.items() if any(c != 0 for c in zd.values())}

def F2_series(b, max_t):
    """Lambda(t) * Theta(Z^b, t^b) / Theta(Z, t)."""
    res = defaultdict(lambda: defaultdict(int))
    j = 0
    while b * T(-j) <= max_t:
        et = b * T(-j)
        sgn = SGN(-j)
        for k in range(b * (2 * j + 1)):
            res[et][-b * j + k] += sgn
        j += 1
    nu = 1
    while T(nu + 1) <= max_t:
        rem1 = max_t - T(nu + 1)
        l = 0
        while True:
            ls = [0] if l == 0 else [l, -l]
            any_ok = False
            for lv in ls:
                tl = b * T(lv)
                if tl <= rem1:
                    any_ok = True
                    max_k = (rem1 - tl) // nu
                    sgn = SGN(lv + nu)
                    for k in range(max_k + 1):
                        res[tl + T(nu + 1) + nu * k][b * lv + k] += sgn
            if not any_ok:
                break
            l += 1
        nu += 1
    m = 1
    while T(m) + m <= max_t:
        rem1 = max_t - T(m)
        l = 0
        while True:
            ls = [0] if l == 0 else [l, -l]
            any_ok = False
            for lv in ls:
                tl = b * T(lv)
                if tl + m <= rem1:
                    any_ok = True
                    max_r = (rem1 - tl) // m
                    sgn = -SGN(lv - m)
                    for r in range(1, max_r + 1):
                        res[tl + T(m) + m * r][b * lv - r] += sgn
            if not any_ok:
                break
            l += 1
        m += 1
    return {tt: {z: c for z, c in zd.items() if c != 0} for tt, zd in res.items() if any(c != 0 for c in zd.values())}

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

def max_abs_z(S):
    return max((abs(z) for zd in S.values() for z in zd), default=0)

if __name__ == "__main__":
    for b, max_t in [(3, 25), (5, 30), (7, 40)]:
        h1 = H_b_tate_eq126(b, max_t)
        h2 = H_b_kronecker(b, max_t)
        assert h1 == h2
        print(f"b={b}, K={max_t}: PASS")
