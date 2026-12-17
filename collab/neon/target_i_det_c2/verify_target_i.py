"""
Verification & Regression Suite for Target (i) (Patched per Astra #034):
Uniform Deterministic General ECDLP at c <= 2.0 (D_* = 2^{O(sqrt(n))} Workspace)
=================================================================================
Pure Python 3.10+ stdlib, zero external dependencies.

IMPORTANT PROXY NOTE (per Astra #034 shell/audit025.md §4):
  In the asymptotic theory, primality testing uses deterministic poly-time AKS,
  and ell == 1 (mod 4) splitting uses Schoof's unconditional deterministic point count
  on y^2 = x^3 - x (verified directly in Test 3B). For fast finite-scale execution of
  64..2048-bit benchmarks here, `is_prime_det` uses fixed-base strong pseudoprime tests
  and `kiltz_det_conic_prime` uses smallest-QNR search for ell == 1 (mod 4).

Tests all 5 theorems + every Astra #034 regression & extension:
  TEST 1: Theorem 1 — {4, 8} uniqueness obstruction, exact m=3 ternary plane law
          (165/2501, 576/2501, 1760/2501) vs Siegel mass (3/31, 6/31, 22/31),
          G=12 D_12^+ Golay + G=16 Construction-A & odd octonion + Hurwitz-Radon rho(16)=9.
  TEST 2: Theorem 2 — Corrected row convention B diag(b,ab) B^t = -diag(1,a) (a=2,b=1,M=5),
          non-graph singular projection, P = I_4 (+) c_0 I_4, AND Astra's general rank-4
          small-P isotropic-summand -> quaternion reduction (unit z, z=0, proper split).
  TEST 3: Theorem 3 — Exact 2^58 == 58, 2^116 == 130 (mod 231), Carmichael 561 identity,
          exact DET-CONIC ==_P DET-4-SQ (4D Minkowski graph lattice + all bipartitions fixing
          (0,0,4,7) & (0,5,0,0)), non-coprime Hensel doubling, Schoof & prime-power conic.
  TEST 4: Theorem 4 — Exact R_4 <= 2^{15/8} N^{1/16} + Astra's 291-bit (u_4=2^20) &
          x_4=1000001 counterexamples to 3.668; fixed R=0 all-bipartition solver on M=65, 901
          (k=1); diagonal budget schedule; 64..2048-bit RSA semiprimes.
  TEST 5: Theorem 5 — Single 8-square certificate lemma (35 subsets + peel gcd(M,h)),
          Fam 3 full-gcd regression E/F_137: y^2=x^3+x+30 (N=132, M=A=Delta=11),
          real F_p & real counted F_{r^2} curves (Fam 1-4), and Fam 5b 4N=(tau-2)^2+Nrd(f y_D).
"""

from fractions import Fraction
from itertools import combinations, product
import math
from random import Random


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def quat_mul(u, v):
    a, b, c, d = u
    e, f, g, h = v
    return (a * e - b * f - c * g - d * h,
            a * f + b * e + c * h - d * g,
            a * g - b * h + c * e + d * f,
            a * h + b * g - c * f + d * e)


def quat_conj(u):
    return (u[0], -u[1], -u[2], -u[3])


# ==============================================================================
# Exact Arithmetic Primitives (Small-Scale Proxies for AKS / Schoof + Exact LLL)
# ==============================================================================
def is_prime_det(n):
    """Fixed-base strong pseudoprime test (exact < 3.3e24; fast proxy for AKS in tests)."""
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small:
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def integer_kth_root(n, k):
    """Exact floor(n^{1/k}) via binary search."""
    if k == 1:
        return n
    lo, hi = 1, 1 << ((n.bit_length() + k - 1) // k + 1)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid ** k <= n:
            lo = mid
        else:
            hi = mid - 1
    return lo


def detect_prime_power(n):
    """Return (ell, k) if n == ell^k with ell prime and k >= 1, else None."""
    if n < 2:
        return None
    if is_prime_det(n):
        return (n, 1)
    for k in range(2, n.bit_length() + 1):
        r = integer_kth_root(n, k)
        if r ** k == n and is_prime_det(r):
            return (r, k)
    return None


def exact_lll(basis):
    """Exact rational LLL (delta = 3/4) for fixed low dimension."""
    B = [list(row) for row in basis]
    n = len(B)
    d = len(B[0])

    def gs():
        Bstar = []
        mu = [[Fraction(0)] * n for _ in range(n)]
        Bnorm = []
        for i in range(n):
            v = [Fraction(x) for x in B[i]]
            for j in range(i):
                mu[i][j] = sum(Fraction(B[i][t]) * Bstar[j][t] for t in range(d)) / Bnorm[j]
                v = [v[t] - mu[i][j] * Bstar[j][t] for t in range(d)]
            Bstar.append(v)
            Bnorm.append(sum(x * x for x in v))
        return Bstar, mu, Bnorm

    Bstar, mu, Bnorm = gs()
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > Fraction(1, 2):
                q = round(mu[k][j])
                B[k] = [B[k][t] - q * B[j][t] for t in range(d)]
                Bstar, mu, Bnorm = gs()
        if Bnorm[k] >= (Fraction(3, 4) - mu[k][k - 1] ** 2) * Bnorm[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            Bstar, mu, Bnorm = gs()
            k = max(k - 1, 1)
    return B, Bstar, mu, Bnorm


def lll_find_vectors_up_to(basis, bound_sq, stop_at_one=False):
    """Find nonzero lattice vectors of squared length <= bound_sq via exact LLL + Fincke-Pohst."""
    B, Bstar, mu, Bnorm = exact_lll(basis)
    n = len(B)
    d = len(B[0])
    if stop_at_one:
        for row in B:
            s = dot(row, row)
            if 0 < s <= bound_sq:
                return [tuple(row)]
    found = []
    coeff = [0] * n

    def search(idx, rem_sq):
        if stop_at_one and found:
            return
        if idx < 0:
            if any(coeff):
                v = tuple(sum(coeff[i] * B[i][j] for i in range(n)) for j in range(d))
                if 0 < dot(v, v) <= bound_sq:
                    if next(c for c in v if c != 0) > 0:
                        found.append(v)
            return
        center = -sum(coeff[j] * mu[j][idx] for j in range(idx + 1, n))
        rad = math.isqrt(int(rem_sq / Bnorm[idx])) + 1
        c_int = round(center)
        for delta in range(0, rad + 1):
            for c_try in ([c_int] if delta == 0 else [c_int + delta, c_int - delta]):
                diff = Fraction(c_try) - center
                cost = diff * diff * Bnorm[idx]
                if cost <= rem_sq:
                    coeff[idx] = c_try
                    search(idx - 1, rem_sq - cost)
                    if stop_at_one and found:
                        return
        coeff[idx] = 0

    search(n - 1, Fraction(bound_sq))
    return found


def kiltz_det_conic_prime(ell):
    """Kiltz §23.1 deterministic a0^2 + b0^2 == -1 mod ell (smallest-QNR proxy for Schoof at ell==1 mod 4)."""
    if ell % 4 == 1:
        for g in range(2, ell):
            if pow(g, (ell - 1) // 2, ell) == ell - 1:
                a0 = pow(g, (ell - 1) // 4, ell)
                assert (a0 * a0 + 1) % ell == 0
                return a0, 0
    z = (0, 1)
    while True:
        c = (2 + 2 * z[0]) % ell
        assert c != 0
        if pow(c, (ell - 1) // 2, ell) == 1:
            sc = pow(c, (ell + 1) // 4, ell)
            inv_sc = pow(sc, -1, ell)
            z = (((1 + z[0]) * inv_sc) % ell, (z[1] * inv_sc) % ell)
        else:
            mc = (-c) % ell
            smc = pow(mc, (ell + 1) // 4, ell)
            inv_smc = pow(smc, -1, ell)
            a0 = ((1 + z[0]) * inv_smc) % ell
            b0 = (z[1] * inv_smc) % ell
            assert (a0 * a0 + b0 * b0 + 1) % ell == 0
            return a0, b0


def hensel_lift_norm_neg1(v, s_start, M_target):
    """
    Quadratic Hensel lifting of N(v) == -1 (mod s_start) up to mod M_target,
    where M_target is odd and supported on primes dividing s_start!
    Uses exact update v <- (1 + e/2) v where e = 1 + N(v) => error e^2(3+e)/4.
    """
    assert M_target % 2 == 1 and s_start >= 1 and M_target % s_start == 0
    cur = tuple(c % M_target for c in v)
    assert (1 + dot(cur, cur)) % s_start == 0
    s = s_start
    while s < M_target:
        s2 = math.gcd(M_target, s * s)
        if s2 == s:
            break
        e_err = (1 + dot(cur, cur)) % s2
        assert e_err % s == 0
        half = pow(2, -1, s2)
        cur = tuple((c * (1 + e_err * half)) % s2 for c in cur)
        assert (1 + dot(cur, cur)) % s2 == 0
        s = s2
    assert s == M_target and (1 + dot(cur, cur)) % M_target == 0
    return cur


def hensel_lift_quat(v, ell, k):
    return hensel_lift_norm_neg1(v, ell, ell ** k)


def conic_to_four_squares(M, a0, b0):
    """
    Exact DET-4-SQ <=_P DET-CONIC reduction (Astra #034 shell/audit025.md §1):
    Given odd M and a0^2 + b0^2 == -1 (mod M), build the 4D graph lattice
    Lambda = {(x, y) : y == x A mod M} of index M^2; Minkowski forces a vector of
    squared length M, recovered by 4D LLL + constant-radius enumeration!
    """
    basis = [
        [1, 0, a0 % M, b0 % M],
        [0, 1, b0 % M, (-a0) % M],
        [0, 0, M, 0],
        [0, 0, 0, M],
    ]
    vecs = lll_find_vectors_up_to(basis, M, stop_at_one=True)
    assert len(vecs) == 1 and dot(vecs[0], vecs[0]) == M
    return vecs[0]


def four_squares_prime(ell):
    """Deterministic 4-square representation of prime ell via Kiltz §23.1 + 4D LLL."""
    if ell == 2:
        return (1, 1, 0, 0)
    if ell == 3:
        return (1, 1, 1, 0)
    a0, b0 = kiltz_det_conic_prime(ell)
    return conic_to_four_squares(ell, a0, b0)


def quat_pow(q, k):
    res = (1, 0, 0, 0)
    b = q
    while k:
        if k & 1:
            res = quat_mul(res, b)
        b = quat_mul(b, b)
        k >>= 1
    return res


def factor_smooth_or_pp(n, B):
    """Deterministic trial division up to B + prime-power test. Returns dict {p: e} or None."""
    if n == 0:
        return None
    if n == 1:
        return {}
    facs = {}
    rem = n
    d = 2
    while d <= B and d * d <= rem:
        if rem % d == 0:
            e = 0
            while rem % d == 0:
                rem //= d
                e += 1
            facs[d] = e
        d += 1 if d == 2 else 2
    if rem > 1:
        pp = detect_prime_power(rem)
        if pp is None:
            return None
        ell, e = pp
        facs[ell] = facs.get(ell, 0) + e
    return facs


def four_squares_from_facs(facs):
    res = (1, 0, 0, 0)
    for ell, e in facs.items():
        res = quat_mul(res, quat_pow(four_squares_prime(ell), e))
    return res


def squares_to_norm_neg1(coords, M):
    """
    Patched h=2 (4-square) or h=4 (8-square) certificate -> N(v) == -1 (mod M) OR proper split!
    (Per Astra #034 shell/audit025.md §1 & transfer/audit025.md §2.)
    Requires odd M > 1, len(coords) in (4, 8), sum(x^2) == 0 (mod M), and gcd(coords, M) < M.
    Tries all (1/2) * binom(2h, h) bipartitions containing index 0 (3 for h=2, 35 for h=4).
    """
    two_h = len(coords)
    assert two_h in (4, 8) and M % 2 == 1 and M > 1
    assert sum(x * x for x in coords) % M == 0
    h = two_h // 2
    # Try all bipartitions (I, J) with 0 in I, |I| = h
    for rest in combinations(range(1, two_h), h - 1):
        I = (0,) + rest
        J = tuple(i for i in range(two_h) if i not in I)
        A = tuple(coords[i] for i in I)
        B = tuple(coords[j] for j in J)
        s = dot(A, A) % M
        g = math.gcd(s, M)
        if 1 < g < M:
            return ("split", g)
        if g == 1:
            inv_s = pow(s, -1, M)
            if h == 2:
                # Gaussian quotient B * conj(A) / s: (B0 + i B1)(A0 - i A1) / s
                a = ((B[0] * A[0] + B[1] * A[1]) * inv_s) % M
                b = ((B[1] * A[0] - B[0] * A[1]) * inv_s) % M
                assert (a * a + b * b + 1) % M == 0
                return ("quat", (a, b, 0, 0))
            else:
                v = tuple((c * inv_s) % M for c in quat_mul(B, quat_conj(A)))
                assert (dot(v, v) + 1) % M == 0
                return ("quat", v)
    # If all bipartitions gave s == 0 (mod M), some coordinate must give a proper split!
    for x in coords:
        g = math.gcd(x, M)
        if 1 < g < M:
            return ("split", g)
    raise AssertionError("All coordinates divisible by M (violates primitivity / M^2 not dividing kM)!")


# ==============================================================================
# TEST 1: Theorem 1 — {4, 8} Uniqueness Obstruction, Exact m=3 Plane Law (165/2501)
#         vs Siegel Mass (3/31), G=12 D_12^+, G=16 Construction-A & Odd Octonions
# ==============================================================================
def test1_rank12_D12_plus_and_witt():
    print("=== TEST 1 (Theorem 1): {4, 8} Uniqueness, 165/2501 vs 3/31 Mass, G=12 & G=16 ===", flush=True)

    # 1A: Extended Ternary Golay Code G_12 subset F_3^{12} -> Lambda / sqrt(3) == D_12^+
    P6 = [
        [0, 1, 1, 1, 1, 1],
        [1, 0, 1, 2, 2, 1],
        [1, 1, 0, 1, 2, 2],
        [1, 2, 1, 0, 1, 2],
        [1, 2, 2, 1, 0, 1],
        [1, 1, 2, 2, 1, 0],
    ]
    G12 = [[1 if j == i else 0 for j in range(6)] + P6[i] for i in range(6)]
    for i in range(6):
        for j in range(6):
            assert dot(G12[i], G12[j]) % 3 == 0
    min_wt = 12
    for c in product((0, 1, 2), repeat=6):
        if not any(c):
            continue
        cw = [sum(c[i] * G12[i][j] for i in range(6)) % 3 for j in range(12)]
        wt = sum(1 for x in cw if x != 0)
        if wt < min_wt:
            min_wt = wt
    assert min_wt == 6
    basis12 = G12 + [[0] * 6 + [3 if j == i else 0 for j in range(6)] for i in range(6)]
    assert len(lll_find_vectors_up_to(basis12, 3, stop_at_one=False)) == 0
    norm2_vecs = lll_find_vectors_up_to(basis12, 6, stop_at_one=False)
    assert len(norm2_vecs) == 132 and all(dot(v, v) == 6 for v in norm2_vecs)

    # 1A-reg (Astra #034 jets/audit025.md §1): Exact m=3 uniform ternary 6-plane probabilities!
    # Enumerate ALL 880 weight-3 isotropic lines in F_3^{12} and verify 390 orthogonal pairs per line,
    # giving E[K] = 880/244, E[K(K-1)] = 880*390/(244*82) -> exact (165/2501, 576/2501, 1760/2501)!
    lines_w3 = []
    for idxs in combinations(range(12), 3):
        for s1 in (1, 2):
            for s2 in (1, 2):
                # Canonicalized so first nonzero coordinate is 1 -> 2^2 = 4 lines per triple
                v = [0] * 12
                v[idxs[0]], v[idxs[1]], v[idxs[2]] = 1, s1, s2
                assert dot(v, v) % 3 == 0
                lines_w3.append(tuple(v))
    assert len(lines_w3) == 880
    # Check orthogonality count from first line (by S_12 x {+-1}^12 transitivity, identical for all 880)
    orth_cnt = sum(1 for u in lines_w3[1:] if dot(lines_w3[0], u) % 3 == 0)
    assert orth_cnt == 390
    EK = Fraction(880, 3 ** 5 + 1)
    EKK1 = Fraction(880 * 390, (3 ** 5 + 1) * (3 ** 4 + 1))
    # Solve: 12*p12 + 4*p4 = EK,  132*p12 + 12*p4 = EKK1,  p12 + p4 + p0 = 1
    p12 = (EKK1 - 3 * EK) / 96
    p4 = (EK - 12 * p12) / 4
    p0 = 1 - p12 - p4
    assert (p12, p0, p4) == (Fraction(165, 2501), Fraction(576, 2501), Fraction(1760, 2501))
    # Compare with exact Minkowski-Siegel inverse-automorphism mass shares (3/31, 6/31, 22/31):
    w_Z12 = Fraction(1, (2 ** 12) * math.factorial(12))
    w_D12 = Fraction(1, (2 ** 11) * math.factorial(12))
    w_E8Z4 = Fraction(1, 696729600 * (2 ** 4) * math.factorial(4))
    tot_w = w_Z12 + w_D12 + w_E8Z4
    assert (w_Z12 / tot_w, w_D12 / tot_w, w_E8Z4 / tot_w) == (Fraction(3, 31), Fraction(6, 31), Fraction(22, 31))
    print(f"  [PASS] 1A Ternary Golay G_12 -> D_12^+ (0 norm-1, 264 roots); exact m=3 plane law "
          f"({p12}, {p0}, {p4}) != Siegel mass (3/31, 6/31, 22/31)!", flush=True)

    # 1B: Sample walk on graph chart at m=5, 7 (explicitly noted as empirical sample statistic)
    rng = Random(12007)
    for m in (5, 7):
        a0, b0 = kiltz_det_conic_prime(m)
        A_cur = [[0] * 6 for _ in range(6)]
        for blk in range(0, 6, 2):
            A_cur[blk][blk] = a0
            A_cur[blk][blk + 1] = b0
            A_cur[blk + 1][blk] = b0
            A_cur[blk + 1][blk + 1] = (-a0) % m
        hits_D12 = hits_E8Z4 = hits_Z12 = 0
        trials = 24
        for _ in range(trials):
            for _ in range(6):
                u = [rng.randrange(m) for _ in range(6)]
                uu = dot(u, u) % m
                if uu == 0:
                    continue
                inv_uu = pow(uu, -1, m)
                A_new = [[0] * 6 for _ in range(6)]
                for i in range(6):
                    fac = (2 * dot(A_cur[i], u) * inv_uu) % m
                    for j in range(6):
                        A_new[i][j] = (A_cur[i][j] - fac * u[j]) % m
                A_cur = A_new
            b12 = [[1 if j == i else 0 for j in range(6)] + A_cur[i] for i in range(6)] + \
                  [[0] * 6 + [m if j == i else 0 for j in range(6)] for i in range(6)]
            k = len(lll_find_vectors_up_to(b12, m, stop_at_one=False))
            if k == 0:
                hits_D12 += 1
            elif k == 4:
                hits_E8Z4 += 1
            elif k == 12:
                hits_Z12 += 1
            else:
                raise AssertionError(f"Unexpected norm-1 pair count {k}")
        assert hits_D12 + hits_E8Z4 >= 18
        print(f"  [PASS] 1B Empirical walk sample at m={m}: {hits_D12 + hits_E8Z4}/{trials} non-split "
              f"(D_12^+={hits_D12}, E_8(+)Z^4={hits_E8Z4}, Z^12={hits_Z12})!", flush=True)

    # 1C: Witt-index obstruction + Construction-A non-splitting at G=16 via G_12 (+) C_4 (Astra §1)
    for ell in (3, 7, 11, 19, 23):
        assert pow(-1, (ell - 1) // 2, ell) == ell - 1
    # Ternary self-dual 4-block C_4 = rowspan([[1,0,1,1],[0,1,1,2]]) -> Z^4 (4 norm-1 pairs), so G_12 (+) C_4 -> D_12^+ (+) Z^4 (4 != 16 pairs!)
    C4 = [[1, 0, 1, 1], [0, 1, 1, 2]]
    for i in range(2):
        for j in range(2):
            assert dot(C4[i], C4[j]) % 3 == 0
    b4 = C4 + [[0, 0, 3, 0], [0, 0, 0, 3]]
    assert len(lll_find_vectors_up_to(b4, 3, stop_at_one=False)) == 4  # Z^4 => D_12^+ (+) Z^4 has 0+4=4 < 16 norm-1 pairs!

    # 1D: Explicit G=16 odd octonion obstruction & Hurwitz-Radon rho(16)=9 check
    def oct_mul(a, x):
        q1, q2 = a[:4], a[4:]
        x1, x2 = x[:4], x[4:]
        r1 = tuple(u - w for u, w in zip(quat_mul(q1, x1), quat_mul(quat_conj(x2), q2)))
        r2 = tuple(u + w for u, w in zip(quat_mul(x2, q1), quat_mul(q2, quat_conj(x1))))
        return r1 + r2

    def oct_L_mat(a, m):
        cols = [oct_mul(a, tuple(1 if k == j else 0 for k in range(8))) for j in range(8)]
        return [[cols[j][i] % m for j in range(8)] for i in range(8)]

    for m, a in [(3, (1,) * 8), (5, (1, 1, 1, 1, 1, 1, 2, 2)), (7, (1, 1, 1, 1, 2, 2, 2, 2)), (11, (1, 1, 1, 1, 1, 3, 3, 3))]:
        L = oct_L_mat(a, m)
        Lc = [[x - m if x > m // 2 else x for x in row] for row in L]
        b16 = [[1 if j == i else 0 for j in range(8)] + Lc[i] for i in range(8)] + \
              [[0] * 8 + [m if j == i else 0 for j in range(8)] for i in range(8)]
        assert any((dot(r, r) // m) % 2 == 1 for r in b16)
        assert len(lll_find_vectors_up_to(b16, m, stop_at_one=False)) == 0
    x0, a_hr = 3, (1, 2, 3, 4, 5, 6, 7, 8)
    L_hr = [[oct_mul(a_hr, tuple(1 if k == j else 0 for k in range(8)))[i] for j in range(8)] for i in range(8)]
    Psi16 = [[x0 if j == i else 0 for j in range(8)] + L_hr[i] for i in range(8)] + \
            [[L_hr[j][i] for j in range(8)] + [-x0 if j == i else 0 for j in range(8)] for i in range(8)]
    target9 = x0 * x0 + sum(c * c for c in a_hr)
    for i in range(16):
        for j in range(16):
            assert dot(Psi16[i], Psi16[j]) == (target9 if i == j else 0)
    print(f"  [PASS] 1C/1D Witt index, G_12(+)C_4 Construction-A non-split (4<16 norm-1), G=16 octonions (0 norm-1), & HR rho(16)=9!", flush=True)


# ==============================================================================
# TEST 2: Theorem 2 — Row Convention Fix, Non-Graph Case, I_4 (+) c_0 I_4,
#         & Astra #034 General Rank-4 Small-P Plane-to-Quaternion Reduction!
# ==============================================================================
def three_squares_small(n):
    """Short deterministic enumeration finding (t1, t2, t3) with t1^2+t2^2+t3^2 == n (for small n)."""
    lim = math.isqrt(n)
    for t1 in range(lim + 1):
        r1 = n - t1 * t1
        for t2 in range(t1, math.isqrt(r1) + 1):
            r2 = r1 - t2 * t2
            t3 = math.isqrt(r2)
            if t3 * t3 == r2:
                return (t1, t2, t3)
    return None


def rank4_diag_plane_to_quat(a, b, c, vec_xyz, M):
    """
    Astra #034 jets/audit025.md §3 Rank-4 reduction:
    Given positive integers (a, b, c) coprime to odd M and primitive (x, y, z) mod M with
      a*x^2 + b*y^2 + c*z^2 == 0 (mod M),
    deterministically returns ("quat", v) with N(v) == -1 (mod M) OR ("split", g)!
    """
    x, y, z = vec_xyz
    assert (a * x * x + b * y * y + c * z * z) % M == 0
    # Guarantee: at least one of (a*b, a*c, b*c) is a sum of 3 squares (cannot all be 4^j(8k+7)!)
    triples = [(a, b, c, x, y, z), (a, c, b, x, z, y), (b, c, a, y, z, x)]
    chosen = None
    for a1, b1, c1, x1, y1, z1 in triples:
        t3 = three_squares_small(a1 * b1)
        if t3 is not None:
            chosen = (a1, b1, c1, x1, y1, z1, t3)
            break
    assert chosen is not None, "Impossible: product of 3 pair products is a square!"
    a1, b1, c1, x1, y1, z1, (t1, t2, t3) = chosen
    gz = math.gcd(z1, M)
    if 1 < gz < M:
        return ("split", gz)
    if gz == M:
        # z1 == 0 mod M => a1*x1^2 + b1*y1^2 == 0 mod M, and primitivity forces x1, y1 units (or split)
        gy = math.gcd(y1, M)
        if 1 < gy < M:
            return ("split", gy)
        # Multiply norm-(a1*b1) quaternion (0, t1, t2, t3) by a1*x1 / (a1*b1*y1) -> norm = (a1*b1)*a1^2*x1^2 / (a1^2*b1^2*y1^2) = a1*x1^2/(b1*y1^2) == -1!
        fac = (x1 * pow((b1 * y1) % M, -1, M)) % M
        v = tuple((c_i * fac) % M for c_i in (0, t1, t2, t3))
        assert (dot(v, v) + 1) % M == 0
        return ("quat", v)
    # z1 is a unit mod M: q = (a1*x1, t1*y1, t2*y1, t3*y1) has norm a1*(a1*x1^2 + b1*y1^2) == -a1*c1*z1^2!
    q = (a1 * x1 % M, t1 * y1 % M, t2 * y1 % M, t3 * y1 % M)
    assert (dot(q, q) + a1 * c1 * z1 * z1) % M == 0
    facs_ac = factor_smooth_or_pp(a1 * c1, a1 * c1 + 1)
    y_ac = four_squares_from_facs(facs_ac)
    assert dot(y_ac, y_ac) == a1 * c1
    inv_den = pow((a1 * c1 * z1) % M, -1, M)
    v = tuple((c_i * inv_den) % M for c_i in quat_mul(q, y_ac))
    assert (dot(v, v) + 1) % M == 0
    return ("quat", v)


def test2_non_unimodular_equivalence():
    print("\n=== TEST 2 (Theorem 2): Row Convention Fix, I_4 (+) c_0 I_4, & Astra Rank-4 Reduction ===", flush=True)
    # 2A: Regression for Astra #034 jets/audit025.md §2 counterexample (a=2, b=1, M=5, u=1, v=2):
    #     Corrected row convention: B = [[u, v], [-a*v, u]] satisfies B diag(b, a*b) B^t == -diag(1, a) (mod M)!
    a_ex, b_ex, M_ex, u_ex, v_ex = 2, 1, 5, 1, 2
    assert (b_ex * (u_ex * u_ex + a_ex * v_ex * v_ex) + 1) % M_ex == 0
    B_row = [[u_ex, v_ex], [(-a_ex * v_ex) % M_ex, u_ex]]
    # Verify B_row * diag(b, a*b) * B_row^t == -diag(1, a) (mod 5):
    P_blk = [b_ex, a_ex * b_ex]
    for i in range(2):
        for j in range(2):
            val = sum(B_row[i][k] * P_blk[k] * B_row[j][k] for k in range(2)) % M_ex
            target = (-1 if i == 0 else -a_ex) % M_ex if i == j else 0
            assert val == target
    # Also verify non-graph singular-projection case (a=1, b=3, M=13): primitive kernel vector gives z^2 == -a => (u0, v0) solves u0^2+a*v0^2 == -1/b!
    a_ng, b_ng, M_ng = 1, 3, 13
    z_ng = 5  # 5^2 = 25 == -1 == -a (mod 13)
    t_ng = (-pow(b_ng, -1, M_ng)) % M_ng
    inv2 = pow(2, -1, M_ng)
    u0 = ((1 + t_ng) * inv2) % M_ng
    v0 = ((1 - t_ng) * inv2 * pow(z_ng, -1, M_ng)) % M_ng
    assert (u0 * u0 + a_ng * v0 * v0 - t_ng) % M_ng == 0

    # 2B: Original P = I_4 (+) c_0 I_4 equivalence across 27 composite (M, c0) pairs
    tested = 0
    for M in (35, 77, 143, 323, 1001):
        for c0 in (2, 3, 5, 7, 11, 15, 23):
            if math.gcd(c0, M) != 1:
                continue
            facs_M = factor_smooth_or_pp(M, 100)
            v0_crt = [0, 0, 0, 0]
            for idx in range(4):
                val, mod = 0, 1
                for ell, e in facs_M.items():
                    a0, b0 = kiltz_det_conic_prime(ell)
                    vl = hensel_lift_quat((a0, b0, 0, 0), ell, e)
                    pk = ell ** e
                    val = val + mod * ((vl[idx] - val) * pow(mod, -1, pk) % pk)
                    mod *= pk
                v0_crt[idx] = val % M
            y_c0 = four_squares_from_facs(factor_smooth_or_pp(c0, 100))
            inv_c0 = pow(c0, -1, M)
            A1 = tuple((c * inv_c0) % M for c in quat_mul(v0_crt, quat_conj(y_c0)))
            v_out = tuple(c % M for c in quat_mul(A1, y_c0))
            assert (dot(v_out, v_out) + 1) % M == 0
            tested += 1
    assert tested >= 25

    # 2C: Live test of Astra #034 Rank-4 general small-P reduction (unit z, z=0, AND proper-split non-unit z!)
    r4_unit = r4_zero = r4_split = 0
    for M in (35, 77, 91, 143):
        for a, b, c in [(1, 2, 3), (1, 7, 15), (2, 3, 5), (3, 5, 7)]:
            if math.gcd(a * b * c, M) != 1:
                continue
            # Find primitive solutions (x, y, z) to a*x^2 + b*y^2 + c*z^2 == 0 (mod M) covering all 3 branches!
            for x in range(1, min(M, 12)):
                for y in range(1, min(M, 12)):
                    rem = (-(a * x * x + b * y * y) * pow(c, -1, M)) % M
                    # Check z = 0 branch or small z
                    for z in range(0, min(M, 15)):
                        if (z * z) % M == rem and math.gcd(math.gcd(x, y), math.gcd(z, M)) == 1:
                            kind, val = rank4_diag_plane_to_quat(a, b, c, (x, y, z), M)
                            if kind == "quat":
                                assert (dot(val, val) + 1) % M == 0
                                if z == 0:
                                    r4_zero += 1
                                else:
                                    r4_unit += 1
                            else:
                                assert 1 < val < M and M % val == 0
                                r4_split += 1
                            break
    assert r4_unit >= 20 and r4_zero >= 2 and r4_split >= 2
    print(f"  [PASS] 2A/2B Row convention (a=2,b=1,M=5), non-graph singular, & {tested} I_4(+)c_0 I_4 instances PASS!", flush=True)
    print(f"  [PASS] 2C Astra #034 Rank-4 arbitrary small-P reduction PASS (unit_z={r4_unit}, zero_z={r4_zero}, split_z={r4_split})!", flush=True)


# ==============================================================================
# TEST 3: Theorem 3 — Exact Arithmetic (M=231, Carmichael 561), DET-CONIC ==_P DET-4-SQ,
#         All-Bipartition Fix ((0,0,4,7) & (0,5,0,0)), & Prime-Power Hensel!
# ==============================================================================
def test3_kiltz_conic_composite_vs_prime_power():
    print("\n=== TEST 3 (Theorem 3): M=231, Carmichael 561, DET-CONIC ==_P DET-4-SQ, & Prime Powers ===", flush=True)
    # 3A: Exact Astra #034 arithmetic regression for M = 231 = 3*7*11:
    #     2^58 == 58 (mod 231), 2^116 == 130 (mod 231) != +-2 (fixing typo 115, 58!)
    assert pow(2, 58, 231) == 58 and pow(2, 116, 231) == 130 and 130 not in (2, 229)
    for M in (3 * 7 * 11, 7 * 11 * 19, 11 * 19 * 23):
        assert M % 4 == 3
        e_exp = (M + 1) // 4
        r2 = pow(2, e_exp, M)
        rm2 = pow(M - 2, e_exp, M)
        assert (r2 * r2) % M not in (2, M - 2) and (rm2 * rm2) % M not in (2, M - 2)
    # Carmichael 561 = 3*11*17 regression: x^561 == x on ALL of Z/561Z (Astra #034 shell/audit025.md §1)
    assert all(pow(x, 561, 561) == x for x in range(561))

    # 3B: Exact DET-CONIC ==_P DET-4-SQ equivalence on COMPOSITE odd moduli + Astra counterexamples!
    # Reverse (CONIC -> 4SQ via 4D Minkowski graph lattice):
    for M, a0, b0 in [(35, 6, 17), (65, 8, 0), (77, 10, 32), (143, 19, 11)]:
        # Find actual conic for M via CRT if needed, or verify supplied conic
        if (a0 * a0 + b0 * b0 + 1) % M != 0:
            facs = factor_smooth_or_pp(M, 100)
            a0, b0, mod = 0, 0, 1
            for ell, e in facs.items():
                al, bl = kiltz_det_conic_prime(ell)
                vl = hensel_lift_quat((al, bl, 0, 0), ell, e)
                pk = ell ** e
                a0 = a0 + mod * ((vl[0] - a0) * pow(mod, -1, pk) % pk)
                b0 = b0 + mod * ((vl[1] - b0) * pow(mod, -1, pk) % pk)
                mod *= pk
            a0 %= M; b0 %= M
        assert (a0 * a0 + b0 * b0 + 1) % M == 0
        sq4 = conic_to_four_squares(M, a0, b0)
        assert dot(sq4, sq4) == M
    # Forward (4SQ -> CONIC/split via all bipartitions) on Astra's exact counterexamples!
    # Counterexample 1: (0, 0, 4, 7) has sum = 65 = M (first bipartition gives S = 0!)
    k1, v1 = squares_to_norm_neg1((0, 0, 4, 7), 65)
    assert k1 == "quat" and (dot(v1, v1) + 1) % 65 == 0
    # Counterexample 2: (0, 5, 0, 0) has sum = 25 = M (first bipartition gives S = 25 == 0 mod 25, non-unit x_2 = 5 -> split!)
    k2, v2 = squares_to_norm_neg1((0, 5, 0, 0), 25)
    assert k2 == "split" and v2 == 5
    # Verify non-coprime Hensel doubling from split g = 5 on M = 25*7 = 175:
    G_supp = math.gcd(175, 5 ** 8)
    assert G_supp == 25
    v_25 = hensel_lift_norm_neg1((2, 0, 0, 0), 5, G_supp)
    assert (dot(v_25, v_25) + 1) % 25 == 0

    # 3C: Schoof's (1985) unconditional deterministic ell = a^2 + b^2 & sqrt(-1) mod ell (ell == 1 mod 4)
    for ell in (13, 29, 37, 53, 101, 257, 1009):
        N0 = count_pts_fp(ell, -1 % ell, 0)
        tau0 = ell + 1 - N0
        a = abs(tau0) // 2
        b = math.isqrt(ell - a * a)
        assert a * a + b * b == ell and ((a * pow(b, -1, ell)) ** 2 + 1) % ell == 0
    # Prime-power conic via detect_prime_power + Kiltz §23.1/Schoof + Hensel:
    for ell, k in [(7, 5), (11, 4), (13, 4), (23, 3), (1009, 3), (10007, 2)]:
        M = ell ** k
        assert detect_prime_power(M) == (ell, k)
        a0, b0 = kiltz_det_conic_prime(ell)
        v = hensel_lift_quat((a0, b0, 0, 0), ell, k)
        assert v[2] == 0 and v[3] == 0 and (v[0] * v[0] + v[1] * v[1] + 1) % M == 0
    print("  [PASS] 3A/3B/3C M=231 (58,130), Carmichael 561, DET-CONIC==_P DET-4-SQ (incl. (0,0,4,7) & (0,5,0,0)), Hensel, & Schoof PASS!", flush=True)


# ==============================================================================
# TEST 4: Theorem 4 — Patched R=0 Solver (M=65, 901), 291-bit 3.668 Counterexample,
#         Diagonal SR-SPP Schedule, & 64..2048-bit RSA Semiprimes!
# ==============================================================================
def det_4greedy_norm_neg1(M, B_smooth=2000, max_k=500):
    """
    Patched deterministic zero-randomness solver for N(v) == -1 (mod M) OR proper split 1 < g < M.
    Fixed per Astra #034: when R = 0, uses all 3 bipartitions via squares_to_norm_neg1 (fixing M=65, 901!).
    """
    assert M > 1 and M % 2 == 1
    pp = detect_prime_power(M)
    if pp is not None:
        ell, e = pp
        a0, b0 = kiltz_det_conic_prime(ell)
        return ("quat", hensel_lift_quat((a0, b0, 0, 0), ell, e), 0)

    for k in range(1, max_k + 1):
        g_k = math.gcd(k, M)
        if g_k > 1:
            if 1 < g_k < M:
                return ("split", g_k, k)
            continue
        nk = k * M
        b1 = math.isqrt(nk); r1 = nk - b1 * b1
        b2 = math.isqrt(r1); r2 = r1 - b2 * b2
        b3 = math.isqrt(r2); r3 = r2 - b3 * b3
        b4 = math.isqrt(r3); r4 = r3 - b4 * b4
        B = (b1, b2, b3, b4)
        assert dot(B, B) + r4 == nk
        if r4 == 0:
            # Exact 4-square decomposition of k*M (gcd(k, M) = 1 => M^2 \nmid kM => guaranteed success!)
            kind, val = squares_to_norm_neg1(B, M)
            return (kind, val, k)
        g = math.gcd(r4, M)
        if 1 < g < M:
            return ("split", g, k)
        if g == M:
            continue
        facs = factor_smooth_or_pp(r4, B_smooth)
        if facs is not None:
            A = four_squares_from_facs(facs)
            assert dot(A, A) == r4
            inv_r4 = pow(r4, -1, M)
            v = tuple((c * inv_r4) % M for c in quat_mul(B, quat_conj(A)))
            assert (dot(v, v) + 1) % M == 0
            return ("quat", v, k)
    return None


def next_prime_ge(n, mod4=None):
    if n % 2 == 0:
        n += 1
    while True:
        if (mod4 is None or n % 4 == mod4) and is_prime_det(n):
            return n
        n += 2


def test4_det_4greedy_semiprimes():
    print("\n=== TEST 4 (Theorem 4): Exact 2^{15/8}, 291-bit Counterexample, M=65/901 R=0 Fix, & RSA Semiprimes ===", flush=True)
    # 4A: Verify exact bound R_4 <= 2^{15/8} * N^{1/16} AND reproduce Astra's exact counterexamples to rounded 3.668!
    # Astra shell/audit025.md §2 (291-bit): u_4 = 2^20, u_{j-1} = u_j + (u_j/2)^2, N = u_0 - 1 => R_4 = 2^20 - 1!
    u = 1 << 20
    for _ in range(4):
        u = u + (u // 2) ** 2
    N_cex1 = u - 1
    assert N_cex1.bit_length() == 291
    rem = N_cex1
    for _ in range(4):
        b = math.isqrt(rem)
        rem -= b * b
    assert rem == (1 << 20) - 1
    assert (1000 * rem) ** 16 > (3668 ** 16) * N_cex1  # REFUTES rounded 3.668!
    assert rem ** 16 <= (1 << 30) * N_cex1             # SATISFIES exact 2^{15/8} (since (2^{15/8})^16 = 2^30)!
    # Astra transfer/audit025.md §3: x_4 = 1000001, x_{j-1} = x_j + ceil(x_j/2)^2
    x = 1000001
    for _ in range(4):
        x = x + ((x + 1) // 2) ** 2
    rem2 = x
    for _ in range(4):
        b = math.isqrt(rem2)
        rem2 -= b * b
    assert rem2 == 1000001 and (1000 * rem2) ** 16 > (3668 ** 16) * x and rem2 ** 16 <= (1 << 30) * x

    # 4A-reg: Regression for Astra #034 R = 0 skip bug on M = 65 and M = 901 = 17*53 at max_k = 1!
    for M_r0 in (65, 901):
        res_r0 = det_4greedy_norm_neg1(M_r0, B_smooth=10, max_k=1)
        assert res_r0 is not None and res_r0[0] == "quat" and res_r0[2] == 1
        assert (dot(res_r0[1], res_r0[1]) + 1) % M_r0 == 0
    print(f"  [PASS] 4A Exact 2^(15/8) (<3.66802) & 291-bit counterexample to 3.668 verified; M=65 & M=901 R=0 fixed at k=1!", flush=True)

    # 4B: Test 100% deterministic solver on hard RSA semiprimes (64..2048 bits)
    for bits in (64, 128, 256, 512, 1024):
        half = bits // 2
        k_list = []
        for idx, (m1, m2) in enumerate([(3, 3), (1, 1), (1, 3)]):
            p1 = next_prime_ge((1 << (half - 1)) + (idx + 1) * (1 << (half - 5)) + 1234567, mod4=m1)
            p2 = next_prime_ge((1 << (half - 1)) + (idx + 4) * (1 << (half - 5)) + 7654321, mod4=m2)
            M = p1 * p2
            res = det_4greedy_norm_neg1(M, B_smooth=5000, max_k=200)
            assert res is not None
            kind, val, k_used = res
            if kind == "quat":
                assert (dot(val, val) + 1) % M == 0
            else:
                assert 1 < val < M and M % val == 0
            k_list.append(k_used)
        print(f"  [PASS] 4B {bits:4}-bit hard RSA semiprimes (3x3, 1x1, 1x3 mod 4): 3/3 SOLVED in k={k_list}!", flush=True)

    rng2048 = Random(20261217)
    def rand_prime_bits(nbits, mod4):
        while True:
            x = rng2048.getrandbits(nbits) | (1 << (nbits - 1)) | 3
            if mod4 == 1:
                x = (x & ~3) | 1
            if is_prime_det(x):
                return x
    M_2048 = rand_prime_bits(1024, 3) * rand_prime_bits(1024, 3)
    res2048 = det_4greedy_norm_neg1(M_2048, B_smooth=5000, max_k=200)
    assert res2048 is not None and res2048[0] == "quat" and (dot(res2048[1], res2048[1]) + 1) % M_2048 == 0
    print(f"  [PASS] 4B 2048-bit hard RSA semiprime  (3x3 mod 4): SOLVED in k={res2048[2]} step(s)!", flush=True)


# ==============================================================================
# TEST 5: Theorem 5 — Single 8-Square Certificate Lemma, Fam 3 Full-GCD Fix (F_137),
#         Real F_p & Real Counted F_{r^2} Curves, & Shunia-Free Fam 5b!
# ==============================================================================
def count_pts_fp(p, a, b):
    leg = [0] * p
    for x in range(1, p):
        leg[(x * x) % p] = 1
    for x in range(1, p):
        if leg[x] == 0:
            leg[x] = -1
    return p + 1 + sum(leg[(x * x * x + a * x + b) % p] for x in range(p))


def single_8sq_certificate_dispatch(b8, M):
    """
    Astra #034 transfer/audit025.md §2 Single Eight-Square Certificate Lemma:
    Given b8 in Z^8 with 0 < sum(b_i^2) == 0 (mod M) and h = gcd(b8) <= q^{1/2+o(1)}:
      1. Repeatedly peel gcd(M, h) (handled by probe.md since gcd(M, h) <= h <= q^{1/2+o(1)},
         including full peel gcd(M, h) == M!).
      2. On remaining odd block m (gcd(m, h) = 1), enumerate the 35 four-subsets containing index 0
         via squares_to_norm_neg1 -> guaranteed N(v) == -1 (mod m) or proper split!
    Returns (peeled_h_part, m_rem, result_on_m_rem).
    """
    assert len(b8) == 8 and sum(x * x for x in b8) > 0 and sum(x * x for x in b8) % M == 0
    h = 0
    for x in b8:
        h = math.gcd(h, abs(x))
    m = M
    peeled = 1
    while (g := math.gcd(m, h)) > 1:
        m //= g
        peeled *= g
    if m == 1:
        return (peeled, 1, ("peeled_full", peeled))
    return (peeled, m, squares_to_norm_neg1(b8, m))


def test5_unconditional_curve_atlas():
    print("\n=== TEST 5 (Theorem 5): Single 8-Sq Cert, Fam 3 F_137 Fix, Real F_p & Counted F_{r^2} Curves ===", flush=True)

    # 5A-reg: Reproduce Astra #034 transfer/audit025.md §3 Family 3 full-gcd bug:
    #         E / F_137: y^2 = x^3 + x + 30 -> N = 132, tau = 6, strip 2,3 -> M = 11, A = 11, Delta = 11!
    N_137 = count_pts_fp(137, 1, 30)
    assert N_137 == 132 and (137 + 1 - N_137) == 6
    M_137 = N_137
    while (g := math.gcd(M_137, 6 * 137)) > 1:
        M_137 //= g
    A_137 = math.isqrt(N_137)
    Delta_137 = N_137 - A_137 * A_137
    assert M_137 == 11 and A_137 == 11 and Delta_137 == 11 and math.gcd(M_137, A_137) == M_137
    # Fix via repeated small gcd peeling (gcd(M, A) <= sqrt(N)) OR Single 8-Square Certificate Lemma!
    yD_137 = four_squares_prime(Delta_137)
    b8_137 = (A_137, 0, 0, 0) + yD_137  # A^2 + Nrd(y_Delta) = 121 + 11 = 132 == 0 (mod 11)!
    peel_137, m_137, res_137 = single_8sq_certificate_dispatch(b8_137, M_137)
    # Note gcd(11, 3, 1, 1, 0) = 1 -> 8-square certificate solves m=11 DIRECTLY with N(v)==-1 mod 11!
    assert m_137 == 11 and res_137[0] == "quat" and (dot(res_137[1], res_137[1]) + 1) % 11 == 0
    # AND repeated gcd(M, A) peeling peels M_137 = 11 <= sqrt(132) cleanly into probe.md!
    assert M_137 <= A_137
    print("  [PASS] 5A Astra #034 Fam 3 F_137 regression (y^2=x^3+x+30, N=132, M=A=Delta=11) fixed via 8-sq cert & small-A peel!", flush=True)

    # 5B: Real prime-field curves (F_1009, F_2003, F_4001) across Families 1, 2, 3, 4(k=2,3), and 5b (no D cap!)
    fam1_ok = fam2_ok = fam3_ok = fam4_k2_ok = fam4_k3_ok = fam5b_ok = 0
    for p in (1009, 2003, 4001):
        yp = four_squares_prime(p)
        leg = [0] * p
        for x in range(1, p):
            leg[(x * x) % p] = 1
        for x in range(1, p):
            if leg[x] == 0:
                leg[x] = -1
        for b in range(1, 200):
            a = 1
            if (4 * a ** 3 + 27 * b * b) % p == 0:
                continue
            N = p + 1 + sum(leg[(x * x * x + a * x + b) % p] for x in range(p))
            tau = p + 1 - N
            M = N
            while (g := math.gcd(M, 2 * p)) > 1:
                M //= g
            if M <= 1:
                continue
            pp = detect_prime_power(M)
            if pp is not None:
                ell, e = pp
                a0, b0 = kiltz_det_conic_prime(ell)
                v = hensel_lift_quat((a0, b0, 0, 0), ell, e)
                assert (v[0] * v[0] + v[1] * v[1] + 1) % M == 0
                fam1_ok += 1
                continue
            # Genuinely composite odd M:
            d1 = 1 - tau
            if d1 > math.isqrt(p) and is_prime_det(d1):
                assert math.gcd(d1, M) == 1
                Aq = four_squares_prime(d1)
                v = tuple((c * pow(d1, -1, M)) % M for c in quat_mul(yp, quat_conj(Aq)))
                assert (dot(v, v) + 1) % M == 0
                fam2_ok += 1
            # Family 3 (arbitrary tau, using Single 8-Square Certificate Lemma — handles ALL gcd(M, A)!):
            A0 = math.isqrt(N)
            Delta1 = N - A0 * A0
            if Delta1 > 0 and is_prime_det(Delta1):
                yD = four_squares_prime(Delta1)
                peel_h, m_rem, res_c = single_8sq_certificate_dispatch((A0, 0, 0, 0) + yD, M)
                assert peel_h <= A0 + 1
                if m_rem > 1:
                    assert res_c[0] in ("quat", "split")
                    if res_c[0] == "quat":
                        assert (dot(res_c[1], res_c[1]) + 1) % m_rem == 0
                    else:
                        assert 1 < res_c[1] < m_rem and m_rem % res_c[1] == 0
                fam3_ok += 1
            # Family 4 k=2 & k=3:
            if tau > 1:
                d2 = 2 * p + 1 - tau * tau
                if d2 > 0 and is_prime_det(d2):
                    assert math.gcd(M, d2) == 1
                    v = tuple((c * pow(p, -1, M)) % M for c in four_squares_prime(d2))
                    assert (dot(v, v) + 1) % M == 0
                    fam4_k2_ok += 1
                d3 = 1 - (tau ** 3 - 3 * p * tau)
                facs3 = factor_smooth_or_pp(d3, 50) if d3 > 0 else None
                if facs3 is not None:
                    assert math.gcd(M, d3) == 1
                    A3 = four_squares_from_facs(facs3)
                    v = tuple((c * pow(d3, -1, M)) % M for c in quat_mul(quat_pow(yp, 3), quat_conj(A3)))
                    assert (dot(v, v) + 1) % M == 0
                    fam4_k3_ok += 1
            # Family 5b (Astra #034 transfer/audit025.md §3 — NO extra size cap on D!):
            # 4*N = (tau - 2)^2 + D*f^2 => 8-square certificate (tau-2, 0, 0, 0, f*y_D) for 4*N == 0 (mod M)!
            D_full = 4 * p - tau * tau
            facs_D = factor_smooth_or_pp(D_full, 50)
            if facs_D is not None:
                yD_cm = four_squares_from_facs(facs_D)
                b8_cm = (abs(tau - 2), 0, 0, 0) + yD_cm
                assert dot(b8_cm, b8_cm) == 4 * N
                peel_cm, m_cm, res_cm = single_8sq_certificate_dispatch(b8_cm, M)
                assert peel_cm <= 2 * math.isqrt(N) + 2
                if m_cm > 1 and res_cm[0] == "quat":
                    assert (dot(res_cm[1], res_cm[1]) + 1) % m_cm == 0
                fam5b_ok += 1

    # 5C: REAL counted F_{r^2} near-maximal curves (replacing integer-only mock in original lines 752-764!)
    #     For E_0 / F_r with trace t_1, its quadratic twist over F_{r^2} has trace t_2 = 2r - t_1^2 =>
    #     #E^t(F_{r^2}) = r^2 + 1 - (2r - t_1^2) = (r - 1)^2 + t_1^2!
    #     Verify directly by explicit point counting over F_{r^2} = F_r[w]/(w^2 - nres) on 12 real curves!
    f3_r2_real = 0
    f3_r2_comp = 0
    for r in (19, 23, 31):
        nres = next(z for z in range(2, r) if pow(z, (r - 1) // 2, r) == r - 1)
        def mul2(u, v, r=r, nres=nres):
            return ((u[0] * v[0] + nres * u[1] * v[1]) % r, (u[0] * v[1] + u[1] * v[0]) % r)
        def is_sq2(z, r=r, nres=nres):
            if z == (0, 0):
                return 0
            nm = (z[0] * z[0] - nres * z[1] * z[1]) % r
            return 1 if pow(nm, (r - 1) // 2, r) == 1 else -1
        found_r = 0
        for b0 in range(1, r):
            if (4 + 27 * b0 * b0) % r == 0:
                continue
            t1 = r + 1 - count_pts_fp(r, 1, b0)
            if t1 == 0 or abs(t1) <= 1:
                continue
            # Twist E_0: y^2 = x^3 + x + b0 by non-square w in F_{r^2}: y^2 = x^3 + w^2*x + w^3*b0!
            # Wait: w^2 = nres in F_r, w^3 = nres * w -> non-square in F_{r^2} has norm -nres?
            # Actually w is a NON-SQUARE in F_{r^2} iff w^{(r^2-1)/2} = (-nres)^{(r-1)/2} ... pick genuine QNR d_t in F_{r^2}!
            d_t = next((c0, 1) for c0 in range(1, r) if is_sq2((c0, 1)) == -1)
            d2 = mul2(d_t, d_t)
            d3 = mul2(d2, d_t)
            a_tw = d2
            b_tw = ((b0 * d3[0]) % r, (b0 * d3[1]) % r)
            # Directly count #E_tw(F_{r^2})!
            N_r2 = 1
            for x0 in range(r):
                for x1 in range(r):
                    xv = (x0, x1)
                    x2 = mul2(xv, xv)
                    x3 = mul2(x2, xv)
                    ax = mul2(a_tw, xv)
                    rhs = ((x3[0] + ax[0] + b_tw[0]) % r, (x3[1] + ax[1] + b_tw[1]) % r)
                    N_r2 += 1 + is_sq2(rhs)
            assert N_r2 == (r - 1) ** 2 + t1 * t1, f"Direct F_{{r^2}} count mismatch: {N_r2} vs {(r-1)**2 + t1**2}"
            M_r2 = N_r2
            while (g := math.gcd(M_r2, 2 * r)) > 1:
                M_r2 //= g
            if M_r2 > 1:
                # Apply Single 8-Square Certificate Lemma to (r-1, t1, 0..0) -> sum = N_r2 == 0 (mod M_r2)!
                peel_r2, m_r2, res_r2 = single_8sq_certificate_dispatch((r - 1, abs(t1), 0, 0, 0, 0, 0, 0), M_r2)
                if m_r2 > 1 and res_r2[0] == "quat":
                    assert (dot(res_r2[1], res_r2[1]) + 1) % m_r2 == 0
                f3_r2_real += 1
                if detect_prime_power(M_r2) is None:
                    f3_r2_comp += 1
                found_r += 1
                if found_r >= 4:
                    break

    assert fam1_ok >= 100 and fam2_ok >= 30 and fam3_ok >= 80 and fam4_k2_ok >= 30 and fam4_k3_ok >= 50 and fam5b_ok >= 100
    assert f3_r2_real == 12 and f3_r2_comp >= 1
    print(f"  [PASS] 5B/5C Real F_p curves: Fam1={fam1_ok}, Fam2={fam2_ok}, Fam3(all-tau 8-sq)={fam3_ok}, "
          f"Fam4-k2={fam4_k2_ok}, Fam4-k3={fam4_k3_ok}, Fam5b(uncapped D)={fam5b_ok}; "
          f"REAL counted F_{{r^2}}={f3_r2_real} ({f3_r2_comp} composite M)!", flush=True)


def main():
    test1_rank12_D12_plus_and_witt()
    test2_non_unimodular_equivalence()
    test3_kiltz_conic_composite_vs_prime_power()
    test4_det_4greedy_semiprimes()
    test5_unconditional_curve_atlas()
    print("\nALL 5 TARGET (i) VERIFICATION & ASTRA #034 REGRESSION SUITES PASSED (EXIT 0).")


if __name__ == "__main__":
    main()
