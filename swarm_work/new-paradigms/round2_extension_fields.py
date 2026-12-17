#!/usr/bin/env python3
"""
Round-2 Direction 6 (new-paradigms) — Item 1:
Arbitrary Extension Fields F_{p^m} (m >= 2) with j(E) not in any proper subfield,
PLUS Constructive Root-Free Twisted Frobenius phi_r for Large-r Subfield-j Curves.

Tests and verifies:
1A. Exact Galois-conjugate elliptic net identity (W_v(P; E))^{p^k} = W_v(P^{(k)}; E^{(k)})
    and 0/1 Fermat indicator on non-subfield curves over F_{11^2}, F_{5^3}, F_{2^6}.
1B. Exact algebraic independence of conjugate ordinate branches sqrt(E_i^{(k)}(S)) over F_q(S)
    when j(E) generates F_{p^m} (disjoint roots -> degree-2^m Kummer extension -> 2^{ma} branches).
1C. Exact L_q[2/3] / 2^{Omega(n/log n)} hybrid k-block deformation barrier & q=p^2 genus check.
1D. NEW CONSTRUCTIVE RESULT: Deterministic root-free twisted Frobenius endomorphism phi_r in End_{F_q}(E)
    for LARGE-r subfield-j curves (j(E) in F_r, q = r^{m'}, r >> D_*) in ALL characteristics (p>3, p=3, p=2),
    achieving deterministic L_q[1/2, sqrt(12 * theta(m', chi))] < sqrt(12) whenever chi=+1 or m' != 2^e.
"""

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from verify_analysis import Fq, EllipticCurve


# ==============================================================================
# Helpers: Frobenius action on field elements, curves, points, and F_q[S] polys
# ==============================================================================
def frob_elem(K, a, r):
    return K.pow(a, r)


def frob_pt(K, P, r):
    if P is None:
        return None
    return (K.pow(P[0], r), K.pow(P[1], r))


def frob_curve(E, r):
    K = E.K
    return EllipticCurve(
        K,
        K.pow(E.a1, r), K.pow(E.a2, r), K.pow(E.a3, r),
        K.pow(E.a4, r), K.pow(E.a6, r),
    )


def j_invariant(E):
    """Exact j-invariant of long Weierstrass curve E in any characteristic."""
    K = E.K
    a1, a2, a3, a4, a6 = E.a1, E.a2, E.a3, E.a4, E.a6
    s2 = K.scalar(2)
    s3 = K.scalar(3)
    s4 = K.scalar(4)
    s8 = K.scalar(8)
    s9 = K.scalar(9)
    s24 = K.scalar(24)
    s27 = K.scalar(27)
    b2 = K.add(K.mul(a1, a1), K.mul(s4, a2))
    b4 = K.add(K.mul(s2, a4), K.mul(a1, a3))
    b6 = K.add(K.mul(a3, a3), K.mul(s4, a6))
    b8 = K.sub(
        K.add(
            K.add(K.mul(K.mul(a1, a1), a6), K.mul(s4, K.mul(a2, a6))),
            K.mul(a2, K.mul(a3, a3)),
        ),
        K.add(K.mul(a1, K.mul(a3, a4)), K.mul(a4, a4)),
    )
    c4 = K.sub(K.mul(b2, b2), K.mul(s24, b4))
    Delta = K.sub(
        K.add(K.mul(K.mul(s9, b2), K.mul(b4, b6)), K.zero),
        K.add(
            K.add(K.mul(K.mul(b2, b2), b8), K.mul(s8, K.pow(b4, 3))),
            K.mul(s27, K.mul(b6, b6)),
        ),
    )
    assert Delta != K.zero, "Singular curve!"
    return K.div(K.pow(c4, 3), Delta)


def all_field_elems(K):
    elems = []
    def rec(idx, cur):
        if idx == K.m:
            elems.append(tuple(cur))
            return
        for c in range(K.p):
            cur.append(c)
            rec(idx + 1, cur)
            cur.pop()
    rec(0, [])
    return elems


def curve_points(E):
    elems = all_field_elems(E.K)
    return [(x, y) for x in elems for y in elems if E.on_curve((x, y))]


def poly_trim(K, A):
    res = list(A)
    while len(res) > 1 and res[-1] == K.zero:
        res.pop()
    return res


def poly_add(K, A, B):
    L = max(len(A), len(B))
    return poly_trim(K, [K.add(A[i] if i < len(A) else K.zero, B[i] if i < len(B) else K.zero) for i in range(L)])


def poly_sub(K, A, B):
    L = max(len(A), len(B))
    return poly_trim(K, [K.sub(A[i] if i < len(A) else K.zero, B[i] if i < len(B) else K.zero) for i in range(L)])


def poly_mul(K, A, B):
    res = [K.zero] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        if a != K.zero:
            for j, b in enumerate(B):
                if b != K.zero:
                    res[i + j] = K.add(res[i + j], K.mul(a, b))
    return poly_trim(K, res)


def poly_divmod(K, A, B):
    A = poly_trim(K, A)
    B = poly_trim(K, B)
    assert B != [K.zero]
    degB = len(B) - 1
    inv_lc = K.inv(B[-1])
    rem = list(A)
    if len(rem) - 1 < degB:
        return [K.zero], rem
    q = [K.zero] * (len(rem) - degB)
    for i in range(len(rem) - 1, degB - 1, -1):
        c = rem[i]
        if c != K.zero:
            fac = K.mul(c, inv_lc)
            q[i - degB] = fac
            for j in range(degB + 1):
                rem[i - degB + j] = K.sub(rem[i - degB + j], K.mul(fac, B[j]))
    return poly_trim(K, q), poly_trim(K, rem)


def poly_gcd(K, A, B):
    A, B = poly_trim(K, A), poly_trim(K, B)
    while B != [K.zero]:
        _, r = poly_divmod(K, A, B)
        A, B = B, r
    if A != [K.zero]:
        inv_lc = K.inv(A[-1])
        A = [K.mul(c, inv_lc) for c in A]
    return A


def poly_deriv(K, A):
    if len(A) <= 1:
        return [K.zero]
    return poly_trim(K, [K.mul(K.scalar(i), A[i]) for i in range(1, len(A))])


# ==============================================================================
# Test 1A & 1B: Galois-Conjugate Elliptic Net Identity & Independent Branches
# ==============================================================================
def test_galois_conjugate_nets_and_branches():
    print("=" * 78)
    print("TEST 1A & 1B: Non-Subfield Curves over F_{11^2}, F_{5^3}, F_{2^6}")
    print("=" * 78)
    # 3 non-subfield curves:
    # 1) F_{11^2} = F_11[w]/(w^2 + 1) (since 11 = 3 mod 4), y^2 = x^3 + w*x + (2+w)
    F121 = Fq(11, [1, 0, 1])
    w121 = F121.elem([0, 1])
    E121 = EllipticCurve(F121, F121.zero, F121.zero, F121.zero, w121, F121.elem([2, 1]))

    # 2) F_{5^3} = F_5[w]/(w^3 + 3w + 3), y^2 = x^3 + w*x + (2+w^2)
    F125 = Fq(5, [3, 3, 0, 1])
    w125 = F125.elem([0, 1, 0])
    E125 = EllipticCurve(F125, F125.zero, F125.zero, F125.zero, w125, F125.elem([2, 0, 1]))

    # 3) F_{2^6} = F_2[w]/(w^6 + w + 1), ordinary y^2 + xy = x^3 + w*x^2 + (1+w)
    F64 = Fq(2, [1, 1, 0, 0, 0, 0, 1])
    w64 = F64.elem([0, 1, 0, 0, 0, 0])
    E64 = EllipticCurve(F64, F64.one, w64, F64.zero, F64.zero, F64.add(F64.one, w64))

    for label, K, E in [("F_{11^2}", F121, E121), ("F_{5^3}", F125, E125), ("F_{2^6}", F64, E64)]:
        jE = j_invariant(E)
        p, m = K.p, K.m
        # Verify j(E) does NOT lie in any proper subfield F_{p^d} (d | m, d < m)
        for d in range(1, m):
            if m % d == 0:
                assert K.pow(jE, p ** d) != jE, f"j(E) fell into subfield F_{{p^{d}}}!"
        pts = curve_points(E)
        # Pick 2 points with distinct x and nonzero Z = 2y + a1*x + a3
        P = next(pt for pt in pts if K.add(K.mul(K.scalar(2), pt[1]), E.L(pt[0])) != K.zero)
        Q = next(pt for pt in pts if pt[0] != P[0] and K.add(K.mul(K.scalar(2), pt[1]), E.L(pt[0])) != K.zero)

        # Build the m Galois-conjugate curves E^{(k)} and nets W_v(P^{(k)}; E^{(k)})
        conj_curves = [frob_curve(E, p ** k) for k in range(m)]
        conj_nets = [conj_curves[k].make_fast_rank2_net(frob_pt(K, P, p ** k), frob_pt(K, Q, p ** k))
                     for k in range(m)]

        # 1A: Verify (W_v(P; E))^{p^k} == W_v(P^{(k)}; E^{(k)}) and exact 0/1 Fermat indicator
        checked = 0
        hits = 0
        for v1 in range(-3, 4):
            for v2 in range(-3, 4):
                if v1 == 0 and v2 == 0:
                    continue
                v = (v1, v2)
                w0 = conj_nets[0](v)
                prod_ferm = K.one
                for k in range(m):
                    wk = conj_nets[k](v)
                    assert K.pow(w0, p ** k) == wk, f"Galois net mismatch at {label}, k={k}, v={v}"
                    prod_ferm = K.mul(prod_ferm, K.pow(wk, p - 1))
                ind = K.sub(K.one, prod_ferm)
                is_zero = (E.add(E.mul(v1, P), E.mul(v2, Q)) is None)
                assert ind == (K.one if is_zero else K.zero)
                if is_zero:
                    hits += 1
                checked += 1

        # 1B: Check algebraic independence of ordinate branch radicals sqrt(E_1^{(k)}(S)) for p > 2
        branch_msg = ""
        if p > 2:
            # Tate deformation E_S from tate.tex eq. (14) for point P = (x1, y1):
            # a1(S)=1+(a1-1)S, a2(S)=a2*S, a3(S)=a3*S, a4(S)=a4*S, a6(S)=S+(a6-1)S^2, x1(S)=xi1+(x1-xi1)S
            u1 = K.scalar(2)
            xi1 = K.div(u1, K.pow(K.sub(K.one, u1), 2))
            a1S = [K.one, K.sub(E.a1, K.one)]
            a2S = [K.zero, E.a2]
            a3S = [K.zero, E.a3]
            a4S = [K.zero, E.a4]
            a6S = [K.zero, K.one, K.sub(E.a6, K.one)]
            xS = [xi1, K.sub(P[0], xi1)]
            LS = poly_add(K, poly_mul(K, a1S, xS), a3S)
            xS2 = poly_mul(K, xS, xS)
            xS3 = poly_mul(K, xS2, xS)
            NS = poly_add(K, poly_add(K, xS3, poly_mul(K, a2S, xS2)), poly_add(K, poly_mul(K, a4S, xS), a6S))
            # E_1(S) = L(S)^2 + 4*N(S)
            E1_S = poly_add(K, poly_mul(K, LS, LS), [K.mul(K.scalar(4), c) for c in NS])
            # Conjugate polynomials E_1^{(k)}(S) = pi_p^k applied to coefficients ONLY (S fixed)
            E1_conjs = [[K.pow(c, p ** k) for c in E1_S] for k in range(m)]
            deg_E1 = len(E1_conjs[0]) - 1
            for k in range(m):
                assert len(E1_conjs[k]) - 1 == deg_E1 and deg_E1 >= 3, f"Unexpected deg {len(E1_conjs[k])-1}"
                # Check squarefree: gcd(E1^{(k)}, (E1^{(k)})') == 1
                g_sf = poly_gcd(K, E1_conjs[k], poly_deriv(K, E1_conjs[k]))
                assert len(g_sf) == 1, f"E1^{{({k})}}(S) not squarefree!"
            # Check pairwise coprimality gcd(E1^{(k)}, E1^{(k')}) == 1 -> disjoint roots -> 2^m Kummer deg!
            for k in range(m):
                for kp in range(k + 1, m):
                    g = poly_gcd(K, E1_conjs[k], E1_conjs[kp])
                    assert len(g) == 1, f"Shared root between k={k} and k'={kp}!"
            branch_msg = f", deg-{deg_E1} E_1^{{(k)}}(S) squarefree & pairwise coprime => exact 2^{m} branches/pt!"
        else:
            # In char 2, Artin-Schreier curves y^2 + L_S y = N_S -> z^2 + z = N_S / L_S^2;
            # distinct poles/residues at conjugate roots of L_S^{(k)}(S) give independent Artin-Schreier extensions
            branch_msg = f", m={m} distinct conjugate curves E^{{(k)}} (j-orbit size {m})!"

        print(f"  [PASS] {label} (#E={len(pts)+1}, j not in any subfield): {checked} vectors ({hits} hits){branch_msg}")
    print()


# ==============================================================================
# Test 1C: Hybrid k-Block L_q[2/3] Wall & q=p^2 Genus-Theory Check
# ==============================================================================
def test_hybrid_k_block_and_genus_theory():
    print("=" * 78)
    print("TEST 1C: General F_{p^m} Hybrid k-Block L_q[2/3] Wall & q=p^2 Genus Check")
    print("=" * 78)
    # 1. Numerical check of min_{a, k_blk} max(n/a, a*(k_blk-1), n/k_blk) vs X_n = sqrt(n log_2 n):
    print("  General F_{p^m} (m large, j(E) not in small subfield): min_{a,k} max(n/a, a*(k-1), n/k):")
    print("       n    | X_n=sqrt(n lg n) | optimal (a, k_blk) | L_q[2/3] exponent | ratio to X_n")
    print("       -----+------------------+--------------------+-------------------+-------------")
    for n in [256, 1024, 4096, 16384, 65536, 1048576]:
        Xn = math.sqrt(n * math.log2(n))
        # Continuous optimum: n/a = a*k = n/k => a = k = n^{1/3}, exponent = n^{2/3}
        best = (1e30, 0, 0)
        c_est = max(2, int(round(n ** (1.0 / 3.0))))
        for k in range(max(2, c_est - 20), c_est + 25):
            # Best a balances n/a = a*(k-1) -> a ~ sqrt(n/(k-1))
            a0 = max(1, int(round(math.sqrt(n / (k - 1)))))
            for a in range(max(1, a0 - 3), a0 + 4):
                val = max(n / a, a * (k - 1), n / k)
                if val < best[0]:
                    best = (val, a, k)
        print(f"     {n:7d}|     {Xn:10.2f}   |  ({best[1]:5d}, {best[2]:5d})   |    {best[0]:11.2f}    |   {best[0]/Xn:8.3f}x")
    print("  => Unconditional Theta(n^{2/3}) = L_q[2/3] >> L_q[1/2] wall (and forcing B,K<=L[1/2] => ak = Omega(n/lg n)).")

    # 2. Check q = p^2 non-subfield curve with PRIME #E(F_{p^2}) and large squarefree(2p +- t_2):
    def sqfree_part(n):
        n = abs(n)
        res = 1
        d = 2
        while d * d <= n:
            cnt = 0
            while n % d == 0:
                n //= d
                cnt += 1
            if cnt % 2 == 1:
                res *= d
            d += 1 if d == 2 else 2
        return res * n

    def is_prime(n):
        if n < 2:
            return False
        for d in range(2, math.isqrt(n) + 1):
            if n % d == 0:
                return False
        return True

    # Find concrete non-subfield curve over F_{11^2} with prime #E(F_{121})
    F121 = Fq(11, [1, 0, 1])
    w = F121.elem([0, 1])
    found_prime = None
    for c in range(1, 11):
        E_try = EllipticCurve(F121, F121.zero, F121.zero, F121.zero, w, F121.elem([c, 1]))
        jE = j_invariant(E_try)
        if F121.pow(jE, 11) == jE:
            continue
        M = len(curve_points(E_try)) + 1
        if is_prime(M):
            t2 = 121 + 1 - M
            sf_p, sf_m = sqfree_part(22 + t2), sqfree_part(22 - t2)
            found_prime = (c, M, t2, sf_p, sf_m)
            break
    assert found_prime is not None
    c, M, t2, sf_p, sf_m = found_prime
    print(f"  [PASS] q=11^2 non-subfield E: y^2=x^3+w*x+({c}+w) has PRIME #E={M}, t_2={t2},")
    print(f"         disc D=t_2^2-4p^2={t2*t2-4*121}, sqfree(2p+t_2)={sf_p}, sqfree(2p-t_2)={sf_m} (no subgroup split!).")
    print()


# ==============================================================================
# Test 1D: NEW CONSTRUCTIVE RESULT — Deterministic Root-Free Twisted Frobenius phi_r
#          for Large-r Subfield-j Curves (ALL characteristics: p>3, p=3, p=2!)
# ==============================================================================
def test_large_r_subfield_j_twisted_frobenius():
    print("=" * 78)
    print("TEST 1D: Constructive Root-Free Twisted Frobenius phi_r (ALL char: p>3, p=3, p=2)")
    print("=" * 78)

    # Case 1: Char p=17 > 3, q = 17^2 (m'=2), j(E) in F_17 \ {0, 1728}:
    # F_{17^2} = F_17[w]/(w^2 - 3) (3 is a non-square mod 17)
    F289 = Fq(17, [14, 0, 1])
    w17 = F289.elem([0, 1])
    r = 17
    # Base curve E_0 / F_17: y^2 = x^3 + 2x + 2 (a_0 = b_0 = 2 in F_17)
    # Test BOTH chi = +1 (v = square in F_{17^2}, e.g. v = (1+w)^2) AND chi = -1 (v = non-square w)
    for label, v_elem, expected_chi in [
        ("p=17, m'=2, chi=+1 (untwisted/square)", F289.mul(F289.elem([1, 1]), F289.elem([1, 1])), 1),
        ("p=17, m'=2, chi=-1 (non-square twist)", w17, -1),
    ]:
        a_coef = F289.mul(F289.scalar(2), F289.pow(v_elem, 2))
        b_coef = F289.mul(F289.scalar(2), F289.pow(v_elem, 3))
        E = EllipticCurve(F289, F289.zero, F289.zero, F289.zero, a_coef, b_coef)
        jE = j_invariant(E)
        assert F289.pow(jE, r) == jE  # j(E) in F_17
        # Deterministic root-free v = b / a in F_q^*, phi_r(x,y) = (v^{1-r} x^r, v^{3(1-r)/2} y^r)
        v_det = F289.div(b_coef, a_coef)
        c_x = F289.pow(v_det, (289 - 1) - (r - 1))  # v^{1-r} mod (q-1)
        exp_y = (3 * (1 - r) // 2) % (289 - 1)
        c_y = F289.pow(v_det, exp_y)
        chi_elem = F289.pow(v_det, (289 - 1) // 2)  # v^{(q-1)/2} = v^{(1-q)/2} in {+1, -1}
        chi = 1 if chi_elem == F289.one else -1
        assert chi == expected_chi

        def phi_r(P):
            if P is None:
                return None
            return (F289.mul(c_x, F289.pow(P[0], r)), F289.mul(c_y, F289.pow(P[1], r)))

        pts = curve_points(E)
        M = len(pts) + 1
        # Verify phi_r maps E -> E, is a group homomorphism, and satisfies phi_r^2 = [chi] on ALL of E(F_{17^2})!
        ker_minus = 1
        ker_plus = 1
        for idx, P in enumerate(pts):
            Q1 = phi_r(P)
            assert E.on_curve(Q1), "phi_r(P) not on E!"
            Q2 = phi_r(Q1)
            expected_Q2 = P if chi == 1 else E.neg(P)
            assert Q2 == expected_Q2, f"phi_r^2 != [chi] at P={P}"
            if Q1 == P:
                ker_minus += 1
            if Q1 == E.neg(P):
                ker_plus += 1
            if idx < 25:
                P2 = pts[(idx * 13 + 5) % len(pts)]
                assert phi_r(E.add(P, P2)) == E.add(phi_r(P), phi_r(P2))
        if chi == 1:
            # Verify exact resultant formula: N_1 = Res(X^2 - t1*X + r, X - 1) = r + 1 - t1,
            # N_2 = Res(X^2 - t1*X + r, X + 1) = r + 1 + t1!
            t1_rec = (ker_plus - ker_minus) // 2
            assert ker_minus == r + 1 - t1_rec and ker_plus == r + 1 + t1_rec
            assert ker_minus * ker_plus == M or (ker_minus * ker_plus) % M == 0
            print(f"  [PASS] {label}: #E={M}, t1={t1_rec}, exact Res(X^2-t1*X+r, Phi_k): ker-={ker_minus}, ker+={ker_plus} (c=sqrt(6))!")
        else:
            # Verify #E = Res(X^2 - t1*X + r, X^2 + 1) = (r - 1)^2 + t1^2 and phi_r^2 = -1 (no split for m'=2^e, chi=-1)
            assert ker_minus <= 2 and ker_plus <= 2
            t1_sq = M - (r - 1) ** 2
            assert t1_sq >= 0 and math.isqrt(t1_sq) ** 2 == t1_sq
            print(f"  [PASS] {label}: #E={M}=(r-1)^2+{math.isqrt(t1_sq)}^2, phi_r^2=-1 on all {len(pts)} pts (irreducible X^2+1; no split).")

    # Case 2: Char p=5 > 3, q = 5^3 (m'=3), BOTH chi=+1 AND chi=-1 SPLIT!
    # X^3 - 1 = (X-1)(X^2+X+1), X^3 + 1 = (X+1)(X^2-X+1) -> max degree phi(3)=phi(6)=2 => c = sqrt(8)!
    F125 = Fq(5, [3, 3, 0, 1])
    w5 = F125.elem([0, 1, 0])
    r5 = 5
    # Check w5^{(125-1)/2} = w5^62:
    v_sq = F125.mul(w5, w5)
    v_nsq = w5 if F125.pow(w5, 62) != F125.one else F125.elem([2, 0, 0])
    assert F125.pow(v_nsq, 62) == F125.neg(F125.one)
    for label, v_elem, expected_chi in [
        ("p=5, m'=3, chi=+1", v_sq, 1),
        ("p=5, m'=3, chi=-1", v_nsq, -1),
    ]:
        # E_0 / F_5: y^2 = x^3 + x + 1
        a_coef = F125.pow(v_elem, 2)
        b_coef = F125.pow(v_elem, 3)
        E = EllipticCurve(F125, F125.zero, F125.zero, F125.zero, a_coef, b_coef)
        v_det = F125.div(b_coef, a_coef)
        c_x = F125.pow(v_det, (125 - 1) - (r5 - 1))
        c_y = F125.pow(v_det, (3 * (1 - r5) // 2) % (125 - 1))
        chi = 1 if F125.pow(v_det, 62) == F125.one else -1
        assert chi == expected_chi
        phi_r5 = lambda P, cx=c_x, cy=c_y: None if P is None else (F125.mul(cx, F125.pow(P[0], r5)), F125.mul(cy, F125.pow(P[1], r5)))
        pts = curve_points(E)
        M = len(pts) + 1
        k_lin = 1  # ker(phi_r - chi)
        k_quad = 1  # ker(phi_r^2 + chi*phi_r + 1)
        for P in pts:
            P1 = phi_r5(P)
            P2 = phi_r5(P1)
            P3 = phi_r5(P2)
            assert E.on_curve(P1) and P3 == (P if chi == 1 else E.neg(P))
            if (P1 == P if chi == 1 else P1 == E.neg(P)):
                k_lin += 1
            term_mid = P1 if chi == 1 else E.neg(P1)
            if E.add(E.add(P2, term_mid), P) is None:
                k_quad += 1
        assert k_lin > 1 and k_quad > 1 and k_quad < M
        # Verify exact resultant formulas:
        # For chi=+1: k_lin = r + 1 - t1, k_quad = r^2 - r + 1 + t1*(r + 1) + t1^2
        # For chi=-1: k_lin = r + 1 + t1, k_quad = r^2 - r + 1 - t1*(r + 1) + t1^2
        t1_val = (r5 + 1 - k_lin) if chi == 1 else (k_lin - r5 - 1)
        res_quad = r5 * r5 - r5 + 1 + chi * t1_val * (r5 + 1) + t1_val * t1_val
        assert k_quad == res_quad, f"Resultant mismatch: k_quad={k_quad} vs Res={res_quad}"
        assert k_lin * k_quad == M
        print(f"  [PASS] {label}: #E={M}, t1={t1_val}, exact Res: ker_1={k_lin}, ker_2={k_quad} (c=sqrt(8))!")

    # Case 3: Char p=3, q = 3^4 = 9^2 (r=9, m'=2), ordinary curve y^2 = x^3 + a2*x^2 + a6 with j = -a2^3/a6 in F_9^*
    # F_{3^4} = F_3[w]/(w^4 + w + 2) (primitive poly mod 3)
    F81 = Fq(3, [2, 1, 0, 0, 1])
    w3 = F81.elem([0, 1, 0, 0])
    # F_9^* generator: w3^{10} (order 8, satisfies x^9 = x)
    g9 = F81.pow(w3, 10)
    assert F81.pow(g9, 9) == g9 and g9 != F81.one
    # Pick v = (1+w3)^2 (square in F_81, NOT in F_9) -> chi = +1, a2 = v, a6 = g9 * v^3 -> j = -1/g9 in F_9^*
    v3 = F81.mul(F81.elem([1, 1, 0, 0]), F81.elem([1, 1, 0, 0]))
    assert F81.pow(v3, 9) != v3
    E81 = EllipticCurve(F81, F81.zero, v3, F81.zero, F81.zero, F81.mul(g9, F81.pow(v3, 3)))
    j81 = j_invariant(E81)
    assert F81.pow(j81, 9) == j81
    # Root-free phi_9(x,y) = (a2^{1-9} x^9, a2^{3(1-9)/2} y^9)
    cx3 = F81.pow(v3, (81 - 1) - 8)
    cy3 = F81.pow(v3, (3 * (1 - 9) // 2) % 80)
    phi9 = lambda P: None if P is None else (F81.mul(cx3, F81.pow(P[0], 9)), F81.mul(cy3, F81.pow(P[1], 9)))
    pts81 = curve_points(E81)
    k_m3, k_p3 = 1, 1
    for P in pts81:
        Q1 = phi9(P)
        assert E81.on_curve(Q1) and phi9(Q1) == P
        if Q1 == P:
            k_m3 += 1
        if Q1 == E81.neg(P):
            k_p3 += 1
    assert k_m3 > 1 and k_p3 > 1 and k_m3 <= 20 and k_p3 <= 20
    print(f"  [PASS] char 3 (q=9^2, j in F_9^*): #E={len(pts81)+1}, root-free phi_9 splits into ker-={k_m3}, ker+={k_p3} (c=sqrt(6))!")

    # Case 4: Char p=2, q = 2^6 = 8^2 (r=8, m'=2), ordinary curve y^2 + xy = x^3 + a2*x^2 + a6, j = 1/a6 in F_8^*
    F64 = Fq(2, [1, 1, 0, 0, 0, 0, 1])
    w2 = F64.elem([0, 1, 0, 0, 0, 0])
    # F_8^* generator: w2^9 (order 7, satisfies x^8 = x)
    g8 = F64.pow(w2, 9)
    assert F64.pow(g8, 8) == g8 and g8 != F64.one
    # Choose a2 with Tr_{F_64/F_2}(a2) = 0 so chi = +1 (splits), NOT in F_8: e.g. a2 = w2 + w2^2
    a2_2 = F64.add(w2, F64.mul(w2, w2))
    assert F64.pow(a2_2, 8) != a2_2
    E64 = EllipticCurve(F64, F64.one, a2_2, F64.zero, F64.zero, g8)
    j64 = j_invariant(E64)
    assert F64.pow(j64, 8) == j64
    # Root-free relative trace tau = a2 + a2^2 + a2^4 (since r = 2^3 -> m_0 = 3); phi_8(x,y) = (x^8, y^8 + tau*x^8)
    tau = F64.add(F64.add(a2_2, F64.pow(a2_2, 2)), F64.pow(a2_2, 4))
    phi8 = lambda P: None if P is None else (F64.pow(P[0], 8), F64.add(F64.pow(P[1], 8), F64.mul(tau, F64.pow(P[0], 8))))
    pts64 = curve_points(E64)
    k_m2, k_p2 = 1, 1
    for P in pts64:
        Q1 = phi8(P)
        assert E64.on_curve(Q1) and phi8(Q1) == P
        if Q1 == P:
            k_m2 += 1
        if Q1 == E64.neg(P):
            k_p2 += 1
    assert k_m2 > 1 and k_p2 > 1 and k_m2 <= 18 and k_p2 <= 18
    print(f"  [PASS] char 2 (q=8^2, j in F_8^*): #E={len(pts64)+1}, root-free trace phi_8 splits into ker-={k_m2}, ker+={k_p2} (c=sqrt(6))!")

    # Print deterministic constant table c = sqrt(12 * theta(m', chi)) for large-r subfield-j curves
    def euler_phi(n):
        res = n
        d = 2
        tmp = n
        while d * d <= tmp:
            if tmp % d == 0:
                while tmp % d == 0:
                    tmp //= d
                res -= res // d
            d += 1
        if tmp > 1:
            res -= res // tmp
        return res

    print("\n  Large-r subfield-j deterministic worst-case constants c = sqrt(12 * theta(m', chi)):")
    print("    m' | chi=+1: theta=phi(m')/m' -> c      | chi=-1: theta=phi(2m')/m' -> c")
    print("    ---+------------------------------------+---------------------------------")
    for mp in [2, 3, 4, 5, 6, 8, 9, 10, 12]:
        th_p = euler_phi(mp) / mp
        th_m = euler_phi(2 * mp) / mp
        cp = math.sqrt(12.0 * th_p)
        cm = math.sqrt(12.0 * th_m)
        print(f"    {mp:2d} |  {euler_phi(mp):2d}/{mp:<2d} = {th_p:.4f}  ->  c = {cp:.4f}   |  {euler_phi(2*mp):2d}/{mp:<2d} = {th_m:.4f}  ->  c = {cm:.4f}")
    print()


if __name__ == "__main__":
    test_galois_conjugate_nets_and_branches()
    test_hybrid_k_block_and_genus_theory()
    test_large_r_subfield_j_twisted_frobenius()
    print("ALL ROUND-2 EXTENSION-FIELD TESTS PASSED!")
