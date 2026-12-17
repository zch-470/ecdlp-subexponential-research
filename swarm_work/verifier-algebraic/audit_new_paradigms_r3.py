"""
Independent Adversarial Verification Script for Track 6 Round 3 (`new-paradigms` #55).
Checks:
  1. Exact finite-M Jochemsz-May (2006) Coppersmith lattice bound for hypercube Newton polytope [0, d]^m:
     proves asymptotic bound is 2 / (m * (m + 1) * d), exposing the missing factor of m in
     round3_report.md line 24 & TEST 3C line 258 (which wrote 2 / ((m + 1) * d))!
  2. Exact #P-hardness identity: d=3 Cauchy-Binet sum_{I} det(A_I) det(B_I) det(C_I) == perm(M)
     on concrete 3x3 and 4x4 matrices over F_101!
  3. 8x8 elliptic-net & x-coordinate matrix rank check on E/F_101 (ord(P)=96 > 64).
"""
import itertools
import math
import random
import sys

sys.path.insert(0, r"f:\workspace\ecdlp-research")
sys.path.insert(0, r"f:\workspace\ecdlp-research\swarm_work\new-paradigms")
from verify_analysis import Fq, EllipticCurve
from round3_non_v1_prototypes import det_mod, rank_mod


def audit_1_jochemsz_may_exact_bound():
    print("=== AUDIT 1: Exact Jochemsz-May (2006) Hypercube [0, d]^m Coppersmith Bound ===")
    # For f(x_1, ..., x_m) = 0 mod p with Newton polytope [0, d]^m and leading monomial prod x_j^d:
    # Monomials S = { x_1^{i_1} ... x_m^{i_m} : 0 <= i_j <= d*M } (tau = 0 optimal).
    # For each monomial i in S, max power k of f dividing leading term is k(i) = min(i_j // d).
    # Shift polynomial p^{M - k(i)} * x^{i - k(i)*d} * f^{k(i)} has diagonal entry X^{sum i_j} * p^{M - k(i)}.
    # Howgrave-Graham condition det(L) < p^{M * |S|}  <=>  beta * s_X + s_p < M * |S|
    # <=> beta < (M * |S| - s_p) / s_X = (sum_{i in S} k(i)) / (sum_{i in S} sum_j i_j)!
    for m, d in [(1, 2), (2, 1), (2, 2), (3, 4)]:
        true_lim = 2.0 / (m * (m + 1) * d)
        claimed_lim = 2.0 / ((m + 1) * d)
        M_val = 20 if m <= 2 else 6
        D = d * M_val
        sum_k = 0
        sum_X = 0
        for tup in itertools.product(range(D + 1), repeat=m):
            k = min(idx // d for idx in tup)
            sum_k += k
            sum_X += sum(tup)
        beta_M = sum_k / sum_X
        print(f"  m={m}, d={d} (M={M_val:2d}): exact lattice beta_M = {beta_M:.6f} | "
              f"TRUE limit 2/(m(m+1)d) = {true_lim:.6f} | claimed 2/((m+1)d) = {claimed_lim:.6f}")
        assert abs(beta_M - true_lim) < 0.04, f"Mismatch from true limit at m={m}, d={d}"
        if m >= 2:
            assert beta_M < claimed_lim * 0.65, "Expected claimed bound to be wrong by factor m!"
    # Sanity check: at m=2, d=1 (bilinear x*y + ... = 0 mod p), claimed bound 2/3 would give X*Y < p^{4/3} > p (ABSURD!),
    # while true bound 1/3 gives the classic Jochemsz-May bound X*Y < p^{2/3}!
    print("  [BUG CONFIRMED] round3_report.md L24 & TEST 3C L258 missed factor m in denominator:")
    print("                  TRUE Jochemsz-May hypercube bound is 2/(m*(m+1)*2^{m-1}), giving EVEN LARGER gap ((m+1)/2)*2^{m-1}!")


def audit_2_d3_determinant_sum_equals_permanent():
    print("\n=== AUDIT 2: Exact #P-Hardness Identity sum_{|I|=n} det(A_I)det(B_I)det(C_I) == perm(M) ===")
    p = 101
    rng = random.Random(7)
    for n in (3, 4):
        M = [[rng.randrange(0, p) for _ in range(n)] for _ in range(n)]
        # Compute exact permanent of M mod p
        perm_ref = 0
        for pi in itertools.permutations(range(n)):
            prod = 1
            for u in range(n):
                prod = (prod * M[u][pi[u]]) % p
            perm_ref = (perm_ref + prod) % p

        # Construct n^2 x n matrices A, B, C:
        # Row index idx = u*n + v corresponds to edge (u, v) in K_{n,n}.
        # A[u*n+v] = e_u, B[u*n+v] = e_v, C[u*n+v] = M[u][v] * e_v.
        N_rows = n * n
        A, B, C = [], [], []
        for u in range(n):
            for v in range(n):
                eu = [1 if c == u else 0 for c in range(n)]
                ev = [1 if c == v else 0 for c in range(n)]
                cv = [M[u][v] if c == v else 0 for c in range(n)]
                A.append(eu)
                B.append(ev)
                C.append(cv)

        # Sum det(A_I) * det(B_I) * det(C_I) over all n-subsets I of {0, ..., n^2 - 1}
        # Note: for n=4, C(16, 4) = 1820 subsets (instant!)
        d3_sum = 0
        for I in itertools.combinations(range(N_rows), n):
            dA = det_mod([A[i] for i in I], p)
            if dA == 0:
                continue
            dB = det_mod([B[i] for i in I], p)
            if dB == 0:
                continue
            dC = det_mod([C[i] for i in I], p)
            d3_sum = (d3_sum + dA * dB * dC) % p

        assert d3_sum == perm_ref, f"Permanent mismatch for n={n}: {d3_sum} vs {perm_ref}"
        print(f"  [PASS] n={n} ({math.comb(N_rows, n)} subsets): sum det(A_I)det(B_I)det(C_I) == {d3_sum} == perm(M) mod {p}!")


def audit_3_rank_8x8_grid():
    print("\n=== AUDIT 3: 8x8 Elliptic-Net & x-Coordinate Full-Rank Audit on E/F_101 ===")
    p = 101
    Fp = Fq(p, [0, 1])
    E = EllipticCurve(Fp, Fp.zero, Fp.zero, Fp.zero, Fp.scalar(2), Fp.scalar(3))
    pts = [(Fp.scalar(x), Fp.scalar(y)) for x in range(p) for y in range(p)
           if E.on_curve((Fp.scalar(x), Fp.scalar(y)))]
    P = next(pt for pt in pts if E.mul(48, pt) is not None and E.mul(32, pt) is not None)
    assert E.mul(96, P) is None
    Q = E.mul(19, P)
    net = E.make_fast_rank2_net(P, Q)
    G = 8
    W_mat = [[net((G * i + j, -1))[0] for j in range(G)] for i in range(G)]
    X_mat = [[0 if E.add(E.mul(G * i + j, P), E.neg(Q)) is None else E.add(E.mul(G * i + j, P), E.neg(Q))[0][0]
              for j in range(G)] for i in range(G)]
    rkW, rkX = rank_mod(W_mat, p), rank_mod(X_mat, p)
    assert rkW == 8 and rkX == 8
    print(f"  [PASS] 8x8 grid on E/F_101 (ord=96): rank(W)={rkW}/8, rank(X)={rkX}/8 (full rank!).")


if __name__ == "__main__":
    audit_1_jochemsz_may_exact_bound()
    audit_2_d3_determinant_sum_equals_permanent()
    audit_3_rank_8x8_grid()
    print("\nALL INDEPENDENT ADVERSARIAL AUDITS FOR TRACK 6 ROUND 3 COMPLETED!")
