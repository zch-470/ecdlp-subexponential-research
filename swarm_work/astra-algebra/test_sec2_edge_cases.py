#!/usr/bin/env python3
"""Adversarial edge-case audit of Section 2 (§2.2 and §2.3) of general.md.

Tests:
- All edge-case M >= B: M=B, M=B+2, M=2B-1 (a_{s-1}=1, s=2), M=B^2 (B|M, a_{s-1}=1),
  M=B^2-2, M=B^2+2, M=k*B, M=B^3, M=B^10+..., huge odd M.
- Matrix A, vector d, d^t A = M e_0^t.
- R = M^2 + 1 - ||d||^2 > 0, base-B^2 Lagrange 4-square decomposition, ||delta||^2 = M^2 + 1,
  sum(delta) even, h <= 5s.
- Greedy decomposition b_l = c_l . d with 0 <= c_{l,i} < 2B (checks exact max ratio).
- Exact deterministic construction of all-nonzero short t with delta . t = 0 from the h-1
  adjacent relations in §2.3 line 120, under multiple relation orderings (including adversarial).
- Free-lattice eq. (2): sum delta_i Z_{j,i} = M J_j vs original-lattice T Z_{j,i} = (t_i + 1_{i=s-1} M j) e,
  with shifted columns T(f_u) = (B^u + c_u) e and redundant / negative / large digit representations!
"""
from math import isqrt
from random import Random


def lagrange_four_squares(k, pairs_cache):
    """Exact 4-square decomposition of 0 <= k < B^2."""
    if k == 0:
        return ()
    for s1, (a, b) in pairs_cache.items():
        s2 = k - s1
        if s2 in pairs_cache:
            c, d = pairs_cache[s2]
            return tuple(x for x in (a, b, c, d) if x > 0)
    raise RuntimeError(f"Failed 4-square decomposition for {k}")


def build_pairs_cache(B):
    pairs = {}
    for i in range(B):
        ii = i * i
        for j in range(i, B):
            s = ii + j * j
            if s < B * B and s not in pairs:
                pairs[s] = (i, j)
    return pairs


def construct_sec23(M, B, pairs_cache):
    assert M >= B and M % 2 == 1 and B >= 3
    # Base-B digits
    a = []
    tmp = M
    while tmp:
        a.append(tmp % B)
        tmp //= B
    s = len(a)
    assert s >= 2 and a[-1] > 0
    assert sum(a[i] * (B ** i) for i in range(s)) == M

    # Matrix A (s x s)
    A = []
    for i in range(s - 1):
        row = [0] * s
        row[i] = B
        row[i + 1] = -1
        A.append(row)
    A.append(list(a))

    # Vector d
    d = [M // (B ** (i + 1)) for i in range(s - 1)] + [1]
    assert d[-1] == 1
    assert d[s - 2] == a[s - 1]
    for i in range(s - 2):
        assert d[i] == B * d[i + 1] + a[i + 1]
    # Check d^t A = M e_0^t
    dtA = [sum(d[r] * A[r][c] for r in range(s)) for c in range(s)]
    assert dtA == [M] + [0] * (s - 1), (M, B, dtA)

    # Check R > 0 and bound ||d||^2 <= 1 + M^2/(B^2 - 1)
    norm_d_sq = sum(x * x for x in d)
    assert (B * B - 1) * (norm_d_sq - 1) <= M * M
    R = M * M + 1 - norm_d_sq
    assert R > 0

    # Base-B^2 Lagrange 4-square decomposition of R
    b = []
    rem = R
    power = 1
    digits_b2 = 0
    while rem:
        digit = rem % (B * B)
        for q in lagrange_four_squares(digit, pairs_cache):
            b.append(q * power)
        rem //= B * B
        power *= B
        digits_b2 += 1
    assert len(b) >= 1
    assert digits_b2 <= s

    delta = d + b
    h = len(delta)
    assert h <= 5 * s
    assert sum(x * x for x in delta) == M * M + 1
    assert sum(delta) % 2 == 0  # Parity check used in §3.2 and §7.1

    # Greedy decomposition b_l = c_l . d
    c_vecs = []
    max_c = 0
    for bl in b:
        assert 0 < bl < M
        rem_b = bl
        cl = []
        for di in d:
            q, rem_b = divmod(rem_b, di)
            assert 0 <= q <= 2 * B - 2, (M, B, bl, di, q)
            cl.append(q)
            if q > max_c:
                max_c = q
        assert rem_b == 0
        assert sum(x * y for x, y in zip(cl, d)) == bl
        c_vecs.append(cl)

    # Build the h-1 adjacent relations from §2.3 line 120
    rels = []
    for i in range(s - 2):
        v = [0] * h
        v[i] = 1
        v[i + 1] = -B
        v[s - 1] = -a[i + 1]
        assert sum(x * y for x, y in zip(v, delta)) == 0
        rels.append(v)
    # i = s - 2 relation
    v = [0] * h
    v[s - 2] = 1
    v[s - 1] = -a[s - 1]
    assert sum(x * y for x, y in zip(v, delta)) == 0
    rels.append(v)
    # b_l - c_l . d = 0 relations
    for idx, cl in enumerate(c_vecs):
        v = [0] * h
        v[s + idx] = 1
        for j in range(s):
            v[j] = -cl[j]
        assert sum(x * y for x, y in zip(v, delta)) == 0
        rels.append(v)
    assert len(rels) == h - 1

    # Verify every coordinate 0..h-1 is covered by at least one relation
    for coord in range(h):
        assert any(rel[coord] != 0 for rel in rels), (M, B, coord)

    return s, A, d, b, delta, c_vecs, rels, max_c


def construct_t_deterministic(h, delta, rels, order):
    """Exact algorithm from §2.3 line 120 under any given relation ordering."""
    ordered = [rels[idx] for idx in order]
    # Find last appearance of each coordinate
    last_app = [-1] * h
    for step, rel in enumerate(ordered):
        for coord in range(h):
            if rel[coord] != 0:
                last_app[coord] = step
    assert all(step >= 0 for step in last_app)

    t = [0] * h
    lambdas = []
    for step, rel in enumerate(ordered):
        finishing = [c for c in range(h) if last_app[c] == step]
        forbidden = set()
        for c in finishing:
            # t[c] + lam * rel[c] == 0 => lam == -t[c] / rel[c]
            if (-t[c]) % rel[c] == 0:
                forbidden.add((-t[c]) // rel[c])
        assert len(forbidden) <= len(finishing) <= h
        # Choose smallest-magnitude integer (preferring 0, 1, -1, 2, -2, ...)
        lam = 0
        k = 1
        while lam in forbidden:
            lam = k if k > 0 else k
            if lam not in forbidden:
                break
            if -k not in forbidden:
                lam = -k
                break
            k += 1
            lam = k
        assert abs(lam) <= len(finishing)
        lambdas.append(lam)
        for c in range(h):
            t[c] += lam * rel[c]

    assert sum(x * y for x, y in zip(t, delta)) == 0
    assert all(x != 0 for x in t), (t, delta)
    return t, lambdas


def test_eq2_free_and_orig(M, B, s, A, delta, t, rng):
    """Verify eq. (2) in BOTH free lattice and under T with shifted columns and redundant digits."""
    h = len(delta)
    # Build redundant digit representation for random j in [0, M)
    num_digits = s + 4
    total_cols = num_digits + s + 1  # f_0, f_1, ..., f_{total_cols-1}
    # Random nonzero shifts c_u for u >= 1 (c_0 = 0)
    shifts = [0] + [rng.randint(1, 2 * total_cols + 2) for _ in range(1, total_cols)]
    # T maps f_u -> (B^u + shifts[u]) * e
    T_vec = [B ** u + shifts[u] for u in range(total_cols)]
    assert T_vec[0] == 1

    # Helper p_u = f_u - shifts[u] * f_0 has T(p_u) = B^u * e
    def p_vec(u):
        v = [0] * total_cols
        v[u] += 1
        v[0] -= shifts[u]
        return v

    def vec_add(u, v, scale=1):
        return [x + scale * y for x, y in zip(u, v)]

    def vec_T(v):
        return sum(c * tv for c, tv in zip(v, T_vec))

    for trial in range(5):
        # Create redundant (possibly negative/oversized) digits for some integer j
        digits = [rng.randint(-3 * B, 3 * B) for _ in range(num_digits)]
        j_val = sum(digits[u] * (B ** u) for u in range(num_digits))

        # Build X_0 = J_j, X_i = shifted digits
        X = []
        for i in range(s):
            xi = [0] * total_cols
            for u, du in enumerate(digits):
                xi = vec_add(xi, p_vec(u + i), du)
            assert vec_T(xi) == (B ** i) * j_val
            X.append(xi)

        J_j = X[0]
        # Verify X_1 != B * X_0 in the free lattice (unless digits all 0)
        if any(digits):
            assert X[1] != [B * c for c in X[0]]

        # Build Z_{j,i} in free lattice
        Z = []
        for i in range(s):
            zi = [0] * total_cols
            for col_idx in range(s):
                zi = vec_add(zi, X[col_idx], A[i][col_idx])
            zi[0] += t[i]  # + t_i * e
            Z.append(zi)
        for l in range(s, h):
            zl = [0] * total_cols
            zl[0] = t[l]
            Z.append(zl)

        # CHECK FREE-LATTICE EQ. (2): sum delta_i Z_{j,i} == M * J_j (EXACT vector equality!)
        lhs_free = [0] * total_cols
        for i in range(h):
            lhs_free = vec_add(lhs_free, Z[i], delta[i])
        rhs_free = [M * c for c in J_j]
        assert lhs_free == rhs_free, (M, B, lhs_free, rhs_free)

        # CHECK ORIGINAL-LATTICE EQ. (2): T(Z_{j,i}) == (t_i + 1_{i=s-1} M j) e
        for i in range(h):
            expected = t[i] + (M * j_val if i == s - 1 else 0)
            assert vec_T(Z[i]) == expected, (M, B, i, vec_T(Z[i]), expected)


def main():
    rng = Random(20261216)
    max_ratio_t = 0.0
    max_ratio_c = 0.0
    total_cases = 0

    for B in (3, 5, 17, 65):
        pairs_cache = build_pairs_cache(B)
        # Edge-case odd M >= B
        candidates = {
            B, B + 2, 2 * B - 1, 2 * B + 1, 3 * B,
            B * B - 2, B * B, B * B + 2,
            B ** 3 - 2, B ** 3, B ** 3 + 2,
            2 * B ** 3 - B, B ** 4 + B ** 2 + 1,
            B ** 6 + 1, B ** 7 - 2,
        }
        # Add every odd M in [B, min(B^2 + 30, 500)]
        for M in range(B, min(B * B + 30, 500), 2):
            candidates.add(M)
        # Add random huge odd M
        for exp in (4, 8, 12):
            m = rng.randrange(B ** exp, B ** (exp + 1)) | 1
            candidates.add(m)

        for M in sorted(candidates):
            if M < B or M % 2 == 0:
                continue
            s, A, d, b, delta, c_vecs, rels, max_c = construct_sec23(M, B, pairs_cache)
            max_ratio_c = max(max_ratio_c, max_c / B)
            h = len(delta)

            # Test 4 different orderings of rels: natural, reversed, b-first, random
            orderings = [
                list(range(h - 1)),
                list(reversed(range(h - 1))),
                list(range(s - 1, h - 1)) + list(range(s - 1)),
            ]
            perm = list(range(h - 1))
            rng.shuffle(perm)
            orderings.append(perm)

            for order in orderings:
                t, lams = construct_t_deterministic(h, delta, rels, order)
                max_t = max(abs(x) for x in t)
                assert max_t <= 2 * h * h * B
                max_ratio_t = max(max_ratio_t, max_t / (h * B))
                if M <= B ** 4 + 100 and order is orderings[0]:
                    test_eq2_free_and_orig(M, B, s, A, delta, t, rng)
            total_cases += 1

    print(f"Section 2.3 adversarial edge-case audit PASSED: {total_cases} (B, M) instances tested.")
    print(f"  Max greedy coeff / B = {max_ratio_c:.4f} (bound < 2.0)")
    print(f"  Max |t_i| / (h * B)  = {max_ratio_t:.4f} (bound <= 2*h)")


if __name__ == "__main__":
    main()
