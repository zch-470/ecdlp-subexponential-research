"""Exact finite checks for radial.md (Python >= 3.10, standard library).

The finite searches check formulas and examples.  They do not establish the
uniform probability estimate, the asymptotic result or any ECDLP bound.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
from math import gcd, isqrt
from random import Random


def divisors(n):
    return [b for b in range(1, n + 1) if n % b == 0]


def units(n):
    return [s for s in range(n) if gcd(s, n) == 1]


@cache
def phi(n):
    return len(units(n))


def orbit(x, A, b):
    return min(x % b, -x % b, A * x % b, -A * x % b)


def directions(A, b):
    return sorted({orbit(x, A, b) for x in units(b)})


def degree(B):
    J2 = sum(1 for a in range(B) for b in range(B) if gcd(a, b, B) == 1)
    V = sum(phi(b) * phi(B // b) for b in divisors(B))
    D = sum((b - 1) * phi(b) * phi(B // b) for b in divisors(B))
    assert D == J2 - V and D % 16 == 0
    return D // 16


def odd_balanced(x, b):
    """Odd lift of x mod b in (-b,b], with +b at the single tied class."""
    return (x % b) if (x % b) & 1 else (x % b) - b if x % b else b


def argmin(A, b, z):
    return odd_balanced(2 * z, b), odd_balanced(2 * A * z, b)


@cache
def weights(A, b):
    out = []
    for s in range(b):
        x, y = argmin(A, b, s)
        q, rem = divmod(x * x + y * y - 2 * b, 8 * b)
        assert rem == 0 and 0 <= q <= (b - 1) // 4
        out.append(q)
    assert min(out) == 0 and max(out) == out[0] == (b - 1) // 4
    return tuple(out)


def zero_labels(A, b, u):
    w = weights(A, b)
    return [s for s in range(b) if w[u * s % b] == 0]


def check_cosets(A, B):
    """Compute (5) independently by scanning t of odd Gaussian norm."""
    for b in divisors(B):
        if b == 1:
            continue
        # A shortest generator r=(1+i)lambda of squared length 2b.
        x, y = argmin(A, b, zero_labels(A, b, 1)[0])
        assert x * x + y * y == 2 * b
        assert gcd((x + y) // 2, (y - x) // 2) == 1
        w = [None] * b
        L = isqrt(b)
        for a in range(-L, L + 1):
            for c in range(-L, L + 1):
                n = a * a + c * c
                if not n & 1 or n > b:
                    continue
                r, s = x * a - y * c, y * a + x * c
                assert r & 1 and s & 1 and (s - A * r) % b == 0
                z = r * pow(2, -1, b) % b
                t = (n - 1) // 4
                w[z] = t if w[z] is None else min(w[z], t)
        assert tuple(w) == weights(A, b)


def check_phases(A, B):
    """Test (4) -> (6) using raw half-indices, including repeated prime powers."""
    C, rem = divmod(1 + A * A, B)
    assert rem == 0 and C & 1
    count, rows = 0, 0
    for b in divisors(B):
        if b == 1:
            continue
        a = B // b
        for u in directions(A, b):
            if not u & 1:
                u += b
            c = a * u
            anchors = zero_labels(A, b, u)
            assert len(anchors) == 4
            for s0 in anchors:
                x, y = argmin(A, b, u * s0)
                N = (x - 2 * u * s0) // b + A * ((y - 2 * A * u * s0) // b)
                assert (x + A * y) // b == N + 2 * u * C * a * s0
                eta = N * pow(2, -1, a) % a
                assert gcd(eta, a) == 1
                freqs = set()
                for residue in units(a):
                    d = residue
                    while d % 2 == 0 or gcd(c, d) != 1:
                        d += a
                    freq = d * eta % a
                    assert freq not in freqs
                    freqs.add(freq)
                    ph0 = None
                    for j in range(a):
                        s = s0 + b * j
                        l2, m2 = (x - 2 * u * s) // b, (y - 2 * A * u * s) // b
                        assert l2 & 1 and m2 & 1
                        assert b * l2 + 2 * u * s == x and b * m2 + 2 * A * u * s == y
                        ph = (c * d * C * s * s + d * s * (l2 + A * m2)) % (2 * B)
                        if ph0 is None:
                            ph0 = ph
                        assert (ph - ph0 - 2 * b * freq * j) % (2 * B) == 0
                        count += 1
                    rows += 1
                assert len(freqs) == phi(a)
    return count, rows


def check_small_cusps(A, B):
    """Enumerate all primitive rows and the actual T orbits with both types."""
    pending = {(c, d) for c in range(B) for d in range(B) if gcd(c, d, B) == 1}
    counts = Counter()
    while pending:
        c, d = pending.pop()
        a, b = gcd(c, B), B // gcd(c, B)
        group = {(x * c % B, x * (d + j * c) % B)
                 for x in (1, -1, A, -A) for j in range(B)}
        assert len(group) == 4 * b
        assert len(group.intersection(pending)) == len(group) - 1
        counts[b] += 1
        pending.difference_update(group)
        assert min(j for j in range(1, 2 * B + 1) if not j % 2 and j % b == 0) == 2 * b
    assert counts == {b: phi(b) * phi(B // b) // 4 for b in divisors(B)}
    return sum(counts.values())


def witness(A, B, b, k, rng, T, all_directions, trials=400):
    """Find a finite separation certificate without relying on the asymptotic constants.

    The target u=1 suffices: multiplying all labels by a unit of Z/B transports
    that direction to any other one.  We test all final shifts, not just one.
    """
    w = weights(A, b)
    anchor = zero_labels(A, b, 1)[0]
    by_weight = {}
    for z in range(B):
        by_weight.setdefault(w[z % b], []).append(z)
    candidates = [z for z in range(B) if 0 < w[z % b] <= k]
    a = B // b
    for _ in range(trials):
        ss, left = [anchor, (anchor + b) % B], k
        while left:
            if len(ss) >= T - 1:
                break
            if len(ss) >= T - 3 and left in by_weight:
                s = rng.choice(by_weight[left])
            else:
                possible = [z for z in candidates if w[z % b] <= left]
                if not possible:
                    break
                s = rng.choice(possible)
            ss.append(s)
            left -= w[s % b]
        if left:
            continue
        ss.extend(rng.choice(by_weight[0]) for _ in range(T - 1 - len(ss)))
        assert len(ss) == T - 1 and sum(w[z % b] for z in ss) == k
        good = True
        for bp, up in all_directions:
            if (bp, up) == (b, 1):
                continue
            wp = weights(A, bp)
            cost = sum(wp[up * z % bp] for z in ss)
            if b * cost <= bp * k:
                low = min(wp[up * (anchor + b * h) % bp] for h in range(a))
                if b * (cost + low) <= bp * k:
                    good = False
                    break
        if good:
            return ss, anchor
    return None


def check_separation(A, B, T):
    all_directions = [(b, u) for b in divisors(B) if b * b >= B
                      for u in directions(A, b)]
    rng = Random(A * 10**6 + B)
    jets, shifts, vectors = 0, 0, 0
    for b in divisors(B):
        if b * b < B:
            continue
        a = B // b
        # The theorem discards k < epsilon*b.  Here we test every positive k.
        for k in range(1, (b - 1) // 4):
            sol = witness(A, B, b, k, rng, T, all_directions)
            assert sol is not None, (A, B, b, k, T)
            ss, s0 = sol
            assert len(ss) + 1 == T
            assert all(weights(A, b)[(s0 + b * h) % b] == 0 for h in range(a))
            # Independently verify (7) at every rival direction and every shift.
            for bp, up in all_directions:
                wp = weights(A, bp)
                partial = sum(wp[up * z % bp] for z in ss)
                for h in range(a):
                    cost = partial + wp[up * (s0 + b * h) % bp]
                    if (bp, up) == (b, 1):
                        assert cost == k
                    else:
                        assert b * cost > bp * k
                    shifts += 1
            vectors += 1
            jets += phi(a) * phi(b) // 4
    return jets, shifts, vectors


def convolve(x, y, n):
    out = [0] * (n + 1)
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y[:n + 1 - i]):
                out[i + j] += a * b
    return out


def primitive(row):
    factor = gcd(*row)
    if factor > 1:
        return [a // factor for a in row]
    return row


def echelon(rows):
    """Fraction-free elimination in Q, supplied in row order."""
    pivots = {}
    for original in rows:
        row = list(original)
        for i in range(len(row)):
            if row[i]:
                if i not in pivots:
                    pivots[i] = primitive(row)
                    break
                q = pivots[i]
                a, b = row[i], q[i]
                row = primitive([b * u - a * v for u, v in zip(row, q)])
    return pivots


def shell_basis(A, B, H):
    L = isqrt(H)
    raw = [[0] * (H + 1) for _ in range(B)]
    for v in range(-L, L + 1):
        bound = isqrt(H - v * v)
        for w in range(-bound, bound + 1):
            raw[(v + A * w) % B][v * v + w * w] += 1
    assert all(raw[x] == raw[orbit(x, A, B)] for x in range(B))
    return raw


def exact_hankel(A, B, h):
    D = degree(B)
    K = D * h
    raw = shell_basis(A, B, K)
    symbols = sorted({orbit(t, A, B) for t in range(B)})

    def series(seq):
        f = [1] + [0] * K
        for x in seq:
            f = convolve(f, raw[x], K)
        return f

    inputs = list(combinations_with_replacement(symbols, h))
    rows = [series(seq) for seq in inputs]
    piv = echelon(r + [1] for r in rows)
    assert K + 1 not in piv
    H = max(i for i, row in piv.items() if row[-1])
    c = [Fraction(0)] * (H + 1)
    for i in reversed(sorted(piv)):
        if i <= H:
            row = piv[i]
            c[i] = (Fraction(row[-1]) - sum(row[j] * c[j] for j in range(i + 1, H + 1))) / row[i]
            assert isinstance(c[i], Fraction)
    assert c[-1] and all(sum(u * v for u, v in zip(c, row)) == 1 for row in rows)
    assert all(not x for x in piv[H][:H]) and piv[H][-1] != 0
    if h % 2:
        return len(piv), H, None, None

    # In the untransformed basis the point functional sends each product to 1.
    n = H + 1
    R = directions(A, B)
    half = list(combinations_with_replacement(symbols, h // 2))
    J = [[series([x * u % B for x in seq])[:n] for u in R] for seq in half]
    rank = len(echelon(sum(block, []) for block in J))
    assert 2 * rank - n * len(R) <= 1
    # Direct Gram check.  Truncating to n terms drops no product contributions.
    for i, blocks in enumerate(J):
        for blocks2 in J[i:]:
            combined = [0] * n
            for x, y in zip(blocks, blocks2):
                conv = convolve(x, y, H)
                combined = [a + b for a, b in zip(combined, conv)]
            assert sum(a * b for a, b in zip(combined, c)) == len(R)
    return len(piv), H, rank, n * len(R)


def main():
    # Include prime B, repeated primes, several primes and non-unit C=(A^2+1)/B.
    for A, B, T in [(2, 5, 10), (8, 13, 10), (4, 17, 10), (18, 25, 12),
                    (68, 25, 12), (6, 37, 12), (8, 65, 16), (12, 145, 24),
                    (16, 257, 24), (18, 325, 24), (32, 1025, 32)]:
        D = degree(B)
        check_cosets(A, B)
        n, rows = check_phases(A, B)
        cusp_count = check_small_cusps(A, B) if B <= 325 else None
        jets, shifts, vectors = check_separation(A, B, T)
        print(f"A={A} B={B} D={D} cusps/type={cusp_count} phases={n} rows={rows}"
              f" T={T} target_monomials={vectors} comparisons={shifts} jets_by_transport={jets}",
              flush=True)
    for A, B, h in [(2, 5, 2), (2, 5, 6), (8, 13, 4),
                    (4, 17, 3), (4, 17, 4), (18, 25, 2), (18, 25, 3), (18, 25, 4)]:
        dim, cutoff, rank, size = exact_hankel(A, B, h)
        print(f"Q: B={B} h={h} dim={dim} min_H={cutoff} multi_jet_rank={rank} columns={size}",
              flush=True)
    print("PASS: finite examples only. No ECDLP implementation or complexity measurement.")


if __name__ == "__main__":
    main()

