"""Exhaustive finite checks for the counting lemmas in section 9.6.

Only addition of residues in small cyclic groups is used.  No asymptotic
conclusion is inferred from these tests.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations


def check_exponents():
    alpha = Fraction(5, 14)
    beta = Fraction(9, 14)
    gamma = Fraction(3, 14)
    centers = 1 + alpha - beta
    reachable = Fraction(23, 14)
    assert 1 + alpha == Fraction(19, 14)
    assert centers == Fraction(5, 7)
    assert gamma + 2 * centers == 1 + 3 * alpha - 2 * gamma == reachable
    assert reachable + alpha == 1 + alpha + beta == 2
    assert alpha / 2 == Fraction(5, 28)
    # The lower bound on the normalized energy is k^7 / (D+1)^5.
    assert 4 * 2 - 4 + 3 == 7
    assert 3 + 2 == 5
    threshold = Fraction(7, 5)
    assert 2 - threshold == Fraction(3, 5)
    assert (threshold - 1) / 2 == Fraction(1, 5)


def check_set(modulus, values, stats):
    a = tuple(sorted(values))
    k = len(a)
    by_difference = [[] for _ in range(modulus)]
    by_sum = [[] for _ in range(modulus)]
    fixed = Counter((2 * x) % modulus for x in a)
    for x in a:
        for y in a:
            if x != y:
                by_difference[(x - y) % modulus].append((x, y))
                if x < y:
                    by_sum[(x + y) % modulus].append((x, y))
    r = [len(pairs) for pairs in by_difference]
    s = [2 * len(pairs) for pairs in by_sum]
    excess = sum(max(0, len(pairs) - 1) for pairs in by_sum)
    bad = {x: set() for x in a}
    labels = {x: set() for x in a}
    for center, pairs in enumerate(by_sum):
        if len(pairs) >= 2:
            for x, y in pairs:
                bad[x].add(y)
                bad[y].add(x)
                labels[x].add(center)
                labels[y].add(center)
    d = max(map(len, bad.values()))
    assert sum(map(len, bad.values())) <= 4 * excess
    assert max(fixed.values()) <= 2

    # Each valid oriented walk determines g and all three chosen indices.
    seen = set()
    for g, pairs in enumerate(by_difference):
        if not pairs:
            continue
        for i, (x, y) in enumerate(pairs):
            admissible = [
                j for j, (u, v) in enumerate(pairs)
                if i != j and x != v and y != u
            ]
            assert len(admissible) >= r[g] - 3
            other_centers = (labels[x] & labels[y]) - {(x + y) % modulus}
            assert other_centers == {(x + pairs[j][1]) % modulus for j in admissible}
        if r[g] < 12:
            continue
        stats["large_differences"] += 1
        before = len(seen)
        for i, (x, y) in enumerate(pairs):
            for j, (u, v) in enumerate(pairs):
                if i == j or x == v or y == u:
                    continue
                for ell, (c, e) in enumerate(pairs):
                    if ell in (i, j) or c in (y, v) or e in (x, u):
                        continue
                    walk = x, v, c, y
                    assert v in bad[x] and c in bad[v] and y in bad[c]
                    assert walk not in seen
                    seen.add(walk)
                    assert (x - y) % modulus == g
                    assert (v + g) % modulus == u and (c - g) % modulus == e
        count = len(seen) - before
        assert count >= r[g] * (r[g] - 3) * (r[g] - 6)
        assert r[g] ** 3 <= 4 * count
    assert len(seen) <= k * d ** 3
    assert sum(v ** 3 for v in r if v >= 12) <= 4 * k * d ** 3
    stats["walks"] += len(seen)
    seen.clear()

    # Test all distinct nonempty levels of the large-center graph and the empty graph.
    for cutoff in sorted({4, max(s) + 2} | {v for v in s if v >= 4}):
        rich = {y for y, v in enumerate(s) if v >= cutoff}
        graph = {x: {y for y in bad[x] if (x + y) % modulus in rich} for x in a}
        reach = {(x, z) for x in a for y in graph[x] for z in graph[y]}
        x_count = len(reach)
        assert len(rich) * cutoff <= 4 * excess
        for rho in (12, 16):
            large_count = sum(v for v in r if v > rho)
            assert x_count <= k + rho * len(rich) ** 2 + large_count
            assert large_count * rho ** 2 <= 4 * k * d ** 3
        missing = set()
        witnessed = set()
        for g, pairs in enumerate(by_difference):
            if not pairs:
                continue
            before_bad, before_good = len(missing), len(witnessed)
            for i, (x, y) in enumerate(pairs):
                for j, (u, v) in enumerate(pairs):
                    if i == j:
                        continue
                    if v not in graph[x]:
                        key = (x, v, u, y)
                        assert (x + v) % modulus == (u + y) % modulus
                        assert key not in missing
                        missing.add(key)
                    if y in graph[u] and any(
                        ell not in (i, j) and z in graph[x] and z in graph[u]
                        for ell, (_, z) in enumerate(pairs)
                    ):
                        record = (x, u, y)
                        assert (x, u) in reach and record not in witnessed
                        witnessed.add(record)
                        assert (x - y) % modulus == g and (u - g) % modulus == v
            if r[g] >= 3:
                assert r[g] * (r[g] - 1) <= (
                    3 * (len(missing) - before_bad) + len(witnessed) - before_good
                )
        low = sum(v * v for v in s if 4 <= v < cutoff)
        diagonal = 2 * sum(fixed[y] * (s[y] + fixed[y]) for y in fixed)
        assert len(missing) <= low + diagonal
        assert low <= 4 * excess * cutoff
        assert len(witnessed) <= x_count * d
        assert sum(v * (v - 1) for v in r if v >= 3) <= 3 * len(missing) + x_count * d

        # The off-diagonal weighted center-difference bound, checked in integers.
        p = sum(s[y] for y in rich)
        q = sum(s[y] ** 2 for y in rich)
        weighted, multiplicity = Counter(), Counter()
        for y in rich:
            for z in rich:
                if y != z:
                    gap = (y - z) % modulus
                    weighted[gap] += s[y] * s[z]
                    multiplicity[gap] += 1
        energy = sum(v ** 2 for v in weighted.values())
        assert energy <= max(multiplicity.values(), default=0) * q ** 2
        corr = sum(t * r[g] for g, t in weighted.items())
        assert q ** 2 <= k * (max((s[y] for y in rich), default=0) * q + corr)
        heavy = sum(t * r[g] for g, t in weighted.items() if r[g] >= 12)
        assert heavy ** 3 <= 4 * k * d ** 3 * p ** 2 * energy
        stats["cutoffs"] += 1
        stats["missing_records"] += len(missing)
        stats["witnessed_records"] += len(witnessed)
    stats["sets"] += 1


def main():
    check_exponents()
    stats = Counter()
    for modulus in range(5, 12):
        for k in range(2, modulus + 1):
            for values in combinations(range(modulus), k):
                check_set(modulus, values, stats)
    # Dense examples specifically exercise the d_g >= 12 part of the proof.
    for modulus in (12, 13, 14, 17, 20, 24):
        for values in (range(modulus), range(1, modulus), range(0, modulus, 2),
                       [x for x in range(modulus) if x % 5 != 3]):
            check_set(modulus, values, stats)
    assert min(stats.values()) > 0
    print(dict(stats))


if __name__ == "__main__":
    main()
