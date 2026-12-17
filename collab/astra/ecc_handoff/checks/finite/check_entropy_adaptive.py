"""Finite conditional-entropy and random-order checks on anonymous tuple blocks."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import log2, prod


def entropy(c):
    n = sum(c.values())
    return sum(v / n * log2(n / v) for v in c.values() if v)


def verify():
    # Candidate block labels have two orientations. Future-pool size is fixed.
    D, p, h = 16, 3, 2
    indices = tuple(range(p))
    perms = list(permutations(indices))
    pool = tuple(product(range(D), range(h)))
    support = prod((D - i) * h for i in indices)
    selected = []
    for blocks in permutations(range(D), p):
        for dirs in product(range(h), repeat=p):
            u = tuple(zip(blocks, dirs))
            if (blocks[0] + 2 * blocks[1] + dirs[2]) % 5 >= 2:
                continue
            m = (blocks[0] + blocks[1] // 2 + dirs[1] + 2 * dirs[0]) % 3
            selected.append((u, m))
    p_c = F(len(selected), support)
    assert F(1, 4) < p_c < F(1, 2)
    for order in perms:
        prior = Counter(m for u, m in selected)
        total = 0.0
        for j, i in enumerate(order):
            now = Counter((m,) + tuple(u[q] for q in order[:j + 1]) for u, m in selected)
            d = log2((D - j) * h) + entropy(prior) - entropy(now)
            assert d >= -1e-10
            total += d
            prior = now
        assert total <= log2(3) + log2(1 / p_c) + 1e-10
        assert abs(total - (log2(1 / p_c) + entropy(Counter(m for u, m in selected)))) < 1e-10
    # Adaptive hypothetical old-coordinate reads. A valid path cannot read i.
    counts = Counter()
    for u, m in selected[::113]:
        for i in indices:
            for v in pool:
                q = (m + v[0]) % p
                seen = set()
                if v[1]:
                    seen.add(q)
                    if (u[q][0] + m) % 2:
                        seen.add((q + 1 + u[q][1]) % p)
                if i in seen:
                    continue
                ell = len(seen)
                rate = sum(seen <= set(order[:order.index(i)]) for order in perms)
                assert F(rate, len(perms)) * F(ell + 1, 3) == F(1, 3)
                counts[ell] += 1
    assert set(counts) == {0, 1, 2}
    # The enumeration uses a tiny D, so use the admitted lower bound for the
    # signed event inequality. This lower bound is uniform over acceptance tests.
    relevant = 2**126
    assert F(3, 4) * (1 - F(2, relevant - 2)) > F(7, 10)
    gap = F(125447, 100000) + F(1, 384) + F(8, relevant)
    assert 2 * F(8, 9)**2 > gap**2
    assert F(3) + F(2) + F(3, relevant) + F(1, 2) + F(1, 6 * relevant) + F(3, 4) < 7
    assert F(1, 128) - F(2, relevant) - F(2, relevant**2) >= F(1, 256)
    assert F(1, 128) / (1 - F(2, relevant) - F(1, relevant**2)) <= F(1, 64)
    print("ordered chains", len(perms), "history probability", p_c)
    print("adaptive thinning paths", sorted(counts.items()))


if __name__ == "__main__":
    verify()
