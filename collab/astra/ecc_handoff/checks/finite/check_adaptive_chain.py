"""Exact checks for (F19).  Standard Python, no dependencies."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations
from math import comb, factorial


def check_constants():
    # ln(2) = 2 atanh(1/3). Bound omitted denominators below by 2n+1.
    n = 7
    lo = sum(F(2, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(n))
    hi = lo + F(2, (2 * n + 1) * 3 ** (2 * n + 1)) / (1 - F(1, 9))
    b = F(96913, 100000)
    assert hi < F(69315, 100000)
    assert F(27, 16) * hi * b ** 5 < 1

    R = 2 ** 252
    rho = F(1, 2 ** 50)
    assert R * rho ** 5 >= 1
    assert 2 * rho + 1 / (2 * (1 - rho ** 2)) < 1
    t0 = 2 ** 20
    assert t0 + 3 < R
    assert F(t0 + 4 + comb(t0 + 3, 2), R) < F(1, 2 ** 200)
    a = F(6057, 10000)
    assert (F(5, 8) - rho) * b - F(3, t0) > a
    assert 1 - F(1, 2 ** 200) > a
    print("log upper bound", hi)
    print("budget coefficient", b, "expectation coefficient", a)


def check_permutations():
    # Root i is 0. By symmetry the unmodified continuation needs roots 1..a.
    # A fixed accidentally reused root can be any b. Multiply rates by n.
    checks = 0
    for k in range(1, 8):
        hist = Counter()
        for order in permutations(range(k)):
            hist[frozenset(order[:order.index(0)])] += 1
        for a in range(k):
            need = frozenset(range(1, a + 1))
            paths = [(pre, count) for pre, count in hist.items() if need <= pre]
            assert (a + 1) * sum(count for _, count in paths) == factorial(k)
            for d in (k + 1, k + 4, 2 * k + 17):
                density = []
                # b == k is a fresh block and b < k is an old block.
                for b in range(k + 1):
                    ref = sum(
                        F((a + 1) * count, factorial(k) * (d - len(pre)))
                        for pre, count in paths if b not in pre
                    )
                    assert 0 <= ref <= F(1, d - k)
                    density.append(ref)
                    checks += 1
                assert sum(density[:k]) <= F(k, d - k)
    print("permutation and reference-density checks", checks)


def check_layer_weights():
    checks = 0
    for K in range(13):
        # Integer layers suffice to test the homogeneous inequalities.
        for ascending in combinations_with_replacement(range(6), K + 1):
            J = sum(ascending)
            if J == 0:
                continue
            mu = ascending[0]
            # In ascending order the last-threshold term has multiplier 0.
            Y = sum(j * mass for j, mass in enumerate(ascending))
            assert 2 * Y <= K * (2 * J - (K + 1) * mu)
            z = F((K + 1) * mu, J)
            assert 0 <= z <= 1 and (3 - z) ** 2 - 4 * (2 - z) == (1 - z) ** 2
            for h in (0, 1, 5, 9):
                # s=(10K+h)/10, B=4J/s^3. Check squared bound by cross products.
                r = 10 * K + h
                if r == 0:
                    continue
                assert 30 * J - mu * r >= 0
                assert r * (30 * J - mu * r) ** 2 >= 8000 * J * Y
                checks += 1
    print("weighted layer and integer cutoff checks", checks)


if __name__ == "__main__":
    check_constants()
    check_permutations()
    check_layer_weights()
