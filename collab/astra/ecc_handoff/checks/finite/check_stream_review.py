"""Exact scalar checks for the one-pass review, using no encodings or groups."""
from fractions import Fraction as F
from math import factorial


def integral(w):
    # Primitive for f on [0,w] and [w,q], respectively.
    q = 2 - w
    first = lambda y: y - y**3 / 6
    second = lambda y: y * (1 + w**2 / 4) - y**3 / 12 - w * y**2 / 4
    assert 1 - q**2 / 4 - (w * q - w**2 / 2) / 2 == w**2 / 2
    result = first(w) + second(q) - second(w)
    assert result == F(4, 3) - w + w**2 - w**3 / 2
    return result


def check_bounds():
    u = 2**126
    assert F(2 * u**2, (u - 1)**2) / F(69, 100) < 3
    # ln 2 = 2*atanh(1/3), all coefficients positive.
    assert 2 * (F(1, 3) + F(1, 81)) > F(69, 100)
    assert u * (F(252, 600) - F(5, 12)) == F(u, 300) > 4
    assert u * F(252 - 240, 552) == F(u, 46) > 4
    assert F(2) + F(3, u) < 3
    c1 = integral(F(1, 12))
    c2 = integral(F(2, 23))
    assert c1 == F(4343, 3456)
    assert c1 - F(12566, 10_000) == F(119, 2160000) > F(6, u)
    # The lower bound dominates 1+sqrt(pi*R/2), using pi < 22/7.
    for c in c1, c2:
        assert (c - F(7, u))**2 > F(11, 7)
    # For h=1 and r=R+1, compare the free-replay construction directly.
    assert F(11, 7) * (1 + F(1, u**2)) < F(12566, 10_000)**2
    for w in F(1, 12), F(2, 23):
        q = 2 - w
        assert q**2 / 4 + q / (4 * u) < 1
    print("integrals", c1, c2)
    print("gap", c1 - F(12566, 10_000))


def check_free_replay():
    # tau in this abstract equality experiment is the 1-based first repeat time.
    for r in range(2, 34):
        survival = [F(factorial(r), factorial(r - j) * r**j) for j in range(r + 1)]
        mass = {j + 1: survival[j] * F(j, r) for j in range(1, r + 1)}
        assert sum(mass.values()) == 1
        assert sum(i * p for i, p in mass.items()) == sum(survival)
        paid = sum(max(0, i - 3) * p for i, p in mass.items())
        assert paid == sum(survival) - 3 + F(1, r)
    print("birthday tail identity checked for r=2..33")


if __name__ == "__main__":
    check_bounds()
    check_free_replay()
