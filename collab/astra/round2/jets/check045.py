"""Independent exact arithmetic checks for #045 growing-G report.

Uses small integer lattice examples only. No source or data imports.
"""
from collections import Counter, defaultdict
from itertools import product
from math import isqrt


def dot(u, v):
    return sum(x*y for x, y in zip(u, v, strict=True))


def hadamard():
    H = ((1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1))
    assert all(dot(u, v) == 4*int(u == v) for u, v in product(H, repeat=2))
    C = {u for u in product(range(4), repeat=4) if all(dot(v, u) % 4 == 0 for v in H)}
    assert len(C) == 16 and Counter(u[0] for u in C) == {i: 4 for i in range(4)}
    seen = Counter()
    for x in product(range(-4, 5), repeat=4):
        y = tuple(dot(v, x) for v in H)
        assert tuple(z % 4 for z in y) in C
        assert dot(y, y) == 4*dot(x, x)
        assert tuple(dot(v, y) for v in H) == tuple(4*z for z in x)
        for a, b, c in [(1, 2, -3), (5, 0, 7), (-3, 4, -2)]:
            assert 2*dot(x, (a, b, c, -a-b-c)) == dot(y, (0, a+b, a+c, -b-c))
        seen[0] += 1
    # With a half-characteristic theta[epsilon,eta] the T_* support and
    # its coefficient are functions of r=2m+2epsilon mod 4.
    for eps2, eta2 in product(range(2), repeat=2):
        support = {}
        for m in range(-12, 13):
            r = (2*m+eps2) % 4
            val = (2*m+eps2)*eta2 % 4    # i^val
            assert support.setdefault(r, val) == val
        if eps2 == eta2 == 1:
            assert support == {1:1, 3:3}
        if eps2 == 1:
            assert set(support).isdisjoint({0, 2})
    # As a literal complex half, (1/m)/2 has exact order 2m.
    for m in [3, 5, 7]:
        assert m % (2*m) and (m*(1+m)) % (2*m) == 0
    print("Hadamard changes", seen[0], "C4 size", len(C), "half characteristics", 4)


def centered(z):
    return (z+8) % 17 - 8


def direction(x):
    # Neon's first quaternion at m=17 is (1,1,1,8). We suppress the two
    # indices 3,4 which are identically zero in this first direction.
    a = 9*x % 17
    return tuple(centered(v) for v in (1, a, 1-a, -1-a, -1+8*a, -8-a))


def centers(v):
    return tuple(sorted(sum(centered(k*z)**2 for z in v) for k in range(1, 17)))


def signed_orbit(v):
    return min(tuple(sorted(abs(centered(k*z)) for z in v)) for k in range(1, 17))


def lattice():
    u, w = direction(3), direction(4)
    assert u == (1, -7, 8, 6, -6, -1) and w == (1, 2, -1, -3, -2, 7)
    assert centers(u) != centers(w)
    cols = ((1, 2, -1, -3, 15, 7), (-7, 3, 7, -13, -3, 2),
            (-9, -1, 9, 10, 1, 5), (6, -5, 11, -1, 5, -9),
            (11, 5, 6, 1, -5, 9), (-1, 15, 1, 3, 2, -7))
    assert all(dot(a, b) == 17**2*int(a == b) for a, b in product(cols, repeat=2))
    assert all((z-u[i]*y) % 17 == 0 for i, v in enumerate(cols) for z, y in zip(v, w))
    image = tuple(dot(v, u) for v in zip(*cols))
    assert all((x - image[0]*y) % 17**2 == 0 for x, y in zip(image, w))
    assert image[0] % 17 == 0
    # (T/17)(17 e_i) is column i; (T/17)u=image/17. Inclusion plus equal
    # covolumes proves equality for m Z^6+Z u, with two 17Z summands unchanged.
    signed = defaultdict(list)
    classes = defaultdict(list)
    counts = defaultdict(list)
    for x in range(17):
        v = direction(x)
        signature = centers(v)
        signed[signed_orbit(v)].append(x)
        classes[signature].append(x)
        n = min(signature)
        assert n < 17**2
        # Every congruence class has a UNIQUE shortest representative since
        # m is odd. These two values are genuine unmarked lattice invariants.
        counts[(n, signature.count(n))].append(x)
    assert len(signed) == len(classes) == 9 and len(counts) == 8
    assert sorted(signed.values()) == sorted(classes.values())
    assert counts[(68, 2)] == [3, 4, 10, 16]
    assert centers(direction(1)) != centers(direction(-1))
    print("T u =", image, "centered spectra", len(classes))
    print("true lattice classes", dict(counts))


def edge_cases():
    def greedy(r):
        vals = [r]
        while r:
            r -= isqrt(r)**2
            vals.append(r)
        return vals
    assert greedy(7) == [7, 3, 2, 1, 0]
    for n in range(2, 18):
        j = (n-1).bit_length()
        for u in range(1 << n):
            vals = greedy(u)
            assert len(vals)-1 <= j+3
            if len(vals) > j:
                assert vals[j] <= 6
    # e_0=1 and e_{h+1}=4e_h+1.
    e = 1
    for h in range(30):
        assert e == (4**(h+1)-1)//3
        e = 4*e+1
    print("greedy cases", 2**18-4, "denominator recurrence", 30)


if __name__ == "__main__":
    assert __debug__
    hadamard()
    lattice()
    edge_cases()
    print("PASS")

