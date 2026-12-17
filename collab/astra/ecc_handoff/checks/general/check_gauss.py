"""Tiny integral verification of the coefficient identity in Section 5.3.

The sole input is an upper bound on toy odd integers. A primitive q-th root
is an indeterminate modulo its cyclotomic polynomial. No elliptic data.
"""
from functools import lru_cache
from math import gcd
from collections import Counter


def divisors(m):
    return tuple(i for i in range(1, m + 1) if m % i == 0)


def divmod_monic(poly, mod):
    a = list(poly)
    u = len(a) - len(mod)
    q = [0] * (u + 1)
    for j in range(u, -1, -1):
        c = q[j] = a[j + len(mod) - 1]
        if c:
            for k, b in enumerate(mod):
                if b:
                    a[j + k] -= c * b
    return q, a[:len(mod) - 1]


@lru_cache(None)
def cyclo(m):
    f = [-1] + [0] * (m - 1) + [1]
    for t in divisors(m)[:-1]:
        f, residual = divmod_monic(f, cyclo(t))
        assert not any(residual)
    return tuple(f)


def check_gauss_splitting(limit):
    counts = Counter()
    checked = set()
    for M in range(3, limit + 1, 2):
        for r in divisors(M):
            for h in divisors(M):
                d = h // gcd(r, h)
                g = gcd(d, r)
                rp, dp = r // g, d // g
                t = pow(rp, -1, dp) if dp > 1 else 0
                eta = r * g % h
                twist = (g * g - eta * t) % h
                assert (twist * rp) % h == 0
                if (rp % dp, dp) not in checked:
                    counts["gauss_norms"] += 1
                    checked.add((rp % dp, dp))
                    norm = [0] * dp
                    norm[0] = -dp
                    for a in range(dp):
                        for b in range(dp):
                            norm[rp * (a*a - b*b) % dp] += 1
                    assert not any(divmod_monic(norm, cyclo(dp))[1])
                for j in range(r):
                    diff = [0] * h
                    for i in range(j, M, r):
                        diff[-i*i % h] += 1
                    if j % g == 0:
                        k = j // g
                        for n in range(dp):
                            power = -twist * k*k - eta * rp * n*n
                            diff[power % h] -= M // (r * dp)
                        counts["nonzero_rows"] += 1
                    else:
                        counts["vanishing_rows"] += 1
                    assert not any(divmod_monic(diff, cyclo(h))[1])
                counts["triples"] += 1
                if g > 1 and rp > 1 and dp > 1:
                    counts["mixed_gcd"] += 1
    return dict(counts)


if __name__ == "__main__":
    print(check_gauss_splitting(225))
