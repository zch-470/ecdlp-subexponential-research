"""Synthetic checks of the unweighted and weighted row identities, no curve inputs."""
from math import gcd
from random import Random
from collections import Counter


def check(p, r, m, xi, rng):
    assert gcd(p, m) == 1 and m % r == 0 and m % 2
    assert pow(xi, m, p) == 1
    b = pow(xi, -r, p)
    d = next(i for i in range(1, m+1) if pow(b, i, p)==1)
    F = [0]*r
    G = [0]*r
    G[0] = 1
    for i in range(1,(r+1)//2):
        F[i] = rng.randrange(p)
        F[-i] = -F[i] % p
        G[i] = G[-i] = rng.randrange(p)
    def f(i): return pow(xi, -i*i, p)*F[i%r] % p
    def g(i): return pow(xi, -i*i, p)*G[i%r] % p
    jets = [rng.randrange(p) for _ in range(m)]
    extra, slope = rng.randrange(p), rng.randrange(p)
    c = sum(g(i) for i in range(m)) % p
    if p == 2:
        assert c == 1
    count = 0
    for h in range(1,d+1):
        if d%h:
            continue
        for W in ([1]*h, [int(not i) for i in range(h)], [rng.randrange(p) for _ in range(h)]):
            for u in range(m//r):
                z = pow(b, 2*u, p)
                rows, cols = [0]*m, [0]*m
                actual = 0
                for k in range(m):
                    for j in range(m):
                        i = k+1-j
                        weight = W[j%h]*pow(z, k+1, p) % p
                        rows[j] += weight*f(i)
                        cols[k] += weight*f(i)
                        actual += weight*(g(i)+f(i)*(i*slope+jets[j]-jets[k]-extra))
                expected = pow(b,-u*u*r,p)*c*sum(W[j%h]*pow(z,j,p) for j in range(m))
                assert (actual-expected)%p == 0
                assert all(x%p == 0 for x in rows+cols)
                if W == [int(not i) for i in range(h)] and c:
                    assert bool(actual%p) == (u%(d//h) == 0)
                count += 1
    return count


if __name__ == '__main__':
    rng = Random(102194)
    counts = Counter()
    for p in (2,3,7,13,19,31,61,97,151,181,271):
        for m in (3,5,7,9,15,21,25,27):
            for r in range(3,m+1,2):
                if m%r or m%p == 0: continue
                for xi in range(1,p):
                    if pow(xi,m,p) != 1: continue
                    counts[p] += check(p, r, m, xi, rng)
    print(counts, sum(counts.values()))
