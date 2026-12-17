"""Exact tests for affine.md. Python 3.10+, no dependencies.
Formal odd f / even g include every specialization, even in char 2.
"""
from collections import Counter
from itertools import permutations, product
from math import gcd, prod
from random import Random


def apply(R, x):
    return tuple((1 if k > 0 else -1) * x[abs(k) - 1] for k in R)


def difference(v, w):
    return tuple(x - y for x, y in zip(v, w))


def dot(v, w):
    return sum(x * y for x, y in zip(v, w))


def sign_product(R):
    return prod(1 if x > 0 else -1 for x in R)


def perm_cycles(M, lam, t):
    unseen = set(range(M))
    while unseen:
        j = min(unseen)
        L = []
        while j in unseen:
            L.append(j)
            unseen.remove(j)
            j = (lam * j + t) % M
        assert j == L[0]
        yield L


def formal_jet(M, a, c, d, cycle, step):
    # Keys are (g-index, sorted tuple of f-indices), in an integer
    # polynomial ring. Even a small residual term is detected.
    result = Counter()
    for index, j in enumerate(cycle):
        y = tuple((ai * j + ci) % M for ai, ci in zip(a, c))
        for i, di in enumerate(d):
            z = y[:i] + y[i + 1:]
            if not di or 0 in z:
                continue
            coeff = di * step**index * prod(1 if 2 * x < M else -1 for x in z)
            monomial = min(y[i], M - y[i]), tuple(sorted(min(t, M - t) for t in z))
            result[monomial] += coeff
    return {k: v for k, v in result.items() if v}


def large_factor(M, bound):
    for p in range(2, M + 1):
        if M % p == 0:
            if p > bound:
                return True
            while M % p == 0:
                M //= p
        if M == 1:
            return False
    return False


def check(M, a, c, R, b, bp, lam, t, delta, stats, full=False):
    B = max(map(abs, b + bp + (1,)))
    h = len(a)
    eps = sign_product(R)
    d = difference(bp, b)
    assert M % 2 and gcd(lam, M) == 1
    assert M > 8*h*h*B**3 or large_factor(M, 4*h*B**2)
    assert dot(a, d) % M == 0
    assert all((x-lam*y) % M == 0 for x, y in zip(apply(R, a), a))
    assert all((x-y-t*z) % M == 0 for x, y, z in zip(apply(R, c), c, a))
    v = difference(bp, apply(R, b))
    assert all((x-delta*y) % M == 0 for x, y in zip(v, a))

    for cycle in perm_cycles(M, lam, t):
        char2_only = eps == -1 and len(cycle) % 2
        P = formal_jet(M, a, c, d, cycle, 1 if char2_only else eps)
        if char2_only:
            assert all(v % 2 == 0 for v in P.values())
            stats["char2_only_orbits"] += 1
            stats["nonzero_even_polynomials"] += bool(P)
        else:
            assert not P
            stats["integer_zero_orbits"] += 1

    # Independent direct check on every displacement for selected fixtures.
    if full:
        for p in (2, 3, 5, 7):
            rng = Random(3107 * M + p)
            f = [0] * M
            g = [0] * M
            g[0] = 1
            for i in range(1, (M+1)//2):
                f[i] = rng.randint(1, p-1)
                f[-i] = -f[i] % p
                g[i] = g[-i] = rng.randrange(p)
            for x in range(M):
                for C in perm_cycles(M, lam, t - delta*x):
                    if eps**len(C) % p != 1:
                        continue
                    value = 0
                    for k, j in enumerate(C):
                        y = tuple((ai*j+ci) % M for ai, ci in zip(a, c))
                        if x:
                            left, right = (prod(f[(u+s*x)%M] for u,s in zip(y,l)) for l in (bp,b))
                            value += (left - right) * eps**k
                        else:
                            for i, di in enumerate(d):
                                value += eps**k * di * g[y[i]] * prod(f[u] for k2,u in enumerate(y) if k2 != i)
                    assert value % p == 0
                    stats["finite_field_orbit_sums"] += 1
    stats["data"] += 1
    stats["moving_slopes"] += any(v) and any(d)
    stats["nonunit_delta"] += gcd(delta, M) > 1
    stats["different_norms"] += dot(b, b) != dot(bp, bp)


def generated(stats):
    rng = Random(19082026)
    # Enumerate signed permutations and all nontrivial shift differences
    # through dimension three. Use one valid short slope per difference.
    for h in (2, 3):
        for M in (13, 17, 35*3, 143):
            if not (M > 8*h*h or large_factor(M, 4*h)):
                continue
            for perm in permutations(range(1, h+1)):
                for signs in product((1, -1), repeat=h):
                    R = tuple(x*s for x,s in zip(perm, signs))
                    for v in product(range(-2, 3), repeat=h):
                        if not any(v):
                            continue
                        lam = next((z for z in range(1, M) if gcd(z,M)==1 and
                                    all((x-z*y)%M==0 for x,y in zip(apply(R, v), v))), None)
                        if lam is None:
                            continue
                        for b in product((-1, 0, 1), repeat=h):
                            bp = tuple(x+y for x,y in zip(apply(R, b), v))
                            if bp == b or max(map(abs, bp))>1 or dot(v, difference(bp,b))%M:
                                continue
                            delta = rng.choice([x for x in range(1, M) if gcd(x,M)==1])
                            a = tuple(x*pow(delta,-1,M)%M for x in v)
                            C = rng.choice([x for x in product(range(-1,2), repeat=h)
                                            if apply(R,x)==x])
                            j0 = rng.randrange(M)
                            c = tuple((x-j0*y)%M for x,y in zip(C,a))
                            check(M,a,c,R,b,bp,lam,(1-lam)*j0,delta,stats)
                            break


def main():
    stats = Counter()
    generated(stats)
    # Negative sign and a unique zero coordinate on the fixed orbit.
    check(59,(2,1,-1),(0,1,1),(-1,3,2),(0,2,-1),(2,0,1),-1,0,1,stats,True)
    # Non-injective centre, nonunit delta, large composite M.
    check(303,(102,102,0),(0,0,3),(-1,-2,3),(1,2,1),(2,1,1),-1,0,3,stats,True)
    # Pure size branch, no large prime factor, and CRT-mixed eigenvalue.
    # lambda = -1 mod 81, +1 mod 5. Here v=0. The slope move swaps factors.
    check(405,(5,-5,81,81),(0,0,1,1),(2,1,4,3),(1,1,1,0),(1,1,0,1),161,0,0,stats)
    # Growing M and nontrivial phase symmetries with all factors odd.
    for M in (53, 625, 3125):
        check(M,(2,1,-1),(0,1,1),(-1,3,2),(0,2,-1),(2,0,1),-1,0,1,stats)
    # Height-bound counterexample from the note.
    M = 11
    a = 1,1,3
    poly = formal_jet(M,a,(0,0,0),(2,2,6),range(11),1)
    value = sum(v for (gi, fi), v in poly.items() if gi==3 and set(fi) <= {1,3})
    assert value == 12
    assert stats["moving_slopes"] and stats["nonzero_even_polynomials"]
    print("PASS", dict(sorted(stats.items())))
    print("Out-of-range example M=11, signed hit =", value, "= 2 (mod 5)")


if __name__ == "__main__":
    main()
