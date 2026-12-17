"""Small exact checks for packet.md. Uses only Python 3.10+ stdlib and
the adjacent check025.py, check_recovery.py for elementary arithmetic helpers.
"""
from collections import Counter
from itertools import product
from math import gcd, isqrt
from random import Random
from check025 import dot, sq, sphere
from check_recovery import eye, mm, join, ax, transpose, rank

rng = Random(90573)
stats = Counter()


def test_fibers(m, h, b, paired):
    # G=2h, independent hyperbolic pairs from two-square similarities.
    a, t = next((i,j) for i, j in product(range(m), repeat=2)
                if (i*i+j*j+1) % m == 0)
    R = eye(h, 0)
    for j in range(0, h, 2):
        R[j][j], R[j][j+1] = a, t
        R[j+1][j], R[j+1][j+1] = -t, a
    E = join(eye(h), R)
    D = ax(join(eye(h), ax(R, -1, m)), pow(2, -1, m), m)
    if paired:
        F = [D[1], [(-x) % m for x in D[0]]]
    else:
        assert h >= 2*b
        F = D[b:b+b]
    assert mm(E, transpose(D), m) == eye(h)
    gram = mm(E[:b], transpose(F), m)
    assert (gram == eye(b, 0)) == (not paired)
    cut = 2
    for z in sphere(m*cut, 2*h):
        n = sq(z)
        if n == 0 or n > m*cut or next(v for v in z if v) < 0 or gcd(*z) != 1:
            continue
        # Keep only lengths of the allowed shells, then compute k,l exactly.
        if not any(n % j == 0 and m % (n//j) == 0 for j in range(1,cut+1)):
            continue
        alpha, beta = [dot(z,v) % m for v in D], [dot(z,v) % m for v in E]
        assert n % m == 2*dot(alpha, beta) % m
        common = all(not dot(u, z) % m for u in E[:b]+F)
        choices = {}
        for x in range(m):
            coeff = [0]*h
            if paired:
                coeff[0], coeff[1] = -x*alpha[1], x*alpha[0]
            else:
                coeff[b:b+b] = [x*y for y in alpha[:b]]
            errors = alpha[b:] + [u-v for u, v in zip(coeff,beta)]
            orth = [dot(u,z)+x*dot(v,z) for u,v in zip(E[:b],F)]
            k, l = m//gcd(m,*errors), m//gcd(m,*orth)
            d = m//k
            assert k % l == 0 and n % d == 0
            chi = n*l//d
            stats["chi"] += 1
            if chi > cut:
                continue
            assert l == 1
            stats["short"] += 1
            if d > 1:
                assert gcd(d,*alpha[:b]) == 1
                assert choices.setdefault(d,x%d) == x%d
                stats["active"] += 1
                if d < m:
                    stats["proper divisor"] += 1
                # A direct coordinate-space check independent of projection errors.
                w = [sum(alpha[i]*(E[i][j]+x*F[i][j]) for i in range(b)) % d
                     for j in range(2*h)]
                assert all((v-u)%d == 0 for u, v in zip(w,z))
            elif common:
                assert chi == n
                stats["fixed"] += 1
        if n <= cut and common:
            assert not choices
    stats["fiber groups"] += 1


def shell_rank():
    # Quaternion fixture adapted from the rank-eight check of #045.
    # For m>=11 the centered codeword is the only possible lift to the
    # first two shells. Enumerate the whole public four-plane modulo m.
    for m in [11, 13, 17]:
        a,b,c,d = next(v for v in product(range(1,m), repeat=4)
                       if (sq(v)+1) % m == 0)
        R = [[a,-b,-c,-d], [b,a,-d,c], [c,d,a,-b], [d,-c,b,a]]
        E = join(eye(4), R)
        D = ax(join(eye(4), ax(R,-1,m)), pow(2,-1,m), m)
        T = E[:2]+D[:2]
        assert mm(T, transpose(T), m) == [[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]]
        short = []
        hits = Counter()
        cols = transpose(T)
        for w in product(range(m), repeat=4):
            if not any(w):
                continue
            z = tuple((dot(w,u)+m//2) % m - m//2 for u in cols)
            if sq(z) <= 2*m:
                short.append(z)
                for x in range(m):
                    if (w[2]+x*w[1]) % m == (w[3]-x*w[0]) % m == 0:
                        assert sq(z) in (m,2*m)
                        hits[x] += 1
        prime = 1000000007
        assert not any(prime%j == 0 for j in range(2,isqrt(prime)+1))
        # Hadamard bounds every minor, so the modular rank is exact here.
        assert (2*m)**4 < prime
        r = rank(short, prime)
        print("T shell", m, "rank", r, "vectors", len(short),
              "slopes", dict(sorted(hits.items())))
        assert r in range(1,9)


def plucker():
    # Positive input: small graph of T found modulo all m.
    # Split input: same graph mod an unknown proper divisor only.
    for m in (35, 55, 65, 77, 91, 121):
        for b in (1, 2):
            A = [[rng.randrange(-2, 3) for _ in range(3)] for _ in range(4)]
            U = ax(A, pow(b,-1,m), m)
            d = next(k for k in range(2,m) if m%k==0)
            for delta in (0,d):
                V = [u[:] for u in U]
                V[1][1] = (V[1][1]+delta) % m
                matches = [[gcd(m,b*x-u) for x,u in zip(r,s)] for r,s in zip(V,A)]
                if delta:
                    assert matches[1][1] == d
                else:
                    assert all(x==m for row in matches for x in row)
                stats["graph tests"] += 1


def binary():
    for _ in range(120):
        # Build a fully coupled positive four-dimensional Gram matrix.
        I = eye(4)
        for _ in range(5):
            i,j = rng.sample(range(4),2)
            c = rng.randrange(-3,4)
            I[i] = [x+c*y for x,y in zip(I[i],I[j])]
        I = [u + [rng.randrange(-2,3)] for u in I]
        Q = [[dot(x,y) for y in I] for x in I]
        A = [r[:2] for r in Q[:2]]
        a,b,c = A[0][0], A[0][1], A[1][1]
        adj = ((c,-b),(-b,a))
        det = a*c-b*b
        C = [r[2:] for r in Q[:2]]
        B = [r[2:] for r in Q[2:]]
        F = [[det*B[i][j] - sum(C[k][i]*adj[k][l]*C[l][j]
              for k,l in product(range(2),repeat=2))
              for j in range(2)] for i in range(2)]
        for _ in range(10):
            x = [rng.randrange(-6,7) for _ in range(4)]
            y,z = x[:2],x[2:]
            N = dot(x,[dot(r,x) for r in Q])
            Cz = [dot(u,z) for u in C]
            v = [det*t+dot(w,Cz) for t,w in zip(y,adj)]
            P = det*N-dot(z,[dot(r,z) for r in F])
            assert (a*v[0]+b*v[1])**2 + det*v[1]**2 == a*det*P
            stats["binary norm"] += 1
        for ell,j in [(3,2),(5,2),(7,1),(2,3)]:
            p = ell**j
            vals = Counter((x*x*F[0][0]+2*x*y*F[0][1]+y*y*F[1][1]) % p
                           for x,y in product(range(p),repeat=2))
            if 2*(F[0][0]*F[1][1]-F[0][1]**2) % ell:
                assert max(vals.values()) <= 2*(j+1)*p
                stats["good local"] += 1
            else:
                stats["bad local"] += 1


if __name__ == "__main__":
    assert __debug__
    for m in (3,5,7,9,15,21,25,35):
        test_fibers(m,2,1,False)
        test_fibers(m,2,2,True)
    for m in (3,5):
        test_fibers(m,4,2,False)
        test_fibers(m,4,2,True)
    shell_rank()
    plucker()
    binary()
    print(dict(stats))
    assert stats["proper divisor"] and stats["fixed"] and stats["good local"]
    print("PASS")

