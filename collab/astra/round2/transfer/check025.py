"""Independent finite arithmetic checks of #025 Thm 5, no imported project code.
Run python -E -B astra/round2/transfer/check025.py from collab/.
Toy enumeration for mathematical identities only. No group logarithms.
"""
from collections import Counter
from itertools import combinations, product
from functools import lru_cache
from math import gcd, isqrt


def odd(m, p, aux=2):
    while (g := gcd(m, p * aux)) > 1:
        m //= g
    return m


@lru_cache(maxsize=None)
def factors(m):
    assert m > 0
    d, out = 2, []
    while d*d <= m:
        while m % d == 0:
            out.append(d)
            m //= d
        d += 1
    return tuple(out) if m == 1 else (*out, m)


def spp(m, cap):
    return m > 0 and len({d for d in factors(m) if d > cap}) <= 1


def prime(m):
    return m >= 2 and factors(m) == (m,)


def norm(u):
    return sum(x*x for x in u)


@lru_cache(maxsize=None)
def rep_prime(p):
    assert prime(p)
    # Independent table of two squares, used only with small prime arguments.
    table = {}
    for a in range(isqrt(p) + 1):
        for b in range(isqrt(p - a*a) + 1):
            t = a*a + b*b
            if p - t in table:
                return (a, b, *table[p-t])
            table[t] = (a, b)
            if 2*t == p:
                return (a, b, a, b)
    raise AssertionError(p)


def mul(a, b):
    w,x,y,z = a
    t,u,v,r = b
    return (w*t-x*u-y*v-z*r, w*u+x*t+y*r-z*v,
            w*v-x*r+y*t+z*u, w*r+x*v-y*u+z*t)


def conj(a):
    return a[0], -a[1], -a[2], -a[3]


def rep(m):
    a = (1, 0, 0, 0)
    for p in factors(m):
        a = mul(a, rep_prime(p))
    assert norm(a) == m
    return a


def ratio(a, b, m):
    assert gcd(norm(b), m) == 1 and (norm(a) + norm(b)) % m == 0
    v = tuple(c*pow(norm(b), -1, m) % m for c in mul(a, conj(b)))
    assert (norm(v) + 1) % m == 0


def pcount(p, a, b):
    assert (4*a**3 + 27*b*b) % p != 0
    # Direct histogram of the sizes of the fibres of y -> y^2.
    fib = Counter(y*y % p for y in range(p))
    return 1 + sum(fib[(x**3+a*x+b) % p] for x in range(p))


def atlas():
    totals = Counter()
    for p in (1009, 2003, 4001):
        for b in range(1, 200):
            if (4+27*b*b) % p == 0:
                continue
            N = pcount(p, 1, b)
            t = p+1-N
            m = odd(N, p)
            if m <= 1:
                continue
            if spp(m, 1):
                squares = {i*i % m for i in range(m)}
                assert any((-1-s) % m in squares for s in squares)
                totals["F1"] += 1
                continue
            d = 1-t
            if d*d > p and prime(d):
                ratio(rep(d), rep(p), m)
                totals["F2"] += 1
            if t <= 1:
                continue
            a = isqrt(N)
            delta = N - a*a
            assert gcd(m, delta) == gcd(m, a*a)
            if prime(delta) and gcd(m, delta) == 1:
                ratio(rep(delta), (a,0,0,0), m)
                totals["F3"] += 1
            d2, d3 = 2*p + 1 - t*t, 1 + t*(3*p - t*t)
            if prime(d2):
                ratio(rep(d2), (p,0,0,0), m)
                totals["F4.2"] += 1
            if spp(d3, 50):
                ratio(rep(d3), rep(p**3), m)
                totals["F4.3"] += 1
    assert totals == {"F1":134,"F2":33,"F3":50,"F4.2":51,"F4.3":139}
    print("F_p direct counts", dict(sorted(totals.items())))


def square_witnesses():
    # (r, non-square s, Delta, a, b) over F_r[w]/(w^2-s).
    data = [
        (31,3,23,(1,0),(1,10)), (31,3,19,(1,0),(6,13)),
        (31,3,11,(1,1),(4,24)), (31,3,7,(1,1),(10,30)),
        (61,2,19,(1,0),(17,25)), (61,2,7,(1,0),(18,15)),
        (61,2,23,(1,0),(19,6)), (61,2,11,(1,0),(21,20)),
        (101,2,23,(1,0),(24,9)), (101,2,19,(1,0),(42,3)),
        (101,2,7,(1,0),(46,27)), (101,2,11,(1,0),(49,6)),
        (101,2,3,(2,0),(19,41)),
    ]
    composite = 0
    for r,s,d,a,b in data:
        assert pow(s, (r-1)//2, r) == r-1
        def plus(x, y):
            return (x[0]+y[0]) % r, (x[1]+y[1]) % r
        def times(x, y):
            return ((x[0]*y[0]+s*x[1]*y[1]) % r,
                    (x[0]*y[1]+x[1]*y[0]) % r)
        def cube(x):
            return times(times(x,x), x)
        disc = plus(times((4,0), cube(a)), times((27,0), times(b,b)))
        assert disc != (0,0)
        elem = list(product(range(r), repeat=2))
        fib = Counter(times(y,y) for y in elem)
        N = 1 + sum(fib[plus(plus(cube(x),times(a,x)),b)] for x in elem)
        assert N == (r-1)**2+d
        m = odd(N, r)
        ratio(rep(d), (r-1,0,0,0), m)
        composite += int(not prime(m))
    assert composite == 7
    print("F_(r^2) explicit equations verified", len(data), "composite M", composite)


def field(p, e):
    # Build the additive table and multiplication via a full orbit of X
    # in a monic polynomial quotient. A full orbit gives a field.
    q = p**e
    lo = p**(e-1)
    if p == 2:
        def add(a,b):
            return a ^ b
    else:
        def add(a,b):
            t = 0
            for i in range(e):
                t += (a % p + b % p) % p * p**i
                a //= p
                b //= p
            return t
    for rel in range(1, q):
        if rel % p == 0:
            continue
        seq, logs, x = [], {}, 1
        while x not in logs and x != 0:
            logs[x] = len(seq)
            seq.append(x)
            c, x = x // lo, x % lo * p
            for _ in range(c):
                x = add(x,rel)
        if len(seq) == q-1 and x == 1:
            def times(a,b):
                return 0 if not a or not b else seq[(logs[a]+logs[b]) % (q-1)]
            return add, times
    raise AssertionError((p,e))


def extension_counts():
    # Nonsingular long Weierstrass models. In char 2 use a3=1 or a1=a6=1.
    models = {
        2:[(1,0,0,0,1),(0,0,1,0,0)],
        3:[(0,1,0,0,1),(0,0,0,2,0)],
        5:[(0,0,0,1,1),(0,0,0,0,1)],
    }
    total = 0
    for p, curves in models.items():
        Ns = [[] for _ in curves]
        for k in range(1, (4 if p == 5 else 6)+1):
            plus, times = field(p,k)
            q = p**k
            for counts,(a1,a2,a3,a4,a6) in zip(Ns,curves):
                N = 1
                for x in range(q):
                    rhs = plus(times(plus(times(plus(x,a2),x),a4),x),a6)
                    c = plus(times(a1,x),a3)
                    N += sum(times(y,plus(y,c)) == rhs for y in range(q))
                counts.append(N)
        for counts in Ns:
            t = p + 1 - counts[0]
            prev, T = 2,t
            for k,N in enumerate(counts,1):
                assert N == p**k + 1 - T and N % counts[0] == 0
                assert gcd(odd(counts[0],p),1-T) == 1
                if 1-T > 0 and odd(counts[0],p) > 1:
                    ratio(rep(1-T), rep(p**k), odd(counts[0],p))
                prev,T = T,t*T-p*prev
                total += 1
    print("direct long Weierstrass extension counts", total)


def traces():
    totals = Counter()
    # Hasse-compatible integer data, no assumption of realizability.
    for p in (2,3,5,7,11,13,17,19,23,29,31):
        for e in range(1,8):
            q = p**e
            if q > 4096:
                break
            for t in range(-isqrt(4*q), isqrt(4*q)+1):
                N = q + 1 - t
                m = odd(N,p)
                if m <= 1:
                    continue
                prev,T = 2,t
                for k in range(1,65):
                    d = 1 - T
                    assert (q**k + d) % N == 0 and gcd(m,d) == 1
                    if k == 2:
                        assert d == 2*q+1-t*t
                        assert (d>0) == (t*t<=2*q)
                    if k == 3:
                        assert d == 1+t*(3*q-t*t)
                        if t>0:
                            assert (d>0) == (t*t<=3*q)
                    if t % p != 0:
                        assert T % p == pow(t,k,p)
                    totals["trace"] += 1
                    if d > 0:
                        totals["positive"] += 1
                    prev,T = T,t*T-q*prev
                D = 4*q-t*t
                if D == 0:
                    continue
                z = t - 2
                for f in range(1,isqrt(D)+1):
                    if D % (f*f):
                        continue
                    b = D//(f*f)
                    R = m
                    while (g := gcd(R, z if z else f)) > 1:
                        assert g <= 2*isqrt(q)+4
                        R //= g
                        totals["CM-peel"] += 1
                    if R > 1 and z:
                        assert gcd(b*f,R)==1
                        ratio(tuple(x*f for x in rep(b)),(z,0,0,0),R)
                    elif R > 1:
                        assert b % R == 0
                    totals["CM"] += 1
    print("integer Hasse data", dict(sorted(totals.items())))


def greedy(m):
    b = []
    for _ in range(4):
        a = isqrt(m)
        m -= a*a
        b.append(a)
    return (*b,*rep(m)) if m else (*b,0,0,0,0)


def certificate(b, M, log):
    # A single eight-square witness, independent of any recursive sub-witness.
    assert M > 1 and M % 2 == 1 and norm(b) % M == 0 and norm(b) > 0
    g = gcd(*b)
    while (c := gcd(M,g)) > 1:
        log["peel"] += 1
        M //= c
    if M == 1:
        return
    def split(m):
        for S in combinations(range(1,8),3):
            a = (b[0],*(b[i] for i in S))
            c = tuple(b[i] for i in range(1,8) if i not in S)
            d = gcd(m,norm(a))
            if d == 1:
                ratio(c,a,m)
                log["ratio"] += 1
                return
            if d < m:
                log["overlap"] += int(gcd(d,m//d) != 1)
                log["split"] += 1
                split(d)
                split(m//d)
                return
        raise AssertionError((b,m))
    split(M)


def edges():
    N = pcount(137,1,30)
    assert N == 132 and odd(N,137,210) == isqrt(N) == N-isqrt(N)**2 == 11
    b = greedy(901)
    assert b == (30,1,0,0,0,0,0,0) and norm(b[:2]) == 901
    x = target = 1_000_001
    for _ in range(4):
        x += ((x+1)//2)**2
    assert x % 2 == 1 and norm(greedy(x)[4:]) == target
    assert 3668**16*x < (1000*target)**16 < 2**30*1000**16*x
    log = Counter()
    for m in range(3,4000,2):
        for k in (1,2,3,11):
            certificate(greedy(k*m), m, log)
            log["cert"] += 1
    for m in range(3,50,2):
        certificate((m,)*8, m*m, log)
    assert log["overlap"] and log["peel"] and log["split"]
    print("edge regressions + certificates", dict(sorted(log.items())))


if __name__ == "__main__":
    atlas()
    square_witnesses()
    extension_counts()
    traces()
    edges()

