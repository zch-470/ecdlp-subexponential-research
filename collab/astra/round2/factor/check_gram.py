"""Exact tests for gram.md. No third-party libraries or generated files."""
from fractions import Fraction as Q
from itertools import product
from math import prod
from random import Random


def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return tuple(a or [Q(0)])


def add(*polys):
    return trim(sum((f[i] for f in polys if i < len(f)), Q(0))
                for i in range(max(map(len, polys), default=1)))


def scale(f, c):
    return trim(c*t for t in f)


def sub(f, g):
    return add(f, scale(g, -1))


def mul(f, g):
    out = [Q(0)]*(len(f)+len(g)-1)
    for i, u in enumerate(f):
        for j, v in enumerate(g):
            if u and v:
                out[i+j] += u*v
    return trim(out)


def mono(i, a=1):
    return (Q(0),)*i + (Q(a),)


def sq(f):
    return mul(f, f)


def norm(v):
    return add(*(sq(f) for f in v))


def divide(f, g):
    assert g != (0,)
    a = list(f)
    q = [Q(0)]*max(1, 1+len(f)-len(g))
    for i in range(len(f)-len(g), -1, -1):
        t = q[i] = Q(a[i+len(g)-1], g[-1])
        for j, u in enumerate(g):
            a[i+j] -= t*u
    return trim(q), trim(a)


def exact(f, g):
    q, r = divide(f, g)
    assert r == (0,)
    return q


def evaluate(f, x):
    y = Q(0)
    for z in reversed(f):
        y = y*x + z
    return y


def rank(rows):
    a = [list(map(Q, row)) for row in rows]
    k = 0
    for j in range(len(a[0])):
        i = next((i for i in range(k, len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[k], a[i] = a[i], a[k]
        p = a[k][j]
        a[k] = [t/p for t in a[k]]
        for i in range(k+1, len(a)):
            v = a[i][j]
            if v:
                a[i] = [x-v*y for x, y in zip(a[i], a[k])]
        k += 1
    return k


def cassels(P, nums, den):
    """Univariate denominator elimination by reflections."""
    assert norm(nums) == mul(P, sq(den))
    steps = 0
    while len(den) > 1:
        qr = [divide(n, den) for n in nums]
        a, b = zip(*qr)
        if norm(b) == (0,):
            nums, den = tuple(a), (Q(1),)
            break
        c = exact(norm(b), den)
        assert len(c) < len(den)
        nxt = [sub(mul(u, c), mul(v, sub(P, norm(a)))) for u, v in qr]
        assert norm(nxt) == mul(P, sq(c))
        nums, den = nxt, c
        steps += 1
    out = [scale(u, Q(1, den[0])) for u in nums]
    assert norm(out) == P and all(len(f) <= 2 for f in out)
    return steps


def stage(f, s, H):
    # Input count D+1. Multiplier G has degree 2sH, quotient degree <=2H-2.
    m = s*H
    G = add(mono(0), mono(2*m))
    assert len(f) <= 2*m+2*H-1
    high, low = divide(f, G)
    base = add(*(mono(2*j*H) for j in range(s)))
    w = sub(low, base) + (Q(0),)*(2*m)
    z = []
    C = []
    for j in range(s):
        p = scale(w[j*H:(j+1)*H], Q(1, 2))
        q = scale(w[m+j*H:m+(j+1)*H], Q(-1, 2))
        z.extend((p, q))
        C.extend((add(mono(j*H), p, scale(mul(mono(m), q), -1)),
                  add(mul(mono(m), p), q)))
    residue = sub(high, norm(z))
    assert len(residue) <= 2*H-1
    assert add(norm(C), mul(G, residue)) == f
    return C, G, residue


def chain(f, layers):
    cur = f
    coords = []
    U, V = mono(0), mono(0, 0)
    for i, s in enumerate(layers):
        H = prod(j+1 for j in layers[i+1:])
        C, G, cur = stage(cur, s, H)
        for j in range(0, len(C), 2):
            u, v = C[j], C[j+1]
            coords.extend((sub(mul(U, u), mul(V, v)), add(mul(V, u), mul(U, v))))
        U, V = sub(U, mul(V, mono(s*H))), add(V, mul(U, mono(s*H)))
        assert f == add(norm(coords), mul(norm((U, V)), cur))
    assert len(cur) == 1 and len(coords) == 2*sum(layers)
    return coords, norm((U, V)), -cur[0]


def degree_on_line(k):
    # Finite differences of the exact correction on P(X)=t.
    samples = [chain((Q(t),), [1]*k)[2] for t in range(2**k+2)]
    deg = 0
    while len(set(samples)) > 1:
        samples = [b-a for a, b in zip(samples, samples[1:])]
        deg += 1
    assert samples[0] and deg == 2**k
    return deg


def main():
    rng = Random(20261217)
    reflections, sample_cases = 0, 0
    for n in range(2, 6):
        for _ in range(7):
            v = [trim([rng.randint(-4, 4), rng.randint(-3, 3)]) for _ in range(n)]
            P, nums, den = norm(v), v, mono(0)
            for _ in range(2):
                w = [trim([rng.randint(-3, 3), rng.randint(-3, 3)]) for _ in range(n)]
                if norm(w) == (0,):
                    w[0] = mono(0, 1)
                d = norm(w)
                pairing = add(*(mul(x, y) for x, y in zip(nums, w)))
                nums = [sub(mul(x, d), scale(mul(pairing, y), 2)) for x, y in zip(nums, w)]
                den = mul(den, d)
            reflections += cassels(P, nums, den)
            sample_cases += 1
    print("rational quadratic norms", sample_cases, "denominator reductions", reflections)

    sharp = 0
    for s, H in product(range(1, 6), range(1, 7)):
        m = s*H
        # Columns of the linear labeling map, checked in the quotient.
        G = add(mono(0), mono(2*m))
        cols = []
        gram = []
        for j, sign, i in product(range(s), (1, -1), range(H)):
            u = mono(i) if sign == 1 else scale(mono(m+i), -1)
            v = mono(m+i) if sign == 1 else mono(i)
            row = [mono(0, 0)]*(2*s)
            row[2*j], row[2*j+1] = u, v
            assert exact(norm(row), G) == mono(2*i)
            label = divide(scale(mul(mono(j*H), u), 2), G)[1]
            cols.append(label + (Q(0),)*(2*m-len(label)))
            gram.append([evaluate(z, x) for x in range(H) for z in row])
        assert rank(cols) == rank(gram) == 2*m
        sharp += 1
    print("equality cases, residue and real evaluation ranks", sharp)

    hit = 0
    for layers in [(1,), (2,), (5,), (1, 1), (1, 2), (2, 1), (3, 3),
                   (1, 1, 1), (2, 2, 2), (1, 3, 2), (1, 1, 1, 1), (1,)*5]:
        D = 2*(prod(s+1 for s in layers)-1)
        for _ in range(4):
            f = trim(Q(rng.randint(-48, 48), 1 << rng.randrange(4)) for _ in range(D+1))
            C, G, lam = chain(f, layers)
            assert len(G)-1 == D
            assert add(f, scale(G, lam)) == norm(C)
            assert all(len(p)-1 <= D//2 for p in C)
            for x in (-2, 0, 1, 3):
                v = [evaluate(c, x) for c in C]
                assert evaluate(f, x)+lam*evaluate(G, x) == sum(z*z for z in v)
                for mod in (9, 15, 45, 49, 77):
                    def red(q):
                        return q.numerator*pow(q.denominator, -1, mod) % mod
                    assert (red(evaluate(f, x)) + red(lam)*red(evaluate(G, x))
                            - sum(red(z)**2 for z in v)) % mod == 0
            hit += 1
    print("exact chains", hit, "odd composite evaluations", 20*hit)
    print("degrees along P=t", [degree_on_line(i) for i in range(1, 6)])


if __name__ == "__main__":
    main()
