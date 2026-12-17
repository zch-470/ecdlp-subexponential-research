"""Independent arithmetic checks for #057 and audit057.md. Python 3.10+."""
from fractions import Fraction as F
from itertools import product, combinations
from math import factorial, prod, isqrt
from random import Random

rng = Random(572402)


def grouped():
    cases = 0
    for d, g, h in product((2, 4, 7), (1, 2, 4), (5, 9)):
        A = 1 << h
        B = A*A+1
        R = isqrt((4*B)**2*d//12)
        for J in (1, 2, 3, 5, 8):
            for _ in range(10):
                v = [rng.randrange(-R, R+1) for _ in range(g*d)]
                w = [rng.randrange(-R, R+1) for _ in range(g*d)]
                z = [rng.randrange(-2*A*d, 2*A*d+1) for _ in range(d)]
                original = sum((B**g)**i*(sum(B**j*(v[i*g+j]+A*w[i*g+j])
                               for j in range(g)) + z[i]*B**g) for i in range(d))
                a = [x+A*y for x, y in zip(v, w)] + [0]
                for i, x in enumerate(z):
                    a[g*(i+1)] += x
                slots = [sum(u*B**j for j,u in enumerate(a[k:k+J]))
                         for k in range(0, len(a), J)]
                assert max(abs(x) for x in slots) <= B**(J+1)
                assert original == sum(x*B**(i*J) for i,x in enumerate(slots))
                cases += 1
    print("digit regroupings", cases)


def check_nodes():
    # K x K represents a split rational etale algebra. Norm polynomial of
    # the two truncated units with constant components 1, -1.
    def norm(a):
        return (1-a)*(a*a-9)*(a-4)
    good = [i for i in range(1, 16) if norm(i)]
    assert len(good) == 12
    for nodes in combinations(good, 6):
        for j in nodes:
            d = prod(j-i for i in nodes if i != j)
            assert factorial(14) % d == 0
    print("unit node tests", len(list(combinations(good, 6))))


def initial():
    n = 0
    for length in range(1, 7):
        for a in (2, 3, 7):
            for nu in product(range(4), repeat=length):
                # One permutation diagonal. Check actual leading terms for
                # odd size (two minimizers) and even size (one minimizer).
                h = sum(2*x+1 for x in nu)
                lower = h//2
                chi = prod(F(-a) if x%2 else -F(1, a) for x in nu)
                leading = chi**lower + (chi**(lower+1) if h%2 else 0)
                assert leading
                raw = lower*lower-lower*h
                sing = sum(x*(x+1) for x in nu)
                pair = sum((x+y+1)**2 for x, y in combinations(nu, 2))
                normalized = raw + (2-length)*sing + pair
                assert 4*normalized == length**2-2*length+(length % 2)
                if length == 2:
                    x, y = nu
                    assert 2*sing - (x-y)**2 - (x+y+1)**2 == -1
                n += 1
    print("one-coordinate parity valuations", n)


def flatten(g, k, offset):
    charts = list(product(range(4), repeat=g))
    labels = list(product(charts, repeat=k))
    ww = [offset + 4**j for j in range(k)]
    def key(row):
        return tuple(sum(t*v for t, v in zip(ww, col)) for col in zip(*row))
    keys = [key(row) for row in labels]
    assert len(set(keys)) == len(labels)
    center = 3*sum(ww)
    C = (center,)*g
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    def comp(u):
        return tuple(center-z for z in u)
    def outside(u):
        return sum(t*sum((a*a+2*a) for a in nu) for t, nu in zip(ww,u))*sum(ww)
    for i, (u, x) in enumerate(zip(labels, keys)):
        optimal = 0
        for j, (v, y) in enumerate(zip(labels, keys)):
            # Unstripped inverse powers across the cut. Remove row/column
            # terms and compare the remaining assignment to squared distance.
            order = sum(w*t*sum((a+b+1)**2 for a,b in zip(alpha,beta))
                        for alpha,w in zip(u,ww) for beta,t in zip(v,ww))
            residual = order-outside(u)-outside(v)-g*sum(ww)**2
            assert residual == 2*dot(x,y)
            d = residual + dot(x,x)+dot(y,y)+dot(C,C)-2*dot(x,C)-2*dot(y,C)
            assert d == sum((a+b-center)**2 for a,b in zip(x,y))
            assert (d == 0) == (y == comp(x))
            optimal += int(d == 0)
        assert optimal == 1
    print("unique assignment rank", (g, k, offset), len(labels))


def target():
    counts = 0
    def compositions(m):
        if m == 0:
            yield ()
        for i in range(1, m+1):
            for rest in compositions(m-i):
                yield (i,)+rest
    for g, u in product(range(2, 12), range(1, 8)):
        for r in compositions(u):
            assert prod(factorial(t*g) for t in r) >= factorial(g)**u
            counts += 1
    # Exact hook lengths via determinant-free product.
    for k in range(2, 25):
        d = factorial(k*k)
        hook = prod(i+j+1 for i in range(k) for j in range(k))
        assert d % hook == 0 and (d//hook)**2 < d
    print("product degree partitions", counts, "square hook checks", 23)


def rank_fall():
    # Pair matrix rank does not imply a contraction lower bound.
    # Complete graph with all identity kernels: all slots must agree.
    delta, n = 4, 5
    weights = [[rng.randrange(1, 19) for _ in range(delta)] for _ in range(n)]
    direct = sum(prod(weights[i][a] for i,a in enumerate(z))
                 for z in product(range(delta), repeat=n)
                 if all(a == b for a,b in combinations(z, 2)))
    compressed = sum(prod(x[i] for x in weights) for i in range(delta))
    assert direct == compressed
    # Even dense nonzero full rank matrices are compatible with efficient
    # histogram contraction for fixed delta and exchangeable unaries.
    n = 6
    dense = sum(2**sum(a == b for a,b in combinations(z, 2))
                for z in product(range(delta),repeat=n))
    hist = sum(factorial(n)//prod(factorial(x) for x in c)
               * 2**sum(x*(x-1)//2 for x in c)
               for c in product(range(n+1),repeat=delta) if sum(c) == n)
    assert dense == hist
    print("full rank pair counterexamples", direct, dense)


if __name__ == "__main__":
    assert __debug__
    grouped()
    check_nodes()
    initial()
    flatten(1, 3, 0)
    flatten(2, 2, 0)
    flatten(1, 2, 16)
    target()
    rank_fall()
    print("PASS")

