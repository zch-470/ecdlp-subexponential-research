"""Toy checks for orbit.md. Python 3.10+ stdlib. No elliptic key instances."""
from collections import Counter
from itertools import combinations, product
from math import comb, factorial, gcd

from check_span import (
    F, add, eye, eval_space, generator, gramdet, integral, kernel, mm,
    mod, mv, scale, tr,
)

stats = Counter()


def sigma(v, i, j, k):
    w = list(v)
    w[i], w[j], w[k] = v[k], v[i], v[j]
    return w


def signed_lifts():
    for d in range(4, 9):
        for a in product((1, -1), repeat=d):
            p = [2, 0, 1] + list(range(3, d))
            # Axes >=3 have arbitrary sign, killed on squaring.
            signs = [a[i]*a[p[i]] for i in range(d)]
            assert all(t == 1 for t in signs[3:])
            assert signs[0]*signs[1]*signs[2] == 1
            for c in list(product((1, -1), repeat=3))[1:-1]:
                # Commutator with a nonconstant diagonal character.
                X = [c[i]*c[p[p[i]]] for i in range(3)]
                assert X.count(-1) == 2
                stats["signed lift commutators"] += 1


def affine_obstruction():
    # Translations of pair flips in the quotient by the chosen axes:
    # variables u_ij, equal on conjugacy orbits and u_ij+u_jk=u_ik.
    for b in range(4, 10):
        pairs = list(combinations(range(b), 2))
        pos = {v: i for i, v in enumerate(pairs)}
        E = eye(len(pairs))
        rows = []
        for j in range(2, b):
            p = sigma(range(b), 0, 1, j)
            for t, (x, y) in enumerate(pairs):
                r = pos[tuple(sorted((p[x], p[y])))]
                rows.append([v-w for v, w in zip(E[t], E[r])])
        rows.append([x+y-z for x, y, z in zip(
            E[pos[0, 1]], E[pos[1, 2]], E[pos[0, 2]])])
        for ell in (2, 3, 5, 7):
            # Row rank over the test field. All quotient translations vanish.
            piv = {}
            for row in rows:
                a = [x % ell for x in row]
                while any(a):
                    t = next(i for i, c in enumerate(a) if c)
                    if t in piv:
                        a = [(x-a[t]*y) % ell for x, y in zip(a, piv[t])]
                    else:
                        piv[t] = [x*pow(a[t], -1, ell) % ell for x in a]
                        break
            assert len(piv) == len(pairs)
            stats["affine systems"] += 1


def basis(b, tag):
    # Scaled by 2. D is the root lattice of even coordinate sum.
    E = scale(eye(b), 2)
    D = [[x-y for x, y in zip(v, E[-1])] for v in E[:-1]] + [[2*x for x in E[-1]]]
    V = E[:-1]+[[1]*b]
    if tag == "Z":
        return E
    if tag == "D":
        return D
    if tag == "dual":
        return V
    if tag == "plus":
        return [[1]*b]+D[1:]
    # Mixed real/imaginary gluing {(x,y) in D^* x D^*: x-y in D}.
    assert tag == "mixed"
    return [x+x for x in V] + [x+[0]*b for x in D]


def in_omega(x, tag):
    if tag == "Z":
        return all(t % 2 == 0 for t in x)
    if tag == "D":
        return in_omega(x, "Z") and sum(x) % 4 == 0
    if tag == "dual":
        return all((x[0]-t) % 2 == 0 for t in x)
    if tag == "plus":
        return in_omega(x, "D") or in_omega([t-1 for t in x], "D")
    n = len(x)//2
    return in_omega(x[n:], "dual") and in_omega([u-v for u, v in zip(x, x[n:])], "D")


def fixed_gluing():
    for b in (6, 8):
        for tag in ("Z", "D", "dual", "plus", "mixed"):
            A = basis(b, tag)
            g = len(A)
            assert all(in_omega(a, tag) for a in A)
            def rotate(v, j):
                return sum((sigma(v[i:i+b], 0, 1, j) for i in range(0, g, b)), [])
            def fixed(v, j):
                d = [u-w for u, w in zip(v, rotate(v, j))]
                return all(t % 2 == 0 for t in d) and in_omega([t//2 for t in d], tag)
            # The generating 3-cycles preserve the lattice. The reductions
            # of g=(sigma-1) on Omega/2 Omega are linear in the tested bits.
            assert all(in_omega(rotate(v, j), tag) for v in A for j in range(2, b))
            cnt = 0
            for k in range(1 << g):
                v = [0]*g
                for i in range(g):
                    if k & (1 << i):
                        v = [u+w for u, w in zip(v, A[i])]
                stats["2-torsion classes"] += 1
                if not all(fixed(v, j) for j in range(2, b)):
                    continue
                cnt += 1
                # Eliminate every deviation from coordinate 0 except on
                # the final axis, changing v/2 only by a lattice vector.
                w = v[:]
                for t in range(0, g, b):
                    for j in range(t+1, t+b-1):
                        w[t+b-1] += w[j]-w[t]
                        w[j] = w[t]
                delta = [u-y for u, y in zip(v, w)]
                assert all(x % 2 == 0 for x in delta)
                assert in_omega([x//2 for x in delta], tag)
            assert cnt <= (16 if tag == "mixed" else 4)
            print("glue", b, tag, cnt)


def projective_groups():
    # Exact projective lines over F_{p^2} include nonsplit fixed points.
    def run(p, kind, cycles=None):
        one = (1, 0, 0, 1)
        def normal(x):
            t = next(u % p for u in x if u % p)
            return tuple(a*pow(t, -1, p) % p for a in x)
        def mul(x, y):
            a, b, c, d = x
            e, f, g, h = y
            return normal((a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h))
        def period(x, h):
            y = x
            for j in range(1, h+1):
                if y == one:
                    return j
                y = mul(y, x)
            return 0
        if kind in ("cyclic", "dihedral"):
            lam = next(i for i in range(2, p) if period((i, 0, 0, 1), p-1) == p-1)
            gens = [normal((lam, 0, 0, 1))]
            if kind == "dihedral":
                gens.append((0, 1, 1, 0))
            expected = (p-1)*len(gens)
        else:
            x = normal((0, -1, 1, 0))
            y = next((z for a, b in product(range(p), range(1, p))
                      if (z := normal((a, b, (a*(1-a)-1)*pow(b, -1, p), 1-a)))
                      and period(mul(x, z), cycles) == cycles), None)
            if y is None:
                return False
            assert period(y, 3) == 3
            gens = [x, y]
            expected = {3: 12, 4: 24, 5: 60}[cycles]
        H = {one}
        pending = [one]
        while pending:
            g = pending.pop()
            for z in gens:
                h = mul(g, z)
                if h not in H:
                    H.add(h)
                    pending.append(h)
            assert len(H) <= expected
        assert len(H) == expected and expected % p
        nr = next(t for t in range(2, p) if pow(t, (p-1)//2, p) == p-1)
        X = [None]+list(product(range(p), repeat=2))
        def fixed(M, x):
            a, b, c, d = M
            if x is None:
                return c == 0
            u, v = x
            return ((c*(u*u+nr*v*v)+(d-a)*u-b) % p == 0
                    and (2*c*u+d-a)*v % p == 0)
        for g in H-{one}:
            assert sum(fixed(g, x) for x in X) == 2
            stats["nonidentity projective actions"] += 1
        counts = Counter()
        for x in X:
            stabilizer = [g for g in H if fixed(g, x)]
            if len(stabilizer) > 1:
                assert any(period(g, len(stabilizer)) == len(stabilizer)
                           for g in stabilizer)
                counts[len(stabilizer)] += 1
        orders = sorted(u for u, c in counts.items() for _ in range(c*u//expected))
        assert sum(F(1)-F(1, u) for u in orders) == 2-F(2, expected)
        if kind in ("cyclic", "dihedral"):
            assert orders == ([p-1, p-1] if kind == "cyclic" else [2, 2, p-1])
        else:
            assert orders == [2, 3, cycles]
        print("projective", p, kind, expected, orders)
        return True
    for kind in ("cyclic", "dihedral"):
        assert run(13, kind)
    for cycles in (3, 4, 5):
        assert any(run(p, "triangle", cycles) for p in (11, 13, 17, 19, 29))


def tilted_average():
    # The two complementary integral orders remain invariant while the
    # averaging projector is oblique in the original metric.
    for m in (5, 13, 17, 25, 65, 85, 125, 169):
        roots = [x for x in range(m) if (x*x+1) % m == 0]
        for a in roots:
            beta = [1, a, 0, 0]
            K = kernel([beta], 4, m)
            w = generator(beta, m)
            v = [F(x, m) for x in beta]
            for i, j in ((1, 0), (0, -1), (1, 2)):
                U = eye(4)
                U[2][:2], U[3][:2] = [i-a, 1+i*a], [j+a, -1+j*a]
                A = [[-int(i == j) if i >= 2 else int(i == j)
                      for j in range(4)] for i in range(4)]
                J = mm(mm(U, A), add(scale(eye(4), 2), U, -1))
                assert mm(J, J) == eye(4)
                P = scale(add(eye(4), J), F(1, 2))
                assert P != tr(P) and mm(P, P) == P
                for X in (J, tr(J)):
                    assert all(dot_mod(mv(X, k), beta, m) == 0 for k in K)
                for y in (w, v):
                    z = [integral(x-t) for x, t in zip(mv(J, y), y)]
                    assert dot_mod(z, beta, m) == 0
                B = tr(U)[:2]
                chi, E, _ = eval_space(B, beta, m)
                assert E == eye(2) and chi == gramdet(B)
                # chi = det(U_V^t U_V) <= ||P||_F^{2r} in this fixture.
                assert chi <= sum(x*x for row in P for x in row)**2
                stats["oblique averages"] += 1


def dot_mod(x, y, m):
    return sum(a*b for a, b in zip(x, y)) % m


def smith_product():
    for g in range(4, 40, 2):
        deg = 2**g*factorial(g)
        deck = 2**g*2*factorial(g-2)
        assert deg == deck*comb(g, 2)
        stats["binary form fibers"] += 1
        for u in (1, 2, 5, 13):
            N = u*g
            for r in range(1, g+1):
                t = u*r
                ratio = factorial(N)//factorial(N-t)
                # Every included factor is at least every discarded one.
                # Compare each geometric mean with the separating value.
                assert ratio >= (N-t+1)**t
                assert factorial(N-t) <= (N-t+1)**(N-t)
                stats["joint factorial bounds"] += 1


if __name__ == "__main__":
    assert __debug__
    signed_lifts()
    affine_obstruction()
    fixed_gluing()
    projective_groups()
    tilted_average()
    smith_product()
    print(dict(stats))
    print("PASS")

