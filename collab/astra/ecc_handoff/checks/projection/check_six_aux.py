"""Exact finite checks for section 8.8. Standard Python 3.9+, no dependencies."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb


def vertex(z, d, f):
    A = 3 * (comb(z, 2) + d * (z - 1)) + 5 * z + d + f * (z - d)
    L = f * (z + 2 + d)
    margin = 150 + 5 * A + 13 * L + 35 * d - 85 * (z + d + f)
    if not f:
        assert 2 * margin == 15 * (z - 4 + d) * (z - 5 + d)
    elif d:
        assert 2 * margin == 3 * (z - 2) * (5 * z - 13)
    else:
        assert 2 * margin == 20 + 6 * (z - 3) + 15 * (z - 3) * (z - 4)
    assert margin >= 0
    return A, L


def constants():
    for z, d, f in product(range(7), range(2), range(2)):
        vertex(z, d, f)
    for b, loss, target in [(6, 51, F("1.26715")), (7, 49, F("1.25342"))]:
        graph = F(150 + 30 * (b - 1) + 26, 85) + F(35, 170)
        assert graph == F(60 * b + 327, 170)
        coeff = 1 + 1 / (1 + graph)
        assert coeff == F(60 * b + 667, 60 * b + 497)
        assert 18 * coeff + 144 / (1 + graph) < loss
        assert coeff * (F("1.0574") - F(3, 2**126)) - F(loss, 2**126) > target
        # pi < 355/113.
        assert target**2 > F(355, 226)
        print("b, graph bound, coefficient, expectation", b, graph, coeff, target)


def check_geometry():
    # Sign classes of auxiliary vectors. Use all algebraically possible
    # hyperbola outputs, whether or not a given color belongs to a fixed list.
    total = marked = 0
    for p in [7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]:
        def Q(x):
            return (x[0] * x[1]) % p
        def cls(x):
            return min(x, tuple(-y % p for y in x))
        aux = {cls(v) for v in product(range(p), repeat=2)
               if v != (0, 0)}
        doubles = {v for v in aux if 4 * Q(v) % p == 1}
        for u in aux:
            neighbors = weighted = 0
            for x in doubles:
                if u == x:
                    continue
                ways = sum(Q((u[0] + a * x[0], u[1] + a * x[1])) == 1 for a in (-1, 1))
                neighbors += ways > 0
                weighted += ways
                marked += ways == 2
            assert weighted <= 2
            if u in doubles:
                assert neighbors == 0
            total += 1
    assert marked > 0
    print("auxiliary classes, marked double incidences", total, marked)


def pair(a, b):
    assert a != b
    return (a, b) if a < b else (b, a)


def reroute(n, b, edges, incoming, earlier):
    # Every interval contains the final start in this small test. Negative
    # indices represent empty capacity, beyond the older vertices.
    own = set()
    old = {}
    for v, u in incoming.items():
        own.update((w, v) for w in range(v - b + 1, v) if w not in earlier[v])
        for w in earlier[v] - {u}:
            slot = pair(u, w)
            assert slot not in edges and slot not in old
            old[slot] = (u, v)
    moves = 0
    used = set(own)
    for slot, (u, v) in old.items():
        if slot in own:
            assert slot[0] == u
            w = slot[1]
            assert w < v
            t = incoming[w]
            slot = pair(t, u)
            assert slot not in edges and slot not in old
            moves += 1
        assert slot not in used
        used.add(slot)
    assert len(used) == (b - 2) * len(incoming)
    assert len(used) <= (b - 1) * n - len(edges)
    return moves


def graph_checks(n=5):
    universe = list(combinations(range(n), 2))
    bit = {e: 1 << i for i, e in enumerate(universe)}
    cycles = set()
    for length in (3, 4):
        for path in permutations(range(n), length):
            cycles.add(sum(bit[pair(path[i - 1], path[i])] for i in range(length)))
    valid_signings = graphs = markings = decorations = reroutings = 0
    for mask in range(1 << len(universe)):
        short = [c for c in cycles if c & mask == c]
        negative = mask
        good = 0
        while True:
            good += all(bin(negative & c).count("1") % 2 == 1 for c in short)
            if not negative:
                break
            negative = (negative - 1) & mask
        if not good:
            continue
        valid_signings += good
        graphs += 1
        edges = {e for e in universe if bit[e] & mask}
        earlier = [set() for _ in range(n)]
        adj = [set() for _ in range(n)]
        for u, v in edges:
            earlier[v].add(u)
            adj[v].add(u)
            adj[u].add(v)
        for u, v in universe:
            assert len(adj[u] & adj[v]) <= (1 if (u, v) in edges else 2)
        triangles = [c for c in short if bin(c).count("1") == 3]
        on_tri = {i for e in edges if any(bit[e] & c for c in triangles) for i in e}
        eligible = sorted(e for e in edges if not any(bit[e] & c for c in short))
        for mm in range(1 << len(eligible)):
            marked = {e for j, e in enumerate(eligible) if mm & (1 << j)}
            if len({i for e in marked for i in e}) < 2 * len(marked):
                continue
            markings += 1
            incoming = {v: u for u, v in marked}
            for b in (6, 7):
                reroutings += reroute(n, b, edges, incoming, earlier)
            for fm in range(1 << n):
                doubles = {i for i in range(n) if fm & (1 << i)}
                if doubles & on_tri or any(doubles & adj[i] for i in doubles):
                    continue
                if any(sum(1 + (pair(i, j) in marked) for j in doubles & adj[i]) > 2
                       for i in range(n)):
                    continue
                decorations += 1
                sA = sL = paths = outside = 0
                for i in range(n):
                    z, d, f = len(earlier[i]), int(i in incoming), int(i in doubles)
                    A, L = vertex(z, d, f)
                    sA += A
                    sL += L
                    paths += comb(z, 2) + d * (z - 1)
                    outside += d + f * (z - d)
                assert 3 * len(triangles) <= len(edges) - outside
                assert paths <= 2 * (comb(n, 2) - len(edges)) + len(triangles)
                assert sL <= 2 * n
                for b in (6, 7):
                    assert sA <= 6 * (b - 1) * n
                    assert 170 * (len(edges) + len(marked) + len(doubles)) <= (60 * b + 327) * n
    assert reroutings > 0
    print("valid signings, graphs, markings, decorations, reroutings",
          valid_signings, graphs, markings, decorations, reroutings)


if __name__ == "__main__":
    constants()
    check_geometry()
    graph_checks()
