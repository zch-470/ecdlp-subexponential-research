"""Independent, standard-library certificate for the stated B=17, h=3 example."""
from itertools import combinations_with_replacement, product


def det_mod_101(A):
    n = len(A)
    assert all(len(row) == n for row in A)
    B = [row.copy() for row in A]
    det = 1
    for i in range(n):
        j = next((j for j in range(i, n) if B[j][i] % 101), None)
        if j is None:
            return 0
        if i != j:
            B[i], B[j] = B[j], B[i]
            det = -det
        inv = pow(B[i][i], -1, 101)
        det = (det * B[i][i]) % 101
        for k in range(i + 1, n):
            scale = B[k][i] * inv % 101
            B[k] = [(x - scale * y) % 101 for x, y in zip(B[k], B[i])]
    return det


def product_to_32(p, q):
    return [sum(p[j] * q[i - j] for j in range(i + 1)) for i in range(33)]


def verify():
    V = [[0] * 33 for _ in range(17)]
    for x, y in product(range(-5, 6), repeat=2):
        norm = x*x + y*y
        if norm <= 32:
            V[(x + 4*y) % 17][norm] += 1
    labels = [0, 1, 2, 3, 6]
    assert {r * pow(4, k, 17) % 17 for r in labels for k in range(4)} == set(range(17))
    assert all(V[z] == V[4*z % 17] for z in range(17))
    rows = [product_to_32(product_to_32(V[i], V[j]), V[k])
            for i, j, k in combinations_with_replacement(labels, 3)]
    assert len(rows) == 35
    c48 = [-1068,1172,-1052,1032,-943,849,-756,670,-567,497,-411,350,-280,241,
           -181,157,-117,93,-73,55,-40,34,-19,19,-10,8,-6,3,-2,2,0,1]
    assert len(c48) == 32
    assert all(sum(x*y for x,y in zip(r, c48)) == 48 for r in rows)
    assert det_mod_101([r[:31]+[1] for r in rows[:32]]) == 97
    assert det_mod_101(rows[:33]) == 81
    print('B=17, h=3: min H=31, dim S >= 33. Verified over Q using integer certificates.')


if __name__ == '__main__':
    verify()
