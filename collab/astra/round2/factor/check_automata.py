"""Exact finite checks for automata.md. Standard library only."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import comb, prod


def matmul(A, B, m=None):
    C = [[sum(x*y for x, y in zip(r, c)) for c in zip(*B)] for r in A]
    if m:
        C = [[v % m for v in row] for row in C]
    return C


def matvec(A, v, m=None):
    return [row[0] for row in matmul(A, [[x] for x in v], m)]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def inv2(A):
    (a, b), (c, d) = A
    det = a*d-b*c
    return [[Q(d, det), Q(-b, det)], [Q(-c, det), Q(a, det)]]


def order(A, p):
    R = eye(len(A))
    for i in range(1, p**4):
        R = matmul(A, R, p)
        if R == eye(len(A)):
            return i
    raise AssertionError("singular block")


def rank(A):
    A = [list(map(Q, row)) for row in A]
    row = 0
    for j in range(len(A[0])):
        i = next((i for i in range(row, len(A)) if A[i][j]), None)
        if i is None:
            continue
        A[row], A[i] = A[i], A[row]
        h = A[row][j]
        A[row] = [x/h for x in A[row]]
        for k in range(row+1, len(A)):
            h = A[k][j]
            if h:
                A[k] = [x-h*y for x, y in zip(A[k], A[row])]
        row += 1
    return row


def virtual():
    A0 = [[1, 1, 0], [0, 1, 0], [0, 0, 0]]
    A1 = [[1, 1, 0], [1, -1, 0], [2, 3, 1]]
    A = [A0, A1]
    B0, B1 = [[row[:2] for row in matmul(A0, a)[:2]] for a in A]
    assert rank(A0) == 2 and rank(A1) == 3
    # u=0, W={(x,y,0)}. All one-letter maps induce invertible maps
    # on the first two coordinates.
    v0 = [1, 2, 1]
    x, v = 2, matvec(A0, matvec(A1, v0))[:2]
    s = x
    T = matmul(inv2(B1), B0)
    for _ in range(2*s+1):
        v, x = matvec(T, v), x-Q(1, 2)
    target = matvec(A1, v+[0])
    assert 2*x+1 == 0
    target_num = 1 + sum(z*z for z in target)
    assert target_num > 0
    successes = failures = longest = 0
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43):
        B = [row+[0, 0] for row in B1] + [[0, 0, 4, 2], [0, 0, 0, 1]]
        e = order(B, p)
        word = "10" + ("00" + "10"*(2*e-1))*(2*s+1) + "1"
        N, v = 0, v0
        for digit in word:
            i = int(digit)
            N, v = (2*N+i) % (2*p), matvec(A[i], v, p)
        assert len(word) > p.bit_length() and N % p == 0 and N % 2
        longest = max(longest, len(word))
        assert v == [q.numerator*pow(q.denominator, -1, p) % p for q in target]
        wrong = (1 + sum(z*z for z in v)) % p != 0
        assert wrong == (target_num.numerator % p != 0)
        failures += int(wrong)
        successes += int(not wrong)
    assert failures
    print("virtual argument", target_num, "bad modulo ell", failures, "accidental zeros",
          successes, "longest toy word", longest)


def monomials(v, order):
    return [prod(v[i] for i in I)
            for I in combinations_with_replacement(range(len(v)), order)]


def variable():
    # Record independent bits using invertible, position-dependent shears.
    # The fixed leading bit 1 is stored in coordinate zero.
    checks = 0
    for indices in [(5, 4, 3, 2, 1, 0), (0, 2, 5, 3, 4, 1)]:
        states = [([1]+[0]*6, 64)]
        dims = []
        for pos in indices:
            nxt = []
            for v, x in states:
                for b in (0, 1):
                    A = eye(7)
                    A[pos+1][0] = b
                    w, y = matvec(A, v), x+b*(1 << pos)
                    assert sum((1 << j)*w[j+1]**2 for j in range(6)) + 64*w[0]**2 == y
                    nxt.append((w, y))
            states = nxt
            d = rank([[1]+monomials(v, 2) for v, x in states])
            m = len(dims)+1
            assert d == 1+m+comb(m, 2)
            dims.append(d)
            checks += len(states)
        print("quadratic span progression", dims)
    c = 2
    for r in range(1, 5):
        for v in product((-1, 0, 1), repeat=r):
            coords = monomials(v, 2*c)
            assert len(coords) == comb(r+2*c-1, 2*c)
            # Verify the homogeneous lift under the shift and an invertible map.
            D = [sum(z*z for z in v), sum((i+1)*z*z for i, z in enumerate(v))]
            for x in (-4, 1, 3):
                p, q = D
                assert prod(p-u*x*q for u in (1, 2)) == p*p-3*x*p*q+2*x*x*q*q
                checks += 1
    print("checked states and lifts", checks)


if __name__ == "__main__":
    virtual()
    variable()
