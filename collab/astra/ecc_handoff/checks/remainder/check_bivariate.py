"""Small exact checks for a bivariate polynomial remainder by lattice decoding.

Requires Python 3 with python-flint. The arithmetic uses generic random
integer polynomials only. No elliptic curves or cryptographic inputs.
"""

from fractions import Fraction
from itertools import product
from random import Random

from flint import fmpz_mat, nmod_poly


def dot(x, y):
    return sum(u*v for u, v in zip(x, y))


def nearest_plane(matrix, target):
    reduced = fmpz_mat(matrix).lll(delta=0.75)
    basis = [[int(x) for x in row] for row in reduced.tolist()]
    orth = []
    for row in basis:
        residual = row.copy()
        for vector in orth:
            factor = Fraction(dot(row, vector), dot(vector, vector))
            residual = [x-factor*y for x, y in zip(residual, vector)]
        orth.append(residual)
    out = target.copy()
    for row, vector in zip(reversed(basis), reversed(orth)):
        factor = round(Fraction(dot(out, vector), dot(vector, vector)))
        out = [x-factor*y for x, y in zip(out, row)]
    return [x-y for x, y in zip(target, out)]


def irreducible(p, m):
    for coeffs in product(range(p), repeat=m):
        if not coeffs[0]:
            continue
        trial = [*coeffs, 1]
        factors = nmod_poly(trial, p).factor()[1]
        if len(factors) == 1 and factors[0][1] == 1:
            return trial


def prime_stream():
    previous = []
    n = 2
    while True:
        if all(n % p for p in previous if p*p <= n):
            previous.append(n)
            yield n
        n += 1


def evaluate(univariate, a, modulus):
    result = 0
    for x in reversed(univariate):
        result = (result*a+x) % modulus
    return result


def direct_remainder(z, f, k, rhs):
    m = len(f)-1
    out = [0]*(m*k)
    for j, row in enumerate(z):
        vec = row.copy()
        while len(vec) > m:
            top = vec.pop()
            for i in range(m):
                vec[i+len(vec)-m] -= top*f[i]
        for i in range(m):
            out[(j % k)*m+i] += vec[i]*rhs**(j//k)
    return out


def case(p, m, k, nu, mu, rng):
    assert mu % p
    f = irreducible(p, m)
    fnu = f.copy()
    fnu[0] -= nu*p
    d_t, d_T = k+4, m+3
    z = [[rng.randrange(-8, 9) for _ in range(d_T+1)] for _ in range(d_t+1)]
    D = m*k
    A = 1+(m+max(nu, mu))*p
    bits = A.bit_length()
    H = sum(abs(x) for row in z for x in row).bit_length()+(d_T+d_t//k)*bits
    G = D*(H+D+m*bits+D.bit_length()+5)
    P, T, t, C = 1, 0, 0, 0
    used = 0
    for ell in prime_stream():
        if ell in (2, k, p) or ell % k == 1 or not (p*mu) % ell:
            continue
        b = pow(p*mu, pow(k, -1, ell-1), ell)
        a = next((x for x in range(ell) if not evaluate(fnu, x, ell)
                  and (x+b+1) % ell and (x*b+2) % ell), None)
        if a is None:
            continue
        assert pow(b, k, ell) == (p*mu) % ell
        value = evaluate([evaluate(row, a, ell) for row in z], b, ell)
        inv = pow(P, -1, ell)
        T += ((a-T)*inv % ell)*P
        t += ((b-t)*inv % ell)*P
        C += ((value-C)*inv % ell)*P
        P *= ell
        used += 1
        if P >= 1 << G:
            break
    basis = [[P]+[0]*(D-1)]
    for h in range(1, D):
        j, i = divmod(h, m)
        row = [-((pow(T, i, P)*pow(t, j, P)) % P)]+[0]*(D-1)
        row[h] = 1
        basis.append(row)
    vec = nearest_plane(basis, [-C]+[0]*(D-1))
    vec[0] += C
    expected = direct_remainder(z, fnu, k, p*mu)
    assert vec == expected
    assert [v % p for v in vec] == [v % p for v in direct_remainder(z, f, k, 0)]
    return used


if __name__ == '__main__':
    rng = Random(20261216)
    counts = [case(p, m, k, nu, mu, rng)
              for p, m, k, (nu, mu) in product(
                   (2, 3, 5, 7), (1, 2, 3), (3, 5), ((1, 1), (3, 11)))]
    print('bivariate polynomial tests passed', len(counts))
    print('distinct prime points per test', min(counts), max(counts))
