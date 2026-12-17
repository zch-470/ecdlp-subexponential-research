"""Scalar-node checks for stream.md. Python 3.10+, no dependencies.

The core check evaluates the filtered Newton polynomials through order seven
of the explicit genus-two toy equations of check_slice.py. The independent
coefficient recursion below does not call the filtered evaluator.
"""
from itertools import product
from math import prod

P = 257
assert len({pow(3,j,P) for j in range(P-1)}) == P-1


def interp_nodes(n):
    assert (P-1) % n == 0
    return [pow(3,j*((P-1)//n),P) for j in range(n)]


def weights(n, k):
    """Subgroup Fourier inversion, truncated series evaluated at one."""
    return [sum(pow(u,-j,P) for j in range(k))*pow(n,-1,P) % P
            for u in interp_nodes(n)]


def matrix(A, B):
    return [[sum(x*y for x,y in zip(row,col)) % P for col in zip(*B)] for row in A]


def plus(A, B, k=1):
    return [[(x+k*y)%P for x,y in zip(row,col)] for row,col in zip(A,B)]


# (coefficient,T exponent,a exponent,b exponent,c exponent)
# At level 4 put q_1=t*a, q_2=t*b, beta=c. Through the orders needed,
# x_10=t*a, x_01=t*b, x_11=t^2*a*b*c, x_1,-1=t^2*a*b/c.
# Multiply each divided equation by c to obtain the polynomials below.
polys = [
    [(1,0,1,0,1), (-1,0,0,0,1), (-1,1,1,0,1), (1,1,0,0,1),
     (1,4,1,1,0), (1,3,1,0,1), (-3,2,0,0,1),
     (1,3,0,0,1), (1,4,1,1,2), (-1,4,0,0,1), (-1,5,1,1,2)],
    [(1,0,0,1,1), (-1,0,0,0,1), (-1,1,0,1,1), (1,1,0,0,1),
     (1,4,1,1,2), (2,3,0,1,1), (-4,2,0,0,1),
     (1,2,0,0,1), (1,3,1,0,1), (1,3,0,1,1),
     (-1,3,0,0,1), (-1,4,1,0,1), (-1,4,0,1,1)],
    [(1,0,1,1,2), (-1,0,1,1,1), (-1,1,1,1,2), (1,1,1,1,1),
     (1,2,1,0,1), (1,3,1,1,0), (-1,3,1,1,2), (-5,1,0,0,1),
     (1,2,0,1,1), (3,3,1,1,0), (-1,3,0,1,1), (-3,4,1,1,0)]
]


def deriv(poly, j):
    out = []
    for mon in poly:
        a = list(mon)
        if a[j]:
            a[0] *= a[j]
            a[j] -= 1
            out.append(tuple(a))
    return out


F = [[poly] for poly in polys]
J = [[deriv(p,j) for j in (2,3,4)] for p in polys]
I = [[int(i==j) for j in range(3)] for i in range(3)]


def val(A, t, y):
    a,b,c = y
    ts = [pow(t,j,P) for j in range(6)]
    aa,bb,cc = (1,a),(1,b),(1,c,c*c%P)
    return [[sum(k*ts[u]*aa[i]*bb[j]*cc[h] for k,u,i,j,h in poly)%P
             for poly in row] for row in A]


def filtered(t, history, k, matrix_polys):
    # Max ordinary Z degree <= 5+4*s with s<=4. The 32-node rule is exact.
    n = 32
    total = [[0 for _ in row] for row in matrix_polys]
    for z, coeff in zip(interp_nodes(n), weights(n,k)):
        if not coeff:
            continue
        y = [1,1,1]
        for i, delta in enumerate(history):
            scale = pow(z, 2**i,P)
            y = [(x+scale*d)%P for x,d in zip(y,delta)]
        total = plus(total, val(matrix_polys,t*z%P,y),coeff)
    return total


def point(t):
    history = []
    B = I
    for i in range(3):
        size = 2**(i+1)
        r = filtered(t,history,size,F)
        delta = [(-row[0]) % P for row in matrix(B,r)]
        history.append(delta)
        J1 = filtered(t,history,size,J)
        B = matrix(B,plus(plus(I,I),matrix(J1,B),-1))
    y = [(1+sum(q))%P for q in zip(*history)]
    return y, B


def direct(K):
    def mul(a,b):
        return [sum(a[j]*b[i-j] for j in range(i+1)) % P for i in range(K)]
    y = [[1]+[0]*(K-1) for _ in range(3)]
    for n in range(1,K):
        for row, poly in enumerate(polys):
            err = 0
            for c,t,i,j,k in poly:
                if n<t:
                    continue
                v = [1]+[0]*(K-1)
                for z,h in zip(y,(i,j,k)):
                    for _ in range(h):
                        v = mul(v,z)
                err += c*v[n-t]
            y[row][n] = -err % P
    return y


def test_filter():
    assert val(F,0,[1,1,1]) == [[0],[0],[0]]
    assert val(J,0,[1,1,1]) == I
    # At most 3*4^3=192 in the last increment and 4^3*8=512 in B3 by
    # the crude bound. For this actual system a direct degree ledger gives
    # Y1<=1, B1<=1, Y2<=4, B2<=8, Y3<=22, B3<=55.
    nodes = interp_nodes(P-1)
    data = [point(t) for t in nodes]
    def coeff(vals,k):
        return -sum(x*pow(t,-k,P) for t,x in zip(nodes,vals)) % P
    y = [[coeff([v[0][i] for v in data],k) for k in range(8)] for i in range(3)]
    assert y == direct(8)
    assert [a[:6] for a in y] == [[x%P for x in a]
               for a in [[1,0,3,1,0,-2],[1,0,3,0,1,-16],[1,5,3,-29,0,28]]]
    products = [matrix(val(J,t,v[0]),v[1]) for v,t in zip(data,nodes)]
    # Even the implemented unfiltered Jacobian times B is below p−1 in
    # this example by the direct ledger. Verify its inverse through order 7.
    for i,j,k in product(range(3),range(3),range(8)):
        assert coeff([a[i][j] for a in products],k) == int(i==j and k==0)
    print("filtered Newton",len(nodes),"nodes, solution",y,"inverse checks",3*3*8)


def test_ball():
    # Compare monic ordinary-polynomial evaluation followed by reduction
    # against direct multiplication in F_257[X]/(X^2-d).
    # For d=1 the bases X−1, X+1 are nonzero zero divisors.
    pts = [(a,b) for a,b in product(range(-2,3),repeat=2) if a*a+b*b<=5]
    bases = [(P-1,1),(1,1),(3,1)]
    powers = lambda a,b:(1+a*a+b*b,8+2*a*b,3+a)
    zero = 0
    vals = []
    for t in interp_nodes(P-1):
        f = [(x+t*y)%P for x,y in bases]
        if not all(f):
            zero += 1
        # Enumerate the toy generator powers as in the scalar algorithm.
        powers_of_3 = {pow(3,k,P):k for k in range(P-1)}
        vals.append(0 if not all(f) else
             sum(pow(3,sum(powers_of_3[z]*h for z,h in zip(f,powers(a,b)))%(P-1),P)
                 for a,b in pts)%P)
    assert zero == 3
    for d in [1,3]:
        def mul(a,b):
            x,y = a
            u,v = b
            return ((x*u+d*y*v)%P,(x*v+y*u)%P)
        result = [0,0]
        w = (1,0)
        for k in range(32):
            c = -sum(v*pow(t,-k,P) for t,v in zip(interp_nodes(P-1),vals)) % P
            result = [(x+c*z)%P for x,z in zip(result,w)]
            w = mul(w,(0,1))
        exact = [0,0]
        for a,b in pts:
            w = (1,0)
            for base,h in zip(bases,powers(a,b)):
                assert h > 0
                for _ in range(h):
                    w = mul(w,base)
            exact = [(x+z)%P for x,z in zip(exact,w)]
        assert exact == result
        print("one ball",len(pts),"d",d,"monic residue",result)
    assert pow(3,(P-1)//2,P)==P-1


if __name__ == "__main__":
    assert __debug__
    test_filter()
    test_ball()
    print("PASS")

