"""Toy end-to-end check of the moment / normalized endpoint computation.

The curve and branch are rationally parametrized only for independent truth
values. The high moments are extracted by a scalar finite-field scan at each
prime. All modular tests use small artificial input values.
"""
from fractions import Fraction as F
from math import isqrt, prod

A = 14
D = 8
D0 = 12
D2 = 3*D + 4*2 + 5
coeff = [3, -2, 4, 5, -11, 2, 1, 9, 1]


def add(*ps):
    out = [F(0)] * max(map(len,ps))
    for p in ps:
        for i,c in enumerate(p):
            out[i] += c
    return out


def mul(a,b):
    c = [F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j] += x*y
    return c


def power(a,k):
    b = [F(1)]
    while k:
        if k%2:
            b = mul(b,a)
        a = mul(a,a)
        k //= 2
    return b


def times(a,c):
    return [x*c for x in a]


def value(a,x):
    v = 0
    for u in reversed(a):
        v = v*x+u
    return v


def compose(a,x):
    v = [F(0)]
    for u in reversed(a):
        v = add(mul(v,x),[u])
    return v


def div4(a):
    """Divide by 4−X exactly, natural parameter X."""
    b = []
    for z in a[:-1]:
        b.append((z+(b[-1] if b else 0))/4)
    assert a[-1] == -b[-1]
    return b


def solve(a,b,c,d,x,y):
    det = a*d-b*c
    return ((x*d-b*y)/det,(a*y-x*c)/det)


def reduce(q,p):
    return (q.numerator*pow(q.denominator,-1,p))%p


# Parameter X, T=X(2+X)/3, W=−X²/6, y=T+3W, z=3W.
# F(y,z)=z²+(8−6y)z+9y², Q=(X=0). Over y=0 there is a second
# branch X=4. Over T=1 the two endpoints have X=1,−3.
T = [F(0),F(2,3),F(1,3)]
W = [F(0),F(0),-F(1,6)]
Y = add(T,times(W,3))
Z = times(W,3)


def cusp_pole():
    assert not any(add(mul(Z,Z),mul(add([8],times(Y,-6)),Z),times(mul(Y,Y),9)))
    # z0(Y) solves z0²+(8−6Y)z0+9Y²=0 with z0(0)=0.
    z0 = [F(0)]*A
    for i in range(1,A):
        z0[i] = (6*z0[i-1]-9*int(i==2)-mul(z0,z0)[i])/8
    q0 = add(z0,[8,-6])
    # q = Z + q0(Y). Solve for highest nonzero c coefficients so that
    # c q has no Y^{A−2} or Y^{A−1} terms modulo Y^A.
    c = [F(0)]*A
    c[0] = 1
    c[A-4],c[A-3] = solve(q0[2],q0[1],q0[3],q0[2],-q0[A-2],-q0[A-1])
    b = mul(c,q0)[:A]
    assert c[-2:] == b[-2:] == [0,0]
    r = add(compose(b,Y), mul(compose(c,Y),Z))
    U = times(r,6**A)
    for _ in range(A):
        U = div4(U)
    while not U[-1]:
        U.pop()
    assert U[0] != 0 and len(U)-1 <= A-4
    assert value(U,1)*value(U,-3) != 0
    print("single pole order", A, "degree numerator",len(U)-1)
    return U


def low_moments(U):
    n = A*D0-1
    # T'/(1−T) by the elementary recurrence.
    inv = [F(0)]*(n+1)
    inv[0] = 1
    for k in range(1,n+1):
        inv[k] = T[1]*inv[k-1]+(T[2]*inv[k-2] if k>=2 else 0)
    dt = mul(inv,[F(2,3),F(2,3)])[:n+1]
    V = power(U,D0)
    def moment(p):
        return sum(c*dt[n-i] for i,c in enumerate(mul(V,p)) if i<=n)
    M = [moment(power(Y,j)) for j in range(5)]
    Wm = [moment(mul(W,power(Y,j))) for j in range(2)]
    a,b = solve(M[0],M[1],M[1],M[2],-M[2],-M[3])
    assert all(a*M[j]+b*M[j+1]+M[j+2]==0 for j in range(3))
    g = [a,b,F(1)]
    endpoints = [F(1,2),-F(7,2)]
    assert all(value(g,y) == 0 for y in endpoints)
    ws = solve(M[0],M[1],M[1],M[2],*Wm)
    assert ws == (-F(1,3),F(1,3))
    assert M[0]*M[2]-M[1]**2 != 0
    print("endpoint polynomial",g,"W(Y)",ws)
    return M, endpoints, ws


def prime(a):
    return a>=2 and all(a%i for i in range(2,isqrt(a)+1))


def high_residue(Umod,p):
    # k=A*D2−1. Compute both moments using only scalar points at p.
    # Degrees U^D2 + Y + T' + R^sharp + finite (1−T)^{-1} are <p−1.
    k = A*D2-1
    assert (len(Umod)-1)*D2+2+1+4*D+2*k < p-1
    lo, hi = 0, 0
    inv3, inv6 = pow(3,-1,p), pow(6,-1,p)
    for x in range(1,p):
        t = x*(x+2)*inv3 % p
        w = -x*x*inv6 % p
        y = (t+3*w) % p
        dt = (2*x+2)*inv3 % p
        u = value(Umod,x) % p
        geom = (k+1 if t==1 else (1-pow(t,k+1,p))*pow(1-t,-1,p)) % p
        # R^sharp(t,W)=sum c_j t^{2(D−j)} W^j.
        R = sum(a*pow(t,2*(D-j),p)*pow(w,j,p) for j,a in enumerate(coeff)) % p
        v = -pow(x,-k,p)*pow(u,D2,p)*R*geom*dt % p
        lo,hi = (lo+v)%p,(hi+y*v)%p
    return lo,hi


def finite_prime(U,M,roots,ws,p):
    red = lambda x: reduce(x,p)
    m = [red(z) for z in M]
    a,b = high_residue([red(z) for z in U],p)
    invdet = pow(m[0]*m[2]-m[1]*m[1],-1,p)
    v = ((a*m[2]-b*m[1])*invdet%p,(b*m[0]-a*m[1])*invdet%p)
    answers = []
    for y in roots:
        w = value(ws,y)
        x = y+F(1,2)
        u = value(U,x)/x**A
        # Undo the u power in the low Hankel pairing.
        raw = value(v,red(y))*pow(red(u),D0-D2,p) % p
        B = red(1+w)
        answers.append((pow(B,-1,p),raw*pow(B,-D,p)%p))
    (c,r),(d,s) = answers
    one = (r-s)*pow(c-d,-1,p) % p
    zero = (r-c*one) % p
    return [a*pow(80,2*D+3,p)%p for a in (zero,one)]


def check():
    U = cusp_pole()
    M, roots, ws = low_moments(U)
    raw = [value(coeff,value(ws,y)) for y in roots]
    assert raw[0].denominator%3 == 0 and raw[1].denominator%3 != 0
    C0 = [1/(1+value(ws,y)) for y in roots]
    assert C0 == [F(6,5),-F(2)]
    normalized = [z*u**D for z,u in zip(raw,C0)]
    alpha = solve(1,C0[0],1,C0[1],*normalized)
    truth = [a*80**(2*D+3) for a in alpha]
    assert all(z.denominator == 1 for z in truth)
    assert all(a.denominator%3 for a in alpha)
    vals = []
    for p in range(2003,5000):
        if not prime(p):
            continue
        if reduce(M[0]*M[2]-M[1]*M[1],p) == 0:
            continue
        pair = finite_prime(U,M,roots,ws,p)
        assert pair == [reduce(z,p) for z in truth]
        vals.append((p,pair))
        if len(vals)>=16:
            break
    assert prod(p for p,_ in vals) > 8*max(map(abs,truth))
    # The toy cross-check above knows full integers. This final CRT uses
    # only the residues and the prescribed small precision.
    for a in range(1,11):
        modulus = 3**a
        out = [0,0]
        rounded = [0,0]
        unit = 32*len(vals)
        for p,pair in vals:
            mi = 1
            for q,_ in vals:
                if q != p:
                    mi = mi*q % (p*modulus)
            for i,z in enumerate(pair):
                d = z*pow(mi,-1,p)%p
                rounded[i] += unit*d//p
                out[i] = (out[i]+d*mi)%modulus
        pp = 1
        for p,_ in vals:
            pp = (pp*p)%modulus
        out = [(x-((s+unit//2)//unit)*pp)*pow(80,-(2*D+3),modulus)%modulus
               for x,s in zip(out,rounded)]
        # The only good endpoint is X=−3, W=−3/2. A direct inversion of
        # the unnormalized coordinate denominator at X=1 would have failed.
        Winput = -3*pow(2,-1,modulus)%modulus
        b = (1+Winput)%modulus
        answer = (out[0]+out[1]*pow(b,-1,modulus))*pow(b,D,modulus)%modulus
        assert answer == value(coeff,Winput)%modulus
    print("auxiliary residue scans",len(vals),"high orders",A*D2-1,"p-adic checks",10)


if __name__ == "__main__":
    assert __debug__
    check()
    print("PASS")

