"""Independent tests for Neon #013 Theorem C and the replacement expansion.

Python 3.10+ standard library. Decimal values are finite diagnostics, not the
general proof of precision. Coefficient transport is checked over Q exactly.
"""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import factorial, comb, prod

getcontext().prec = 76
PI = D("3.141592653589793238462643383279502884197169399375105820974944592307816406286")
ZERO,ONE = D(0),D(1)


def dec(x):
    return D(x.numerator)/x.denominator if isinstance(x,F) else D(x)


@cache
def bern(n):
    if n==0: return F(1)
    return -sum(bern(j)*comb(n+1,j) for j in range(n))/F(n+1)


def deriv(t,k):
    # Coefficient [z^k] exp(-pi*(t+z)^2) using the binomial formula.
    return sum(((-PI)**(a+j)*2**j*t**j /
                D(factorial(a)*factorial(j))
                for a in range(k//2+1) for j in [k-2*a]),ZERO)*factorial(k)


def integral(j):
    if j==0: return ONE/2
    if j==1: return ONE/(2*PI)
    return (j-1)*integral(j-2)/(2*PI)


def moment(t,j):
    # Unnormalized sum of (t*n)^j exp(-pi*(t*n)^2).
    if t >= D("0.01"):
        return sum((((t*i)**j if j else ONE)*(-PI*(t*i)**2).exp()
                    for i in range(int(14/t)+1)),ZERO)
    out = integral(j)/t + (D("0.5") if j==0 else ZERO)
    if j%2:
        for r in range((j+1)//2,41):
            v = (2*r-1-j)//2
            out -= dec(bern(2*r))*t**(2*r-1)*(-PI)**v/(2*r*factorial(v))
    return out


def midpoint(h,sigma,K):
    d = ONE/(h*sigma)
    # Jacobi inversion gives the normalized reference at the original step.
    ref = (ONE+2*(-PI/d**2).exp())/(2*d) + ONE/2
    main = h*sum((-PI*(d*(h*(D(z)+D("0.5"))-D("0.5")))**2).exp()
                 for z in range(int(12*sigma)+1))
    val = main
    for r in range(1,K+1):
        cr = dec((1-F(2)**(1-2*r))*bern(2*r)/factorial(2*r))
        t = -d/2
        val += cr*(1-h**(2*r))*d**(2*r-1)*(-PI*t*t).exp()*deriv(t,2*r-1)
    return ref-val


def unbounded():
    s = D(2)
    expected = s*((-PI*s*s).exp()-(-4*PI*s*s).exp()+(-9*PI*s*s).exp())
    vals = []
    for h in [D(1000),D(10)**6,D(10)**9]:
        err = midpoint(h,s,4)
        vals.append(err)
        print(f"H={h}  absolute error={err:.13E}  error/H={err/h:.13E}")
    assert vals[-1]>10000*vals[0]
    assert abs(vals[-1]/(D(10)**9)-expected)<D("1e-12")


def neon_fixture():
    # Independent reference using the absolutely convergent off-diagonal
    # expansion, not the other solver in the tested module.
    d = D("0.0001")
    rho = D("-0.45")
    ref = sum((-2*PI*rho)**j * moment(ONE,j)*moment(d,j)/factorial(j)
              for j in range(145))
    coarse = corr = ZERO
    H = D(400)
    for x in range(14):
        c0 = D(x)**2 if x else ZERO
        def q(v):
            return c0+2*rho*x*d*v+(d*v)**2
        coarse += H*sum((-PI*q(H*(z+D("0.5"))-D("0.5"))).exp() for z in range(220))
        offset = rho*x-d/2
        for r in range(1,9):
            cr = dec((1-F(2)**(1-2*r))*bern(2*r)/factorial(2*r))
            corr += (cr*(1-H**(2*r))*d**(2*r-1)*(-PI*q(D("-0.5"))).exp()
                     *deriv(offset,2*r-1))
    a,b = abs(coarse/ref-1),abs((coarse+corr)/ref-1)
    assert D("1.42e-5")<a<D("1.44e-5")
    assert D("3.07e-27")<b<D("3.09e-27")
    print(f"Neon test 4: independent reference={ref:.36f}  rel0={a:.6E} rel8={b:.6E}")


def plus(a,j,n=1):
    return tuple(x+n*(i==j) for i,x in enumerate(a))


def moment_oracle(B):
    @cache
    def H(v):
        if not any(v): return F(1)
        i = next(i for i,x in enumerate(v) if x)
        a = plus(v,i,-1)
        return sum((2*B[i][j]*aj*H(plus(a,j,-1))
                    for j,aj in enumerate(a) if aj),F(0))
    return H


def solve(A,r):
    a = [list(row)+[v] for row,v in zip(A,r)]
    for i in range(len(a)):
        assert a[i][i]
        a[i] = [b/a[i][i] for b in a[i]]
        for j in range(len(a)):
            if j!=i:
                a[j] = [x-a[j][i]*b for x,b in zip(a[j],a[i])]
    return [v[-1] for v in a]


def shift(B,a,h,direction):
    # h[eps] = H_(a+eps), retrieve h'[eps] = H_(a+e_dir+eps).
    s = len(B)
    out = {}
    for eps in h:
        if not eps[direction]:
            out[eps] = h[plus(eps,direction)]
            continue
        U = [i for i,t in enumerate(eps) if not t]
        J = [i for i,t in enumerate(eps) if t]
        u = {j:(a[j]+1)*h[plus(eps,j,-1)] for j in J}
        rhs = [h[plus(eps,i)]/2-sum(B[i][j]*u[j] for j in J) for i in U]
        u.update(zip(U,solve([[B[i][j] for j in U] for i in U],rhs)))
        out[eps] = 2*sum(B[direction][j]*u[j] for j in range(s))
    return out


def check_transport():
    checks = 0
    for s in range(1,6):
        B = tuple(tuple(F(6 if i==j else (-1)**(i+j),16) for j in range(s)) for i in range(s))
        H = moment_oracle(B)
        h = {eps:H(eps) for eps in product((0,1),repeat=s)}
        a = (0,)*s
        for k in range(18):
            index = (k+1)%s
            h = shift(B,a,h,index)
            a = plus(a,index)
            for eps,val in h.items():
                assert val == H(tuple(x+y for x,y in zip(a,eps)))
                checks += 1
    print("exact rational transport comparisons",checks)


def hybrid():
    B = ((F(3,12),F(1,12),F(0)), (F(1,12),F(3,12),F(-1,12)), (F(0),F(-1,12),F(3,12)))
    H = moment_oracle(B)
    s = len(B)
    t = (ONE/2,ONE,2*ONE)
    def base(j):
        return [moment(u,j)/factorial(j) for u in t]
    M = [base(j) for j in range(45)]
    tot = ZERO
    for k in range(23):
        g = ZERO
        for a in range(2*k+1):
            for b in range(2*k-a+1):
                c = 2*k-a-b
                g += dec(H((a,b,c)))*M[a][0]*M[b][1]*M[c][2]
        tot += PI**k*g
    def quadratic(v):
        return sum(x*x for x in v)-sum(dec(B[i][j])*v[i]*v[j] for i in range(s) for j in range(s))
    ref = sum((-PI*quadratic(tuple(v*t[i] for i,v in enumerate(a)))).exp()
              for a in product(range(17),range(9),range(5)))
    err = abs(tot/ref-1)
    assert err<D("1e-8")
    print(f"3D mixed-sign correlation K=22 direct vs Taylor relative error {err:.5E}")


def glauber():
    for a in (10,100,1000):
        # Stationary mass bound and a lower bound after floor(exp(pi*a)/16)
        stationary = ONE/(ONE+(-PI/16*2).exp())
        tv = ONE-D(2)/16-stationary
        assert tv>ONE/4
        print(f"Glauber example a={a} TV lower bound {tv:.5f} after exp(pi*a)/16")


if __name__=="__main__":
    if not __debug__: raise SystemExit("assertions are required")
    unbounded()
    neon_fixture()
    check_transport()
    hybrid()
    glauber()
    print("PASS")

