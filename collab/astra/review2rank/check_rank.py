"""Independent finite checks of review2rank/audit.md. Python, NumPy, mpmath.

The numerical tests deliberately use small grids and double precision. They
check identities and implementation strategy, not the asymptotic bit bound.
"""
from fractions import Fraction as F
from itertools import product
from math import ceil, floor, pi, sqrt
from random import Random
import numpy as np
import mpmath as mp


def counterexamples():
    n = np.arange(32)
    target = np.exp(-2*pi*(n-1)**2).sum()
    wrong = np.exp(-pi*((n-1)**2+n*n)).sum()
    f = np.exp(-pi*n*n).sum()
    print(f"B, s=1: target={target:.15g} printed_integral={wrong:.15g}")
    print(f"B, s=2: target={target*f:.15g} printed_integral={wrong*f:.15g}")
    assert target > 1 and wrong < .087 and abs(wrong*f-.0901631806091262) < 1e-14
    # Dual counterexample, exact rational bound.  All candidates lie in
    # [-sqrt(P),sqrt(P)]^2, by the largest eigenvalue of G.
    for P in (10,26,74,266,1034):
        R = ceil(sqrt(P))
        kept = []
        for i,j in product(range(-R,R+1),repeat=2):
            # cost = ||parallel||^2/(1+P^(-4)) + ||orthogonal||^2 * P^4
            cost = F(P**4,1+P**2)*(F((i+P*j)**2,P**4+1)+(j-P*i)**2)
            if cost <= F(P,3):
                kept.append((i,j))
        assert kept == [(0,0)]
    # Uniform precision choice for D, beta rounded upwards by at most 1.
    for P in range(1,1001):
        noise = 3 * F(2)**((P+2)//3+10+P-((4*P+2)//3+14))
        assert noise + F(1,1000) < F(1,4)
    print("D precision envelopes=1000, rational dual counterexamples=5")
    # Actual integer radix shear with C a dense star.  The numerical test
    # checks growth of rho/L, not singular values of ill-conditioned G.
    for s in (17,65,257):
        A = np.eye(s)*(2+ceil(sqrt(s-1)/4))
        A[-1,:-1] = A[:-1,-1] = -.25
        B = 17
        p = np.zeros(s)
        p[:4] = [1,4,B,4*B]
        p[-1] = B*B
        rho = sqrt(A[0,0]*p@np.linalg.solve(A,p))
        print(f"star: s={s}, G00={A[0,0]:g}, rho/L={rho/p[-1]:.6f}")


def kkt(d, lam, v, h):
    B = sorted({a*b/(lam*c) for a,b,c in zip(d,h,v) if c})
    trials = [B[0]-1, B[-1]+1]+[(a+b)/2 for a,b in zip(B,B[1:])]
    for probe in trials:
        free = [a*b>lam*c*probe for a,b,c in zip(d,h,v)]
        y = (-sum(w*t for w,t,z in zip(v,h,free) if not z)
             /(1+lam*sum(w*w/a for w,a,z in zip(v,d,free) if z)))
        mu = [max(F(0),b-lam*c*y/a) for a,b,c in zip(d,h,v)]
        if y == sum(c*(u-b) for c,u,b in zip(v,mu,h)):
            tau = [a*(u-b)+lam*c*y for a,b,c,u in zip(d,h,v,mu)]
            assert all(t >= 0 and not t*u for t,u in zip(tau,mu))
            return mu,tau
    raise AssertionError("KKT failure")


def kkt_test():
    rng = Random(17411)
    count = 0
    for _ in range(200):
        v = [F(2,3), F(-1,3), F(2,3)]
        d = [F(rng.randint(1,100),rng.randint(1,100)) for _ in v]
        lam = F(rng.randint(1,12),rng.randint(1,5))
        h = [F(rng.randint(-100,100),rng.randint(1,7)) for _ in v]
        mu,tau = kkt(d,lam,v,h)
        def form(x):
            return sum(a*(b-c)**2 for a,b,c in zip(d,x,h))+lam*sum(a*(b-c) for a,b,c in zip(v,x,h))**2
        for x in [list(map(round,mu)),[rng.randrange(25) for _ in v]]:
            assert (form(x)-form(mu)==
                    sum(a*(b-c)**2+2*t*b for a,b,c,t in zip(d,x,mu,tau))
                    +lam*sum(a*(b-c) for a,b,c in zip(v,x,mu))**2)
            count += 1
    print(f"KKT exact rational identities={count}")


def moment_vector(u, size):
    # Integrate z^j exp(-2*pi*i*u*z) for z in [-1,1].
    mp.mp.dps = 75
    y = -2*mp.pi*mp.j*mp.mpf(str(u))
    if abs(u) < 1:
        coeff = [mp.mpc(1)]
        for j in range(1,100):
            coeff.append(coeff[-1]*y/j)
        return np.array([complex(mp.fsum(2*coeff[i]/(i+j+1)
                                         for i in range(j%2,100,2)))
                         for j in range(size)])
    out = []
    for j in range(size):
        val = (mp.exp(y)-(-1)**j*mp.exp(-y)-j*(out[-1] if j else 0))/y
        out.append(val)
    return np.array(list(map(complex,out)))


def filon_case(d, lam, v, h):
    mu,tau = kkt(d,lam,v,h)
    mu, tau, v, d, lam = (np.asarray(z,dtype=float) for z in (mu,tau,v,d,lam))
    T = 5*sqrt(lam)
    # A numerical trial with H=25, dyadic exterior panels, and modest
    # further subdivisions.  The theorem uses exact rational nodes.
    cuts = {0.,T}
    for a,c in zip(d,abs(v)):
        if c == 0 or a >= 1:
            continue
        r = min(.5,5*sqrt(a))
        widths = [0,r]
        while widths[-1] < .5:
            widths.append(min(.5,2*widths[-1]))
        for m in range(ceil(T*c)+1):
            for w in widths:
                for z in [(m-w)/c,(m+w)/c]:
                    if 0 < z < T:
                        cuts.add(z)
    cuts = sorted(cuts)
    # Only the finite test uses a direct lattice list.
    def factors(j, neg=False):
        a,u,t = d[j],mu[j],tau[j]
        r = round(u)
        if neg:
            ns = np.arange(-ceil(6/sqrt(a)+2),0,dtype=float)
        else:
            ns = np.arange(max(0,r-ceil(6/sqrt(a)+2)),r+ceil(6/sqrt(a)+3),dtype=float)
        cost = a*((ns-u)**2-(r-u)**2)+2*t*ns
        return ns,np.exp(-pi*cost)
    regular = [factors(j) for j in range(len(v))]
    neg = [factors(j,True) if mu[j] and d[j]<1 else None for j in range(len(v))]
    assert len(regular) == 2
    n0,w0 = regular[0]
    n1,w1 = regular[1]
    combined = v[0]*(n0[:,None]-mu[0]) + v[1]*(n1[None,:]-mu[1])
    exact = np.sum(np.exp(-pi*lam*combined**2)*w0[:,None]*w1[None,:])
    m = 15
    grid = np.linspace(-1,1,m)
    inverse = np.linalg.inv(np.vander(grid,m,increasing=True))
    total, rotations, panels = 0.,0,0
    zero = moment_vector(0,m)
    for x0,x1 in zip(cuts,cuts[1:]):
        if x1-x0 < 1.e-14:
            continue
        parts = 8
        ell = (x1-x0)/(2*parts)
        for j in range(parts):
            center = x0 + (2*j+1)*ell
            ts = center+ell*grid
            J = np.asarray(np.exp(-pi*ts*ts/lam),dtype=complex)
            omega = 0.
            for axis,(a,c,u) in enumerate(zip(d,v,mu)):
                if (neg[axis] is not None and c != 0 and
                    abs(center*c-round(center*c)) >= 5*sqrt(a)):
                    ns,wt = neg[axis]
                    omega += c*(1+u)
                    J *= -(np.exp(2j*pi*c*ts[:,None]*(ns[None,:]+1))@wt)
                else:
                    ns,wt = regular[axis]
                    J *= np.exp(2j*pi*c*ts[:,None]*(ns[None,:]-u))@wt
            vect = moment_vector(omega*ell,m) if omega else zero
            rotations += bool(omega)
            total += ell*np.exp(-2j*pi*omega*center)*(vect@(inverse@J))
            panels += 1
    error = abs(2*total.real/sqrt(lam)/exact-1)
    print(f"Filon: h={h}, panels={panels}, frequency panels={rotations}, rel.error={error:.4g}")
    assert error < 1.e-7
    return rotations


def main():
    counterexamples()
    kkt_test()
    for u in (.1, .9, 3., 12345.,2**30+.25):
        v = moment_vector(u,6)
        z = 2*mp.pi*mp.mpf(str(u))
        assert abs(v[0]-complex(2*mp.sin(z)/z)) < 1.e-13
    d = [F(1,256), F(1,64)]
    v = [F(3,5), F(-4,5)]
    count = 0
    for h in [[0,0],[13,4],[-50,20],[10000,12],[40,-11]]:
        count += filon_case(d, F(1), v, list(map(F,h)))
    assert count > 0
    print("PASS. Exact counterexamples, finite KKT identities, and reduced-precision quadrature tests.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    main()

