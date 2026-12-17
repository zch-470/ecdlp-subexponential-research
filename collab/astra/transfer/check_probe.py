"""Exact finite examples for the auxiliary probe theorem. Python 3.10+, stdlib.

The verifier intentionally expands the label sums and enumerates the finite
subgroups. It tests the algebraic reduction, not v1's Gaussian implementation.
"""
from collections import Counter
from functools import lru_cache
from itertools import product, islice
from math import gcd, isqrt

from check_lang import K, Curve


class Net:
    def __init__(self, e, P):
        self.e, self.P = e, P
        x, y = P
        a1, a2, a3, a4, a6 = e.a1, e.a2, e.a3, e.a4, e.a6
        b2, b4, b6 = a1**2 + 4*a2, 2*a4 + a1*a3, a3**2 + 4*a6
        b8 = a1**2*a6 + 4*a2*a6 - a1*a3*a4 + a2*a3**2 - a4**2
        w2 = 2*y+a1*x+a3
        w3 = 3*x**4+b2*x**3+3*b4*x**2+3*b6*x+b8
        w4 = w2*(2*x**6+b2*x**5+5*b4*x**4+10*b6*x**3+10*b8*x*x+
                 (b2*b8-b4*b6)*x+b4*b8-b6**2)
        self.seed = [K.zero, K.lst[1], w2, w3, w4]
        self.inv = w2**-1

    @lru_cache(None)
    def __call__(self, j):
        if j < 0:
            return -self(-j)
        if j < 5:
            return self.seed[j]
        k = j//2
        if j % 2:
            return self(k+2)*self(k)**3 - self(k-1)*self(k+1)**3
        return self(k)*self.inv*(self(k+2)*self(k-1)**2 - self(k-2)*self(k+1)**2)

    def nu(self, M):
        rho = self(M+1)**2*self(2)/self(M+2)
        chi = self(M+1)/rho
        result = rho/chi**((M-1)//2)
        assert result**2 == chi and result**M == rho
        return result

    def mixed(self, Q, M, sg=1):
        # Independent W_(i,1) from the x-coordinate cross-product identity.
        # No input logarithm or discrete-log oracle is used in this subroutine.
        e = self.e
        P = self.P if sg==1 else e.neg(self.P)
        a = {-sg: P[0]-Q[0], 0: K.lst[1], sg: K.lst[1]}
        a[-2] = (P[0]-e.sub(Q,P)[0])*a[-1]**2
        aq, ap = [Q], [None]
        for _ in range(M):
            aq.append(e.add(aq[-1],P))
            ap.append(e.add(ap[-1],P))
        for i in range(2, M+1):
            for m in range(1, min(i,3)+1):
                if i-2*m < -2 or not a[i-2*m] or aq[i-m] is None:
                    continue
                a[i] = (ap[m][0]-aq[i-m][0])*a[i-m]**2*self(m)**2/a[i-2*m]
                break
            else:
                raise AssertionError((P,Q,i))
            assert bool(a[i]) == bool(aq[i])
        return {sg*i:w for i,w in a.items()}

    def rank_two(self,Q,limit,ht):
        # Build a genuine rank-two net by polarization in directions
        # (0,1), ..., (3,1). At most three choices are forbidden at a time.
        row = self.mixed(Q,limit)
        row.update(self.mixed(Q,6*ht+6,-1))
        e = self.e
        ap = e.cycle(self.P)
        aq = e.cycle(Q)
        def point(a,b):
            return e.add(ap[a%len(ap)],aq[b%len(aq)])
        @lru_cache(None)
        def W2(a,b):
            if b == 0:
                return self(a)
            if b == 1:
                return row[a]
            for i in range(4):
                v = point(i,1)
                t = point(a-i,b-1)
                if v is None or t is None or point(a-2*i,b-2) is None:
                    continue
                value = ((v[0]-t[0])*W2(a-i,b-1)**2 * row[i]**2
                         / W2(a-2*i,b-2))
                assert bool(value) == bool(point(a,b))
                return value
            raise AssertionError((a,b))
        return W2


def digits(M):
    a = [1]
    rem = M-1
    while rem:
        a.append(isqrt(rem))
        rem -= a[-1]**2
    return a


def order(z, m):
    t = z
    for j in range(1, m+1):
        if t == 1:
            return j
        t *= z
    raise ArithmeticError("not in subgroup")


def primary(v, M):
    t = K.size-1
    while (d := gcd(t,M)) > 1:
        t //= d
    y = v**t
    if y == 1:
        mu = v**pow(M,-1,t)
        assert mu**M == v
        return mu, None
    while y**M != 1:
        y = y**M
    return None, y


def basis_factory(W,h):
    @lru_cache(None)
    def basis(a,b):
        c0 = W(a,b)
        c2 = W(a+1,b)*W(a-1,b)
        c3 = W(a+1,b)**2*W(a-2,b)
        return [c0**(h-2*i-3*j)*c2**i*c3**j
                for j in (0,1) for i in range((h-3*j)//2+1)]
    return basis


def samples(basis, alpha, M, h, nu, B=0, chi=None, nuQ=None):
    # Precompute only the factors independent of u and lambda.
    one = K.lst[1]
    rows = []
    for j in range(M):
        w = nu**(-h*j*j)
        if B:
            w *= chi**(-h*j)*nuQ**(-h)
        tail = [basis(a*j, a*B) for a in alpha[1:]]
        rows.append((w,tail))
    table = {}
    for eps in product(range(h),repeat=len(alpha)-1):
        scores = []
        for w,tail in rows:
            z = w
            for row,i in zip(tail,eps):
                z *= row[i]
            scores.append(z)
        table[eps] = scores

    def compute(u, lam, mu, full=False):
        phase = lam*(mu**(-2*h*u) if mu is not None else one)
        head = [basis(j+u,B) for j in range(M)]
        powers = [phase**i for i in range(M)]
        out = {}
        for key,scores in table.items():
            for i in range(h):
                value = sum((head[j][i]*powers[j]*v for j,v in enumerate(scores) if v), K.zero)
                if full:
                    out[(i,)+key] = value
                elif value:
                    return True
        return out if full else False
    return compute


def one_case(p,d,coeff,M,r,selection=0):
    for method in (Curve.neg, Curve.add, Curve.m, Net.__call__):
        method.cache_clear()
    K.reset(p,d)
    e = Curve(coeff,p**d)
    points = list(e.points())
    P = next(islice((P for P in points if len(e.cycle(P)) == r),selection,None))
    C = e.cycle(P)
    assert len(points)%M == M%r == 0 and M%2 and gcd(M,p)==1
    W = Net(e,P)
    nu = W.nu(M)
    vr = W.nu(r)
    assert nu == vr**(M//r)
    for i in range(-2,2*M+1):
        assert W(i+r) == vr**(r+2*i)*W(i)
        assert bool(W(i)) == bool(C[i%r])
    alpha = digits(M)
    h = 9 if p == 2 else 4
    assert gcd(M,h) == 1
    one = K.lst[1]
    mu0, lam0 = primary(nu,M)
    lam_order = order(lam0,M) if lam0 else 0
    roots = [z for z in K.lst if z and z**M == nu]
    if mu0:
        assert mu0 in roots
    # Include all distinct hidden orders, and the algorithm's actual root.
    samples_by_D = {}
    for z in roots:
        samples_by_D[order(vr/z**r,M//r)] = z
    if mu0:
        samples_by_D[order(vr/mu0**r,M//r)] = mu0
    count = Counter()
    base = samples(basis_factory(lambda a,b: W(a),h),alpha,M,h,nu)
    for D,mu in samples_by_D.items():
        for u in range(1,M+1):
            assert base(u,one,mu) == (u % D == 0)
            count["hidden"] += 1
    primitive = next((z for z in K.lst if z and z**M == 1 and order(z,M) == M), None)
    if primitive:
        for u in range(1,M+1):
            assert base(0,primitive**u,None) == (u*r%M == 0)
            count["frequency"] += 1
    if r >= 5:
        # Test every nontrivial target on small groups, distinct composite
        # classes and signs on the larger ones.
        targets = range(2,r-1) if r <= 13 else sorted({2,3,5,7,r//5,r//2,r-2})
        for x in targets:
            Q = C[x]
            vq = Net(e,Q).nu(M)
            direct = W.rank_two(Q,(max(alpha)+1)*M+5,max(alpha))
            chi = direct(M,1)/nu**M
            c,delta = W(x)/W(x+1), W(x)**-1
            assert chi == c**M*nu**(2*x)
            assert vq == delta**M*nu**(x*x)
            def W2(a,b):
                out = direct(a,b)
                assert out == c**(a*b)*delta**(b*b)*W(a+x*b)
                count["mixed"] += 1
                return out
            for a in (-1, 0, 1, M, M+1):
                for t in set(alpha):
                    W2(a,t)
            shifted = samples(basis_factory(W2,h),alpha,M,h,nu,1,chi,vq)
            if 1 in samples_by_D:
                mu = samples_by_D[1]
                B = base(1,one,mu,True)
                G = shifted(1,one,mu,True)
                assert any(B.values())
                ratio = next(G[k]/v for k,v in B.items() if v)
                beta = c*mu**(2*x)
                assert all(G[k] == v*ratio for k,v in B.items())
                assert ratio == beta**h and beta**M == chi
                i = pow(h,-1,M)
                assert beta == ratio**i*chi**((1-i*h)//M)
                count["beta"] += len(B)
            if primitive:
                lam = primitive**(M//r)
                B = base(0,lam,None,True)
                G = shifted(0,lam,None,True)
                assert any(B.values())
                assert all(G[k] == v*lam**(-x) for k,v in B.items())
                count["log"] += len(B)
    alg = ("d="+str(lam_order)) if lam0 else ("D="+str(order(vr/mu0**r,M//r)))
    print(f"q={p**d:3} #E={len(points):3} M={M:3} r={r:3} h={h} {alg:5} "
          f"D tested={sorted(samples_by_D)} {dict(count)}")
    return count, alg


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions are required")
    total = Counter()
    branches = set()
    for params in [
        (2,5,(0,0,1,0,0),11,11),
        (2,6,(1,0,0,0,1),7,7),
        (3,3,(0,-1,0,0,-1),19,19),
        (3,5,(0,-1,0,0,-1),11,11),
        (3,5,(0,-1,0,0,-1),121,11),
        (3,5,(0,-1,0,0,-1),121,11,18),
        (19,1,(0,0,0,2,12),9,3),
        (29,1,(0,0,0,1,7),35,35),
        (29,1,(0,0,0,1,7),35,7),
        (43,1,(0,0,0,1,12),35,5,2),
        (101,1,(0,0,0,1,2),5,5),
        (101,1,(0,0,0,1,2),25,5),
        (101,1,(0,0,0,1,2),25,25),
        (197,1,(0,0,0,1,27),7,7),
        (211,1,(0,0,0,1,9),35,35),
    ]:
        result, branch = one_case(*params)
        total.update(result)
        branches.add(branch)
    print("OK",dict(total),"branches",sorted(branches))

