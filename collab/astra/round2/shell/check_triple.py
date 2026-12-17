"""Finite exact checks for triple.md, Python 3.10+ standard library.

Formal Fourier identities are checked in prime fields containing all required
roots of unity. Conjugation is implemented by negating exponents before
reduction. Counts, collision inequalities, shifts, and integral normalizations
are ordinary integer or rational checks. No asymptotic inference from samples.
"""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import gcd, isqrt, lcm, prod


@cache
def fac(n):
    out = {}
    for i in range(2, isqrt(n)+1):
        while n % i == 0:
            n //= i
            out[i] = out.get(i,0) + 1
    if n > 1:
        out[n] = 1
    return out


@cache
def ph(n):
    return prod((p-1)*p**(a-1) for p,a in fac(n).items())


@cache
def mu(n):
    return prod(-1 if e==1 else 0 for e in fac(n).values())


def jac(u,q):
    v = 1
    for p,e in fac(q).items():
        z = pow(u,(p-1)//2,p)
        v *= (-1 if z==p-1 else z)**e
    return v


def ram(q,x):
    h = q//gcd(q,x)
    return mu(h)*ph(q)//ph(h)


@cache
def roots(order):
    p = 1+order
    while fac(p)!={p:1}:
        p += order
    a = next(a for a in range(2,p) if all(pow(a,(p-1)//f,p)!=1 for f in fac(p-1)))
    w = pow(a,(p-1)//order,p)
    vals = [pow(w,i,p) for i in range(order)]
    assert len(set(vals))==order and pow(w,order,p)==1
    return p,vals


def primitive_log(q):
    if q==1:
        return {0:0},1
    if q%2:
        m = ph(q)
        g = next(g for g in range(1,q) if gcd(g,q)==1 and
                 len({pow(g,t,q) for t in range(m)})==m)
        return {pow(g,j,q):j for j in range(m)},m
    assert q>=8 and q & (q-1)==0
    m = q//4
    return {(s*pow(5,j,q))%q:(j+(m//2)*(s<0))%m
            for s in (-1,1) for j in range(m)},m


def local_moments():
    tested = zero = collision = 0
    for q in (3,5,7,9,11,13,25,27,49,8,16,32,64):
        prime,level = next(iter(fac(q).items()))
        logs,m = primitive_log(q)
        L = lcm(q,m)
        p,rt = roots(L)
        v = lambda a: rt[a*(L//q)%L]
        chi = lambda a: rt[logs[a%q]*(L//m)] if gcd(a,q)==1 else 0
        for d in (prime**e for e in range(1,level+1)):
            g = q//d
            pairs = Counter(x*(x+g)%d for x in range(d) if gcd(x*(x+g),d)==1)
            assert sum(t*t for t in pairs.values())<=2*d*(fac(d)[prime]+1)
            collision += 1
        for K in range(min(q,7)):
            z = {a:chi(a)*v(K*pow(a,-1,q))%p for a in logs}
            zs = {a:pow(x,-1,p) for a,x in z.items()}
            # Two independent Fourier summations for the fourth moment.
            lhs = sum((sum(x*v(a*u) for a,x in z.items())*
                       sum(x*v(-a*u) for a,x in zs.items()))**2 for u in range(q))%p
            rs = []
            for h in range(q):
                R = sum(z[a]*zs.get((a+h)%q,0) for a in z)%p
                rs.append(R)
                if h:
                    g = gcd(h,q)
                    d = q//g
                    hi = pow(h//g,-1,d)
                    t = 0
                    for a in range(d):
                        if gcd(a*(a+g),d)>1:
                            continue
                        t += chi(a*pow(a+g,-1,q))*v(
                            g*K*hi*pow(a*(a+g),-1,d))
                    assert R==g*t%p
                    if level>=2 and K%prime==0:
                        assert R==(0 if d>=prime*prime else -g%p)
                        zero += 1
                tested += 1
            rhs = q*sum(rs[h]*rs[-h] for h in range(q))%p
            assert lhs==rhs
    print("local autocorrelations",tested,"nonunit phases",zero,
          "prime-power collision bounds",collision)


def regroup():
    count = 0
    for r,D,Q in ((1,3,10),(3,2,17),(4,5,19),(5,6,21),(9,10,26),(16,17,35)):
        if r==4:
            logs,m = {1:0,3:1},2
        else:
            logs,m = primitive_log(r)
        ss = [s for s in range(1,Q//r+1) if D<r*s<=Q and gcd(r,s)==1 and mu(s)]
        T = lcm(r,m,*(r*s for s in ss))
        p,rt = roots(T)
        chi = lambda x: rt[logs[x%r]*(T//m)] if x%r in logs else 0
        exp = lambda x,y: rt[x*(T//y)%T]
        for b in (0,1):
            for u in range(1,10):
                # Sum actual nonzero local modes of all periods first.
                coeff = Counter()
                for s in ss:
                    f = [chi(u-(2*z+b)**2)*ram(s,u-(2*z+b)**2)*mu(s)*
                         pow(ph(s),-1,p)%p for z in range(r*s)]
                    for k in range(r*s):
                        coeff[F(k,r*s)] += pow(r*s,-1,p)*sum(
                            x*exp(-k*j,r*s) for j,x in enumerate(f))
                predicted = {}
                for d in sorted({d for s in ss for d in range(1,s+1) if s%d==0}):
                    tail = 0
                    for s in ss:
                        if s%d:
                            continue
                        e = s//d
                        J = jac(u,e if e%2 else e//2)
                        if e%2==0 and (u-b)%2:
                            J = -J
                        tail += mu(e)*J*pow(ph(e),-1,p)
                    for k in range(r):
                        c = sum(chi(u-(2*z+b)**2)*exp(-k*z,r) for z in range(r))
                        c *= pow(r,-1,p)
                        for a in range(d):
                            if gcd(a,d)!=1:
                                continue
                            v = sum(ram(d,u-(2*z+b)**2)*exp(-a*z,d) for z in range(d))
                            key = (F(k,r)+F(a,d))%1
                            assert key not in predicted
                            predicted[key] = (c*v*mu(d)*tail*pow(d*ph(d),-1,p))%p
                assert predicted == {f:x%p for f,x in coeff.items()}
                count += len(predicted)
    print("regrouped Fourier coefficients",count)


def phase_tests():
    cells = moments = 0
    for h in (1,2,3):
        i,j = 8,8+h
        q = 8*h
        for b in (0,1):
            c = 4*b*h-4*(j*j-i*i)
            for r in (1,2,3,5,7):
                # Signals of zero sum on every residue class mod qr.
                period = q*r
                g = [((i*i+3*i+7)%11)-5 for i in range(period)]
                f = g+[-z for z in g]
                z = [0]*r
                for s,x in enumerate(f):
                    for t in range((s+c)%q,len(f),q):
                        y = (t-s-c)//q
                        u = s+(2*(y-i)+b)**2
                        assert t==u-(2*(y-j)+b)**2
                        z[u%r] += x*f[t]
                assert z==[0]*r
                cells += 1
    for r in (1,2,3,5,6,8,9,12,25):
        for h in (2,7,13,31):
            w = [((a+1)**3-4*a)%17-8 for a in range(h)]
            c = Counter()
            for a,x in enumerate(w):
                c[a%r]+=x
            lhs = r*sum(x*x for x in c.values())
            assert lhs<=r*((h+r-1)//r)*sum(x*x for x in w)
            moments+=1
    print("residue-wise major arc cancellation",cells,"frequency energy",moments)


def roots_and_triples():
    local = triples = 0
    for d in range(2,220):
        vals = Counter((z*z)%d for z in range(d))
        for a in range(d):
            assert vals[a]**2 <= 4**(len(fac(d))+2)*d
            local += 1
    for x in range(1024,3072):
        r = isqrt(x)
        a = r-(r%2)-2
        u = [x-(a-2*j)**2 for j in range(8)]
        for s,t,l in combinations(range(8),3):
            c = (t-l,l-s,s-t)
            assert all(c)
            assert sum(d*(u[j]+4*j*j) for d,j in zip(c,(s,t,l)))==0
            assert a==s+t+(u[t]-u[s])//(4*(t-s))
            triples += 1
    print("square congruence counts",local,"three projections",triples)


if __name__=="__main__":
    assert __debug__
    local_moments()
    regroup()
    phase_tests()
    roots_and_triples()
    print("PASS")

