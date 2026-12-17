"""Finite checks of the subfield decompositions. Run with python -B."""
from collections import Counter
from functools import lru_cache
from math import gcd, lcm, isqrt

from check_lang import K, Curve


def divisors(n):
    return [d for d in range(1,n+1) if n%d == 0]


def polydiv(A,B):
    A = A[:]
    q = [0]*(len(A)-len(B)+1)
    assert B[-1] == 1
    for j in reversed(range(len(q))):
        q[j] = A[j+len(B)-1]
        for k,c in enumerate(B):
            A[j+k] -= q[j]*c
    assert not any(A)
    return q


@lru_cache(None)
def phi(n):
    result = [-1]+[0]*(n-1)+[1]
    for d in divisors(n)[:-1]:
        result = polydiv(result,phi(d))
    return result


def norm(F,t,r):
    # F(alpha)=a+b*alpha in Z[X]/(X^2-t X+r)
    a = b = 0
    for c in reversed(F):
        a,b = c-r*b,a+t*b
    return a*a + t*a*b + r*b*b


def combine(A,B):
    a,r = A
    b,s = B
    g = gcd(r,s)
    if (a-b)%g:
        return None
    t = ((b-a)//g)*pow(r//g,-1,s//g) % (s//g)
    return a+r*t,lcm(r,s)


def verify(p,d,m,chi):
    for method in (Curve.neg, Curve.add, Curve.m):
        method.cache_clear()
    r, q = p**d,p**(d*m)
    K.reset(p,d*m)
    base = [x for x in K.lst[1:] if x**r == x]
    outside = [x for x in K.lst if x**r != x]
    if p == 2:
        def trace(x,j):
            return sum(x**(2**i) for i in range(j))
        v = next(x for x in outside if trace(x,d*m)==int(chi<0))
        tau = trace(v,d)
        a6 = base[-1]
        e = Curve((1,v,0,0,a6),q)
        def step(P):
            if P is None: return None
            x,y = P
            return x**r,y**r+tau*x**r
    else:
        v = next(x for x in outside if x**((q-1)//2) == K.lst[chi%p])
        if p==3:
            e = Curve((0,v,0,0,base[-1]*v**3),q)
        else:
            b = next(x for x in base if 4+27*x*x)
            e = Curve((0,0,0,v**2,b*v**3),q)
        def step(P):
            if P is None: return None
            x,y = P
            return v**(1-r)*x**r,v**(3*(1-r)//2)*y**r
    pts = list(e.points())
    group = set(pts)
    N = len(group)
    F = {P:step(P) for P in pts}
    assert set(F.values()) == group
    def mul(c,P):
        if c < 0: return mul(-c,e.neg(P))
        Q = None
        while c:
            if c%2: Q = e.add(Q,P)
            c,P = c//2,e.add(P,P)
        return Q
    def ev(H,P):
        Q = None
        for c in reversed(H):
            Q = e.add(F[Q],mul(c,P))
        return Q
    assert all(ev([-chi]+[0]*(m-1)+[1],P) is None for P in pts)
    cyclo = divisors(m) if chi==1 else [i for i in divisors(2*m) if m%i != 0]
    cofactors = [polydiv([-chi]+[0]*(m-1)+[1],phi(i)) for i in cyclo]
    t = next(t for t in range(-isqrt(4*r),isqrt(4*r)+1)
             if all(e.add(F[F[P]],mul(r,P)) == mul(t,F[P]) for P in pts)
             and norm([-chi]+[0]*(m-1)+[1],t,r) == N)
    if m == 2 and chi==1:
        assert t*t == q+1-N+2*r
    ann = [norm(phi(i),t,r) for i in cyclo]
    prod = 1
    for a in ann: prod *= a
    assert prod == N
    components = [{P:ev(H,P) for P in pts} for H in cofactors]
    for H,B,s in zip(components,ann,cyclo):
        assert all(ev(phi(s),H[P]) is None and mul(B,H[P]) is None for P in pts)
    # The bad part may be solved separately. In these tiny tests enumerate it.
    odd = N
    while (g:=gcd(odd,2*m*p)) > 1:
        odd //= g
    bad = N//odd
    projections = [{P:mul(odd,P) for P in pts}]
    projections.extend({P:mul(bad,H[P]) for P in pts} for H in components)
    totals = Counter()
    for P in pts:
        idx = {R:i for i,R in enumerate(e.cycle(P))}
        maps = [{R:i for i,R in enumerate(e.cycle(proj[P]))} for proj in projections]
        assert lcm(*(len(i) for i in maps)) == len(idx)
        for Q in pts:
            ans = (0,1)
            for table,proj in zip(maps,projections):
                target = proj[Q]
                ans = combine(ans,(table[target],len(table))) if target in table else None
                if ans is None:
                    break
            expected = (idx[Q],len(idx)) if Q in idx else None
            assert ans == expected
            totals["ok" if ans else "absent"] += 1
    print(f"p={p:2} q={q:3} r={r:2} m={m} chi={chi:+} N={N:3} t={t:+3} "
          f"ann={ann} {dict(totals)}")
    return totals


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("assertions are required")
    all_counts = Counter()
    for case in [
        (2,3,2,1),(2,3,2,-1),(2,2,3,1),(2,2,3,-1),(2,1,6,1),
        (3,2,2,1),(3,2,2,-1),(3,1,3,1),(3,1,3,-1),
        (5,1,2,1),(5,1,2,-1),(5,1,3,1),(5,1,3,-1),
        (7,1,2,1),(11,1,2,1),(19,1,2,1),
    ]:
        all_counts.update(verify(*case))
    print("OK",dict(all_counts))

