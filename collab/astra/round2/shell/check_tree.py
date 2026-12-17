"""Exact finite checks for tree.md, Python 3.10+ standard library.

These are deterministic algebraic audits on small integer or modular inputs.
They do not check analytic cancellation in the asymptotic regimes.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, prod


def alternating_difference(f, vectors, x=0, y=0):
    r = 0
    for take in product((0,1),repeat=len(vectors)):
        z = x+sum(a*t for (a,_),t in zip(vectors,take))
        u = y+sum(b*t for (_,b),t in zip(vectors,take))
        r += (-1)**(len(vectors)-sum(take))*f(z,u)
    return r


def phase():
    det = degrees = 0
    for shifts in combinations(range(7),3):
        slopes = [4*t for t in shifts]
        weights = [F(1,prod(s-t for t in slopes if s!=t)) for s in slopes]
        for x in range(-3,4):
            for y in range(-3,4):
                z = [y+s*x for s in slopes]
                # a^2 via Vandermonde second divided difference, plus u.
                r = sum(xi*xi*w for xi,w in zip(z,weights))
                y_recovered = F(slopes[1]*z[0]-slopes[0]*z[1],slopes[1]-slopes[0])
                assert r+y_recovered == x*x+y
                det += 1
        for hs in product((-3,-1,1,2),repeat=3):
            vectors = [(h,-s*h) for h,s in zip(hs,slopes)]
            f = lambda a,u: 7*(a*a+u)**2 - 13*(a*a+u) + 3*a
            c = alternating_difference(f,vectors,0,1)
            for x,y in ((0,-4),(1,0),(2,5)):
                assert alternating_difference(f,vectors,x,y)==c+24*7*prod(hs)*x
            degrees += 1
    for q,s,t,x,y in product((8,16,24),(-1,1),(2,5),(-1,0,1),(3,4)):
        def f(a,b):
            m = 123+q*a+(t+2*s*(b-a))**2
            return 3*m*m+5*m
        def box(z):
            return f(z,z)-f(x,z)-f(z,y)+f(x,y)
        diff = [box(i) for i in range(5)]
        for _ in range(4):
            diff = [b-a for a,b in zip(diff,diff[1:])]
        assert diff[0] == -32*3*24
    print("Vandermonde reconstruction",det,"three directional differences",degrees,
          "box fourth differences",72)


def periodic_transport():
    cases = 0
    for q in range(1,31):
        for s,b in ((1,0),(2,0),(2,1)):
            # Complementary coordinate u ensures bijectivity at every modulus.
            counts = Counter((((s*z+b)**2+u)%q,z) for z,u in product(range(q),repeat=2))
            assert len(counts)==q*q and min(counts.values())==1
            for length in (1,3,4,7):
                left = F(1001,2)
                right = left+length
                center = (left+right)/2
                # Weight in (4) is exact for full unweighted continuous cells
                # when the midpoint is used for the quadratic change of variable.
                image = (s*right+b)**2-(s*left+b)**2
                assert image/(2*s*(s*center+b))==length
                cases += 1
    print("residue transports and cell masses",cases)


def omega(q):
    r = 0
    for p in range(2,q+1):
        if q%p==0:
            r += 1
            while q%p==0:
                q //= p
    return r


def fibers():
    total = surviving = singular = 0
    for q in (3,4,5,7,8,9,11,12,15,16,18,25,27,32,45,49):
        for a,b,c in ((0,1,2),(1,4,8),(0,6,5),(1,7,4)):
            kernel = gcd(q,4*(a-b))
            singular += kernel>1
            for j in (1,3):
                counter = Counter()
                ww = [w for w in range(q) if gcd(q,w-2*c)<=j]
                for x,z in product(range(q),repeat=2):
                    f,g = (x-(z-2*a)**2)%q,(x-(z-2*b)**2)%q
                    for w in ww:
                        h = (x-(w-2*c)**2)%q
                        counter[f,g,h]+=1
                assert sum(counter.values())==q*q*len(ww)
                assert max(counter.values())<=kernel*4**omega(q)*j
                total+=q**3
                surviving += sum(counter.values())
    print("single-node inputs",total,"masked",surviving,
          "nonunit slope choices",singular)


def mask(x,q):
    return int(gcd(x-4,q)==1)


def consume(x,z,w,q):
    return ((x-z*z)%q,(x-(z-2)**2)%q,(x-(w-4)**2)%q)


def tree_moment(q):
    # Unnormalized exact period sums. Compare actual second moment with the
    # independent two-variable upper bound at both internal levels.
    leaf = [[(x*x + 2*j*x + j + 3)%7+1 for x in range(q)] for j in range(9)]
    def merge(fs):
        values,upper = [],[]
        for x in range(q):
            s = sum(mask(z,q)*prod(f[a] for f,a in zip(fs,consume(x,z,z,q)))
                    for z in range(q))
            z = sum(fs[0][a]**2 * fs[1][b]**2 for a,b,_ in
                    (consume(x,u,0,q) for u in range(q)))
            w = sum(mask(v,q)*fs[2][consume(x,0,v,q)[2]]**2 for v in range(q))
            assert s*s <= z*w
            values.append(s)
            upper.append(z*w)
        return values,upper
    levels = [merge(leaf[3*i:3*i+3]) for i in range(3)]
    top, tms = merge([a for a,_ in levels])
    expanded = 0
    for m,z,w in product(range(q),repeat=3):
        if mask(w,q):
            expanded += prod(levels[i][1][x] for i,x in enumerate(consume(m,z,w,q)))
    assert sum(x*x for x in top)<=sum(tms)<=expanded
    # Three branch coordinates, four parent nodes, nine independent variables.
    quotient = (gcd(4,q)*4**omega(q))**4
    assert expanded <= quotient*prod(sum(x*x for x in f) for f in leaf)
    return expanded


def full_tree():
    for q in (3,4,5,7,8,9,15):
        tree_moment(q)
    # Explicit two-level fiber enumeration at q=3 (3^9 tuples).
    q = 3
    out = Counter()
    for state in product(range(q),repeat=9):
        if not all(mask(state[i],q) for i in (2,4,6,8)):
            continue
        root = consume(*state[:3],q)
        values = tuple(v for i,u in enumerate(root)
                       for v in consume(u,*state[3+2*i:5+2*i],q))
        out[values] += 1
    assert sum(out.values()) == 3**5*2**4 and max(out.values()) <= 2**4
    print("depth-two ternary energies",7,"explicit fibers",len(out),
          "largest fiber",max(out.values()))


def singleton():
    count = 0
    for p in (3,5,7,11,13,17,19):
        chi = {x:(0 if not x else 1 if pow(x,(p-1)//2,p)==1 else -1)
               for x in range(p)}
        for z,w in product(range(p),repeat=2):
            for a,b in product((0,2,4),repeat=2):
                assert sum(chi[(m-(z-a)**2-(w-b)**2)%p] for m in range(p))==0
                count += 1
    print("outer-prime singleton cancellations",count)


if __name__ == "__main__":
    assert __debug__
    phase()
    periodic_transport()
    fibers()
    full_tree()
    singleton()
    print("PASS")

