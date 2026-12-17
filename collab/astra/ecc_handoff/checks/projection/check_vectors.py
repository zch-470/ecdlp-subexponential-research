"""Small-field checks for the two-dimensional additive counting lemmas."""
from fractions import Fraction as F
from itertools import combinations, product
from collections import Counter


def check_field(p):
    def neg(x):
        return (-x[0] % p, -x[1] % p)

    def plus(x, y):
        return ((x[0]+y[0]) % p, (x[1]+y[1]) % p)

    def minus(x, y):
        return plus(x, neg(y))

    def cls(x):
        return min(x, neg(x))

    def norm(x):
        return x[0]*x[1] % p

    def target(x):
        return norm(x) == 1

    vs = tuple(product(range(p), repeat=2))
    cs = [x for x in vs if x < neg(x)]
    hc = {x for x in cs if target(x)}
    halves = {x for x in cs if target(plus(x,x))}
    assert len(hc) == len(halves) == (p-1)//2
    for w in vs[1:]:
        chords = [(x,minus(x,w)) for x in vs if target(x) and target(minus(x,w))]
        assert len(chords) <= 2
        if len(chords) == 2:
            x,y = chords[0]
            assert chords[1] == (neg(y),neg(x))
    triples = set()
    def colors(x,y):
        return {cls(z) for z in (plus(x,y),minus(x,y)) if target(z)}
    for x,y in combinations(hc,2):
        for z in colors(x,y):
            triple = frozenset((x,y,z))
            assert len(triple)==3
            triples.add(triple)
    assert len(triples) == ((p-1)//6 if p%3==1 else 0)
    assert all(not (a & b) for a,b in combinations(triples,2))
    partners = Counter()
    half_neighbours = Counter()
    for x,y in combinations(cs,2):
        covered = colors(x,y)
        if not covered:
            continue
        if x in halves:
            half_neighbours[y]+=1
            assert y not in halves
        if y in halves:
            half_neighbours[x]+=1
        if len(covered)==2:
            partners[x]+=1
            partners[y]+=1
            assert (norm(x)+norm(y))%p==1
            for a in halves.intersection((x,y)):
                assert frozenset(covered | {cls(plus(a,a))}) in triples
    assert max(partners.values(),default=0)<=1
    assert max(half_neighbours.values(),default=0)<=2
    # All possible double intersections for two distinct signed rows.
    for x,x2 in combinations(vs,2):
        columns = [y for y in vs if target(minus(x,y)) and target(minus(x2,y))]
        assert len(columns)<=2
        if len(columns)==2:
            y,z=columns
            assert z==minus(plus(x,x2),y)
            assert minus(x,y)==neg(minus(x2,z))
            assert (x2==neg(x)) == (z==neg(y))
    return len(triples),sum(partners.values())//2


def bounds():
    D=F(17,6)
    coeff2=F(8,9)*((D+1)**2-F(1,6))/D**2
    assert coeff2 == F(4*1046,51**2)>F(1268,1000)**2
    assert coeff2 > F(11,7)
    for s in range(1,25):
        z=F(s-1,s+1)
        for a in range(1,25):
            for b in range(a+1):
                zz=F(b,a)
                assert min(s-1,(s+1)*zz)+1-zz/2 <= s-z/2
    print("separate two-slot model comparison (not P13) verified")


if __name__=='__main__':
    for p in [5,7,11,13,17,19]:
        print(p,check_field(p))
    bounds()
