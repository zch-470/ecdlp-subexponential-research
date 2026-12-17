"""Finite tests for one_reciprocal.md. Python 3, no dependencies."""
from itertools import product
from math import lcm, prod
from random import Random


def check_partitions():
    # Split one current coset into its full set of children in one
    # primary direction. Model inseparable children as repeated weights.
    rng = Random(4131)
    count = 0
    for p, d in [(2,0), (2,1), (3,0), (3,1), (5,0), (5,1)]:
        for _ in range(40):
            leaves = [(1, ())]
            for _ in range(8):
                j = rng.randrange(len(leaves))
                k, path = leaves.pop(j)
                ell = rng.choice((2,3,5))
                b = ell ** (d if ell == p else 2)
                for child in range(ell**2):
                    leaves.append((k*ell, path + ((ell,child%b),)))
            K = lcm(*(k for k,_ in leaves))
            assert sum((K//k)**2 for k,_ in leaves) == K*K
            for ell in (2,3,5):
                v = max(sum(a==ell for a,_ in path) for _,path in leaves)
                assert len(leaves) >= 1 + (ell**2-1)*v
            for _ in range(10):
                x = {ell:[rng.randrange(ell**(d if ell == p else 2))
                          for _ in range(8)] for ell in (2,3,5)}
                total = 0
                for k,path in leaves:
                    depth = {2:0,3:0,5:0}
                    for a,b in path:
                        if x[a][depth[a]] != b:
                            break
                        depth[a] += 1
                    else:
                        total += p ** ((2-d)*(8-depth[p]))
                assert total == p ** ((2-d)*8)
                count += 1
    print("weighted partition points", count)


class Field:
    def __init__(self, p, m):
        self.p, self.m, self.q = p, m, p**m
        self.dig = [[(i//p**j)%p for j in range(m)] for i in range(self.q)]
        self.e = [p**j for j in range(m)]
        # Obtain a primitive monic modulus and log table by exact enumeration.
        for c in range(1,self.q):
            if c%p == 0:
                continue
            f = self.dig[c]
            x, powers, seen = 1, [], set()
            for _ in range(self.q-1):
                if not x or x in seen:
                    break
                powers.append(x)
                seen.add(x)
                a = self.dig[x]
                x = sum((((a[j-1] if j else 0)-a[-1]*f[j])%p)*self.e[j]
                        for j in range(m))
            if x==1 and len(seen)==self.q-1:
                break
        else:
            raise AssertionError("no primitive modulus")
        self.log = {a:i for i,a in enumerate(powers)}
        self.exp = powers + powers
        self.neg = [sum(((-x)%p)*y for x,y in zip(v,self.e)) for v in self.dig]

    def add(self,*items):
        return sum((sum(v)%self.p)*e for v,e in
                   zip(zip(*(self.dig[x] for x in items)),self.e))

    def mul(self,x,y):
        return self.exp[self.log[x]+self.log[y]] if x and y else 0

    def div(self,x,y):
        assert y
        return self.exp[(self.log[x]-self.log[y])%(self.q-1)] if x else 0


def check_field(p,m,M,b):
    # y^2+a3*y=x^3+a4*x, supersingular in these tests.
    f = Field(p,m)
    a3, a4 = (1,0) if p==2 else (0,p-1 if p==3 else 1)
    add, mul, neg, div = f.add, f.mul, f.neg, f.div
    sub = lambda x,y: add(x,neg[y])
    by_rhs = {}
    for y in range(f.q):
        by_rhs.setdefault(mul(y,add(y,a3)),[]).append(y)
    points = [None] + [(x,y) for x in range(f.q)
                       for y in by_rhs.get(mul(x,add(mul(x,x),a4)),[])]

    def plus(P,Q):
        if P is None or Q is None:
            return Q if P is None else P
        x,y = P
        u,v = Q
        if x==u:
            if add(y,v,a3)==0:
                return None
            assert P==Q
            slope = div(add(mul(3%p,mul(x,x)),a4), add(y,y,a3))
        else:
            slope = div(sub(y,v), sub(x,u))
        x3 = add(mul(slope,slope),neg[x],neg[u])
        return (x3, add(mul(slope,sub(x,x3)),neg[y],neg[a3]))

    def times(k,P):
        R = None
        while k:
            if k&1:
                R = plus(R,P)
            k //= 2
            if k:
                P = plus(P,P)
        return R

    H = [P for P in points if times(M,P) is None]
    assert len(H) == M*M
    T = next(P for P in points if times(M,times(b,P)) is not None)
    A = times(b,T)
    fiber = [P for P in points if times(b,P)==A]
    assert len(fiber)==(1 if b==p else b*b)
    anchors = fiber * (b*b//len(fiber))
    checked = 0
    for Y in H[1:6]:
        def ratio(X, anchors):
            z = 1
            for t in anchors:
                z = mul(z, sub(Y[0],plus(X,t)[0]))
            return div(z,sub(times(b,Y)[0],plus(times(b,X),A)[0]))
        values = {ratio(X,anchors) for X in H}
        assert len(values)==1 and 0 not in values
        wrong = anchors[:-1]+[plus(T,H[2])]
        assert len({ratio(X,wrong) for X in H})>1
        checked += len(H)
    print(f"GF({f.q}), M={M}, [b]=[{b}], geometric fiber={len(fiber)}, "
          f"centered checks={checked}")


if __name__=="__main__":
    check_partitions()
    for params in [(2,10,11,2),(3,6,7,3),(43,2,11,2)]:
        check_field(*params)

