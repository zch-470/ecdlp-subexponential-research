"""Exact tests of the deterministic small-characteristic root reduction.

Finite tests use enumeration/trial irreducibles and exact sums instead of the
asymptotic irreducibility, net-sum and multiplicative-DLP algorithms.
"""
from itertools import product
import sys
from pathlib import Path
from math import gcd,prod,lcm

sys.dont_write_bytecode = True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"transfer"))
from check_probe import K, Curve, Net, basis_factory, digits
from check_subfield import divisors,phi,norm


class Field:
    """Tiny power-basis arithmetic without a table of all field elements."""
    def __init__(self,p,d):
        self.p,self.d,self.q = p,d,p**d
        for c in range(1,self.q):
            if c%p and self.check(c):
                self.f = c
                break
        else:
            raise ArithmeticError("no irreducible")
    def add(self,a,b):
        if self.p==2: return a^b
        c,p,w = 0,self.p,1
        while a or b:
            c += w*((a+b)%p)
            a,b,w = a//p,b//p,w*p
        return c
    def scale(self,a,c):
        if c==0 or not a: return 0
        if c==1: return a
        v,p,w = 0,self.p,1
        while a:
            v += w*((a*c)%p)
            a,w = a//p,w*p
        return v
    def mul(self,a,b):
        v,p = 0,self.p
        while b:
            b,c = divmod(b,p)
            if c: v = self.add(v,self.scale(a,c))
            hi,a = divmod(p*a,self.q)
            if hi: a = self.add(a,self.scale(self.f,-hi))
        return v
    def power(self,a,k):
        v = 1
        while k:
            if k%2: v = self.mul(v,a)
            a,k = self.mul(a,a),k//2
        return v
    def pgcd(self,a,b):
        while b:
            while a>=1 and len(self.vec(a)) >= len(self.vec(b)):
                u,v = self.vec(a),self.vec(b)
                c = -u[-1]*pow(v[-1],-1,self.p)
                a = self.add(a,self.scale(b*self.p**(len(u)-len(v)),c))
            a,b = b,a
        return a
    def vec(self,a):
        out = []
        while a:
            a,b = divmod(a,self.p)
            out.append(b)
        return out
    def check(self,c):
        self.f = c
        if self.d==1: return True
        x = z = self.p
        for j in range(1,self.d+1):
            z = self.power(z,self.p)
            if j <= self.d//2 and self.pgcd(self.q+c,self.add(z,self.scale(x,-1))) >= self.p:
                return False
        return x==z
    def order(self,a,bound):
        t = a
        for i in range(1,bound+1):
            if t==1: return i
            t = self.mul(t,a)
        raise ArithmeticError("bound")
    def candidates(self):
        d = 1
        while self.p**d <= (self.d-1)**2: d += 1
        if d >= self.d:
            return range(1,self.q)
        return range(self.p**d,2*self.p**d)
    def project(self,M):
        assert (self.q-1)%M==0
        for a in self.candidates():
            y = self.power(a,(self.q-1)//M)
            if y!=1:
                yield y
    def eval(self,coefs,x):
        val = 0
        for c in reversed(coefs):
            val = self.add(self.mul(val,x),c)
        return val
    def embed(self,base_deg):
        # The fixtures are small, so enumerate the base field only after
        # obtaining one field generator of the desired degree.
        q0 = self.p**base_deg
        assert K.size==q0
        if base_deg == 1: return list(range(q0))
        a = next(x for x in self.project(q0-1)
                 if all(self.power(x,self.p**b)!=x for b in divisors(base_deg)[:-1]))
        candidates = [self.eval(self.vec(v),a) for v in range(q0)]
        rhs = self.vec((K.lst[self.p]**base_deg).a)
        t = next(z for z in candidates if self.power(z,base_deg)==self.eval(rhs,z))
        mapping = [self.eval(self.vec(v),t) for v in range(q0)]
        assert len(set(mapping))==q0
        for x in K.lst:
            assert self.power(mapping[x.a],q0)==mapping[x.a]
        return mapping


def actual(p,m,k,coeff,M,r):
    for fn in (Curve.neg,Curve.m,Curve.add,Net.__call__):
        fn.cache_clear()
    K.reset(p,m)
    if coeff=="exception":
        t = next(t for t in K.lst if t**3-t==1)
        coeff=(0,0,0,-1,t*t)
    e = Curve(coeff,p**m)
    pts = list(e.points())
    P = next(P for P in pts if len(e.cycle(P))==r)
    C = e.cycle(P)
    FF = Field(p,m*k)
    assert M%r==0
    embeds = FF.embed(m)
    candidates = []
    g = 1
    for trial in FF.project(M):
        d = FF.order(trial,M)
        candidates.append((trial,d))
        g = lcm(g,d)
        if d==M: break
    assert g==M
    if not any(d==M for _,d in candidates):
        # Combine already identified orders using only gcds.
        z,d = 1,1
        for y,b in candidates:
            t = b//gcd(b,d)
            a = d
            while (v:=gcd(a,t))>1: a//=v
            j = b
            while (v:=gcd(j,t))>1: j//=v
            z = FF.mul(FF.power(z,d//a),FF.power(y,j))
            d = a*(b//j)
            assert FF.order(z,M)==d
        lam = z
    else:
        lam = next(z for z,d in candidates if d==M)
    assert FF.order(lam,M)==M
    eta = FF.power(lam,M//r)
    W = Net(e,P)
    nu = W.nu(M)
    h = 9 if p==2 else 4
    alpha = digits(M)
    def evaluate(B,eps,chi,vq):
        terms = []
        for j in range(M):
            val = nu**(-h*j*j)*chi**(-h*j)*vq**(-h)
            for a,i in zip(alpha,eps):
                val *= B(a*j,a)[i]
            terms.append(embeds[val.a])
        return FF.eval(terms,eta)
    one = K.lst[1]
    B0 = basis_factory(lambda a,b: W(a),h)
    for eps in product(range(h),repeat=len(alpha)):
        val = evaluate(B0,eps,one,one)
        if val: break
    assert val
    checked = 0
    for x in sorted({2,3,r//2,r-2}):
        Q = C[x]
        W2 = W.rank_two(Q,(max(alpha)+1)*M+5,max(alpha))
        chi = W2(M,1)/nu**M
        vq = Net(e,Q).nu(M)
        B1 = basis_factory(W2,h)
        shifted = evaluate(B1,eps,chi,vq)
        assert shifted == FF.mul(val,FF.power(eta,r-x))
        checked+=1
    print(f"q={p**m:3} #E={len(pts):3} k={k} M={M:3} r={r:3} "
          f"abs_degree={FF.d} field_size={FF.q} ratio_checks={checked}")


def layered():
    hits = repeat = blocks = mixed = 0
    for q in (2,3,5,7,8,9,11,13,16,17,25,27,29,31,32,43,49,64,101,121,125,139):
        for M in range(2,201):
            if gcd(M,q)>1: continue
            for bound in (1,2,3,6,12):
                z = M
                B = []
                support = set()
                for k in range(1,bound+1):
                    while (v:=gcd(z,q**k-1))>1:
                        B.append((k,v))
                        z //= v
                        blocks += 1
                        if k in support: repeat += 1
                        support.add(k)
                assert all(gcd(z,q**k-1)==1 for k in range(1,bound+1))
                assert prod(v for k,v in B)*z==M and gcd(M//z,z)==1
                lcm_k = lcm(*support) if support else 1
                mixed += lcm_k>bound and (q**lcm_k-1)%(M//z)==0
                hits+=1
    assert repeat and mixed
    print(f"gcd profiles={hits} blocks={blocks} repeated={repeat} noncommon_k={mixed}")


def powers():
    checks = 0
    for p in (2,3,5,7,11,13,17,19,101):
        for m in range(1,90):
            q = p**m
            assert (q**2-1)%(q+1)==0
            if m%2==0:
                s = p**(m//2)
                for sign in (1,-1):
                    assert (q-1)%(s+sign)==0
                    assert (q**3-1)%(q+1+sign*s)==0
                checks += 4
            elif p in (2,3):
                h = m
                if p==3:
                    while h%3==0: h//=3
                R = p**(m//h)
                for sign in (1,-1):
                    t0 = sign*p**((m//h+1)//2)
                    N = prod(norm(phi(j),t0,R) for j in divisors(h))
                    assert abs(q+1-N)==p**((m+1)//2)
                    assert (q**(4 if p==2 else 6)-1)%N==0
                    checks += 1
    print("small-characteristic trace and extension identities",checks)


if __name__=="__main__":
    if not __debug__: raise SystemExit("assertions are required")
    layered()
    powers()
    for case in [
        (2,5,2,(0,0,1,0,0),11,11),
        (3,3,6,"exception",37,37),
        (3,5,1,(0,-1,0,0,-1),121,11),
        (19,1,2,(0,0,0,1,0),5,5),
        (29,1,2,(0,0,0,1,7),35,35),
        (139,1,2,(0,0,0,1,0),35,35),
    ]:
        actual(*case)
    print("PASS")

