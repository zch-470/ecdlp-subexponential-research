"""Independent review of the arithmetic in Neon Track 4B, Python 3.10+.

Only Astra's small-field helpers are loaded. The optional --compare-neon
flag additionally runs the three counterexamples against the audited source
after a digest check. No output files or caches are produced by this script.
"""
import sys
from pathlib import Path
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod
from collections import Counter

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"transfer"))
from check_lang import K, Curve
from check_probe import Net, order
from check_subfield import phi, divisors, norm


def field(p,d):
    for fn in (Curve.neg,Curve.m,Curve.add,Net.__call__):
        fn.cache_clear()
    K.reset(p,d)


def jet(e,P,r,mu):
    """Compare the old drift with the correction from the long-model chord."""
    W = Net(e,P)
    a1 = e.a1
    C = e.cycle(P)
    assert len(C) == r and W.nu(r) == mu**r
    raw = [K.zero,K.zero]
    for i in range(1,r-1):
        raw.append(raw[-1]-e.m(P,C[i]))
    f = [W(i)*mu**(-i*i) for i in range(r)]
    assert sum(f) == K.zero
    new = [raw[i]-i*(raw[-1]+a1)/r for i in range(r)]
    assert all(new[i]+new[r-i] == -a1 for i in range(1,r))
    old = [raw[i]-i*raw[-1]/r for i in range(r)]
    return (1+sum(v*w for v,w in zip(old,f)), 1+sum(v*w for v,w in zip(new,f)),
            tuple(W(i) for i in range(-r,2*r+1)))


def jet_counterexample():
    field(101,1)
    wr = []
    for a1,a2,y,old in [(0,76,100,82),(1,0,37,7),(59,39,19,0)]:
        e = Curve((a1,a2,0,0,1),101)
        P = (K.lst[25],K.lst[y])
        x,z = P
        assert z**2+a1*x*z == x**3+a2*x**2+1
        assert z+a1*x/2 == 100 and (a1*a1+4*a2)%101 == 1
        bad,good,ws = jet(e,P,13,K.lst[62])
        assert bad == old and good == 82
        wr.append(ws)
    assert len(set(wr)) == 1
    field(2,5)
    assert K.lst[2]**5 == 5  # X^5 + X^2 + 1
    e = Curve((1,0,0,0,K.lst[3]),32)
    P = (K.lst[13],K.lst[18])
    assert P in set(e.points())
    bad,good,_ = jet(e,P,7,K.lst[26])
    assert (bad,good) == (1,23)
    print("first jets: F101 old=82,7,0 corrected=82 for all three; F32 old=1 corrected=23")


def compare_neon():
    import hashlib,runpy
    path = ROOT.parent/"neon"/"track4_subfield"/"verify_track4_subfield.py"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == "91aa6748e65d638a65b1c65ecf72d25fa95ac7e5749ed13da77a87b440188cbf"
    ns = runpy.run_path(str(path))
    F = ns["Fq"](101,[0,1])
    for a1,a2,y,old in [(0,76,100,82),(1,0,37,7),(59,39,19,0)]:
        e = ns["EllipticCurve"](F,(a1,a2,0,0,1))
        P = (F.elem(25),F.elem(y))
        assert e.on_curve(P)
        assert ns["dual_net_eval"](e,P,13,F.elem(62))[0] == F.elem(old)
    F = ns["Fq"](2,[1,0,1,0,0,1])
    e = ns["EllipticCurve"](F,(1,0,0,0,F.from_idx(3)))
    P = (F.from_idx(13),F.from_idx(18))
    assert ns["dual_net_eval"](e,P,7,F.from_idx(26))[0] == F.one
    print("audited source reproduces the F101 and F32 old values")


def false_descent():
    field(3,1)
    traces = {4-len(list(Curve((0,0,0,a,b),3).points())) for a,b in product([1,2],range(3))}
    assert traces == {-3,0,3}
    assert {t**3-9*t for t in traces} == {0}
    field(3,3)
    t = next(z for z in K.lst if z**3-z==1)
    sizes = []
    for sign in (1,-1):
        beta = sign*t**2
        assert (beta+beta**3+beta**9) != 0
        e = Curve((0,0,0,-1,beta),27)
        sizes.append(len(list(e.points())))
    assert sizes == [37,19]
    print("F27: all F3 j=0 traces after extension are 0, actual traces -9 and 9")


def factors(a):
    x = 2
    while x*x<=a:
        if a%x == 0:
            power = 1
            while a%x == 0:
                power *= x
                a //= x
            yield x,power
        x += 1
    if a>1:
        yield a,a


def criterion():
    # Instead of evaluating large orbit determinants, force their prime-power
    # divisors locally by the two distinct cyclotomic roots in Z/l^e.
    def trim(u,m):
        while (g:=gcd(u,m))>1:
            u//=g
        return u
    counts = Counter()
    for m,sg,r in product(range(2,19), (1,-1), (2,3,5,7,8,13,17,23,29,53,128,131)):
        levels = divisors(m) if sg == 1 else [d for d in divisors(2*m) if m%d]
        q = r**m
        for t in range(-isqrt(4*r),isqrt(4*r)+1):
            AB = {}
            for k in levels:
                a = b = 0
                for c in reversed(phi(k)):
                    a,b = t*a+b,c-r*a
                AB[k] = (a,b)
            ns = {k:r*a*a+t*a*b+b*b for k,(a,b) in AB.items()}
            assert prod(ns.values()) == norm([-sg]+[0]*(m-1)+[1],t,r)
            for k,j in combinations(levels,2):
                common = trim(gcd(ns[k],ns[j]),6*m*r)
                counts["pair"] += 1
                if not t and ((2*k==j and k%2) or (2*j==k and j%2)):
                    assert sg == 1
                    assert ns[k] == ns[j] == sum(x*r**i for i,x in enumerate(phi(max(k,j))))
                    assert gcd(common,(q-1)//common) == 1
                    counts["opposite"] += 1
                    continue
                if common == 1:
                    continue
                for l,le in factors(common):
                    uv = []
                    for u in (k,j):
                        a,b = AB[u]
                        z = -b*pow(a,-1,le)%le
                        assert (z*z-t*z+r)%le == 0
                        assert pow(z,u,le)==1 and all(pow(z,d,l)!=1 for d in divisors(u)[:-1])
                        uv.append(z)
                    assert (sum(uv)-t)%le == 0 and (uv[0]-uv[1])%l
                    counts["local"] += 1
                    counts["higher"] += le>l
            # Verify the Hall split, using the actual gcd to remove all shared
            # primes. Extra removals by orbit values only restrict the test.
            for k in levels:
                C = trim(ns[k],6*m*r*prod(ns[j] for j in levels if j!=k))
                for d in divisors(m):
                    D = sum(x*r**i for i,x in enumerate(phi(d)))
                    u = C//trim(C,D)
                    if u==1: continue
                    C //= u
                    b1 = gcd(u,D)
                    b2 = gcd(u//b1,D)
                    assert b2*b2<=u
                    V = trim(u,b2)
                    assert D%V==0
                    B = D//trim(D,V)
                    assert B%V==0 and (q-1)%B==0
                    assert gcd(B,(q-1)//B)==1
                    assert gcd(V,prod(ns.values())//V)==1
                    counts["hall"] += 1
                    counts["peel"] += b2>1
                    counts["saturate"] += B>V
                assert gcd(C,q-1) == 1
    assert min(counts.values())>0
    print("local powers and Hall saturation",dict(counts))


def pairing():
    # Abstract perfect pairings in two generators with unequal exponents.
    checks = Counter()
    for l in (5,7):
        for A in range(1,5):
            for B in range(A+1):
                a,b = l**A,l**B
                for c,d,e,g in product(range(3),repeat=4):
                    if (not B and not c) or (A>B and B and not c*g):
                        continue
                    if A==B and (c*g-d*e)%l==0:
                        continue
                    for i,j in product(range(A+1),range(B+1)):
                        x,y = l**i,l**j
                        r = lcm(a//gcd(x,a),b//gcd(y,b))
                        T = c*x*x+(d+e)*x*y*(a//b)+g*y*y*(a//b)
                        d0 = a//gcd(a,T)
                        assert r%d0==0
                        assert (a*b)%((r//d0)**2*d0) == 0
                        checks["bilinear"] += 1
                        checks["isotropic"] += (d0==1 and r>1)
    print("abstract perfect pairings",dict(checks))


def char2_probe():
    field(2,8)
    e = Curve((0,0,1,0,0),256)
    P = next(P for P in e.points() if len(e.cycle(P))==5)
    W = Net(e,P)
    nu = W.nu(25)
    def row(m):
        a = W(m)
        b = W(m+1)*W(m-1)
        c = W(m+2)*W(m-1)**2
        return ([a**(9-2*i)*b**i for i in range(5)] +
                [c*a**(6-2*i)*b**i for i in range(4)])
    alpha = (1,4,2,2)
    vals = [[row(i*j) for i in alpha] for j in range(25)]
    roots = [z for z in K.lst if z**5==1]
    counts = [0]*len(roots)
    for eps in product(range(9),repeat=4):
        v = [prod((t[k] for k,t in zip(eps,arr)), start=nu**(-9*j*j)) for j,arr in enumerate(vals)]
        assert v[:5]*5 == v
        for i,z in enumerate(roots):
            counts[i] += bool(sum(t*z**j for j,t in enumerate(v[:5])))
    assert len(roots)==5 and all(counts)
    print("char2 F256 period-5 probes",9**4,"coverage",counts)


def compatible():
    # p=97 and 139 both admit nonexceptional supersingular models.
    counts = Counter()
    for p in (97,139):
        ab = next((a,b) for a,b in product(range(1,9),range(1,p))
                  if (4*a**3+27*b*b)%p and sum(pow((x**3+a*x+b)%p,(p-1)//2,p)
                     == 1 for x in range(p))*2+
                     sum((x**3+a*x+b)%p==0 for x in range(p)) == p)
        field(p,2)
        A = K.lst[p]**2
        e = Curve((0,0,0,ab[0]*A**2,ab[1]*A**3),p*p)
        U = (e.a6/e.a4)**((1-p)//2)
        M = (p+1)//(2 if p==97 else 4)
        Kc = (K.size-1)//M
        L = Kc//(p-1)
        assert gcd(M,Kc)==1
        c1 = M*pow(M*M,-1,Kc)
        pts = list(e.points())
        def f(P):
            if P is None: return None
            return (P[0]**p*U**2,P[1]**p*U**3)
        for sign in (1,-1):
            root = (sign*U)**(-L*pow(Kc,-1,M))
            assert root**M == 1
            candidates = [P for P in pts if P and f(P) == (P if sign==1 else e.neg(P))]
            G = next(P for P in candidates if len(e.cycle(P))==M)
            C = e.cycle(G)
            for r in divisors(M):
                if r<5: continue
                P = C[M//r]
                cycle = e.cycle(P)
                W = Net(e,P)
                mu = W.nu(M)**c1*root
                assert mu**r == W.nu(r)
                for x in range(2,r-1):
                    Q = cycle[x]
                    mixed = W.mixed(Q,M)
                    chi = mixed[M]/W.nu(M)**M
                    beta = chi**c1/root
                    assert beta == W(x)/W(x+1)*mu**(2*x)
                    counts["period_basis"]+=1
                    counts["proper"] += r<M
    print("t1=0 compatible pairs",dict(counts))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("assertions are required")
    false_descent()
    jet_counterexample()
    if "--compare-neon" in sys.argv:
        compare_neon()
    criterion()
    pairing()
    char2_probe()
    compatible()
    print("PASS")

