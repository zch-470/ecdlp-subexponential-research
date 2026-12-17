"""Bounded checks for hasse.md. Only toy integers, no elliptic log engine.
Use python -E -B -X utf8 astra/round2/positive/check_hasse.py
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import gcd, isqrt, prod, pi, cos, sin, comb, fsum

def factors(n):
    fac = []
    d = 2
    while d*d <= n:
        while n%d == 0:
            fac.append(d)
            n //= d
        d += 1
    if n > 1:
        fac.append(n)
    return fac

def primes(y):
    return [i for i in range(2,y+1) if factors(i)==[i]]

def segtree(B, w, vec, seq):
    """Leaves a^(J/s^w); direct J used only in independent comparisons."""
    if len(seq)==1:
        yield seq[0],vec
        return
    a,b = seq[:len(seq)//2],seq[len(seq)//2:]
    for path, other in ((a,b),(b,a)):
        v = vec
        for s in other:
            v = [pow(z,s**w,B) for z in v]
        yield from segtree(B,w,v,path)

def project(B,w,vec,s,info):
    if all(z==1 for z in vec):
        info["inactive"]+=1
        return 0
    info["active"]+=1
    assert any((f-1)%s==0 for f in factors(B))
    maxd = -1
    for z in vec:
        h = z
        for d in range(w+1):
            a = gcd(h-1,B)
            if 1<a<B:
                info["local order"]+=1
                return a
            if a==B:
                if maxd<d:
                    maxd,g=d,z
                break
            h=pow(h,s,B)
        else:
            raise AssertionError((B,s,z))
    assert maxd>0
    h=pow(g,s**(maxd-1),B)
    for z in vec:
        x=0
        for i in range(maxd):
            info["digits"]+=1
            t=pow(z*pow(g,-x,B),s**(maxd-1-i),B)
            for j in range(s):
                a=gcd(t-pow(h,j,B),B)
                if 1<a<B:
                    info["mismatched digit"]+=1
                    return a
                if a==B:
                    x+=s**i*j
                    break
            else:
                raise AssertionError((B,s,z,i))
        assert pow(g,x,B)==z
    return 0

def split(B,y,bases,info):
    seq=primes(y)
    assert len(bases)>0 and all(gcd(t,B)==1 for t in bases)
    w=3+B.bit_length()
    J=prod(seq)**w
    # Full J written here to cross-check the streamed version.
    for t in bases:
        h=t
        for s in seq:
            h=pow(h,s**w,B)
        assert h==pow(t,J,B)
        a=gcd(h-1,B)
        if a==1:
            info["no target"]+=1
            return 1
        if a<B:
            info["first gcd"]+=1
            return a
    leaves = list(segtree(B,w,bases,seq))
    assert [s for s,_ in leaves]==seq
    assert sum(any(z!=1 for z in vals) for s,vals in leaves)<=B.bit_length()
    assert gcd(*(J//s**w for s in seq))==1
    for s,vals in leaves:
        assert vals==[pow(a,J//s**w,B) for a in bases]
        a=project(B,w,vals,s,info)
        if a:
            return a
    # Shortened basis can be insufficient in tiny examples.
    info["small closure"]+=1
    subgroup={1}
    for z in bases:
        A=set()
        for t in tuple(subgroup):
            h=t
            while h not in A:
                A.add(h)
                h=h*z%B
        subgroup=A
    for p in set(factors(B)):
        assert len({x%p for x in subgroup})==len(subgroup)
    assert len(subgroup)<isqrt(B)+1
    return B

def test_projection():
    info=Counter()
    for y in (2,3,5,7,13,23):
        ps=[p for p in primes(223) if p>y]
        for p,r in combinations_with_replacement(ps,2):
            B=p*r
            a=split(B,y,primes(min(5,y)),info)
            if a==1:
                assert all(max(factors(z-1),default=1)>y for z in (p,r))
            else:
                assert B%a==0
            info["powers" if p==r else "distinct"]+=1
    # Manufacture all powers of one cyclic generator on two fields.
    for s,d,p,r in ((2,3,17,41),(3,2,19,37),(5,2,101,151)):
        m=s**d
        def gen(l):
            return next(t for t in range(2,l) if pow(t,m,l)==1!=pow(t,m//s,l))
        g,h=gen(p),gen(r)
        def crt(x,y):
            return x+p*((y-x)*pow(p,-1,r)%r)
        for i in range(m):
            for j in range(m):
                z=crt(pow(g,i,p),pow(h,j,r))
                a=project(p*r,d,[crt(g,h),z],s,info)
                assert (a==0)==(i==j) and (not a or a in (p,r))
    assert all(info[k]>0 for k in ("mismatched digit","local order","first gcd",
                                  "digits","active","inactive","powers","no target"))
    print("small-basis projections",dict(info))

def bspline(t):
    """Irwin-Hall order six at 3+3t. Integral over t equals 1/3."""
    if abs(t)>=1:
        return Q(0)
    return sum((-1)**j*comb(6,j)*max(Q(0),3+3*t-j)**5 for j in range(7))/120

def dual(q,p,u,v,D,a):
    x=q+1
    Uv=u*v
    # Square q makes tau rational in these bounded checks.
    tau=Q(isqrt(q),8*D)
    assert 0<tau<1 and isqrt(q)**2==q
    r0=x*pow(Uv,-1,a)%a if a>1 else 0
    r=x//Uv
    direct=sum(bspline(Q(x-Uv*t,Uv)/tau) for t in (r,r+1) if t%a==r0)
    z=float(tau/a)
    num=(x-Uv*r0)%(a*Uv)
    den=a*Uv
    limit=int(64/z)+1
    def terms():
        for h in range(1,limit+1):
            s=pi*h*z/3
            yield (sin(s)/s)**6*cos(2*pi*((num*h)%den)/den)
    fourier=z/3*(1+2*fsum(terms()))
    tail=2*z/15*(3/(pi*z))**6/limit**5
    assert abs(fourier-float(direct))<tail+2e-12
    return direct,limit

def test_fourier():
    count=Counter()
    for p,e in ((2,14),(3,8),(5,6),(7,4)):
        q=p**e
        U,V=isqrt(q)//3+1,6
        D=U*V
        for u in range(U,U+17):
            if u%p==0: continue
            for v in range(V,2*V):
                if v%p==0: continue
                d,k=dual(q,p,u,v,D,1)
                z,l=dual(q,p,u,v,D,p)
                count["pairs"]+=1
                count["frequency terms"]+=k+l
                count["ordinary"]+=d>z
                count["nonordinary"]+=z>0
                assert d>=z and 0<=d<=1
                if d>0:
                    N=u*v*round(Q(q+1,u*v))
                    assert 2*abs(q+1-N)<isqrt(q)
                    assert (d>z)==((q+1-N)%p!=0)
    assert count["ordinary"]>0 and count["nonordinary"]>0
    print("frequency expansion incl. residue correction",dict(count))

def test_diagonals():
    stats=Counter()
    for H in (1,2,4,8,16):
        for V in (1,2,5,13,22):
            pairs=[(h,v) for h in range(H,2*H) for v in range(V,2*V)]
            mult=Counter(Q(h*V,v*H) for h,v in pairs)
            vals=sorted(mult)
            assert all(4*H*V*(y-x)>=1 for x,y in zip(vals,vals[1:]))
            for k in set(mult.values()):
                assert k*k*sum(m>=k for m in mult.values())<=4*H*V
            delta=Counter(abs(h*w-j*v) for h,v in pairs for j,w in pairs)
            assert delta[0]==sum(m*m for m in mult.values())
            for z in (0,1,2,3,4,8,13,64,128,256):
                assert sum(cnt for t,cnt in delta.items() if t<=z)<=(8*z+1)*delta[0]
            stats["multiplicities"]+=len(mult)
            stats["zero"]+=delta[0]
            stats["all"]+=sum(delta.values())
    for m in range(17,90):
        eps=Q(1,m)
        for de in (Q(9,16),Q(3,5),Q(5,8)):
            u=Q(1,2)-eps
            v=de-2*eps-u
            if v<=0:continue
            k=u+v-Q(1,2)
            x,y,z=k-(k+v)/2,k+Q(1,8)-u/2,k-Q(1,8)
            assert x==-eps/2 and y<=-3*eps/2 and z<=-2*eps
            stats["endpoint"]+=1
    print("rational spacing, repeated fractions and exponents",dict(stats))

if __name__=="__main__":
    test_projection()
    test_fourier()
    test_diagonals()
    print("PASS bounded checks; no asymptotic inference from counts.")
