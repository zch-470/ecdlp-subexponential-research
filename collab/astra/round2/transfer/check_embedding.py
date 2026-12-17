"""Toy exact verification of the order-smooth embedding theorem.
Run python -E -B astra/round2/transfer/check_embedding.py.
No practical benchmark or large-instance solver.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, gcd, isqrt, prod
from check025 import factors, odd, pcount, prime


def gm(a,b,p):
    return (a[0]*b[0]-a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p


def gp(a,n,p):
    r=(1,0)
    while n:
        if n%2:r=gm(r,a,p)
        a=gm(a,a,p)
        n//=2
    return r


def root_checks():
    stats=Counter()
    for p in range(5,500):
        if not prime(p):continue
        for k in (1,2):
            if k==2 and p%4!=3:continue
            q=p**k
            N=odd(p-1 if k==1 else p+1,p)
            for m in range(3,N+1,2):
                if N%m:continue
                y=min(p-1,2**(isqrt(p.bit_length())+1))
                candidates=([(x,0) for x in range(1,y+1)] if k==1 else
                            [(x,z) for x in range(isqrt(y)+1) for z in range(isqrt(y)+1)
                             if 0<x*x+z*z<=y])
                g=next((gp(u,(q-1)//m,p) for u in candidates
                        if gp(u,(q-1)//m,p)!=(1,0)),None)
                if g is None:
                    # Test the actual no-hit conclusion on the whole generated subgroup.
                    H={(1,0)}
                    for a in candidates:
                        h=(1,0)
                        old=set(H)
                        while True:
                            h=gm(h,a,p)
                            if h in old:break
                            H.update(gm(x,h,p) for x in old)
                    assert (q-1)//m%len(H)==0
                    stats["no hit"]+=1
                else:
                    d=next(i for i in range(1,m+1) if gp(g,i,p)==(1,0))
                    assert d>1 and m%d==0
                    stats["order-1" if k==1 else "order-2"]+=1
                    stats["split"]+=int(d<m)
    print("root probes",dict(stats))

    # Small distinct-product counts, using norm equality in Z[i].
    for p in (1009,2003,4001):
        Ls=[l for l in range(5,100) if prime(l) and l%4==1]
        for count in (1,2):
            pts=set()
            for S in combinations(Ls,count):
                a=(1,0)
                for l in S:
                    z=next((x,isqrt(l-x*x)) for x in range(1,isqrt(l)+1)
                           if x*x+isqrt(l-x*x)**2==l)
                    a=gm(a,z,p)
                pts.add(a)
            assert len(pts)==comb(len(Ls),count)


def periods(u,s,B):
    assert s%2 and prime(s) and pow(u,s,B)==1 and gcd(u-1,B)==1
    f=next((i for i in range(1,s) if pow(2,i,s)==s-1),None)
    if f is not None:
        z=(pow(u,(s+1)//2,B),0)
        for i in range(f):
            z=gm(z,(1,pow(u,(pow(2,i,s)*((s+1)//2))%s,B)),B)
        assert (sum(v*v for v in z)+1)%B==0
        return 2
    b=3
    while b%s!=s-1 or not prime(b):b+=8
    c=cyclic_product(u,b,B)
    QR={j*j%b for j in range(1,b)}
    nr=next(j for j in range(1,b) if j not in QR)
    assert all(c[j]==(c[1] if j in QR else c[nr]) for j in range(1,b))
    U,V=2*c[0]-c[1]-c[nr],c[1]-c[nr]
    tri=next((x,y,isqrt(b-x*x-y*y))
             for x in range(isqrt(b)+1)
             for y in range(isqrt(b-x*x)+1)
             if isqrt(b-x*x-y*y)**2==b-x*x-y*y)
    z=pow(u,(s+1)//2,B)*pow(2,-1,B)%B
    assert (z*z*(U*U+sum((a*V)**2 for a in tri))+1)%B==0
    return 4


@lru_cache(None)
def cyclic_product(u,b,B):
    QR={j*j%b for j in range(1,b)}
    c=[1]+[0]*(b-1)
    for j in QR:
        c=[(u*c[x]-c[(x-j)%b])%B for x in range(b)]
    return tuple(c)


def streamed(u,b,B):
    # Finite version of coefficient-by-coefficient modular interpolation.
    QR={j*j%b for j in range(1,b)}
    nr=next(j for j in range(1,b) if j not in QR)
    d=sum(QR)
    needed=len(QR)*(u+1).bit_length()+3
    mods=[]
    v=d+2
    while prod(mods)<2**needed:
        if prime(v):mods.append(v)
        v+=1
    T=prod(mods)
    targets=[0,1,nr]
    residues=[]
    for l in mods:
        line=[0]*3
        for z in range(1,l):
            y=1
            for a in QR:
                y=y*(u-pow(z,a,l))%l
            step=pow(z,-b,l)
            for i,t in enumerate(targets):
                cnt=(d-t)//b+1
                if cnt<=0:continue
                w=(cnt if step==1 else (1-pow(step,cnt,l))*pow(1-step,-1,l))
                line[i]=(line[i]-y*pow(z,-t,l)*w)%l
        residues.append(line)
    K=len(mods)
    F=32*K
    for i,t in enumerate(targets):
        h=0
        result=0
        for l,line in zip(mods,residues):
            v=line[i]*pow(T//l,-1,l)%l
            h+=F*v//l
            result=(result+(T//l%B)*v)%B
        result=(result-((2*h+F)//(2*F))*(T%B))%B
        assert result==cyclic_product(u,b,B)[t]
    print("streamed residue checks",u,b,B,d,K)


def split(B,p,J,stats):
    while B>1:
        assert pow(p,J,B)==1
        if J==1:
            stats["p-1"]+=1
            return
        # Tiny verification values allow direct exponent factorization.
        s=max(factors(J))
        u=pow(p,J//s,B)
        g=gcd(B,u-1)
        if g==B:
            J//=s
            continue
        if g>1:
            stats["overlap"]+=int(gcd(g,B//g)>1)
            stats["split"]+=1
            split(g,p,J//s,stats)
            B//=g
            continue
        if s==2:
            assert u==B-1
            if J%4==0:
                assert (pow(p,J//4,B)**2+1)%B==0
                stats["sqrt -1"]+=1
                return
            assert J==2
            stats["p+1"]+=1
            return
        dim=periods(u,s,B)
        stats["binary" if dim==2 else "quaternion"]+=1
        return


def filter_tests():
    stats=Counter()
    for p in (2,3,5,7,11,13,17,19):
        U=5
        J=factorial(U)**12
        for m in range(3,501,2):
            if gcd(p,m)>1:continue
            N=m
            seen=0
            while (B:=gcd(N,pow(p,J,N)-1))>1:
                split(B,p,J,stats)
                N//=B
                seen+=1
            target=1
            for l in factors(m):
                d=next(j for j in range(1,l) if pow(p,j,l)==1)
                if max(factors(d),default=1)>U:
                    target*=l
            assert target==N
            stats["repeated"]+=int(seen>=2)
            stats["cases"]+=1
    for s in (3,5,7,11,13,17,19,23,31):
        q=next(l for l in range(s+1,10000,s) if prime(l))
        z=next(pow(a,(q-1)//s,q) for a in range(2,q) if pow(a,(q-1)//s,q)!=1)
        # Newton lift an order-s unit to modulus q^2.
        B=q*q
        y=(z-(pow(z,s,B)-1)*pow(s*pow(z,s-1,B),-1,B))%B
        dim=periods(y,s,B)
        stats["lifted binary" if dim==2 else "lifted quaternion"]+=1
    print("embedding filters",dict(stats))


def streamed_filters():
    stats=Counter()
    for p in (2,3,5,7,19):
        U,n=7,13
        primes=[s for s in range(2,U+1) if prime(s)]
        for M in range(3,1001,2):
            if M%p==0:continue
            def visit(lo,hi,z):
                if lo==hi:
                    if prime(lo):yield lo,z
                    return
                mid=(lo+hi)//2
                for a,b,c,d in [(lo,mid,mid+1,hi),(mid+1,hi,lo,mid)]:
                    w=z
                    for s in range(c,d+1):
                        if prime(s):w=pow(w,s**n,M)
                    yield from visit(a,b,w)
            rem=M
            for v in (p-1,p+1):
                while (x:=gcd(v,rem))>1:
                    rem//=x
            for s,z in visit(2,U,p%M):
                assert z==pow(p,prod(t**n for t in primes if t!=s),M)
                prev,v=None,z
                for i in range(1,n+1):
                    w=pow(v,s,M)
                    if i>=2 or s>2:
                        while True:
                            A=gcd(rem,w-1)
                            B=A//gcd(A,pow(v-1,n,A))
                            if B==1:break
                            assert gcd(v-1,B)==1 and pow(v,s,B)==1
                            if s==2:
                                assert (prev**2+1)%B==0
                            else:
                                periods(v%B,s,B)
                            rem//=B
                            stats["extracted"]+=1
                    prev,v=v,w
            target=1
            for l in factors(M):
                d=next(j for j in range(1,l) if pow(p,j,l)==1)
                if max(factors(d),default=1)>U:
                    target*=l
            assert rem==target
            stats["stream cases"]+=1
    print("streamed power tree",dict(stats))


def traces():
    cnt=Counter()
    for p in (2,3,5,7,11,13,17,19):
        for e in range(1,9):
            r=p**e
            for t in (-2,-1,0,1,2):
                a,b=r+1-t,r+1+t
                assert a*b==r*r+1-(t*t-2*r)
                if abs(t)==2:
                    assert min(a,b)==r-1 and max(a,b)==r+3
                if abs(t)==1:
                    assert min(a,b)==r and max(a,b)==r+2
                cnt["small t"]+=1
            if e%2==0:
                h=isqrt(r)
                assert (r+1-2*h)==(h-1)**2 and (r+1+2*h)==(h+1)**2
                assert (r+1-h)*(r+1+h)==r*r+r+1
            if e%2 and p in (2,3):
                t=p**((e+1)//2)
                assert (r+1-t)*(r+1+t)==r*r+(2-p)*r+1
                cnt["small characteristic"]+=1
    for p in (5,7,11,13,17,19,23,29,31,37,41,43):
        for a in range(p):
            for b in range(p):
                if (4*a*a*a+27*b*b)%p:
                    t=p+1-pcount(p,a,b)
                    if abs(t)<=2:cnt[f"actual |t|={abs(t)}"]+=1
    assert pcount(5,0,1)==6 and pcount(7,1,0)==8
    print("trace identities",dict(cnt))


if __name__=="__main__":
    root_checks()
    filter_tests()
    streamed_filters()
    streamed(2,11,7)
    streamed(2,83,127)
    traces()

