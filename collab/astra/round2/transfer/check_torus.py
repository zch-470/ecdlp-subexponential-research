"""Exact finite checks of torus.md using only the Python standard library.
Fixed toy rings and cyclotomic quotients. No command-line inputs.
"""
from collections import Counter,defaultdict
from itertools import product,permutations
from math import gcd,lcm,prod,isqrt
from check025 import factors,prime


def crt(a,p,b,r):
    return (a+p*((b-a)*pow(p,-1,r)%r))%(p*r)


def qa(x,y):
    return x[0]+y[0],x[1]+y[1]


def qm(x,y,d,B=None):
    a,b=x
    c,e=y
    z=(a*c-d*b*e,a*e+b*c)
    return z if B is None else (z[0]%B,z[1]%B)


def qc(x):
    return x[0],-x[1]


def qpow(x,j,d,B):
    z=(1,0)
    while j:
        if j&1:z=qm(z,x,d,B)
        x=qm(x,x,d,B)
        j//=2
    return z


def qnorm(x,d):
    return x[0]**2+d*x[1]**2


def weight():
    stat=Counter()
    for p,r,d,E in ((3,7,1,9),(5,7,3,15),(5,7,3,75),(7,13,3,21),
                    (7,11,2,35),(7,13,3,63),(11,13,1,99)):
        for P in (p,p*p):
            B=P*r
            E1=gcd(E,B**E.bit_length())
            E2=E//E1
            assert E1>1
            S=[[x for x in product(range(m),repeat=2) if qpow(x,E,d,m)==(1,0)]
               for m in (P,r)]
            for x,y in product(*S):
                t=tuple(crt(a,P,b,r)+B*(i+1) for i,(a,b) in enumerate(zip(x,y)))
                V=B*E1
                z=(0,0)
                for j in range(E):
                    z=qa(z,qpow(t,j,d,V))
                assert not any(a%E1 for a in z)
                W=tuple((a//E1)*pow(E2,-1,B)%B for a in z)
                for l in (p,r):
                    roots=[u for u in range(l) if (u*u+d)%l==0]
                    if roots:
                        hits=[(t[0]+u*t[1])%l==1 for u in roots]
                        assert all((W[0]+u*W[1])%l==hit for u,hit in zip(roots,hits))
                        stat['partial geometry']+=len(set(hits))==2
                    else:
                        hit=tuple(a%l for a in t)==(1,0)
                        assert tuple(a%l for a in W)==(int(hit),0)
                assert (pow(gcd(B,*W),B.bit_length(),B)==0)==(gcd(B,qnorm((t[0]-1,t[1]),d))==1)
                stat['divided weights']+=1
                stat['nonreduced bases']+=P!=p
    return stat


def split(stat):
    # Algebra with two unrelated split primes, and a different inert one.
    d=3
    for p,r in ((7,13),(13,19),(19,31)):
        B=p*r
        z=next(i for i in range(B) if (i*i+d)%B==0)
        lam=((-z)%B,1)
        assert qnorm(lam,d)%B==0 and gcd(B,*lam)==1
        h=pow(2*z,-1,B)
        e=(h*z%B,h)
        f=((1-e[0])%B,-e[1]%B)
        assert qm(e,e,d,B)==e and qm(f,f,d,B)==f and qm(e,f,d,B)==(0,0)
        assert qm(lam,e,d,B)==(0,0) and qm(lam,f,d,B)==lam
        assert gcd(B,(e[0]*f[1]-e[1]*f[0]))==1
        assert gcd(5*B,qnorm(lam,d))==B
        stat['idempotent splits']+=1


def phi(k,x):
    if k==1:return x-1
    if k==2:return x+1
    if k==3:return x*x+x+1
    if k==4:return x*x+1
    if k==6:return x*x-x+1
    raise AssertionError(k)


def cmul(x,y,l,p):
    # In the ordinary integral basis 1,...,Z^(l-2), modulo Phi_l.
    c=[0]*l
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            c[(i+j)%l]+=a*b
    return tuple((a-c[-1])%p for a in c[:-1])


def csigma(x,u,l,p):
    c=[0]*l
    for i,a in enumerate(x):c[(i*u)%l]=a
    return tuple((a-c[-1])%p for a in c[:-1])


def cpow(x,e,l,p):
    z=(1,)+(0,)*(l-2)
    while e:
        if e&1:z=cmul(z,x,l,p)
        e//=2
        x=cmul(x,x,l,p)
    return z


def action(x,P,u,l,p,h):
    z=(1,)+(0,)*(l-2)
    t=x
    for a in P:
        z=cmul(z,cpow(t,a%h,l,p),l,p)
        t=csigma(t,u,l,p)
    return z


def determinant(A):
    d=len(A)
    return sum((-1)**sum(B[i]>B[j] for i in range(d) for j in range(i+1,d))
               *prod(A[i][B[i]] for i in range(d)) for B in permutations(range(d)))


def mp(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]


def check_companion(F,a,p):
    d=len(F)-1
    C=[[int(j==i+1) for j in range(d)] for i in range(d-1)]+[[-x for x in F[:-1]]]
    V=[[int(i==j) for j in range(d)] for i in range(d)]
    for _ in range(a):V=mp(V,C)
    D=determinant([[p*int(i==j)-V[i][j] for j in range(d)] for i in range(d)])
    assert 1<=D<=(p+1)**d and gcd(p,D)==1
    return D


def cyclotomic(stat):
    for l,u,F,P in ((5,2,[1,0,1],[-1,0,1]),(7,3,[1,-1,1],[-1,-1,0,1,1])):
        k=l-1
        assert len({pow(u,j,l) for j in range(k)})==k
        for p in (2,3,5,7,11,13,17,19,23,29,31):
            if p==l:continue
            a=next(j for j in range(k) if pow(u,j,l)==p%l)
            f=k//gcd(a,k)
            h=p**f-1
            order=phi(f,p)
            one=(1,)+(0,)*(k-1)
            D=check_companion(F,a,p)
            assert D==order**((len(F)-1)//sum(gcd(j,f)==1 for j in range(1,f+1)))
            norm_bound=check_companion([1]*k,a,p)
            if f==k:assert norm_bound==h//(p-1)
            images=set()
            tested=product(range(min(3,p)),repeat=k)
            for x in tested:
                if cpow(x,h,l,p)!=one:continue
                assert cpow(x,p,l,p)==csigma(x,p,l,p)
                y=action(x,P,u,l,p,h)
                assert cpow(y,order,l,p)==one
                assert action(y,F,u,l,p,h)==one
                z=action(x,[-1,1],u,l,p,h)
                assert action(z,[1]*k,u,l,p,h)==one
                if f==k:assert cpow(z,h//(p-1),l,p)==one
                images.add(y)
                stat['cyclotomic units']+=1
                stat['proper splitting degree']+=f<k
            assert len(images)<=D
            stat['determinants']+=2


def aux_primes(stat):
    # Small orientation argument in variable imaginary quadratic rings.
    Y=21
    for d in (1,2,3,5,7,11,13):
        pool=[]
        for a in range(1,Y+1,2):
            for b in range(2,Y+1,2):
                n=a*a+d*b*b
                if gcd(a,b)!=1 or gcd(n,2*d)>1:continue
                supp={}
                for p in factors(n):
                    t=-a*pow(b,-1,p)%p
                    assert (t*t+d)%p==0
                    supp[p]=t
                pool.append(((a,b),supp))
        T=sorted({p for _,S in pool for p in S})
        for p in T:
            count=Counter(S[p] for _,S in pool if p in S)
            if len(count)<2:continue
            t=count.most_common(1)[0][0]
            pool=[(x,S) for x,S in pool if p not in S or S[p]==t]
        assert len(pool)>=5
        H=(1+d)*Y*Y
        B=next(p for p in range(2*H,3*H) if prime(p))**2
        assert B>2*H**2
        def eta(x):
            y=qm(x,x,d,B)
            return tuple(a*pow(qnorm(x,d),-1,B)%B for a in y)
        seen={}
        for (x,_),(y,_) in product(pool,repeat=2):
            z=qm(x,y,d)
            t=eta(z)
            assert qm(eta(x),eta(y),d,B)==t
            if t in seen:
                z1=seen[t]
                assert qm(z,qc(z1),d)==qm(z1,qc(z),d)
                assert z==z1
            seen[t]=z
            stat['oriented products']+=1
        stat['oriented images']+=len(seen)


def peel(g,h,B,parts):
    if not parts:
        assert g==1 and h==1
        return 1,0
    a=parts[0]
    R=prod(parts[1:])
    w,b=pow(g,R,B),pow(h,R,B)
    d=next(j for j in range(1,a+1) if pow(w,j,B)==1)
    x=next(j for j in range(d) if pow(w,j,B)==b)
    f,y=peel(pow(g,d,B),h*pow(g,-x,B)%B,B,parts[1:])
    return d*f,x+d*y


def schedules(stat):
    for p in (7,13,19,37,61,73,109):
        parts=list(factors(p-1))+[3,5,2]
        for L in (parts,[v for v in parts if v!=3]+[3**parts.count(3)]):
            for g in range(1,p):
                for j in range(0,p-1,3):
                    h=pow(g,j,p)
                    r,x=peel(g,h,p,L)
                    assert x==j%r and pow(g,r,p)==1 and all(pow(g,r//l,p)!=1 for l in factors(r))
                    stat['noncoprime phases']+=1
    for M in (3*5*7*11,7**2*13*17,11**2*19*23):
        w=4*M.bit_length()
        for U,ds in ((2,[3*7,3*11]),(5,[7*11,7*13]),(7,[11*13,13*17])):
            J=prod(s**w for s in range(2,U+1) if prime(s))
            D=prod(ds)**w
            assert gcd(J,D)==1
            assert gcd(J,*[J//s**w*D for s in range(2,U+1) if prime(s)])==1
            for p in set(factors(M)):
                for k in (1,2,3,4,6):
                    a=phi(k,p)
                    assert (J*D%a==0)==all(x<=U or any(z%x==0 for z in ds) for x in factors(a))
                    stat['support unions']+=1


if __name__=='__main__':
    assert __debug__
    s=weight()
    split(s)
    cyclotomic(s)
    aux_primes(s)
    schedules(s)
    print(dict(sorted(s.items())))
    assert s['partial geometry'] and s['proper splitting degree']
    print("PASS")

