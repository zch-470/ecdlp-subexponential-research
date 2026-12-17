"""Small mathematical tests of rough.md. No external packages, no input.
The toy moduli below are fixed products of explicitly listed small prime powers.
"""
from collections import Counter,defaultdict
from itertools import product
from math import gcd,lcm,prod
from check025 import factors,prime


def center(x,m):
    return (x+m//2)%m-m//2


def crt(a,p,b,r):
    return (a+p*((b-a)*pow(p,-1,r)%r))%(p*r)


def roots(p,d,E):
    a=next(a for a in range(2,p) if all(pow(a,(p-1)//l,p)!=1 for l in set(factors(p-1))))
    x=pow(a,(p-1)*(d//p)//E,d)
    T=[pow(x,j,d) for j in range(E)]
    assert len(set(T))==E and all(pow(t,E,d)==1 for t in T)
    return T


def lift(g,B,W):
    a=gcd(W,B**W.bit_length())
    G=crt(g,B*a,1,W//a) if a<W else g
    assert gcd(G,B*W)==1 and (G-g)%B==0
    return G


def scalar(g,h,B,E):
    G={}
    for x in range(E+1):
        z=pow(g,x,B)*pow(h,-1,B)%B
        S=sum(pow(z,j,B) for j in range(E))%B
        G[x]=S
        assert (S!=0)==(gcd(B,pow(g,x,B)-h)>1)
        for p in set(factors(B)):
            d=p**factors(B).count(p)
            assert S%d==(E if pow(g,x,p)==h%p else 0)
    return G


def balls(E):
    # Redundant balanced base-3 coordinates; some weights cancel.
    R=defaultdict(list)
    for v in product(range(-3,4),repeat=3):
        x=sum(a*3**j for j,a in enumerate(v))
        if 0<=x<=E:
            R[(tuple(a%2 for a in v),sum(a*a for a in v))].append(x)
    assert set(x for xs in R.values() for x in xs)==set(range(E+1))
    return list(R.values())


def ring(stat):
    for E in (3,5,7,9,15):
        p,r=[x for x in range(2*E+1,150*E+2,2*E) if prime(x)][:2]
        for P in (p,p*p):
            B=P*r
            roots1=roots(p,P,E)
            roots2=roots(r,r,E)
            T=[crt(a,P,b,r) for a,b in product(roots1,roots2)]
            R=balls(E)
            for i in range(0,len(T),max(1,len(T)//17)):
                g=T[i]
                for j in range(0,len(T),max(1,len(T)//13)):
                    h=T[j]
                    G=scalar(g,h,B,E)
                    stat['scalar cases']+=1
                    if gcd(B,pow(g,E,B)-h)!=B and G[E]:stat['partial component']+=1
                    for lo,hi in ((0,E-1),(1,E),(E//3,2*E//3)):
                        xs=[x for x in range(lo,hi+1) if G[x]]
                        A=[sum(G[x] for x in U if lo<=x<=hi)%B for U in R]
                        assert any(A)==bool(xs)
                        if xs:
                            c=gcd(B,pow(g,min(xs),B)-h)
                            assert c>1
                            if c<B:stat['strict components']+=1
                        stat['isolated intervals']+=1
                    if (i+j)%7:continue
                    W=2**3*3**2*P*r*r
                    V=B*W
                    a=lift(g,B,W)
                    b=lift(pow(h,-1,B),B,W)
                    assert gcd(a*b,V)==1
                    for x in (0,1,E//2,E):
                        # Two redundant signed forms for x and j, fixed lift.
                        total=0
                        for j in range(E):
                            for q,t,c in ((0,0,W+7),(2,-1,-7)):
                                z=pow(a,(x-3*q)*(j-3*t),V)
                                z=z*pow(a,3*q*(j-3*t)+3*t*(x-3*q)+9*q*t,V)*pow(b,j,V)%V
                                assert z==pow(a,x*j,V)*pow(b,j,V)%V
                                total+=c*z
                        total%=V
                        assert total%W==0 and total//W==G[x]
                        stat['shared denominator']+=1


def order_p(a,p):
    t=p-1
    for d in factors(p-1):
        if t%d==0 and pow(a,t//d,p)==1:t//=d
    return t


def smooth(d,U):
    return prod(l for l in factors(d) if l>U)


def base_test(stat):
    # The much smaller test cutoff 3 forces all exceptional branches.
    primes=[p for p in range(5,251,2) if prime(p)]
    for i,p in enumerate(primes):
        for r in primes[i+1:]:
            B=p*r
            w=B.bit_length()+3
            data={x:{a:order_p(a,x) for a in (2,3)} for x in (p,r)}
            for U in (2,3,5):
                S={x:smooth(lcm(*data[x].values()),U) for x in (p,r)}
                for E in (1,S[p],lcm(S[p],S[r]),p*r*S[p]*S[r]):
                    stat['local masks']+=1
                    H={x for x in (p,r) if E%S[x]==0}
                    C=[]
                    for a in (2,3):
                        y=pow(a,E,B)
                        J=prod(l**w for l in range(2,U+1) if prime(l))
                        K=gcd(B,pow(y,J,B)-1)
                        assert all(K%x==0 for x in H)
                        if K==1:
                            stat['uncovered']+=1
                            break
                        if K<B:
                            stat['masked split']+=1
                            break
                        c=gcd(B,y*y-1)
                        if c==1:
                            assert all(order_p(y,x)>2 for x in (p,r))
                            stat['roots']+=1
                            break
                        if c<B or 1<gcd(B,y-1)<B:
                            stat['sign split']+=1
                            break
                        z=a if y==1 else -a
                        assert pow(z,E,B)==1
                        C.append(z)
                    else:
                        E0=E//gcd(E,B**E.bit_length())
                        assert gcd(E0,B)==1
                        L=[gcd(B,pow(a,E0,B)-1) for a in C]
                        assert all(c%p==0 for c in L)
                        if min(L)<B:
                            stat['shared prime split']+=1
                            continue
                        g,d=1,1
                        for a in C:
                            ds=[order_p(a,x) for x in (p,r)]
                            f=min(ds)
                            k=gcd(B,pow(a,f,B)-1)
                            assert k>1
                            if k<B:
                                stat['order split']+=1
                                break
                            h=gcd(d,f)
                            D1=gcd(d,(d//h)**w)
                            D2=f//gcd(f,D1**w)
                            assert gcd(D1,D2)==1 and D1*D2==lcm(d,f)
                            g=pow(g,d//D1,B)*pow(a,f//D2,B)%B
                            d=D1*D2
                            assert all(order_p(g,x)==d for x in (p,r))
                        else:
                            for a in C:
                                x=min(next(j for j in range(d) if pow(g,j,u)==a%u) for u in (p,r))
                                k=gcd(B,pow(g,x,B)-a)
                                assert k>1
                                if k<B:
                                    stat['log split']+=1
                                    break
                            else:
                                assert d<=p-1 and all(a%B in {pow(g,j,B) for j in range(d)} for a in C)
                                stat['tiny set too thin']+=1


def log_edge(stat):
    # Prescribed local orders agree while the two local coordinates differ.
    for p,r,d in ((7,13,3),(11,31,5),(19,37,9),(31,61,15)):
        B=p*r
        a,b=roots(p,p,d)[1],roots(r,r,d)[1]
        g=crt(a,p,b,r)
        for j in range(1,d):
            if gcd(j,d)>1:continue
            h=crt(a,p,pow(b,j,r),r)
            assert all(order_p(g,x)==order_p(h,x)==d for x in (p,r))
            W=scalar(g,h,B,d)
            x=next(x for x in range(d) if W[x])
            assert x==1
            c=gcd(B,pow(g,x,B)-h)
            assert c==(B if j==1 else p)
            stat['same order log split' if c<B else 'same order cyclic']+=1


if __name__=='__main__':
    assert __debug__
    s=Counter()
    ring(s)
    base_test(s)
    log_edge(s)
    print(dict(sorted(s.items())))
    assert s['order split'] and s['shared prime split'] and s['masked split']
    print("PASS")

