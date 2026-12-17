"""Orthogonal exact tests for Neon's Track 3B §6 B1 and §7 B2.
Pure Python 3.10+, no dependency on the source under review.
"""
from collections import defaultdict
from itertools import combinations
from math import gcd, isqrt


def all_points(p,A,B):
    assert p>3 and (4*A**3+27*B**2)%p
    table=defaultdict(list)
    for y in range(p):
        table[y*y%p].append(y)
    return [(x,y) for x in range(p) for y in table[(x**3+A*x+B)%p]]


def slope(P,Q,A,n):
    x,y=P
    u,v=Q
    if P==Q:
        return (3*x*x+A)*pow(2*y,-1,n)%n
    return (v-y)*pow(u-x,-1,n)%n


def plus(P,Q,A,n):
    if P is None or Q is None:
        return Q if P is None else P
    x,y=P
    u,v=Q
    if x==u and (y+v)%n==0:
        return None
    s=slope(P,Q,A,n)
    z=(s*s-x-u)%n
    return z,(s*(x-z)-y)%n


def cycle(P,A,p):
    S=[None]
    Q=P
    while Q is not None:
        S.append(Q)
        Q=plus(Q,P,A,p)
    return S


def lift_y(P,x,A,B,p,k):
    y=P[1]
    for j in range(2,k+1):
        n=p**j
        y=(y+(x**3+A*x+B-y*y)*pow(2*y,-1,n))%n
    return x%p**k,y


def t_multiple(P,A,p,k,M):
    """Direct local parameter via (M−1)P+P, including the vertical case.
    All prior additions have unit denominators for a residue point of odd order M.
    """
    n=p**k
    U=P
    for _ in range(M-2):
        U=plus(U,P,A,n)
    x,y=U
    u,v=P
    a=(u-x)%n
    b=(v-y)%n
    assert a%p==0 and b%p
    # x_sum=c/a^2, y_sum=d/a^3. d is a unit, no division by a.
    c=(b*b-a*a*(x+u))%n
    d=(b*(a*a*x-c)-a**3*y)%n
    return -a*c*pow(d,-1,n)%n


def controlled_lift(P,A,B,p,k,M,target):
    """Digit-by-digit inversion of t([M]R), without a logarithm."""
    assert target%p==0 and M%p
    x=P[0]
    for i in range(1,k):
        def value(j):
            return t_multiple(lift_y(P,x+j*p**i,A,B,p,i+1),A,p,i+1,M)
        a,b=value(0),value(1)
        derivative=((b-a)//p**i)%p
        assert derivative==M*pow(2*P[1],-1,p)%p
        x+=((target-a)//p**i*pow(derivative,-1,p)%p)*p**i
    Q=lift_y(P,x,A,B,p,k)
    assert t_multiple(Q,A,p,k,M)==target%p**k
    return Q


def jvalue(A,B,n):
    return 1728*4*A**3*pow(4*A**3+27*B**2,-1,n)%n


def b1():
    p,A,B,M=101,3,17,107
    points=all_points(p,A,B)
    assert len(points)+1==M
    P=points[0]
    orbit=cycle(P,A,p)
    k=4
    n=p**k
    lifts=[None]
    received=set()
    for R in orbit[1:]:
        lifts.append(controlled_lift(R,A,B,p,k,M,0))
        code=p*(1+R[0]+p*R[1])
        L=controlled_lift(R,A,B,p,k,M,code)
        received.add(t_multiple(L,A,p,k,M)//p)
    assert len(received)==M-1
    assert all(plus(lifts[j],lifts[1],A,n)==lifts[(j+1)%M] for j in range(1,M))
    print("B1 prime-to-p canonical lifts",len(lifts)-1,"distinct chosen responses",len(received))
    # Direct derivative of the slope in the second variable against dX/(2Y).
    plus_would_fail=0
    for U,V in combinations(orbit[1:],2):
        x,y=U; u,v=V
        if x==u:
            continue
        W=plus(U,V,A,p)
        deriv=((3*u*u+A)*(u-x)-2*v*(v-y))*pow(u-x,-2,p)%p
        residual=(W[0]-u)%p
        assert residual==(-deriv)%p
        plus_would_fail+=int(residual!=deriv)
    assert plus_would_fail
    print("B1 wrong sign fails on",plus_would_fail,"chords")
    # Independently recover the second-kind rational primitive on the
    # nonsingular torsion orbit, including the regularized sign at -P.
    s=[0,0]
    for j in range(2,M):
        s.append((s[-1]+slope(lifts[1],lifts[j-1],A,n))%n)
    f1=s[-1]*pow(M,-1,n)%n
    F=[(j*f1-s[j])%n for j in range(M)]
    assert all((F[j]+F[-j])%n==0 for j in range(1,M))
    count=0
    for i in range(1,M):
        for j in range(1,M):
            if i+j==M:
                continue
            defect=(F[(i+j)%M]-F[i]-F[j])%n
            assert defect==(-slope(lifts[i],lifts[j],A,n))%n
            count+=1
    print("B1 negative cocycle checks mod 101^4",count)
    # Formal kernel over Z/p², every t=p·c is annihilated by p.
    for t in range(0,p*p,p):
        # (-t:1:0) on Y²Z=X³+A X Z²+B Z³, t²=0.
        assert (-t)**3%(p*p)==0 and p*t%(p*p)==0
    # Find two inequivalent lifts of one anomalous curve.
    # They coincide mod p² and have zero connecting homomorphism.
    p=5
    result=None
    for a in range(1,p):
        for b in range(1,p):
            if not (4*a**3+27*b*b)%p:
                continue
            pts=all_points(p,a,b)
            if len(pts)+1!=p:
                continue
            P=pts[0]
            for h in range(p):
                B=b+p*h
                U=lift_y(P,P[0],a,B,p,2)
                if t_multiple(U,a,p,2,p):
                    continue
                pair=[]
                for shift in (0,p*p):
                    B2=B+shift
                    U=lift_y(P,P[0],a,B2,p,4)
                    t=t_multiple(U,a,p,4,p)
                    assert t%(p*p)==0
                    pair.append((a,B2,jvalue(a,B2,p**3),t))
                assert pair[0][2]!=pair[1][2]
                result=P,pair
                break
            if result:
                break
        if result:
            break
    assert result
    print("B1 anomalous F5 generators and (A,B,j mod125,t([5]P) mod625)",result)
    # M=5 does not kill E(F11) of size 10. μ5 is rational but E[5] is not.
    p=11
    A,B=next((a,b) for a in range(1,p) for b in range(1,p)
             if (4*a**3+27*b*b)%p and len(all_points(p,a,b))==9)
    orders=sorted(len(cycle(P,A,p)) for P in all_points(p,A,B))
    assert {2,5,10}<=set(orders)
    print("B1 order-vs-exponent and extension example",p,A,B,orders)


def fundamental(d):
    assert d<0 and d%4 in (0,1)
    # Remove maximal square giving a quadratic discriminant.
    for f in range(isqrt(-d),0,-1):
        if d%(f*f)==0 and (d//(f*f))%4 in (0,1):
            return d//(f*f),f


def b2():
    for p,A,B,M in [(1009,3,29,1021),(4001,3,8,3917)]:
        pts=all_points(p,A,B)
        assert len(pts)+1==M
        P=pts[0]
        S=cycle(P,A,p)
        assert len(S)==M
        xs=[x for x,y in S[1:(M+1)//2]]
        assert len(set(xs))==len(xs)
        disc,f=fundamental((p+1-M)**2-4*p)
        print("B2",p,"P",P,"fundamental discriminant",disc,"conductor",f)
        mid=len(xs)//2
        def frac(x,y):
            return x*pow(y,-1,p)%p if y%p else None
        maps={
            "square":lambda x:x*x%p,
            "cubic":lambda x:(x**3+5*x)%p,
            "rational2":lambda x:frac(x*x+1,x+3),
            "quartic":lambda x:(x**4+2*x*x+7*x)%p,
            "rational4":lambda x:frac(x**4+1,x*x+2),
            "Chebyshev":lambda x:(16*x**5-20*x**3+5*x)%p,
            "Lattes":lambda x:frac(x**4-2*A*x*x-8*B*x+A*A,4*(x**3+A*x+B)),
            "two_poles":lambda x:frac(1,(x-xs[0])*(x-xs[mid]))
        }
        for key,F in maps.items():
            # Projective fibers include infinity. Count signed ordered lifts
            # separately to check the normalization converting to x-pairs.
            table=defaultdict(lambda:[0,0])
            for i,x in enumerate(xs):
                table[F(x)][int(i>=mid)]+=1
            tot=sum((a+b)*(a+b-1)//2 for a,b in table.values())
            cross=sum(a*b for a,b in table.values())
            signed=defaultdict(list)
            for i,(x,_) in enumerate(S[1:],1):
                signed[F(x)].append((x,int(min(i,M-i)>mid)))
            all_signed=all_color=one_color=0
            for bucket in signed.values():
                for x,i in bucket:
                    for y,j in bucket:
                        if x!=y:
                            all_signed+=1
                            all_color+=i!=j
                            one_color+=i<j
            assert (all_signed,all_color,one_color)==(8*tot,8*cross,4*cross)
            a,b=table[None]
            if key=="two_poles":
                assert a*b==1 and a+b==2
            if key=="Lattes":
                assert not tot and {F(x) for x in xs}==set(xs)
            print(" ",key,tot,cross,"poles",a,b)
        # A cheap separating but injective first layer, followed by an
        # intentionally expensive univariate indicator.
        images=[maps["Lattes"](x) for x in xs]
        roots=images[:mid]
        for i,x in enumerate(images):
            product=1
            for a in roots:
                product=product*(x-a)%p
            assert (1-pow(product,p-1,p))%p==int(i<mid)


if __name__=="__main__":
    assert __debug__
    b1()
    b2()
    print("PASS")

