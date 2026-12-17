"""Exact arithmetic for the sign-minus subfield and exceptional-j reductions.
No solver for ECDLP. Run with python -B; one local field implementation is imported.
"""
from collections import Counter
from functools import cache
from math import gcd,isqrt,prod
from check_reciprocal import Field

stats=Counter()


def prime(b):
    return b>=2 and all(b%j for j in range(2,isqrt(b)+1))


def sq(v):
    return sum(x*x for x in v)


def mul(u,v):
    a,b,c,d=u
    e,f,g,h=v
    w=(a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
    assert sq(w)==sq(u)*sq(v)
    return w


def three(n):
    for a in range(isqrt(n)+1):
        for b in range(isqrt(n-a*a)+1):
            c=isqrt(n-a*a-b*b)
            if a*a+b*b+c*c==n:
                return a,b,c


def four(n):
    # Test fixture only; see proof for the large-prime construction.
    for a in range(isqrt(n)+1):
        v=three(n-a*a)
        if v is not None:
            return (a,)+v


def gram(q,M):
    assert sq(q)%M==M-1
    R=[mul(q,tuple(int(i==j) for i in range(4))) for j in range(4)]
    assert all((sum(a*b for a,b in zip(x,y))+int(i==j))%M==0
               for i,x in enumerate(R) for j,y in enumerate(R))
    stats['norms']+=1


@cache
def gauss_pair(e):
    assert e>1 and e%2
    b=3
    while b%e!=e-1 or not prime(b):
        b+=8
    h=(b-1)//2
    legendre={k*k%b for k in range(1,b)}
    P=[2]
    Q=[0]
    for k in range(1,h+1):
        p=q=0
        for i in range(1,k+1):
            chi=1 if i in legendre else -1
            p+=P[k-i]+b*chi*Q[k-i]
            q+=Q[k-i]-chi*P[k-i]
        assert p%(2*k)==q%(2*k)==0
        P.append(p//(2*k)); Q.append(q//(2*k))
    # Full polynomial identity, not just evaluations.
    values=[0]*b
    for i in range(h+1):
        for j in range(h+1):
            values[i+j]+=P[i]*P[j]+b*Q[i]*Q[j]
    assert values==[4]*b
    v=three(b)
    assert sq(v)==b
    stats['prime_identities']+=1
    stats['max_aux_prime']=max(stats['max_aux_prime'],b)
    return b,P,Q,v


def evaluate(poly,u,M):
    s=0
    for a in reversed(poly):
        s=(s*u+a)%M
    return s


def odd_norm(u,e,M):
    assert (M&1) and gcd(u-1,M)==1 and pow(u,e,M)==1 and e>1
    b,P,Q,v=gauss_pair(e)
    assert sum(pow(u,j,M) for j in range(b))%M==(-pow(u,-1,M))%M
    A=evaluate(P,u,M)
    B=evaluate(Q,u,M)
    factor=pow(2,-1,M)*pow(u,(e+1)//2,M)%M
    quat=(factor*A%M,)+tuple(factor*B*t%M for t in v)
    gram(quat,M)
    return quat


def data(r,t,d):
    # X^d = A X + C modulo X²-tX+r.
    A,C=0,1
    for _ in range(d):
        A,C=C+t*A,-r*A
    return A,C,A*t+2*C


def peel(M,a,bound,parts,label):
    while M>1 and (g:=gcd(M,a))>1:
        assert 1<g<=bound
        parts.append(g)
        M//=g
        stats[label]+=1
        stats['overlap']+=int(gcd(M,g)>1)
    return M


def twist_case(r,t,d):
    assert d>=2 and t*t<=4*r
    q=r**d
    A,C,T=data(r,t,d)
    B=C+1
    N=q+1+T
    assert N==r*A*A+t*A*B+B*B
    assert A*A<=d*d*r**(d-1)
    if T*T==4*q:
        v=-T//2
        assert N==(v-1)**2
        stats['scalar']+=1
        return N
    assert A
    parts=[]
    M=peel(N,2,2,parts,'twos')
    M=peel(M,A,isqrt(d*d*r**(d-1)),parts,'A')
    if M>1:
        lam=-B*pow(A,-1,M)%M
        assert (lam*lam-t*lam+r)%M==0 and pow(lam,d,M)==M-1
        if d%2==0:
            root=pow(lam,d//2,M)
            gram((root,0,0,0),M)
            stats['even']+=1
        else:
            M=peel(M,lam+1,r+1+t,parts,'lambda+1')
            if M>1:
                odd_norm((-lam)%M,d,M)
                stats['odd']+=1
    assert prod(parts)*M==N
    stats['twist_cases']+=1
    return N


def exceptional(p,k,t):
    q=p**k
    N=q+1-t
    delta=4*q-t*t
    if not delta:
        assert N==(t//2-1)**2
        stats['exc_scalar']+=1
        return
    if not t:
        y=(1,0,0,0)
        for _ in range(k):
            y=mul(y,four(p))
        assert sq(y)==q
        gram(y,N)
        stats['exc_zero']+=1
        return
    if p in (2,3):
        assert t%(p**((k+1)//2))==0
    D=next(d for d in range(1,9) if delta%d==0 and isqrt(delta//d)**2==delta//d)
    f=isqrt(delta//D)
    assert D in (1,2,3)
    parts=[]
    M=peel(N,2,2,parts,'exc_twos')
    M=peel(M,D*f,isqrt(4*q*D),parts,'exc_gcd')
    if M>1:
        v=(t-2)*pow(f,-1,M)%M
        assert (v*v+D)%M==0 and gcd(M,v)==1
        gram(tuple(y*pow(v,-1,M)%M for y in four(D)),M)
    assert prod(parts)*M==N
    stats['exc_cm']+=1


def count(f,model):
    # model=(a1,a2,a3,a4,a6) in a polynomial basis.
    a1,a2,a3,a4,a6=model
    add,mul=f.add,f.mul
    q=f.q
    z=Counter(mul(y,y) for y in range(q))
    h=Counter(mul(y,add(y,1)) for y in range(q))
    n=1
    for x in range(q):
        c=add(mul(a1,x),a3)
        v=add(mul(x,add(mul(x,add(x,a2)),a4)),a6)
        n+=h[f.div(v,mul(c,c))] if c else z[v]
    return n


def real_families(p,k):
    q=p**k
    f=Field(p,k)
    base=Field(p,1)
    # Generic j. Select a geometrically nontrivial twist by a nonsquare
    # (odd characteristic) or a parameter of absolute trace one.
    if p==2:
        a=next(t for t in range(1,q) if f.add(*(f.exp[f.log[t]*2**i%(q-1)] for i in range(k)))==1)
        generic=[((1,0,0,0,1),(1,a,0,0,1))]
    else:
        v=f.exp[1]
        vv=f.mul(v,v); vvv=f.mul(vv,v)
        if p==3:
            generic=[((0,1,0,0,b),(0,v,0,0,f.mul(b,vvv))) for b in range(1,p)]
        else:
            generic=[((0,0,0,1,b),(0,0,0,vv,f.mul(b,vvv)))
                     for b in range(1,p) if (4+27*b*b)%p]
    for E0,E in generic:
        t=p+1-count(base,E0)
        assert twist_case(p,t,k)==count(f,E)
        stats['actual_twists']+=1
    if p==2:
        cases=[(0,0,1,a,b) for a in range(2) for b in (0,1,f.exp[1])]
    elif p==3:
        cases=[(0,0,0,a,b) for a in (1,2,f.exp[1]) for b in (0,1,f.exp[1])]
    else:
        cases=[(0,0,0,0,a) for a in (1,2,f.exp[1])]+[(0,0,0,a,0) for a in (1,2,f.exp[1])]
    for E in cases:
        t=q+1-count(f,E)
        exceptional(p,k,t)
        stats['actual_exceptional']+=1


def main():
    assert __debug__
    for e in range(3,52,2):
        gauss_pair(e)
    for r in (2,3,4,5,7,8,9,11,13,16,17,19,23,25,27,29,31,37,41,43,47,49):
        for t in range(-isqrt(4*r),isqrt(4*r)+1):
            for d in range(2,28):
                twist_case(r,t,d)
    # Deliberately test higher powers of a prime dividing the order bound.
    for k in range(2,10):
        M=3**k
        e=3**(k-1)
        assert pow(4,e,M)==1
        parts=[]
        assert peel(M,4-1,3,parts,'nonreduced')==1 and parts==[3]*k
    for p,k in [(2,2),(2,3),(2,4),(2,5),(2,6),(2,7),(2,8),
                (3,2),(3,3),(3,4),(3,5),(3,6),(5,2),(5,3),(5,4),
                (7,2),(7,3),(11,2),(13,2),(17,2),(19,2)]:
        real_families(p,k)
    for k,v in stats.items():
        print(k,v)
    assert all(stats[k] for k in ('A','lambda+1','even','odd','overlap','exc_scalar','exc_zero','exc_cm'))
    print("PASS")


if __name__=="__main__":
    main()

