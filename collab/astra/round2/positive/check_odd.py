"""Finite arithmetic checks for the smooth-generator proof; no curve solver."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, prod

def factors(n):
    out={}
    a=2
    while a*a<=n:
        while n%a==0:
            n//=a
            out[a]=out.get(a,0)+1
        a+=1
    if n>1:out[n]=1
    return out

def prime(n):
    return n>1 and all(n%d for d in range(2,isqrt(n)+1))

def order(g,s):
    d=s-1
    for p in factors(d):
        while d%p==0 and pow(g,d//p,s)==1:d//=p
    assert pow(g,d,s)==1
    return d

def generate(s,gens):
    # Use one representative for the largest power of each prime.
    pieces={}
    for b in gens:
        d=order(b,s)
        for p,e in factors(d).items():
            if p not in pieces or e>pieces[p][0]:
                pieces[p]=(e,b,d//p**e,d)
    R=prod(p**v[0] for p,v in pieces.items())
    w=prod(pow(b,k,s) for e,b,k,d in pieces.values())%s
    assert order(w,s)==R and all(pow(b,R,s)==1 for b in gens)
    def word(i):
        return [(b,i*k%d) for e,b,k,d in pieces.values() if i*k%d]
    def value(word):
        return prod(pow(b,k,s) for b,k in word)%s
    pairs=[]
    h=1
    for i in range(R):
        k=(-1-h)%s
        if pow(k,R,s)==1:
            pairs.append((i,k))
        h=h*w%s
    c=(s-1)//R
    # The integer inequality from Jacobi orthogonality.
    assert (c*c*len(pairs)-(s-2))**2<=s*(c*c-1)**2
    if not pairs:return R,None
    i,k=pairs[0]
    j=next(j for j in range(R) if pow(w,j,s)==k)
    wi,wj=word(i),word(j)
    assert (1+value(wi)+value(wj))%s==0
    return R, (wi,wj)

@lru_cache(None)
def ternary(b):
    for a in range(isqrt(b)+1):
        for d in range(isqrt(b-a*a)+1):
            c=isqrt(b-a*a-d*d)
            if a*a+d*d+c*c==b:return a,d,c
    raise ValueError(b)

def norm4(x,b,B,s):
    if b==2:
        z=(1,pow(x,(s+1)//2,B),0,0)
    else:
        assert prime(b) and b%8==3
        qr={j*j%b for j in range(1,b)}
        c=[1]+[0]*(b-1)
        for j in qr:
            c=[(x*c[l]-c[(l-j)%b])%B for l in range(b)]
        plus,minus=c[1],c[next(i for i in range(1,b) if i not in qr)]
        assert all(c[j]==(plus if j in qr else minus) for j in range(1,b))
        U,V=2*c[0]-plus-minus,plus-minus
        z=tuple(a*pow(2,-1,B)%B for a in [U,*[V*d for d in ternary(b)]])
    assert (sum(t*t for t in z)-sum(pow(x,k,B) for k in range(b)))%B==0
    return z

def qmul(X,Y,B):
    a,b,c,d=X
    e,f,g,h=Y
    return tuple(z%B for z in (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
                              a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e))

def wordnorm(word,u,B,s):
    v=u
    z=(1,0,0,0)
    h=1
    for b,e in word:
        for _ in range(e):
            z=qmul(z,norm4(v,b,B,s),B)
            v=pow(v,b,B)
            h=h*b%s
    assert v==pow(u,h,B)
    assert (sum(t*t for t in z)*(1-u)-1+v)%B==0
    return h,z

def root(B,s):
    value=0
    for p,e in factors(B).items():
        d=p**e
        assert (p-1)%s==0
        r=next(z for a in range(2,p) if (z:=pow(a,(p-1)*p**(e-1)//s,d))%p!=1)
        value+=r*(B//d)*pow(B//d,-1,d)
    value%=B
    assert gcd(value-1,B)==1 and pow(value,s,B)==1
    return value

def verify(s,B,w):
    u=root(B,s)
    h,z=wordnorm(w[0],u,B,s)
    k,y=wordnorm(w[1],u,B,s)
    a=pow(u,(s+1)//2,B)
    b=pow(a,h+1,B)
    out=[a*v%B for v in z]+[b*v%B for v in y]
    assert (h+k+1)%s==0 and (1+sum(v*v for v in out))%B==0
    return out

def test():
    stats=Counter()
    samples=[]
    for s in range(3,1200,2):
        if not prime(s):continue
        stats["prime orders"]+=1
        chosen=None
        for cutoff in (2,3,11,19,43,59,67):
            gens=[2]+[b for b in range(3,cutoff+1,8) if b!=s and prime(b)]
            R,words=generate(s,gens)
            stats["subgroups"]+=1
            if words is None:
                stats["empty small trial"]+=1
                continue
            if R%2:stats["odd-order pair"]+=1
            if R<s-1:stats["proper subgroup pair"]+=1
            if chosen is None or (R%2==1 and cutoff<=11):chosen=words,R
        assert chosen
        words,R=chosen
        p,r=[j for j in range(2*s+1,200*s+2,2*s) if prime(j)][:2]
        for B in (p,p**2,p*r,p**2*r):
            out=verify(s,B,words)
            stats["eight-square witnesses"]+=1
            if B==p**2*r and len(samples)<4 and R%2:
                samples.append((s,B,R,words,out))
    print(dict(stats))
    print("odd-order examples",samples)
    # Auxiliary period evaluated at p and 1 where the ambient ring may contain b.
    count=0
    for b in (3,11,19,43,59,67,83):
        for B in (b,b*b,3*b,5*b,9*b*b):
            for x in (0,1,2,b-1,b,b+1,2*b+3):
                norm4(x,b,B,3)
                count+=1
    print("nonunit auxiliary prime checks",count)
    # Check the character-sum count for *every* subgroup of the small fields.
    check=0
    for s in (p for p in range(3,700) if prime(p)):
        g=next(x for x in range(2,s) if order(x,s)==s-1)
        for r in range(1,s):
            if (s-1)%r:continue
            idx=(s-1)//r
            H={pow(g,idx*i,s) for i in range(r)}
            N=sum((-1-h)%s in H for h in H)
            assert (N*idx**2-(s-2))**2<=(idx**2-1)**2*s
            check+=1
    print("all-subgroup count inequalities",check)
    print("PASS")

if __name__=="__main__":
    assert __debug__
    test()
