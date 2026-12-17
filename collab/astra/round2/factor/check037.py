"""Exact, small independent regressions for Neon #037. Python 3.10+, no external packages."""
from collections import Counter
from itertools import product,combinations
from math import gcd,isqrt


def octonion_split():
    # a=(1+i,0) in Cayley-Dickson pairs acts by (x,y) -> ((1+i)x,y(1+i)).
    # Signed swaps or transposition do not affect Hamming weights.
    def pair(x,y): return ((x-y)%3,(x+y)%3)
    def images(x): return sum((pair(x[i],x[i+1]) for i in range(0,8,2)),())
    assert sum(sum(c!=0 for c in x+images(x))==3 for x in product(range(3),repeat=8))==32
    print("m=3 quaternion-supported octonion graph: 16 unit pairs")


def pp(n):
    if n<=1: return False
    p=next((p for p in range(2,isqrt(n)+1) if n%p==0),n)
    while n%p==0: n//=p
    return n==1


def four(n):
    # Independent tiny oracle standing in for the factored norm step only.
    for a in range(isqrt(n)+1):
        for b in range(isqrt(n-a*a)+1):
            t=n-a*a-b*b
            for c in range(isqrt(t)+1):
                d=isqrt(t-c*c)
                if c*c+d*d==t: return (a,b,c,d)
    raise AssertionError(n)


def dispatch(x,M):
    assert sum(t*t for t in x)%M==0
    for idx in combinations(range(1,8),3):
        A=[x[j] for j in (0,*idx)]
        B=[x[j] for j in range(1,8) if j not in idx]
        h=sum(t*t for t in A)
        g=gcd(h,M)
        if g==M: continue
        if g!=1: return "split",g
        a,b,c,d=A
        i,j,k,l=B
        z=(i*a+j*b+k*c+l*d,-i*b+j*a-k*d+l*c,-i*c+k*a-l*b+j*d,-i*d+l*a-j*c+k*b)
        return "quat",tuple((t*pow(h,-1,M))%M for t in z)
    return "split",next(gcd(t,M) for t in x if 1<gcd(t,M)<M)


def greedy(M):
    b=[]
    for _ in range(4):
        b.append(isqrt(M))
        M-=b[-1]**2
    return tuple(b),M


def schedule(M):
    assert M%2 and not pp(M)
    for j in range((M-1).bit_length()+1):
        for i in range(j+1):
            for k in range(1,min(2**i,M-1)+1):
                if gcd(k,M)>1: return j,i,k,("split",gcd(k,M))
                b,r=greedy(k*M)
                if r==0: return j,i,k,dispatch(b+(0,0,0,0),M)
                g=gcd(r,M)
                if g==M: continue
                if g>1: return j,i,k,("split",g)
                rem=r
                for p in range(2,2**(j-i)+1):
                    while rem%p==0: rem//=p
                if rem==1 or pp(rem): return j,i,k,dispatch(four(r)+b,M)
    raise AssertionError(M)


def test_schedule():
    levels=Counter()
    # Invert the greedy steps to force a genuinely composite, non-prime-power remainder.
    fixtures=[]
    for r in (6,10,12,14,15,18,20,21):
        for off in range(20):
            M=r
            for _ in range(4):
                M+=((M+1)//2+off)**2
            if M%2 and gcd(M,r)==1 and sum(M%p==0 for p in (3,5,7,11,13,17,19,23,29,31))>=2:
                assert greedy(M)[1]==r
                fixtures.append(M)
                break
    assert fixtures
    for M in list(range(3,3500,2))+fixtures:
        if pp(M): continue
        j,i,k,(tag,val)=schedule(M)
        levels[j]+=1
        if tag=="split": assert 1<val<M and M%val==0
        else: assert (sum(t*t for t in val)+1)%M==0
        if M in (65,901): assert k==1 and greedy(M)[1]==0
    assert levels[1]>0
    print("Diagonal cutoff levels",dict(levels),"forced",fixtures)


if __name__=="__main__":
    assert __debug__
    octonion_split()
    test_schedule()
    assert pow(2,58,231)==58 and pow(2,116,231)==130
    assert all(pow(k,561,561)==k for k in range(561))
    print("PASS")
