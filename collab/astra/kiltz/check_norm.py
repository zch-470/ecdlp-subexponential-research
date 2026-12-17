"""Exact finite checks of norm splitting, without randomized or asymptotic search."""
from itertools import combinations
from math import gcd,isqrt
from collections import Counter
from functools import cache
from check_cm import mul,decompose
from check_composite import norm

counts=Counter()


def quotient(a,b,m):
    inv=pow(norm(b),-1,m)
    t=mul(a,(b[0],-b[1],-b[2],-b[3]))
    result=tuple(x*inv%m for x in t)
    assert (1+norm(result))%m==0
    return result


def merge(u,v,A,B):
    m=u*v
    w=v
    while (g:=gcd(w,u))!=1: w//=g
    s=u
    n=m//w
    while s<n:
        s=gcd(n,s*s)
        z=(1+norm(A))*pow(2,-1,s)
        A=tuple(t*(1+z)%s for t in A)
        assert (1+norm(A))%s==0
        counts['lift']+=1
    return tuple(a+n*((b-a)*pow(n,-1,w)%w) for a,b in zip(A,B))


@cache
def small(m):
    # Small reference witness; the proof uses a representation oracle instead.
    return reduce8(decompose(m)+(0,)*4)


def reduce8(v):
    m=norm(v)
    for ids in combinations(range(8),4):
        a=tuple(v[i] for i in ids)
        t=norm(a)
        if not 0<t<m: continue
        b=tuple(v[i] for i in range(8) if i not in ids)
        g=gcd(t,m)
        if g==1:
            counts['unit']+=1
            return quotient(b,a,m)
        counts['split']+=1
        break
    else:
        g=isqrt(m)
        assert g*g==m
        counts['one_coordinate']+=1
    assert 1<g<m
    x=merge(g,m//g,small(g),small(m//g))
    assert (1+norm(x))%m==0
    return x


def tuples(m,h=8,top=1000):
    if h==0:
        if m==0: yield ()
        return
    for a in range(min(isqrt(m),top),-1,-1):
        if h*a*a<m: break
        for t in tuples(m-a*a,h-1,a):
            yield (a,)+t


def main():
    assert __debug__
    for m in range(3,106,2):
        for t in tuples(m):
            assert (norm(reduce8(t))+1)%m==0
            counts['represented']+=1
    for p in (2,3,5,7,11,13,23,29,43,59,101):
        q=p
        while q<10**5:
            for d in range(1,2*isqrt(q)+2):
                M=q+d
                while (g:=gcd(2*p,M))>1: M//=g
                if M>1:
                    assert gcd(d,M)==1
                    quotient(decompose(q),decompose(d),M)
                    counts['trace']+=1
            q*=p
    assert all(counts[k]>0 for k in ('unit','split','lift','one_coordinate'))
    print(dict(counts))
    print("PASS")
if __name__=='__main__': main()
