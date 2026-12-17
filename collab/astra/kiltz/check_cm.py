"""Arithmetic only. Synthetic Frobenius traces, including non-realizable ones.
No curve input or practical parameters. Python 3.10+, stdlib.
"""
from functools import lru_cache
from math import gcd,isqrt,prod
from collections import Counter
from itertools import product
from check_composite import representations,dot,norm

counts=Counter()

def split_excess(v):
    D=1
    p=2
    while p*p<=v:
        if v%(p*p)==0: v//=p*p
        elif v%p==0: D*=p; v//=p
        else: p+=1
    return D*v

def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g+c*e+d*f-b*h, a*h+d*e+b*g-c*f)

@lru_cache(None)
def decompose(n):
    if n==1: return 1,0,0,0
    for i in range(2,isqrt(n)+1):
        if n%i==0: return mul(decompose(i),decompose(n//i))
    return next(representations(n))   # small prime fixture only

def check(q,t):
    discr=4*q-t*t
    if discr<=0: return
    D=split_excess(discr)
    f=isqrt(discr//D)
    assert D*f*f==discr
    N=q+1-t
    M=N
    parts=[]
    while (b:=gcd(M,D*f))>1:
        assert b*b<=4*q*D
        parts.append(b); M//=b
    assert M*prod(parts)==N
    if len(parts)>1: counts['iterated']+=1
    if any(gcd(x,y)>1 for i,x in enumerate(parts) for y in parts[i+1:]): counts['overlap']+=1
    while (b:=gcd(M,2*3*5*7))>1:
        M//=b
    counts['all']+=1
    if M==1: return
    z=(t-2)*pow(f,-1,M)%M
    assert (z*z+D)%M==0 and gcd(z,M)==1
    a=decompose(D)
    assert norm(a)==D
    T=tuple(v*pow(z,-1,M)%M for v in a)
    B=[mul(T,v) for v in ((1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1))]
    for i,j in product(range(4),repeat=2):
        assert (dot(B[i],B[j])+int(i==j))%M==0
    counts['quaternion']+=1
    if D%8==7: counts['needs_four']+=1
    if all(a): return
    y=sorted(a,key=abs)[1:]
    nonzero=sorted((abs(v) for v in y if v),reverse=True)
    while len(nonzero)<3: nonzero.append(0)
    c,d,e=nonzero
    S=c*c+d*d
    while (b:=gcd(M,S))>1:
        assert b<=D
        M//=b
    if M==1: return
    inv=pow(S,-1,M)
    assert (((c*z+d*e)*inv)**2+((c*e-d*z)*inv)**2+1)%M==0
    counts['two_coordinate']+=1

def main():
    assert __debug__
    for p in [2,3,5,7,11,13,17,19,23,29,31,43,59,73,127,233,257,419]:
        q=p
        while q<=30000:
            for t in range(-isqrt(4*q),isqrt(4*q)+1):
                check(q,t)
            q*=p
    for k in ('quaternion','needs_four','two_coordinate','overlap','iterated'):
        assert counts[k]
    print(dict(counts))
    print("PASS")

if __name__=='__main__': main()
