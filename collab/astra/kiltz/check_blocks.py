"""Synthetic exact checks for cyclotomic blocks. Python >=3.10, stdlib only."""
from math import gcd,isqrt,prod
from functools import cache
from collections import Counter
from fractions import Fraction as Q

counts=Counter()
def prime(n): return n>1 and all(n%i for i in range(2,isqrt(n)+1))
def divisors(n): return [d for d in range(1,n+1) if n%d==0]

@cache
def phi(j):
    # Exact cyclotomic polynomial via truncated product (Möbius inversion).
    def mu(k):
        if any(k%(p*p)==0 for p in range(2,isqrt(k)+1)): return 0
        return (-1)**sum(prime(p) for p in divisors(k))
    if j==1: return [-1,1]
    v=sum(gcd(j,x)==1 for x in range(j))
    r=[1]+[0]*v
    for d in divisors(j):
        m=mu(j//d)
        if m==1:
            for i in range(v,d-1,-1): r[i]-=r[i-d]
        if m==-1:
            for i in range(d,v+1): r[i]+=r[i-d]
    assert r[-1]==1
    return r

def val(f,x,n):
    y=0
    for c in reversed(f): y=(y*x+c)%n
    return y

@cache
def period_pair(e):
    b=next(b for b in range(3,100000,8) if (b+1)%e==0 and prime(b))
    # Monic polynomial of quadratic residues, by Newton identities.
    D=[(Q(1),Q(0))]
    for j in range(1,(b+1)//2):
        a=c=0
        for k in range(1,j+1):
            u,v=D[-k]
            s=1 if pow(k,(b-1)//2,b)==1 else -1
            a+=u+b*s*v
            c+=v-s*u
        D.append((a/(2*j),c/(2*j)))
    L=[int(2*x) for x,y in reversed(D)]
    H=[int(2*y) for x,y in reversed(D)]
    assert list(zip(L,H))==[(2*x,2*y) for x,y in reversed(D)]
    coeff=[0]*b
    for i,a in enumerate(L):
        for j,c in enumerate(L):
            coeff[i+j]+=a*c+b*H[i]*H[j]
    assert coeff==[4]*b
    w=next((i,j,isqrt(b-i*i-j*j)) for i in range(isqrt(b)+1)
           for j in range(isqrt(b-i*i)+1) if isqrt(b-i*i-j*j)**2==b-i*i-j*j)
    counts['period_identities']+=1
    return L,H,w

def block(j,r,t):
    A,B=0,0
    f=phi(j)
    for z in reversed(f): A,B=B+t*A,z-r*A
    N=B*B+t*A*B+r*A*A
    assert N>0
    if j<=2:
        assert N==r+1+(-t if j==1 else t)
        return N
    M=N
    parts=[]
    g=gcd(A,B)
    assert N%(g*g)==0
    for base in (2*j,g):
        while (d:=gcd(base,M))>1:
            assert d*d<=N or base==2*j
            M//=d
            parts.append(d)
    if g>1: counts['nontrivial_gcd']+=1
    if len(parts)>1: counts['repeated']+=1
    assert prod(parts)*M==N
    if M==1: return N
    assert gcd(M,A)==1
    x=-B*pow(A,-1,M)%M
    assert (x*x-t*x+r)%M==val(f,x,M)==0
    assert pow(x,j,M)==1
    for d in divisors(j)[:-1]:
        assert gcd(pow(x,d,M)-1,M)==1
    if j%4==0:
        assert (pow(x,j//4,M)**2+1)%M==0
        counts['binary']+=1
    else:
        e=j if j%2 else j//2
        u=x if j%2 else x*x%M
        L,H,w=period_pair(e)
        scale=pow(u,(e+1)//2,M)*pow(2,-1,M)%M
        quaternion=[val(L,u,M)*scale]+[val(H,u,M)*scale*v for v in w]
        assert (1+sum(v*v for v in quaternion))%M==0
        counts['quaternion']+=1
    return N

def main():
    assert __debug__
    for m in range(2,31):
        for r in (2,3,4,5,7,9,11,13,16,17,19,25,31,49):
            for t in range(-isqrt(4*r),isqrt(4*r)+1):
                z0,z1=2,t
                for _ in range(1,m):
                    z0,z1=z1,t*z1-r*z0
                for sign in (1,-1):
                    indices=[i for i in divisors(2*m) if (m%i==0)==(sign==1)]
                    assert prod(block(i,r,t) for i in indices)==r**m+1-sign*z1
                    counts['inputs']+=1
                    effective=max(2 if i<=2 else len(phi(i))-1 for i in indices)
                    assert effective<=m
    assert all(counts[k] for k in ('binary','quaternion','repeated','nontrivial_gcd'))
    print(dict(counts))
    print("PASS")

if __name__=='__main__': main()
