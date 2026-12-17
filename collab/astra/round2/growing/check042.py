"""Exact toy checks of the period multipliers, shadow sign, jets and greedy recursion."""
from itertools import product
from fractions import Fraction as F
from math import factorial, isqrt, comb

def tr(A):
    return list(map(list,zip(*A)))
def mul(A,B):
    return [[sum(x*y for x,y in zip(a,b)) for b in tr(B)] for a in A]
def sub(A,B):
    return [[x-y for x,y in zip(a,b)] for a,b in zip(A,B)]
def modsum(A,x):
    return tuple(sum(v*w for v,w in zip(a,x))%2 for a in A)
def od(A):
    return tuple(row[i]%2 for i,row in enumerate(A))
def identity(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]
def shear(i,j,t):
    A=identity(4)
    A[i][j]=t
    return A
def periods():
    ctr=bad=0
    for a,b in product(range(1,12), repeat=2):
        m=a*a+b*b
        if m%2==0:continue
        U=[[a,b,0,0],[-b,a,0,0],[0,0,a,b],[0,0,-b,a]]
        for i,j,t in product(range(4),range(4),(-3,-2,-1,1,2,3)):
            if i==j:continue
            W=shear(i,j,t)
            Z=shear(i,j,-t)
            B=mul(W,U)
            Q=mul(W,tr(W))
            J=mul(tr(Z),Z)
            C=mul(J,B)
            expected=[[m*x for x in r] for r in identity(4)]
            assert mul(tr(B),C)==expected and mul(B,tr(C))==expected
            o=(1,)*4
            assert modsum(B,o)==od(Q) and modsum(C,o)==od(J)
            assert modsum(tr(C),od(Q))==modsum(tr(B),od(J))==o
            if (modsum(tr(C),od(J)),modsum(tr(B),od(Q)))!=(o,o):
                bad+=1
                if (a,b,i,j,t)==(1,2,0,1,1):
                    print("m=5 diag Q,J, swapped pullbacks",od(Q),od(J),
                          modsum(tr(C),od(J)),modsum(tr(B),od(Q)))
            ctr+=1
    print("unimodular examples, swapped failures",ctr,bad)
    assert bad>0
def glue():
    # q^(3/2) monomials at every half-offset, after removing the integer part.
    odd=0
    for e in product((0,1),repeat=12):
        shifted=(sum(e)+1)%2==0
        coeff=(-(1)+(-1)**sum(e))//2
        assert coeff==-int(shifted)
        assert (-1-(-1)**(sum(e)+1))//2==coeff
        odd+=shifted
    assert odd==2048
    print("standard glued half-shell, nonzero coefficients",odd)
def commutator(A,B):
    return sub(mul(A,B),mul(B,A))
def outer(u):
    return [[a*b for a in u] for b in u]
def jet(u):
    X=outer(u)
    return [[(3+7*u[i]**2)*(i==j)+6*X[i][j] for j in range(12)] for i in range(12)]
def cumulants():
    # Orthogonal pair, generic rational orthogonal frame via a Householder reflection.
    z=[F(i) for i in range(1,13)]
    w=sum(x*x for x in z)
    H=[[F(i==j)-2*z[i]*z[j]/w for j in range(12)] for i in range(12)]
    assert mul(H,tr(H))==identity(12)
    for full,frame in [(False,identity(12)),(True,H)]:
        u,v=frame[:2]
        A,B=jet(u),jet(v)
        C=commutator(A,B)
        D=sub(commutator(outer(u),B),commutator(outer(v),A))
        assert all(x==6*y for cc,dd in zip(C,D) for x,y in zip(cc,dd))
        assert any(y for dd in D for y in dd)==full
        assert (len(set(a*a for a in u))==12)==full
        print("quartic commutator nonzero, distinct squared components",
              bool(any(y for dd in D for y in dd)),len(set(a*a for a in u)))
def greedy():
    # minimal positive parent s.t. s-floor(sqrt(s))^2=r.
    for r in range(1,8000):
        a=(r+1)//2
        u=a*a+r
        assert isqrt(u)==a
        if a:assert (a-1)**2+r>=a*a
        assert 4*u>=r*r
    # direct binomial size checks with V=n^3 and D=4^s (sufficiently large n).
    for n in (16,64,256):
        s=isqrt(n)
        D,V=4**s,n**3
        assert min(D,V)*max(D,V).bit_length()>=min(D,V)
        if n==16:assert comb(D+V,V).bit_length()<=V*(D+V).bit_length()+1
        print("n, log2 chart overhead (lower), log2 structural upper",n,
              s*((4**n.bit_length()*factorial(n.bit_length())).bit_length()-1),V*(D+V).bit_length())
def primitive():
    # A plane spanned by (I, R) for the displayed composite moduli.
    import math
    count=0
    for m in [3,5,9,15,21,25,27,35,45,49,65,81,125]:
        a,b=next((a,b) for a,b in product(range(m),repeat=2) if (a*a+b*b+1)%m==0)
        for i,j in product(range(m),repeat=2):
            v=(i,j,(a*i-b*j)%m,(b*i+a*j)%m)
            v=tuple((x+m//2)%m-m//2 for x in v)
            k,r=divmod(sum(x*x for x in v),m)
            assert r==0
            if math.gcd(k,m)==1:
                assert math.gcd(*v,m)==1
                count+=1
    print("composite primitive checks",count)
if __name__=="__main__":
    assert __debug__
    periods()
    glue()
    cumulants()
    greedy()
    primitive()
    print("PASS")
