"""Small exact checks for #013, Track 4A sections 2-5."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from math import gcd
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"coupling"))
from check_masks import Field,Curve,normalized,echelon

def picard():
    E=Curve(Field(13,[0]),2,0)
    P=(1,4)
    def i(Q):
        return ((-Q[0])%13,(8*Q[1])%13) if Q else None
    def mul(n,Q):
        z=E.multiples(Q)
        return z[n%len(z)]
    assert len(E.pts)==10 and len(E.multiples(P))==5 and i(P)==mul(-2,P)
    assert all(i(i(Q))==mul(-1,Q) for Q in E.pts)
    kernel1=[Q for Q in E.pts if E.plus(Q,i(Q)) is None]
    kernel5=[Q for Q in E.pts if E.plus(mul(2,Q),i(Q)) is None]
    assert set(kernel1)=={None,(0,0)} and len(kernel5)==5
    assert E.plus(E.plus(P,mul(-1,i(P))),mul(6,P))==E.plus(mul(2,P),mul(-1,i(P)))
    assert 2+4==5+1 and gcd(2*5,13)==1
    print("Picard: nonzero 2-torsion class",kernel1[1], "psi-kernel size",len(kernel5))

def x03():
    p=7
    a=lambda s:3*(1-s)%p
    delta=lambda s:(a(s)**3-27)%p
    c4=lambda s:(a(s)**4-24*a(s))%p
    assert delta(0)==0 and (-81)%p and c4(0) and delta(1) and not c4(1)
    E=[None]+[(x,y) for x,y in product(range(p),repeat=2) if (y*y+y-x**3)%p==0]
    assert pow(2,3,p)==1 and len([Q for Q in E if not Q or 2*Q[0]%p==Q[0]])==3
    print("X0(3): simple node at S=0, smooth CM fiber S=1, marked kernel over base")

def chart(k):
    B=5**k
    b=2*B**k
    M=1+b*b*B
    s=k+2
    assert B**(s-1)<=2*b*B<B**s
    # F=(1,b; -bB,1). Solve A_F^t x = y where only the second entry of the last block is 1.
    last=[F(b*B*B**(s-1),M),F(B**(s-1),M)]
    blocks=[[[0]*2 for _ in range(2)] for _ in range(s)]
    blocks[0]=[[1,0],[0,1]]
    blocks[k][0][1]=2
    blocks[k+1][1][0]=-2
    def Ft(i):
        return [sum(blocks[i][v][u]*last[v] for v in range(2)) for u in range(2)]
    prev=[0,0]
    for i in range(s-1):
        prev=[(x-y)/B for x,y in zip(prev,Ft(i))]
    assert [y-x for x,y in zip(prev,Ft(s-1))]==[0,1]
    assert F(B,3)<last[0]<F(B,2)
    return B,M.bit_length(),float(last[0])

def masks():
    for p,a,b,r in [(19,0,2,13),(37,5,0,13)]:
        K=Field(p,[0])
        E=Curve(K,a,b)
        L=next(L for P in E.pts if len(L:=E.multiples(P))==r)
        f=next(normalized(E,L))
        C=[[f[(k-j)%r] for k in range(r)] for j in range(r)]
        assert len(echelon(K,C,r))==r-1
        for x in range(r):
            for j in range(r):
                lhs=sum(f[(k+1-j+x)%r] for k in range(r) if k!=j)
                rhs=f[(x+1)%r]*sum(f[(j+1-k)%r] for k in range(r) if k!=j)
                assert (lhs-rhs)%p==0
        assert any(sum(C[i][j] for j in range(1,r))%p for i in range(r))
        print("CM",p,"circulant rank",r-1,"valid off-diagonal support",r*(r-1))
    K=Field(2,[1,1,0,0,0,0])
    E=Curve(K,0,7,h=1)
    L=next(L for P in E.pts if len(L:=E.multiples(P))==3 and list(normalized(E,L)))
    f=next(normalized(E,L))
    mu=next(u for u in range(1,64) if K.mul[K.pow(u,-3)][E.vertical(L[1])]==f[2])
    G=K.add[1][K.inv[mu]]
    assert G not in (0,1)
    print("ordinary binary",L[1],"mu",mu,"G",G)

def windows():
    for L in range(1,601):
        assert all((1+x)**L>=(1+L)**x for x in [0,1,L//2,L-1,L])
    print("600 unequal width checks")

if __name__=='__main__':
    assert __debug__
    picard()
    x03()
    print("Kani (radix, bits, inverse entry)",[chart(i) for i in (1,2,4,8,16)])
    masks()
    windows()
    print("PASS")

